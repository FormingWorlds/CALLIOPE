# Code architecture

CALLIOPE is a small package of 11 pure Python modules, plus `__init__.py` and a `data/` folder with 2 partition files (`partition_coefficients_placeholder.toml` and `partition_laws_core.toml`) and the iron volume table `paleos_fe_volumes.npz`. The build writes `_version.py`. The package has no compiled extensions and no thread or process pools. This page maps each module to its responsibility and shows how they call each other.

## Package layout

```
src/calliope/
├── __init__.py              # version string only
├── _version.py              # package version, written by the build
├── constants.py             # molar masses, element list, plotting colours
├── oxygen_fugacity.py       # IW buffer parameterisations
├── chemistry.py             # ModifiedKeq class, six redox couples
├── solubility.py            # solubility classes of the reactive and noble gases
├── h2_melt.py               # H2 in silicate melt, activity model
├── melt_oxygen.py           # O from the silicate per S and N, S and N limits of a melt
├── solve.py                 # speciation, mass balance, outer solver
├── metal.py                 # partition file reader, partition laws, named laws, metal reservoir masses
├── core_split.py            # core and mantle split of a bulk inventory
├── iw_pressure.py           # pressure dependence of the IW buffer up to core pressures
├── structure.py             # simple core/mantle mass split
└── data/                    # partition_coefficients_placeholder.toml, partition_laws_core.toml, paleos_fe_volumes.npz
```

Plus the test suite:

```
tests/
├── test_<module>.py         # unit tests per module, for example test_metal.py, test_solve.py
├── test_core.py             # tests of calliope.constants
├── test_stoichiometry.py    # cross-module mass-balance tests
└── test_init.py             # version smoke test
```

And the development tooling under `tools/` (Jupyter notebooks for fitting JANAF tables to Schaefer-style functional forms; the JANAF source data files for H$_2$S, NH$_3$, S$_2$).

## Module responsibilities

### `constants.py`

Exports the static data CALLIOPE needs:

- `M_earth`, `R_earth`, `R_core_earth`, `M_core_earth`, `ocean_moles`: planetary reference values for unit conversions.
- `const_G`, `mol`, `R_gas`: physical constants.
- `molar_mass`: dictionary mapping species names to kg/mol.
- `volatile_species`: ordered list of the eleven species CALLIOPE handles.
- `element_list`: ordered list of the elements H, O, C, N, S, He, Ne, Ar, Kr and Xe. `element_list_chnos` holds the first five.
- `dict_colors`: colour scheme used in PROTEUS plots (so figures across the ecosystem stay consistent).

Pure data; no side effects, no logic.

### `oxygen_fugacity.py`

Single class `OxygenFugacity` with four model methods (`hirschmann` default, `fischer`, `oneill` legacy, `sastre27`, which is `hirschmann` at 1 bar and, with a pressure, the buffer of `iw_pressure.sastre27`). Stateless: instantiate once, call repeatedly with `(T, fO2_shift)`. See [Oxygen fugacity](oxygen_fugacity.md) for the equations.

### `iw_pressure.py`

The IW buffer at depth: `sastre27(T, P)` gives $\log_{10} f_{\mathrm{O}_2}$ with $T$ in K and $P$ in GPa, and `sastre27_flags` marks the points outside the data behind it. The helper functions give the Fe and FeO volumes and the iron melting curve. See [Oxygen fugacity](oxygen_fugacity.md).

### `chemistry.py`

Single class `ModifiedKeq` with eight model methods (`schaefer_C`, `schaefer_H`, `schaefer_CH4`, `janaf_CO`, `janaf_H2`, `janaf_SO2`, `janaf_H2S`, `janaf_NH3`). Composes with `OxygenFugacity` to produce the modified equilibrium constant $G_\mathrm{eq}(T, f_{\mathrm{O}_2})$. See [Equilibrium chemistry](equilibrium_chemistry.md).

### `solubility.py`

Eight concrete subclasses of an abstract `Solubility` base: `SolubilityH2O`, `SolubilityCO2`, `SolubilityCO`, `SolubilityCH4`, `SolubilityN2`, `SolubilityS2`, `SolubilityH2`, and `SolubilityNobleGas` for the noble gases. The constructor selects the composition, the law or the noble gas. The `__call__` interface is uniform (`solubility(p, *args)` returns ppmw) but the `*args` differ per species: H$_2$O takes only $p$, CO$_2$ takes $(p, T)$, S$_2$ takes $(p, T, \Delta\mathrm{IW})$, etc. This irregularity is by design; flat-out wrapping into a uniform signature would hide the actual physical dependences.

See [Solubility laws](solubility.md) for the equations.

### `h2_melt.py`

The H$_2$ law `'basalt_gilmore26'`: `h2_mole_fraction` and `h2_ppmw` give the H$_2$ content of the melt, `critical_temperature` and `is_miscible` say where gas and melt are 1 fluid. `SolubilityH2` calls `h2_ppmw`. See [H$_2$ in the melt](h2_melt.md).

### `melt_oxygen.py`

The settings of `ddict['melt_oxygen']` with the oxygen that each S and each nitride N of the melt sets free, and `sulfur_limit`, the largest S content of a melt. `solve.py` counts this oxygen in the O balance and compares the melt with the limits. See [Oxygen from dissolved sulfur and nitrogen](melt_oxygen.md).

### `solve.py`

The orchestration layer. Two solver entry points, the buffered mode and the authoritative-O mode, share the speciation tree and aggregation functions:

- `equilibrium_atmosphere(target_d, ddict, ...)`: buffered-mode outer driver. Takes a four-key `target_d` and the IW-buffer offset in `ddict`, solves the $4\times 4$ H/C/N/S mass-balance system. In both modes, each noble gas in use adds 1 key and 1 pressure.
- `equilibrium_atmosphere_authoritative_O(target_d, ddict, ...)`: authoritative-O outer driver. Takes a five-key `target_d` (H, C, N, S, O) and solves the $5\times 5$ system for the four pressures plus $\Delta\mathrm{IW}$. See [Authoritative-oxygen mode](authoritative_oxygen.md) for the augmented mass balance.

Plus seven shared helpers:

- `get_partial_pressures(pin, ddict)`: walks the eleven-species speciation tree from the four primary pressures.
- `atmosphere_mass(pin, ddict)`: applies Bower et al. (2019)[^cite-bower2019] Eq. 2 to every species and aggregates atomic-mass tallies per element.
- `dissolved_mass(pin, ddict)`: applies the chosen solubility law for each soluble species and aggregates atomic-mass tallies per element.
- `get_target_from_params(ddict)`: translates `hydrogen_earth_oceans`, `CH_ratio`, `nitrogen_ppmw`, `sulfur_ppmw` into kg-per-element targets (four-key, for the buffered mode).
- `get_target_from_pressures(ddict)`: back-computes kg-per-element targets from prescribed initial atmospheric pressures.
- `get_initial_pressures(target_d)`: random guess generator for the four primary pressures, used after a failed [start in $\ln p$](mass_balance.md#start-in-ln-p).
- `get_initial_pressures_with_fO2(target_d, fO2_hint, ...)`: random guess generator for the authoritative-O solver. It gives the start when the $\Delta\mathrm{IW}$ search fails, and every restart, with its own $\Delta\mathrm{IW}$ redraw.

Plus the inner-loop residual functions `func` (four-vector for buffered) and `func_authoritative_O` (five-vector), the L2-norm objectives `obj` and `obj_authoritative_O`, and three private versions (`_get_partial_pressures`, `_atmosphere_mass`, `_dissolved_mass`) that take `fO2_shift` as a positional argument so both solver modes can share the physics path.

`_log_pressure_start(...)` gives the cold start of the buffered mode: the root of the balances in $\ln p$, with a small generator of its own. `_checked_state(...)` holds the rules that a root must pass in both modes: finite values, closed balances, no negative pressure and no gas above $10^7$ bar. `_fO2_shift_ceiling(...)` gives the largest accepted $\Delta\mathrm{IW}$ at a temperature, in both modes. These private helpers serve only the authoritative-O mode. `_warm_start_authoritative_O(...)` builds the start of a cold start from a 1-D search on $\Delta\mathrm{IW}$ with `equilibrium_atmosphere`. `_o_budget_conditioning(...)` gives, at the root, the sensitivity $(1/M_\mathrm{O})\,\mathrm{d}m_\mathrm{O} / \mathrm{d}\log_{10} f_{\mathrm{O}_2}$, returned as `dlnO_dlog10fO2`, and the sum over the other budgets $m_e$ of $(1/M_\mathrm{O})\,|\partial m_\mathrm{O} / \partial \ln m_e|$. Here $m_\mathrm{O}$ is the O budget, and $M_\mathrm{O}$ (`_o_scale`) is the O from the silicate plus the budget where that is above 0, because the budget itself can be near or below 0; together with `rtol`, these 2 values give `fO2_shift_uncertainty` ([How well the O budget sets $\Delta\mathrm{IW}$](authoritative_oxygen.md#o-budget-conditioning)).

`get_partial_pressures` is *the* call that defines what species CALLIOPE knows about. To add a new species, you add an entry in `volatile_species` (constants.py), an entry in `molar_mass` (constants.py), a `ModifiedKeq` model method (chemistry.py) if it is a derived species, a `Solubility` subclass (solubility.py) if it has dissolved-melt physics, and the speciation step in `get_partial_pressures` plus the atomic-mass tally in `atmosphere_mass`. Tests need the analytical-vs-code consistency check in `tests/test_stoichiometry.py`.

### `metal.py`

The optional metal reservoir ([Metal reservoir](metal.md)). `load_partition_table` reads and checks a partition file, `partition_table` builds one with registered laws in place, and `check_partition_table` checks a table before the solve uses it; `log10_D` evaluates one law and `mass_D` converts its $D$ to the mass basis; `exchange_metal` gives the O and Si of the metal from their exchange $K_D$; `metal_masses` gives the mass of each element in the metal; `out_of_range` sets the range flags. `solve.py` calls them in 2 places: `_core_masses` (through `metal_masses`) adds the core term to `func` and `func_authoritative_O`, and `_with_metal` runs the fixed point on the metal composition. `equilibrium_atmosphere` and `equilibrium_atmosphere_authoritative_O` call `_with_metal` when `metal_mass` is above zero. The folder `src/calliope/data/` holds the iron volume table and 2 partition files: `partition_coefficients_placeholder.toml` is the default table, and `partition_laws_core.toml` holds named laws for S, O and Si.

### `core_split.py`

`split_core_mantle` splits the bulk H, C, N and S of a planet between core and mantle at one equilibration point ([Core and mantle split](core_split.md)). It takes its laws by name from `metal.get_law`, runs a fixed point on the metal composition through `metal.mass_D`, checks the element ledger of every split and flags each law outside its range from the distances of `metal.range_distance`. No other module calls it.

### `structure.py`

Single function `calculate_mantle_mass(radius, mass, core_frac)` that returns `M_mantle = M_planet - M_core` assuming Earth-like core density. Only standalone runs use it. PROTEUS does not call it. Its outgassing step passes `hf_row['M_mantle']`, which the interior structure and energetics steps of PROTEUS set. The core mass comes from the structure solve; with Zalmoxis it is the mass enclosed at the core-mantle boundary node of the Zalmoxis mesh. PROTEUS passes no `metal_mass`, so a PROTEUS run has no metal reservoir.

## Call graph

```
            equilibrium_atmosphere              equilibrium_atmosphere_authoritative_O
                       │                                          │
                       ▼                                          ▼
              get_initial_pressures              get_initial_pressures_with_fO2
                       │                                          │
                       └────────────┬─────────────────────────────┘
                                    ▼
                    scipy.optimize.fsolve / minimize  ◄─── ModifiedKeq.__call__
                                    │                              ▲
                                    ▼                              │
                       func / func_authoritative_O                 │
                                    │                              │
                  ┌─────────────────┴─────────────────┐            │
                  ▼                                   ▼            │
        _atmosphere_mass                     _dissolved_mass       │
                  │                                   │            │
                  │     ┌─────────────────────────────┤            │
                  │     ▼                             ▼            │
                  │     _get_partial_pressures  Solubility{...}.__call__
                  │             │                                  │
                  ▼             ▼                                  │
        atmosphere_mean_molar_mass     ModifiedKeq.__call__  ◄─────┘
                                              │
                                              ▼
                                       OxygenFugacity.__call__
```

The graph is a DAG with a single feedback loop (the outer solver → residual → speciation → modified-equilibrium-constant cycle) and two entry points that start from different guess generators and meet at the residual function. On a cold start, `equilibrium_atmosphere_authoritative_O` also calls `equilibrium_atmosphere` through `_warm_start_authoritative_O`. The private versions (`_get_partial_pressures`, `_atmosphere_mass`, `_dissolved_mass`) take `fO2_shift` as a positional argument so both modes share the physics path; the public versions read it from `ddict` for backward compatibility. The solver hands its state on through the `pin` and `ddict` dictionaries; some modules also share private helpers and constants (`iw_pressure.py` and `oxygen_fugacity.py`, `metal.py` and the 2 solvers).

## What is *not* in CALLIOPE

By design:

- **No interior structure** (`structure.py` is a one-line fallback, not a real model).
- **No time stepping** (CALLIOPE is a steady-state equilibrium solver).
- **No I/O beyond small data files** (no NetCDF writes; the only file reads are the packaged partition files, the iron volume table `paleos_fe_volumes.npz` and the file you pass to `load_partition_table`; no logging beyond the module-level `log` handle).
- **No threading** (deterministic single-threaded; PROTEUS provides parallelism by sweeping at the outer level).
- **No JAX, no PyTorch** (pure NumPy + SciPy).
- **Little state** (the laws added with `register_law`, which last for one Python session; the warnings already logged, each logged once per process; and 2 cached tables, the iron volumes and the H$_2$ coexistence line).

These omissions are deliberate: CALLIOPE is a calculation kernel, not a framework. Anything that needs framework-level features (logging, status files, retries, parallel sweeps, plotting orchestration) lives in the PROTEUS wrapper.

## Performance

A single `equilibrium_atmosphere()` call takes:

- about 1 ms with a good warm start (`p_guess` from the previous iteration);
- about 3 ms with a cold start, and 10 to 20 ms with 5 noble gases;
- the residual evaluation (`func`) is $\le$1 ms; the bulk of the time is in `fsolve` step iteration.

A cold start of `equilibrium_atmosphere_authoritative_O` runs at most 40 of these buffered solves for its fO2 search before its own first attempt, about 0.05 to 0.1 s in total.

For batch use cases (sensitivity sweeps, parameter studies), wrap a Python loop around `equilibrium_atmosphere()`; the cost of the function call is small enough that running thousands of cases serially is straightforward. For Monte-Carlo studies with $10^5$+ cases, parallelise at the outer Python level (e.g. `multiprocessing.Pool.map`); CALLIOPE itself is not threaded but is process-safe.

## See also

- [API reference](../Reference/api/index.md) for the auto-generated per-symbol documentation.
- [Source on GitHub](https://github.com/FormingWorlds/CALLIOPE/tree/main/src/calliope) for the actual implementation.

[^cite-bower2019]: D. J. Bower, D. Kitzmann, A. S. Wolf, P. Sanan, C. Dorn, A. V. Oza, *[Linking the evolution of terrestrial interiors and an early outgassed atmosphere to astrophysical observations](https://doi.org/10.1051/0004-6361/201935710)*, Astronomy & Astrophysics, 631, A103, 2019. [SciX](https://scixplorer.org/abs/2019A%26A...631A.103B/abstract).
