# Coupling to PROTEUS

This page is the **practical recipe** for using CALLIOPE inside a PROTEUS coupled run: which TOML blocks matter, which settings are documented where, and which combinations are known to be safe.

For the underlying control flow (per-iteration sequence diagram, what the wrapper passes to `equilibrium_atmosphere()`, how warm-starts are constructed, what gets written back into `hf_row`), see the [theory page](../Explanations/proteus_coupling.md).

!!! note "Metal reservoir"
    The [metal reservoir](../Explanations/metal.md) of CALLIOPE is available in standalone runs only. PROTEUS does not pass `metal_mass`, and no PROTEUS config key turns it on, so a coupled run keeps all of the H, C, N and S in the gas and the melt.

## Minimal `[outgas]` block

A PROTEUS config file starts with the line `config_version = "3.4"`; PROTEUS refuses a file without it. The short blocks on this page leave it out.

```toml
[outgas]
module       = "calliope"     # or "atmodeller" or "dummy"
fO2_shift_IW = 2.0            # log10 shift relative to IW buffer (default)
mass_thresh  = 1e16           # kg; an element below it has a zero guess;
                              # also the absolute tolerance of a fallback
T_floor      = 700.0          # K, magma temperatures below this are clipped
solver_rtol  = 1e-4           # relative tolerance on mass balance
solver_atol  = 1e-6           # fsolve step tolerance (mapped to xtol, not atol)
h2_binodal   = false          # Rogers+2025 H2-MgSiO3 binodal; true is refused

  [outgas.calliope]
  include_H2O = true
  include_CO2 = true
  include_N2  = true
  include_S2  = true
  include_SO2 = true
  include_H2S = true
  include_NH3 = true
  include_H2  = true
  include_CH4 = true
  include_CO  = true
  solubility  = true          # if false, force Phi_global = 0 (no melt dissolution)
```

The four primary species (`H2O`, `CO2`, `N2`, `S2`) **must** be included; the wrapper will refuse to run with any of them set to `false`. The six secondary species of the list can be disabled individually if you want a constrained sub-system (e.g. `include_NH3 = false` to suppress ammonia chemistry).

## Choosing the elemental-budget mode

CALLIOPE needs total H, C, N, S inventories in kilograms. PROTEUS gives you two ways to specify them via `[planet]`:

```toml
[planet]
volatile_mode       = "elements"        # or "gas_prs"
volatile_reservoir  = "mantle"          # or "mantle+core"; sets the reservoir for ppmw
```

### `volatile_mode = "elements"` (most common)

```toml
[planet.elements]
use_metallicity = false      # if true, scales C/N/S to H from solar abundances

H_mode   = "oceans"          # "oceans" | "ppmw" | "kg"
H_budget = 1.0               # interpreted per H_mode

C_mode   = "C/H"             # "C/H" | "ppmw" | "kg"
C_budget = 0.1

N_mode   = "ppmw"
N_budget = 2.0

S_mode   = "ppmw"
S_budget = 200.0
```

The wrapper translates these into the four budget fields CALLIOPE expects:

- `H_mode = "oceans"` → `hydrogen_earth_oceans = H_budget`
- `H_mode = "ppmw"`   → `H_kg = H_budget * 1e-6 * M_reservoir`
- `H_mode = "kg"`     → `H_kg = H_budget`

C, N, S follow the same pattern; `C/H` is interpreted as a mass ratio relative to H.

### `volatile_mode = "gas_prs"` (initial-pressure mode)

```toml
[planet]
volatile_mode = "gas_prs"
fO2_source    = "user_constant"   # or "from_mantle_redox"; this mode refuses the default "from_O_budget"

[planet.gas_prs]
H2O = 220.0     # bar
CO2 = 100.0
N2  = 1.0
S2  = 0.01
# another gas does not change the inventory; the chemistry sets it
```

When `volatile_mode = "gas_prs"`, the wrapper calls `get_target_from_pressures(ddict)` to back out the elemental inventory implied by the 4 prescribed pressures. The first solve adds the gases that are in equilibrium with them, so the [total pressure is higher than the sum that you set](usage.md#pattern-2-solve-from-initial-partial-pressures); on every subsequent iteration the same elemental inventory is preserved.

## Selecting the fO2 dispatch

The PROTEUS schema field `[planet].fO2_source` selects which CALLIOPE entry point the wrapper calls. The two entry points share the same physics; they differ only in which quantity is supplied as input and which is solved for.

| `fO2_source`     | Input             | Solved for       | Entry point                                |
|------------------|-------------------|------------------|--------------------------------------------|
| `user_constant`  | $\Delta\mathrm{IW}$ | atmospheric + dissolved O | `equilibrium_atmosphere`                   |
| `from_O_budget` (default) | mass of free O (the O of the gas and of the dissolved volatiles, without the O of the silicate rock) | $\Delta\mathrm{IW}$        | `equilibrium_atmosphere_authoritative_O`   |
| `from_mantle_redox` | $\Delta\mathrm{IW}$ from the tracked Fe$^{3+}$/Fe$^{2+}$ ratio of the melt | atmospheric + dissolved O | `equilibrium_atmosphere` |

The wrapper passes `fO2_model='sastre27'` in every mode, which equals the Hirschmann (2021)[^cite-hirschmann2021] buffer in a solve; no PROTEUS setting selects the buffer. Under `user_constant` CALLIOPE buffers the redox state to the configured `outgas.fO2_shift_IW` and solves the four-equation H/C/N/S mass balance. The resulting O mass is whatever the equilibrium chemistry requires at that buffer, and is written into `hf_row['O_kg_total']` so the rest of PROTEUS can read it. Under `from_O_budget` (the default) the wrapper passes the running free O total (maintained by the PROTEUS element-budget bookkeeping) as a fifth elemental target and solves a five-equation system that returns the derived $\Delta\mathrm{IW}$ in `hf_row['fO2_shift_IW_derived']`. With the default `O_mode = "ic_chemistry"`, the first call makes this O total with a buffered solve at `outgas.fO2_shift_IW`, for a fully molten mantle at `planet.elements.O_seed_T` (2173 K), and then solves the start state with it. The offset of the first output row can therefore differ from `outgas.fO2_shift_IW` ([start mode of PROTEUS](https://proteus-framework.org/PROTEUS/Explanations/fo2_start.html)). With an O budget of your own, `outgas.fO2_shift_IW` is only the first guess of the solver.

See [Coupling to PROTEUS (theory)](../Explanations/proteus_coupling.md#step-5-call-the-solver) for the per-iteration control flow and [Authoritative-oxygen mode](../Explanations/authoritative_oxygen.md) for the augmented five-residual mass balance.

### Worked example: buffered fO2 mode (`user_constant`)

In this mode the user fixes $\Delta\mathrm{IW}$ and the chemistry returns the O budget. Set `O_mode = "ic_chemistry"` so the wrapper does not pre-populate an O target: the first outgas call writes one in, and PROTEUS carries it from there.

```toml
config_version = "3.4"

[orbit]
    semimajoraxis = 1.0                  # [AU]

[planet]
    mass_tot      = 1.0                  # [M_earth]
    volatile_mode = "elements"
    fO2_source    = "user_constant"      # buffered mode

    [planet.elements]
        H_mode   = "oceans"
        H_budget = 1.0                   # [Earth oceans]
        C_mode   = "C/H"
        C_budget = 0.1                   # [C/H mass ratio]
        N_mode   = "ppmw"
        N_budget = 2.0
        S_mode   = "ppmw"
        S_budget = 200.0
        O_mode   = "ic_chemistry"        # O is derived from the chemistry
        O_budget = 0.0                   # ignored under ic_chemistry

[outgas]
    module       = "calliope"
    fO2_shift_IW = 4.0                   # [log10] redox buffer offset (input)

    [outgas.calliope]
        include_H2O = true
        include_CO2 = true
        include_N2  = true
        include_S2  = true
        include_H2  = true
        include_CH4 = true
        include_CO  = true
        include_SO2 = true
        include_H2S = true
        include_NH3 = true
        solubility  = true
```

What the wrapper does on the first call: builds the four-element target $(m_\mathrm{H}, m_\mathrm{C}, m_\mathrm{N}, m_\mathrm{S})$ from `H_budget` etc.; calls `equilibrium_atmosphere` with `fO2_shift_IW = 4.0`; reads back the four primary partial pressures, the seven secondary species, the derived `O_kg_total`, and writes them all into `hf_row`. Subsequent iterations warm-start from the previous-iteration `<s>_bar` values and follow the same path.

### Worked example: authoritative-O mode (`from_O_budget`)

In this mode PROTEUS holds the total O mass and the chemistry returns the derived $\Delta\mathrm{IW}$. This total is the free O that the chemistry counts, in the gas and in the volatiles dissolved in the melt. The O of the silicate rock is not part of it. The mass comes from one of 2 places:

- `O_mode = "ic_chemistry"` (default): you give no O budget. The first call solves a fully molten mantle at 2173 K (`O_seed_T`) with $\Delta\mathrm{IW}$ held at `outgas.fO2_shift_IW`. The O of that solve is the budget from then on, also for the start state. With `O_seed_at = "start"` the buffered solve uses the start state itself.
- `O_mode = "kg"`, `"ppmw"` or `"FeO_mantle_wt_pct"`: you give the budget in `O_budget`, as in the example below. `outgas.fO2_shift_IW` is then only the first guess of the solver, not the redox state. A value near the expected $\Delta\mathrm{IW}$ saves buffered solves.

```toml
config_version = "3.4"

[orbit]
    semimajoraxis = 1.0                  # [AU]

[planet]
    mass_tot      = 1.0                  # [M_earth]
    volatile_mode = "elements"
    fO2_source    = "from_O_budget"      # authoritative-O mode

    [planet.elements]
        H_mode   = "oceans"
        H_budget = 1.0                   # [Earth oceans]
        C_mode   = "C/H"
        C_budget = 0.1                   # [C/H mass ratio]
        N_mode   = "ppmw"
        N_budget = 2.0
        S_mode   = "ppmw"
        S_budget = 200.0
        O_mode   = "kg"                  # O_budget is a mass
        O_budget = 1.28e21               # [kg] free O; IW+2 at 2500 K for this inventory

[outgas]
    module       = "calliope"
    fO2_shift_IW = 2.0                   # [log10] first guess of the solver, not a buffer

    [outgas.calliope]
        include_H2O = true
        include_CO2 = true
        include_N2  = true
        include_S2  = true
        include_H2  = true
        include_CH4 = true
        include_CO  = true
        include_SO2 = true
        include_H2S = true
        include_NH3 = true
        solubility  = true
```

What the wrapper does on the first call: builds the five-element target $(m_\mathrm{H}, m_\mathrm{C}, m_\mathrm{N}, m_\mathrm{S}, m_\mathrm{O})$, with $m_\mathrm{O}$ = `O_budget`; calls `equilibrium_atmosphere_authoritative_O` with `fO2_hint = 2.0`; reads back the four primary partial pressures, the seven secondary species, AND `fO2_shift_derived` (the redox state implied by the supplied O budget), writes them all into `hf_row`. The derived $\Delta\mathrm{IW}$ appears in `hf_row['fO2_shift_IW_derived']`. Subsequent iterations carry the same authoritative O total (modulated by PROTEUS escape bookkeeping) and the redox state can drift across the trajectory.

!!! warning "Do not enter the FeO content of the mantle as the O budget"
    `O_mode = "FeO_mantle_wt_pct"` turns the O of the given FeO content into free O: $m_\mathrm{O} = 0.2227 \times \mathrm{wt\%}/100 \times M_\mathrm{mantle}$. The 8 wt% FeO of Earth's mantle would give $7.2 \times 10^{22}$ kg of free O. For the inventory above, at 2500 K with a fully molten mantle of $4.03 \times 10^{24}$ kg, that is a surface pressure of $1.4 \times 10^4$ bar, 99 % of it O$_2$, at IW+8.5. The budget of $1.28 \times 10^{21}$ kg in the example gives 14.8 bar at IW+2.03.

### Choosing between `user_constant` and `from_O_budget`

| Use `user_constant` when | Use `from_O_budget` when |
|---|---|
| You want a fixed redox state for a parameter sweep (Nicholls et al. (2024)[^cite-nicholls2024] explored seven $\Delta\mathrm{IW}$ values this way) | You want O accounting where escape and outgassing debit the same free O reservoir, so that the redox state changes as the planet evolves |
| You don't have an independent constraint on the planet's O budget | You know the redox state at the start only, or you have an estimate of the free O of the volatiles, for example from an observational retrieval |
| Buffered chemistry is good enough for your scientific question | The redox state is itself the unknown you're trying to infer |

The two modes agree where they should: for any $\Delta\mathrm{IW}$ accepted by `user_constant`, the chemistry returns an O budget; feeding that O budget back through `from_O_budget` recovers the same $\Delta\mathrm{IW}$ to within the solver tolerance (this is the round-trip property pinned to 0.05 dex by `tests/test_authoritative_O.py::TestRoundTrip` and documented on the [authoritative-oxygen page](../Explanations/authoritative_oxygen.md#when-the-two-modes-agree)).

## Redox state

`fO2_shift_IW` is in $\log_{10}$ units relative to the CALLIOPE default IW buffer, Hirschmann (2021)[^cite-hirschmann2021]. Under `fO2_source = "user_constant"` this value is the buffer offset of every solve; under `fO2_source = "from_O_budget"` it is the offset of the solve that sets the O budget (`O_mode = "ic_chemistry"`), or only the first guess when you give an O budget. Common reference values:

| $\Delta\mathrm{IW}$ | Description |
|---|---|
| $-5$ | Highly reduced (Mercury-like; sulphur-derived estimate IW-5.4, Cartier & Wood (2019)[^cite-cartierwood2019]) |
| $-3$ | Reduced (e.g. enstatite-chondrite-like; Mercury Fe-based estimate IW-2.8 to IW-4.5, Cartier & Wood (2019)[^cite-cartierwood2019]) |
| $-1$ | Moderately reduced; near the Mars-mantle source range (Wadhwa (2001)[^cite-wadhwa2001] places the shergottite-source mantle at $\approx$ IW) |
| $0$  | At iron-wüstite buffer (core formation equilibrium at depth) |
| $+2$ | PROTEUS default of `outgas.fO2_shift_IW` |
| $+3.5$ | Sossi et al. (2020)[^cite-sossi2020] preferred Earth's mantle $f_{\mathrm{O}_2}$ |
| $+4$ | Near-modern Earth upper mantle (within FMQ$\,\pm\,2$ per Frost & McCammon (2008)[^cite-frostmccammon2008]) |

Sossi et al. (2020)[^cite-sossi2020] place Earth's modern upper mantle at $\Delta\mathrm{IW} \approx +3.5$; Frost & McCammon (2008)[^cite-frostmccammon2008] report a broader FMQ$\,\pm\,2$ range across mantle settings (approximately IW+1.5 to IW+5.5). The PROTEUS default, $\Delta\mathrm{IW} = +2$, lies inside that range and is more reduced than the value of Sossi et al. (2020).

## Solver tolerances

These solver settings of PROTEUS differ from the CALLIOPE library defaults. `nguess` and `nsolve` are the defaults of `[outgas.calliope]`, where you can change them; the wrapper fixes the other 2:

| Setting | Value | Reason |
|---|---|---|
| `nguess` | $10^3$ | The PROTEUS warm-start almost always lands on the right basin in the first attempt; the second attempt uses the [start in $\ln p$](../Explanations/mass_balance.md#start-in-ln-p). The other attempts start from random pressures. |
| `nsolve` | $3 \times 10^3$ | Per-restart `fsolve` iteration cap. |
| `opt_solver` | `False` | Skip the alternating-solver fallback; if `fsolve` cannot converge from a warm start, it almost always means an upstream bug rather than a basin-of-attraction problem. |
| `print_result` | `False` | Suppress the per-call INFO log; the PROTEUS main loop already prints the partial pressures. |

The TOML field names map to `equilibrium_atmosphere` keyword arguments as follows:

| TOML field | Solver argument | Role |
|---|---|---|
| `solver_rtol` | `rtol` | Relative tolerance on the elemental mass-balance residual. |
| `solver_atol` | `xtol` | Step tolerance on the inner `fsolve` Powell-hybrid iteration. The name is historical; it does *not* set the absolute mass-balance tolerance. |
| `mass_thresh` | `atol` | Absolute part of the looser test of a [fallback](../Explanations/mass_balance.md#no-root-and-fallback) in the buffered mode, in kg; an accepted root meets `rtol` or 10 kg for each element. PROTEUS also sets the guess of an element to zero below this mass. |

## Warm-start behaviour

For `Time` $\ge 1$ yr, the wrapper builds `p_guess` from the previous-iteration `<s>_bar` of the 11 gases. Before that time the wrapper passes `p_guess = None`: in the buffered mode CALLIOPE [starts in $\ln p$](../Explanations/mass_balance.md#start-in-ln-p); with `planet.fO2_source = "from_O_budget"` CALLIOPE first searches $\Delta\mathrm{IW}$ with buffered solves ([cold start](../Explanations/authoritative_oxygen.md#cold-start-from-the-buffered-solve)). From 1 yr on, the guess in this mode also carries the $\Delta\mathrm{IW}$ of the previous call; if the first attempt fails, the second one starts from the search. When a noble gas has a positive budget, the wrapper passes `p_guess = None` on every call, so every call is a cold start. If an element's target inventory drops below `mass_thresh`, the corresponding `p_guess` is forced to zero so that the solver does not waste iterations chasing a vanishing species. If a guess leads to a state above the [maximum of a carbon law](../Explanations/mass_balance.md#more-than-one-root), the call also makes a cold start and returns the state with the lower surface pressure.

## Common pitfalls

- **`Missing required volatile`** at startup: one of H2O / CO2 / N2 / S2 is set to `include = false`. Fix: re-enable it. To suppress the gas, make the budget of its element small; the H inventory must be at least 1 kg.
- **`Could not find solution for volatile abundances`** mid-run: CALLIOPE used all `nguess` attempts, and 10 times as many in the repeat of the wrapper. If the search over $\Delta\mathrm{IW}$ finds no state for the O budget, the message is `no state found that holds the O budget of ... kg`. Look first for an unphysical state in `hf_row`, for example an element total that is far too large. A `T_magma` below `outgas.T_floor` is not a cause, because the wrapper clips it. A NaN in an element total gives a `ValueError` that names the key instead; with `from_O_budget`, so does `M_mantle = 0` or a NaN in `T_magma`. Inspect `proteus_00.log` for the iteration immediately before the CALLIOPE failure; do not bump `nguess` blindly.
- **Atmosphere mass collapses to zero** without escape accounting it: the `check_desiccation` check in `proteus.outgas.wrapper` will refuse to mark the planet desiccated if the loss is unexplained by cumulative escape. This is by design: a real desiccation event must be supported by tracked atmospheric escape, so the check firing means an upstream module silently zeroed the atmosphere and the failure is upstream of CALLIOPE.
- **`Hydrogen inventory must be > 0`**: with `volatile_mode = "elements"` the H inventory is below 1 kg, for example because `H_budget` is 0, its default. The limit comes from the wrapper, which passes C as a ratio to H; CALLIOPE itself also solves without H.
- **Solubility off but `Phi_global > 0`**: not an error, but the wrapper will silently force `Phi_global = 0` when `[outgas.calliope].solubility = false`, so dissolved masses will all be zero regardless of the live melt fraction.

## Next step

For what the wrapper actually does on each iteration (sequence diagram, mapping table, hf_row keys), read [Coupling to PROTEUS (theory)](../Explanations/proteus_coupling.md).

[^cite-cartierwood2019]: C. Cartier, B. J. Wood, *[The role of reducing conditions in building Mercury](https://doi.org/10.2138/gselements.15.1.39)*, Elements, 15, 39-45, 2019. [SciX](https://scixplorer.org/abs/2019Eleme..15...39C/abstract).
[^cite-frostmccammon2008]: D. J. Frost, C. A. McCammon, *[The redox state of Earth's mantle](https://doi.org/10.1146/annurev.earth.36.031207.124322)*, Annual Review of Earth and Planetary Sciences, 36, 389-420, 2008. [SciX](https://scixplorer.org/abs/2008AREPS..36..389F/abstract).
[^cite-nicholls2024]: H. Nicholls, T. Lichtenberg, D. J. Bower, R. Pierrehumbert, *[Magma ocean evolution at arbitrary redox state](https://doi.org/10.1029/2024JE008576)*, Journal of Geophysical Research: Planets, 129, e2024JE008576, 2024. [SciX](https://scixplorer.org/abs/2024JGRE..12908576N/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-sossi2020]: P. A. Sossi, A. D. Burnham, J. Badro, A. Lanzirotti, M. Newville, H. St. C. O'Neill, *[Redox state of Earth's magma ocean and its Venus-like early atmosphere](https://doi.org/10.1126/sciadv.abd1387)*, Science Advances, 6, eabd1387, 2020. [SciX](https://scixplorer.org/abs/2020SciA....6.1387S/abstract).
[^cite-wadhwa2001]: M. Wadhwa, *[Redox state of Mars' upper mantle and crust from Eu anomalies in shergottite pyroxenes](https://doi.org/10.1126/science.1057594)*, Science, 291, 1527-1530, 2001. [SciX](https://scixplorer.org/abs/2001Sci...291.1527W/abstract).
