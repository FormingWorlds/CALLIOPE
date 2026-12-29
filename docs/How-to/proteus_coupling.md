# Coupling to PROTEUS

This page is the **practical recipe** for using CALLIOPE inside a PROTEUS coupled run: which TOML blocks matter, which settings are documented where, and which combinations are known to be safe.

For the underlying control flow (per-iteration sequence diagram, what the wrapper passes to `equilibrium_atmosphere()`, how warm-starts are constructed, what gets written back into `hf_row`), see the [theory page](../Explanations/proteus_coupling.md).

!!! note "Metal reservoir"
    The [metal reservoir](../Explanations/metal.md) of CALLIOPE is available in standalone runs only. PROTEUS does not pass `metal_mass`, and no PROTEUS config key turns it on, so a coupled run keeps all of the H, C, N and S in the gas and the melt.

## Minimal `[outgas]` block

```toml
[outgas]
module       = "calliope"     # or "atmodeller" or "dummy"
fO2_shift_IW = 0.0            # log10 shift relative to IW buffer
mass_thresh  = 1e16           # kg; absolute part of the fallback test
                              # and the per-element zero threshold
T_floor      = 700.0          # K, magma temperatures below this are clipped
solver_rtol  = 1e-4           # relative tolerance on mass balance
solver_atol  = 1e-6           # fsolve step tolerance (mapped to xtol, not atol)
h2_binodal   = false          # keep false: PROTEUS refuses true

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

The four primary species (`H2O`, `CO2`, `N2`, `S2`) **must** be included; the wrapper will refuse to run with any of them set to `false`. You can switch off each of the other six species, for example `include_NH3 = false` to suppress ammonia chemistry. `include_H2 = false` also removes CH$_4$, H$_2$S and NH$_3$. O$_2$ always takes part.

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

C, N, S follow the same pattern, without the mode `"oceans"`. The modes `C/H`, `N/H` and `S/H`, the defaults, are mass ratios to H.

### `volatile_mode = "gas_prs"` (initial-pressure mode)

```toml
[planet]
volatile_mode = "gas_prs"
fO2_source    = "user_constant"   # gas_prs refuses the default from_O_budget

[planet.gas_prs]
H2O = 220.0     # bar
CO2 = 100.0
N2  = 1.0
S2  = 0.01
# secondary species default to 0.0 unless explicitly set
```

When `volatile_mode = "gas_prs"`, the wrapper calls `get_target_from_pressures(ddict)` to back out the elemental inventory implied by the prescribed initial atmosphere; on every subsequent iteration the same elemental inventory is preserved.

## Selecting the fO2 dispatch

The PROTEUS schema field `[planet].fO2_source` selects which CALLIOPE entry point the wrapper calls. The two entry points share the same physics; they differ only in which quantity is supplied as input and which is solved for.

| `fO2_source`     | Input             | Solved for       | Entry point                                |
|------------------|-------------------|------------------|--------------------------------------------|
| `user_constant`  | $\Delta\mathrm{IW}$ | atmospheric + dissolved O | `equilibrium_atmosphere`                   |
| `from_O_budget`  | total O mass      | $\Delta\mathrm{IW}$        | `equilibrium_atmosphere_authoritative_O`   |
| `from_mantle_redox` | $\Delta\mathrm{IW}$ of the mantle, `hf_row['fO2_shift_IW_mantle']` | atmospheric + dissolved O | `equilibrium_atmosphere` |

The wrapper passes `fO2_model='sastre27'`, which equals the Hirschmann (2021) buffer at the 1 bar of a solve; no PROTEUS setting selects the buffer. Under `user_constant` CALLIOPE buffers the redox state to the configured `outgas.fO2_shift_IW` and solves the four-equation H/C/N/S mass balance. The resulting O mass is whatever the equilibrium chemistry requires at that buffer, and is written into `hf_row['O_kg_total']` so the rest of PROTEUS can read it. Under `from_O_budget`, the default, the wrapper passes the running whole-planet O total (maintained by the PROTEUS element-budget bookkeeping) as a fifth elemental target. A cold start begins its search at `outgas.fO2_shift_IW`. The five-equation solve returns the derived $\Delta\mathrm{IW}$ in `hf_row['fO2_shift_IW_derived']`. With `O_mode = "ic_chemistry"`, the default, `outgas.fO2_shift_IW` also sets the O budget at the start of the run.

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

In this mode the run holds the total O mass and the chemistry returns the derived $\Delta\mathrm{IW}$. `O_mode` sets where the O mass comes from:

- `"ic_chemistry"` (default): the run makes a solve at `outgas.fO2_shift_IW` and takes its O mass as the budget. That solve uses a fully molten planet at `planet.elements.O_seed_T` (2173 K); a second one checks that this budget gives the offset back. If one of them fails, or with `O_seed_at = "start"`, the budget comes from the start state. Escape then lowers the budget.
- `"ppmw"`, `"kg"` or `"FeO_mantle_wt_pct"`: `O_budget` gives the O mass.

With the last 3 modes, `outgas.fO2_shift_IW` is only the start value of the search, not the buffered redox state. A cold start begins its search there, so a value near the expected $\Delta\mathrm{IW}$ saves buffered solves. A later call starts from the $\Delta\mathrm{IW}$ of the call before.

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
        O_mode   = "FeO_mantle_wt_pct"   # interpret O_budget as mantle FeO wt%
        O_budget = 8.0                   # 8.0 wt% FeO ~ Earth's modern mantle

[outgas]
    module       = "calliope"
    fO2_shift_IW = 4.0                   # [log10] initial-guess HINT, not buffer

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

What the wrapper does on the first call: builds the five-element target $(m_\mathrm{H}, m_\mathrm{C}, m_\mathrm{N}, m_\mathrm{S}, m_\mathrm{O})$, with $m_\mathrm{O}$ derived from `O_mode = "FeO_mantle_wt_pct"` and `O_budget = 8.0` via $m_\mathrm{O} = M_\mathrm{O}/M_\mathrm{FeO} \times \mathrm{wt\%}/100 \times M_\mathrm{mantle} \approx 0.2227 \times 0.08 \times M_\mathrm{mantle}$; calls `equilibrium_atmosphere_authoritative_O` with `fO2_hint = 4.0`; reads back the four primary partial pressures, the seven secondary species, AND `fO2_shift_derived` (the redox state implied by the supplied O budget), writes them all into `hf_row`. The derived $\Delta\mathrm{IW}$ appears in `hf_row['fO2_shift_IW_derived']`. Subsequent iterations carry the same authoritative O total (modulated by PROTEUS escape bookkeeping) and the redox state can drift across the trajectory.

### Choosing between the two modes

| Use `user_constant` when | Use `from_O_budget` when |
|---|---|
| You want a fixed redox state for a parameter sweep (Nicholls et al. (2024)[^cite-nicholls2024] explored seven $\Delta\mathrm{IW}$ values this way) | You want whole-planet O accounting where escape, ingassing, and the mantle FeO inventory all debit the same O reservoir |
| You don't have an independent constraint on the planet's O budget | You have an O constraint from an FeO-content estimate, a chondritic O/Si ratio, or an observational retrieval |
| Buffered chemistry is good enough for your scientific question | The mantle redox state is itself the unknown you're trying to infer |

The two modes agree within the solver tolerance: for any $\Delta\mathrm{IW}$ accepted by `user_constant`, the chemistry returns an O budget; feeding that O budget back through `from_O_budget` recovers the same $\Delta\mathrm{IW}$ to within ~0.05 dex (this is the round-trip property pinned by `tests/test_authoritative_O.py::TestRoundTrip` and documented on the [authoritative-oxygen page](../Explanations/authoritative_oxygen.md#when-the-two-modes-agree)).

## Redox state

`fO2_shift_IW` is in $\log_{10}$ units relative to the IW buffer of Hirschmann (2021)[^cite-hirschmann2021] at 1 bar. Under `fO2_source = "user_constant"` this value is the buffer offset; under `"from_mantle_redox"` the offset of the mantle takes its place; under `fO2_source = "from_O_budget"` it is the start value of the search, and with `O_mode = "ic_chemistry"` it also sets the O budget. Common reference values:

| $\Delta\mathrm{IW}$ | Description |
|---|---|
| $-5$ | Highly reduced (Mercury-like; sulphur-derived estimate IW-5.4, Cartier & Wood (2019)[^cite-cartierwood2019]) |
| $-3$ | Reduced (e.g. enstatite-chondrite-like; Mercury Fe-based estimate IW-2.8 to IW-4.5, Cartier & Wood (2019)[^cite-cartierwood2019]) |
| $-1$ | Moderately reduced; near the Mars-mantle source range (Wadhwa (2001)[^cite-wadhwa2001] places the shergottite-source mantle at $\approx$ IW) |
| $0$  | At iron-wüstite buffer (core formation equilibrium at depth) |
| $+2$ | PROTEUS default |
| $+3.5$ | Earth's modern upper mantle, Sossi et al. (2020)[^cite-sossi2020] |
| $+4$ | Near-modern Earth upper mantle; within the broader FMQ$\,\pm\,2$ range across mantle settings (approximately IW+1.5 to IW+5.5), Frost & McCammon (2008)[^cite-frostmccammon2008] |

## Solver tolerances

PROTEUS sets these solver arguments. `nguess` and `nsolve` come from `[outgas.calliope]`, with the defaults below; the other 2 are fixed.

| Argument | Value | Reason |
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

For `Time` $\ge 1$ yr, the wrapper builds `p_guess` from the `<s>_bar` columns of the 11 gases in the previous row. Before that time the wrapper passes `p_guess = None`: in the buffered mode CALLIOPE [starts in $\ln p$](../Explanations/mass_balance.md#start-in-ln-p); with `planet.fO2_source = "from_O_budget"` CALLIOPE first searches $\Delta\mathrm{IW}$ with buffered solves ([cold start](../Explanations/authoritative_oxygen.md#cold-start-from-the-buffered-solve)). From 1 yr on, the guess in this mode also carries the $\Delta\mathrm{IW}$ of the previous call; if the first attempt fails, the second one starts from the search. When a noble gas has a positive budget, the wrapper passes `p_guess = None` on every call, so every call is a cold start. If an element's target inventory drops below `mass_thresh`, the corresponding `p_guess` is forced to zero so that the solver does not waste iterations chasing a vanishing species. If a guess leads to a state above the [maximum of a carbon law](../Explanations/mass_balance.md#more-than-one-root), the call also makes a cold start and returns the state with the lower surface pressure.

## Common pitfalls

- **`Missing required volatile`** at startup: one of H2O / CO2 / N2 / S2 is set to `include = false`. Fix: re-enable it (it can still be set to a tiny initial pressure if you want to suppress its mass).
- **`Could not find solution for volatile abundances`** mid-run: CALLIOPE used all `nguess` attempts, and the repeat of PROTEUS with 10 times as many also failed. If the search over $\Delta\mathrm{IW}$ finds no state for the O budget, the message is `no state found that holds the O budget of ... kg`. Almost always caused by an upstream NaN or unphysical state in `hf_row` (e.g. `T_magma < T_floor` after AGNI failed, `M_mantle = 0` after a structure-solve failure). Inspect `proteus_00.log` for the iteration immediately before the CALLIOPE failure; do not bump `nguess` blindly.
- **Atmosphere mass collapses to zero** without escape accounting it: the `check_desiccation` check in `proteus.outgas.wrapper` will refuse to mark the planet desiccated if the loss is unexplained by cumulative escape. This is by design: a real desiccation event must be supported by tracked atmospheric escape, so the check firing means an upstream module silently zeroed the atmosphere and the failure is upstream of CALLIOPE.
- **`Hydrogen inventory must be > 0`**: `H_budget = 0` or `H_mode` mistyped. PROTEUS refuses a planet without H; CALLIOPE itself accepts an H budget of 0.
- **Solubility off but `Phi_global > 0`**: not an error, but the wrapper will silently force `Phi_global = 0` when `[outgas.calliope].solubility = false`, so dissolved masses will all be zero regardless of the live melt fraction.

## Next step

For what the wrapper actually does on each iteration (sequence diagram, mapping table, hf_row keys), read [Coupling to PROTEUS (theory)](../Explanations/proteus_coupling.md).

[^cite-cartierwood2019]: C. Cartier, B. J. Wood, *[The role of reducing conditions in building Mercury](https://doi.org/10.2138/gselements.15.1.39)*, Elements, 15, 39-45, 2019. [SciX](https://scixplorer.org/abs/2019Eleme..15...39C/abstract).
[^cite-frostmccammon2008]: D. J. Frost, C. A. McCammon, *[The redox state of Earth's mantle](https://doi.org/10.1146/annurev.earth.36.031207.124322)*, Annual Review of Earth and Planetary Sciences, 36, 389-420, 2008. [SciX](https://scixplorer.org/abs/2008AREPS..36..389F/abstract).
[^cite-nicholls2024]: H. Nicholls, T. Lichtenberg, D. J. Bower, R. Pierrehumbert, *[Magma ocean evolution at arbitrary redox state](https://doi.org/10.1029/2024JE008576)*, Journal of Geophysical Research: Planets, 129, e2024JE008576, 2024. [SciX](https://scixplorer.org/abs/2024JGRE..12908576N/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-sossi2020]: P. A. Sossi, A. D. Burnham, J. Badro, A. Lanzirotti, M. Newville, H. St. C. O'Neill, *[Redox state of Earth's magma ocean and its Venus-like early atmosphere](https://doi.org/10.1126/sciadv.abd1387)*, Science Advances, 6, eabd1387, 2020. [SciX](https://scixplorer.org/abs/2020SciA....6.1387S/abstract).
[^cite-wadhwa2001]: M. Wadhwa, *[Redox state of Mars' upper mantle and crust from Eu anomalies in shergottite pyroxenes](https://doi.org/10.1126/science.1057594)*, Science, 291, 1527-1530, 2001. [SciX](https://scixplorer.org/abs/2001Sci...291.1527W/abstract).
