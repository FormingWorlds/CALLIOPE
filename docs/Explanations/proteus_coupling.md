# Coupling to PROTEUS

This page is the **theory** of how CALLIOPE plugs into a PROTEUS coupled run: the per-iteration sequence, the dictionary the wrapper builds, the warm-start convention, the elemental-budget translation, and the helpfile keys CALLIOPE is responsible for. For the practical TOML recipe, see the [how-to page](../How-to/proteus_coupling.md).

## Where CALLIOPE sits in the iteration

PROTEUS runs an iterative loop in which interior thermal evolution, structure, atmospheric escape, outgassing and atmosphere radiative transfer each take turns updating their portion of the planet's state, encoded in the `hf_row` dictionary. CALLIOPE occupies the **outgassing** slot. A typical iteration:

```
   ┌──────────────────────────────────────────────────────────────────────────┐
   │  while not done:                                                         │
   │                                                                          │
   │      # 1. Interior thermal evolution (Aragog or SPIDER)                  │
   │      run_interior(...)                        # writes T_magma, T_pot,   │
   │                                               # Phi_global, T_cmb,       │
   │                                               # F_int, M_mantle          │
   │                                                                          │
   │      # 2. Time advance                                                   │
   │      hf_row['Time'] += dt                                                │
   │                                                                          │
   │      # 3. Structure update (Zalmoxis, when a trigger fires)              │
   │      update_structure_from_interior(...)      # writes R_int, M_core,    │
   │                                               # gravity, R_core, P_cmb   │
   │                                                                          │
   │      # 4. Orbit, tides and star                                          │
   │      run_orbit(...)                                                      │
   │                                                                          │
   │      # 5. Atmospheric escape (ZEPHYRUS)                                  │
   │      run_escape(...)                          # writes esc_kg_*,         │
   │                                               # adjusts <e>_kg_total     │
   │                                                                          │
   │      # 6. Outgassing (this is CALLIOPE)                                  │
   │      run_outgassing_and_vapourisation(...)    # writes <s>_bar,          │
   │                                               # <s>_kg_atm/liquid/total, │
   │                                               # P_surf, M_atm,           │
   │                                               # atm_kg_per_mol           │
   │                                                                          │
   │      # 7. Atmosphere radiative transfer (AGNI or JANUS)                  │
   │      run_atmosphere(...)                      # writes T_surf, F_atm,    │
   │                                               # outgoing fluxes          │
   └──────────────────────────────────────────────────────────────────────────┘
```

CALLIOPE is cheap (a few milliseconds per call, up to 0.1 s for a cold start of `from_O_budget`, against seconds to minutes for the atmosphere and the interior), so no update interval limits it. PROTEUS calls it in every iteration and skips the call in 2 cases. The first is a [crystallised or desiccated state](#crystallised-vs-desiccated-states); a crystallised planet skips it only with `params.stop.solid.freeze_volatiles`. The second is a closed [lid seal](https://proteus-framework.org/PROTEUS/Explanations/lid_seal.html), when `outgas.lid_seal.enabled` is set.

## What the wrapper does

`proteus.outgas.calliope.calc_surface_pressures(dirs, config, hf_row)` is the single entry point. Its job is to translate from PROTEUS's TOML config + `hf_row` state vector into the two dicts CALLIOPE expects, call the equilibrium solver, and write the result back.

### Step 1 - build `solvevol_inp`

`construct_options(dirs, config, hf_row)` assembles the `ddict` argument:

| `solvevol_inp[…]` | Source |
|---|---|
| `M_mantle` | `hf_row['M_mantle']` (set by the interior structure and energetics steps) |
| `gravity` | `hf_row['gravity']` |
| `radius` | `hf_row['R_int']` |
| `Phi_global` | `hf_row['Phi_global']` if `config.outgas.calliope.solubility` else `0.0` |
| `T_magma` | `hf_row['T_magma']`, clipped to `config.outgas.T_floor` |
| `fO2_shift_IW` | `config.outgas.fO2_shift_IW`, or `hf_row['fO2_shift_IW_mantle']` with `fO2_source = "from_mantle_redox"` |
| `melt_oxygen` | always `'none'` |
| `<s>_initial_bar` | `config.planet.gas_prs.get_pressure(s)` (only used when `volatile_mode == 'gas_prs'`) |
| `<s>_included` | `config.outgas.calliope.is_included(s)` (per-species TOML flag) |

For `volatile_mode == 'elements'`, the wrapper additionally translates the elemental-budget config:

| Field | Computation | TOML key |
|---|---|---|
| `hydrogen_earth_oceans` | $H_\text{kg} / (N_\text{ocean} \cdot \mu_\mathrm{H_2})$ | `[planet.elements] H_mode = "oceans"\|"ppmw"\|"kg"`, `H_budget = …` |
| `CH_ratio` | $C_\text{kg} / H_\text{kg}$ | `C_mode = "C/H"\|"ppmw"\|"kg"`, `C_budget = …` |
| `nitrogen_ppmw` | $10^6 \cdot N_\text{kg} / M_\text{mantle}$ | `N_mode = "N/H"\|"ppmw"\|"kg"`, `N_budget = …` |
| `sulfur_ppmw` | $10^6 \cdot S_\text{kg} / M_\text{mantle}$ | `S_mode = "S/H"\|"ppmw"\|"kg"`, `S_budget = …` |

If `[planet.elements].use_metallicity = true`, C, N, S are scaled to H using the solar abundances `C_solar`, `N_solar`, `S_solar` from `proteus.utils.constants`, with `metallicity` as the multiplier.

The reservoir mass for `ppmw` conversions is `M_mantle` by default, switchable to `M_int` (= `M_mantle + M_core`) via `config.planet.volatile_reservoir = "mantle+core"`.

### Step 2 - build `target`

`calc_target_masses` (called from `wrapper.calc_target_elemental_inventories`) decides between two paths based on `volatile_mode`:

- `elements`: `target = get_target_from_params(solvevol_inp)` (translates `hydrogen_earth_oceans`, `CH_ratio`, `nitrogen_ppmw`, `sulfur_ppmw` into kg).
- `gas_prs`: `target = get_target_from_pressures(solvevol_inp)` (sums atmospheric + dissolved mass at the prescribed initial pressures).

The result is stored in `hf_row['<element>_kg_total']` for downstream code to read; CALLIOPE itself reads it back for the conservation constraint.

### Step 3 - build `p_guess`

`construct_guess(hf_row, target, mass_thresh)`:

```
if hf_row['Time'] < 1 yr or any noble gas has a target above 0:
    return None                # cold start
else:
    # previous-iteration partial pressures of the 11 gases
    p_guess = {s: hf_row[f'{s}_bar'] for s in vol_list}
    # zero out species whose elemental inventory dropped below mass_thresh
    for s in vol_list:
        if any(target[e] < mass_thresh for e in 'HCNS' if e in s):
            p_guess[s] = 0.0
    return p_guess
```

The previous-iteration partial pressures are an excellent warm start because the planet evolves slowly compared to the equilibrium-chemistry timescale: typically the new partial pressures differ from the old by less than 1%, well within `fsolve`'s basin of attraction. Under `from_O_budget` the guess also carries the $\Delta\mathrm{IW}$ of the previous call.

### Step 4 - flag included volatiles

`flag_included_volatiles(p_guess, config)` reconciles the static `[outgas.calliope].include_<s>` config with the runtime state: a species that is configured-on but whose previous-iteration pressure is exactly zero is treated as off for this iteration. This stops the solver from chasing a species that has already been fully removed by escape or a previous depletion event.

### Step 5 - call the solver

The wrapper selects one of the two CALLIOPE entry points from `config.planet.fO2_source`. The call that sets the O budget of `O_mode = "ic_chemistry"` is the exception: it uses the buffered solver.

```python
fO2_source = call_fO2_source(config, hf_row)   # planet.fO2_source, except for that call
if fO2_source in ('user_constant', 'from_mantle_redox'):
    solvevol_result = equilibrium_atmosphere(
        target,                            # H, C, N, S
        opts,
        xtol=config.outgas.solver_atol,    # fsolve step tolerance (despite the TOML name)
        rtol=config.outgas.solver_rtol,    # relative mass-balance tolerance
        atol=config.outgas.mass_thresh,    # absolute part of the fallback tolerance
        nguess=config.outgas.calliope.nguess,
        nsolve=config.outgas.calliope.nsolve,
        p_guess=p_guess,
        p_guess_max=config.outgas.calliope.p_guess_max,
        print_result=False,
        opt_solver=False,
        fO2_model=IW_BUFFER,               # 'sastre27'
    )
elif fO2_source == 'from_O_budget':
    target['O'] = hf_row['O_kg_total']     # add the fifth element budget
    solvevol_result = equilibrium_atmosphere_authoritative_O(
        target,                            # H, C, N, S, O
        opts,
        fO2_hint=config.outgas.fO2_shift_IW,
        xtol=config.outgas.solver_atol,
        rtol=config.outgas.solver_rtol,
        atol=config.outgas.mass_thresh,
        nguess=config.outgas.calliope.nguess,
        nsolve=config.outgas.calliope.nsolve,
        p_guess=p_guess,
        p_guess_max=config.outgas.calliope.p_guess_max,
        random_seed=RANDOM_SEED,
        print_result=False,
        opt_solver=False,
        fO2_model=IW_BUFFER,
    )
```

`config.outgas.calliope.nguess` and `nsolve` default to $10^3$ and $3\times 10^3$ respectively in the PROTEUS schema; override them in `[outgas.calliope]` if a particular run needs more attempts.

Under `user_constant` CALLIOPE holds the buffer offset at `outgas.fO2_shift_IW` and solves for the four H/C/N/S pressures. Under `from_mantle_redox` the wrapper calls the same solver with `hf_row['fO2_shift_IW_mantle']`.

Under `from_O_budget`, the default, the wrapper passes `hf_row['O_kg_total']` (the whole-planet oxygen total maintained by the PROTEUS element-budget bookkeeping) as the fifth target and solves for the four pressures plus $\Delta\mathrm{IW}$. A cold start begins its search at `outgas.fO2_shift_IW`; a later call starts from the $\Delta\mathrm{IW}$ of the call before. With `O_mode = "ic_chemistry"`, the default, `outgas.fO2_shift_IW` also sets the O budget at the start of the run.

In each call the wrapper passes `fO2_model='sastre27'`, which equals the Hirschmann (2021)[^cite-hirschmann2021] buffer at the 1 bar of a solve; no PROTEUS setting selects the buffer.

The two result dicts share most keys. The buffered one also has `fallback`. The authoritative-O one also has `O_res`, `fO2_shift_derived`, `dlnO_dlog10fO2` and `fO2_shift_uncertainty`. The wrapper writes `fO2_shift_derived` to `hf_row['fO2_shift_IW_derived']`, and `O_res` and `fO2_shift_uncertainty` to the columns of the same name. In the buffered modes `fO2_shift_IW_derived` is the offset of the buffer and `O_res` is 0. Under `from_O_budget`, after the writeback, the wrapper restores `hf_row['O_kg_total']` to the user-supplied target (the value carried by the PROTEUS element-budget bookkeeping), overriding the solver-derived total. The two values agree to within `O_res` by construction, so restoring the authoritative input prevents accumulated solver-tolerance drift from leaking into the running budget across iterations.

If all attempts of a call fail, the wrapper repeats the solve once with 10 times `nguess`. If that fails too, it writes status code 27 to the run's status file and raises the error. A buffered solve can also return its best approximate root; the wrapper keeps it and sets `outgas_converged` to $-1$.

### Step 6 - write back to `hf_row`

For each key in `expected_keys()` (defined in `proteus.outgas.common`), the wrapper copies the matching field from the CALLIOPE result dict into `hf_row`. The `hf_row` keys that CALLIOPE sets:

| Key pattern | Meaning |
|---|---|
| `<s>_bar` | Surface partial pressure of species `s`, bar |
| `<s>_vmr` | Volume mixing ratio (== mole fraction) of `s` |
| `<s>_kg_atm` | Atmospheric column mass of `s`, kg |
| `<s>_kg_liquid` | Mass of `s` dissolved in melt, kg |
| `<s>_kg_solid` | Always 0.0 (CALLIOPE does not partition into solid) |
| `<s>_kg_total` | `_kg_atm + _kg_liquid + _kg_solid`; not for a noble gas, whose total belongs to the escape step |
| `<s>_mol_atm/liquid/solid/total` | Same in mol |
| `P_surf` | Total surface pressure, bar |
| `M_atm` | Total atmospheric mass, kg |
| `atm_kg_per_mol` | Mean molecular mass, kg/mol |
| `<e>_kg_atm/liquid/solid` | Mass of element `e` in each reservoir, kg |
| `O_kg_total` | Total O mass, kg; the wrapper sets it back to the budget under `from_O_budget` |
| `<e>/<e'>_atm` | Atmospheric elemental mass ratios |
| `fO2_shift_IW_derived`, `fO2_shift_uncertainty` | $\Delta\mathrm{IW}$ of the solve and its uncertainty, dex |
| `O_res` | Mass-balance residual of O, kg |

### No metal reservoir in PROTEUS

The wrapper does not pass `metal_mass`, so a PROTEUS run solves gas and melt only: the [metal reservoir](metal.md) is off, and all of the H, C, N and S stays in the gas and the melt. The metal keys of CALLIOPE (`<e>_kg_core`, `w_<e>_core` and the others) are not in `expected_keys()`, so `hf_row` has none of them. The metal reservoir is available in standalone CALLIOPE runs ([tutorial](../Tutorials/metal_reservoir.md)).

After the writeback, `wrapper.run_outgassing` recomputes `M_atm` from the per-species `_kg_atm` sum (defensive: catches any internal inconsistency in the result dict).

### What the O budget counts { #what-the-o-budget-counts }

`O_kg_total` is the O of gas and melt less the [O from the silicate](melt_oxygen.md), as the setting `melt_oxygen` counts it. Its value means something else with each setting. All calls for 1 planet therefore need the same setting: the first one, each later one and those after a restart. PROTEUS always uses `melt_oxygen = 'none'`. An O budget from a CALLIOPE without this count is that of `melt_oxygen = 'none'`.

## Where the binodal lives

PROTEUS refuses `outgas.h2_binodal = true` when it reads the config, so a run does not use the step of this section. The step is `apply_binodal_h2`, which `wrapper.run_outgassing` calls *after* CALLIOPE returns: it applies the Rogers et al. (2025)[^cite-rogers2025] H$_2$-MgSiO$_3$ miscibility correction on top of the CALLIOPE equilibrium. In CALLIOPE itself only the optional [H$_2$ law](h2_melt.md) `basalt_gilmore26` knows about miscibility.

PROTEUS also refuses `interior_struct.zalmoxis.global_miscibility = true`, the radial binodal of Zalmoxis. With it, the step above is skipped, because Zalmoxis divides the H$_2$ in each radial shell during the structure update. See the [Zalmoxis binodal page](https://proteus-framework.org/Zalmoxis/Explanations/binodal.html) for that mechanism.

## Crystallised vs. desiccated states

`wrapper.run_crystallized` and `wrapper.run_desiccated` substitute for `run_outgassing` when the planet has either solidified ($\Phi_\mathrm{global} \le \phi_\text{crit}$) or lost all volatiles. Neither calls CALLIOPE. A crystallised planet exchanges no volatiles between mantle and atmosphere, and escape takes its mass from the atmosphere alone. A desiccated planet has an empty atmosphere and an empty melt; the solid mantle keeps its share (and with solid-phase trapping the melt does too). The desiccation check is inactive while any element is still above `mass_thresh`, and is additionally guarded by an escape-balance check that refuses to claim desiccation if the implied mass loss exceeds `1.5 * esc_kg_cumulative + 1000 kg`. This guard prevents an upstream module failure from silently zeroing the atmosphere via CALLIOPE: a real desiccation event must be backed by accounted-for atmospheric escape.

## See also

- [Coupling to PROTEUS (how-to)](../How-to/proteus_coupling.md) for the TOML recipe and pitfalls.
- [Mass balance & solver](mass_balance.md) for what `equilibrium_atmosphere` does inside.
- [Authoritative-oxygen mode](authoritative_oxygen.md) for the augmented mass balance that `from_O_budget` dispatches to.
- The PROTEUS-side wrapper code: [`src/proteus/outgas/calliope.py`](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/outgas/calliope.py), [`src/proteus/outgas/wrapper.py`](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/outgas/wrapper.py), [`src/proteus/config/_outgas.py`](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/config/_outgas.py).

[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-rogers2025]: J. G. Rogers, E. D. Young, H. E. Schlichting, *[Redefining interiors and envelopes: hydrogen-silicate miscibility and its consequences for the structure and evolution of sub-Neptunes](https://doi.org/10.1093/mnras/staf1940)*, Monthly Notices of the Royal Astronomical Society, 544, 3496-3511, 2025. [SciX](https://scixplorer.org/abs/2025MNRAS.544.3496R/abstract).
