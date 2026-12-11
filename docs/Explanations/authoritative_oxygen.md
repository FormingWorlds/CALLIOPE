# Authoritative-oxygen mode

CALLIOPE offers two equilibrium-chemistry entry points that share the same physics but differ in which quantity is the input and which is the unknown:

- `equilibrium_atmosphere` (the [buffered mode](mass_balance.md)) takes the oxygen fugacity $f_{\mathrm{O}_2}$ as an input via `ddict['fO2_shift_IW']` and solves for the four primary partial pressures $(p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2})$ against the H, C, N, S elemental budgets. Oxygen mass is *implicit*: it is whatever the chemistry requires at the prescribed buffer, and it can change freely between calls.
- `equilibrium_atmosphere_authoritative_O` takes the total oxygen mass as a fifth budget alongside H, C, N, S, and solves for the four pressures *plus* $\Delta\mathrm{IW}$ as a fifth unknown.

This page documents the augmented mass-balance system, the additional solver controls, and the inputs and outputs the two modes share.

## When the two modes agree

The buffered mode and the authoritative-O mode are dual formulations of the same underlying chemistry. For any pair of $\Delta\mathrm{IW}$ and target H, C, N, S budgets, the buffered mode produces an equilibrium atmosphere whose total O mass can be read off the result dict as `O_kg_total`. Feeding the five-element budget $(H, C, N, S, O)$ to the authoritative-O mode, with the O target taken from the buffered run's `O_kg_total`, reproduces the same partial pressures and recovers the same $\Delta\mathrm{IW}$ to within the solver tolerance. The regression test `tests/test_authoritative_O.py::TestRoundTrip::test_round_trip_recovers_fO2_within_tolerance` enforces this round-trip and is the operational definition of "same physics, different unknowns".

The two modes differ only in their degrees-of-freedom accounting:

| Mode | Inputs | Unknowns | Equations |
|---|---|---|---|
| `equilibrium_atmosphere` | $(H, C, N, S)$ targets, $\Delta\mathrm{IW}$ | $(p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2})$ | 4 mass-balance |
| `equilibrium_atmosphere_authoritative_O` | $(H, C, N, S, O)$ targets | $(p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2}, \Delta\mathrm{IW})$ | 5 mass-balance |

## The augmented mass-balance system

Adding an O budget closes the system with one extra constraint. For each element $e \in \{\mathrm{H}, \mathrm{C}, \mathrm{N}, \mathrm{S}, \mathrm{O}\}$:

$$
r_e(\mathbf{x}) = m_e^\mathrm{atm}(\mathbf{x}) + m_e^\mathrm{melt}(\mathbf{x}) - m_e^\mathrm{target} = 0,
$$

where the unknown is the five-vector $\mathbf{x} = (p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2}, \Delta\mathrm{IW})$. The per-species column masses $m_v^\mathrm{atm}$ and dissolved masses $m_v^\mathrm{melt}$ are computed from the [same physics functions](mass_balance.md#atmospheric-column-mass) as the buffered mode; $\Delta\mathrm{IW}$ is read from $\mathbf{x}[4]$, and the residual vector has five entries (one per element in H, C, N, S, O).

The private versions `_atmosphere_mass` and `_dissolved_mass` accept `fO2_shift` as a positional argument, which lets both solver modes consume identical physics through one set of functions. The five-residual function is `solve.func_authoritative_O`:

```python
def func_authoritative_O(x_arr, ddict, mass_target_d):
    pin_dict = {'H2O': x_arr[0], 'CO2': x_arr[1],
                'N2':  x_arr[2], 'S2':  x_arr[3]}
    fO2_shift = x_arr[4]
    mass_atm_d = _atmosphere_mass(pin_dict, fO2_shift, ddict)
    mass_int_d = _dissolved_mass(pin_dict, fO2_shift, ddict)
    return [mass_atm_d[v] + mass_int_d[v] - mass_target_d[v]
            for v in ('H', 'C', 'N', 'S', 'O')]
```

## How $\Delta\mathrm{IW}$ enters as an unknown

$\Delta\mathrm{IW}$ enters the chemistry through the four channels listed on the [oxygen fugacity page](oxygen_fugacity.md#how-deltamathrmiw-enters-the-chemistry): the free $\mathrm{O_2}$ partial pressure, the modified equilibrium constants $G_\mathrm{eq}$, the Gaillard S$_2$ solubility, and the Dasgupta N$_2$ solubility. In the buffered mode $\Delta\mathrm{IW}$ is an input held fixed during the solve; in the authoritative-O mode it is a variable the solver adjusts in concert with the four pressures to satisfy the five-residual system.

The closure mechanism is intuitive: increasing $\Delta\mathrm{IW}$ (more oxidising) drives more H$_2$O at fixed H, more CO$_2$ at fixed C, and more SO$_2$ and dissolved S at fixed S. The Dasgupta N$_2$ solubility has a factor $\exp(-1.6\,\Delta\mathrm{IW})$ in its first term. This term alone would cut dissolved N by $e^{1.6} \approx 5$ per unit of $\Delta\mathrm{IW}$. Per unit step below $\Delta\mathrm{IW} = -4$ the cut is 4.7 to 4.95; from $-3$ to $-2$ it is 2.7 to 4.7. The second term does not depend on $\Delta\mathrm{IW}$, and from $+1$ to $+2$ it limits the cut to at most 1.1. These ranges hold for the default melt, 2000 to 3000 K, $p_{\mathrm{N_2}}$ of 1 to 100 bar and $p_\mathrm{tot}$ of 10 to 1000 bar. N$_2$ in the atmosphere takes up the slack. The aggregated atmospheric + dissolved O mass therefore monotonically increases with $\Delta\mathrm{IW}$ over the physically relevant range, which gives the 5-residual system a unique root for any feasible O target. The `tests/test_authoritative_O_monotonicity.py::TestMonotonicity::test_O_kg_total_strictly_increasing_with_fO2` property test pins this monotonicity over $\Delta\mathrm{IW} \in [-4, +6]$ at two $T_\mathrm{magma}$ values, with a sibling check at $\Phi_\mathrm{global} = 0.3$ over $\Delta\mathrm{IW} \in [-2, +4]$.

## Solver: per-element residual test

`equilibrium_atmosphere_authoritative_O` uses the same hybrid `fsolve` + `trust-constr` outer loop as the buffered mode (see [Mass balance & solver](mass_balance.md#solver-hybrid-powell-trust-region-with-monte-carlo-restart)), with three differences in the acceptance test and the initial-guess generation.

### Per-element tolerance

The buffered mode accepts a solution if the scalar bound

$$
\max_e |r_e| < r_\mathrm{tol} \cdot \max_e m_e^\mathrm{target} + a_\mathrm{tol} + 10\,\mathrm{kg}
$$

is satisfied. The buffered mode never sees O in its residual vector, so the four H/C/N/S targets dominate $\max_e m_e^\mathrm{target}$. In the authoritative-O mode O is now in the residual vector, and at planet scale $m_\mathrm{O}^\mathrm{target} \sim 10^{22}\,\mathrm{kg}$ can be five orders of magnitude larger than $m_\mathrm{N}^\mathrm{target} \sim 10^{17}\,\mathrm{kg}$. A tolerance scaled to the largest target would silently admit N residuals of order $10^{17}\,\mathrm{kg}$, which is the whole N budget.

The authoritative-O mode replaces the scalar bound with a per-element test:

$$
|r_e| < \max\left(r_\mathrm{tol} \cdot m_e^\mathrm{target}, \tfrac{a_\mathrm{tol}}{5}, \mathrm{TRUNC\_MASS}\right) \quad \forall e \in \{\mathrm{H}, \mathrm{C}, \mathrm{N}, \mathrm{S}, \mathrm{O}\}.
$$

The $a_\mathrm{tol}$ budget is split evenly across the five elements so the per-element floor stays in the kilogram range, and the `TRUNC_MASS` constant ($10\,\mathrm{kg}$, from `solve.py`) handles benign sub-kilogram noise that should not block convergence.

### Cold start from the buffered solve

The five unknowns span many orders of magnitude at an oxidised root: at 1500 K, with H, C and S budgets of one tenth of an Earth ocean of hydrogen each and the O to turn them into H$_2$O, CO$_2$ and SO$_2$, the root lies at $\Delta\mathrm{IW} \approx +9.0$ with $p_{\mathrm{S}_2} \approx 8 \times 10^{-12}$ bar, because nearly all S sits in SO$_2$. From a random draw of the four pressures and $\Delta\mathrm{IW}$, `fsolve` reaches such a root in only a few percent of attempts, so a solve that depends on the draws succeeds or fails on one lucky draw, and a change of an input in its last bit can flip the outcome.

On a cold start (`p_guess=None`, no active noble gases) the solver therefore first finds a consistent state. It solves the buffered problem for the H, C, N and S budgets at a fixed $\Delta\mathrm{IW}$ and compares the O it holds with the O budget, $g(\Delta\mathrm{IW}) = \ln(M_\mathrm{O}(\Delta\mathrm{IW}) / M_\mathrm{O}^\mathrm{target})$. Starting at `fO2_hint`, it steps by 2 dex inside $[-12, +12]$ until $g$ changes sign, then narrows the bracket with the Illinois method until $|g| < 10^{-6}$. The pressures of that buffered solve and its $\Delta\mathrm{IW}$ are the first attempt of the five-unknown solve. Those pressures and that offset belong to one equilibrium, which random draws rarely provide. If `fsolve` stops without convergence from this start, but the start itself passes the per-element test, the start is the root.

If the search fails (a buffered solve does not converge, or no sign change lies in $[-12, +12]$), the solver falls back to random draws: the four pressures log-uniform over $[10^{-12}, 10^5]$ bar, $\Delta\mathrm{IW}$ at `fO2_hint` on the first attempt and from $\mathrm{Uniform}(-6, +8)$ on every restart. A call with `p_guess` (PROTEUS passes the state of the previous step) starts from it and does not search.

### Bounds

The trust-region solver uses bounds $[0, 10^7]$ bar on each pressure (same as the buffered mode) and $[-12, +12]$ on $\Delta\mathrm{IW}$. The pressure bounds are physical; the fO2 bounds are wider than the $[-6, +8]$ redraw window so the solver has slack to escape a poor cold start without immediately hitting the constraint, but tight enough to reject runaway trajectories into thermodynamically meaningless regions. `fsolve` ignores these bounds, so after each solve CALLIOPE rejects a root with $\Delta\mathrm{IW}$ outside $[-12, +12]$, a pressure above the ceiling, or a root whose negative pressures, clipped at zero, no longer pass the per-element test (the buffered mode judges such a root by the sign check of [Mass balance & solver](mass_balance.md#solver-hybrid-powell-trust-region-with-monte-carlo-restart), step 4). An accepted root is reported with its pressures clipped at zero.

### Reproducibility

A `random_seed` argument (default `None`) seeds a `np.random.default_rng` for the restart draws and for the draws of the buffered solves of the cold start. Passing an integer makes the solver deterministic across calls at fixed inputs, which is required for regression tests and for diffing two runs. The default `None` preserves the non-deterministic global-state behaviour shared with the buffered mode.

## How well the O budget sets $\Delta\mathrm{IW}$ { #o-budget-conditioning }

The derived offset is only as well determined as the O budget depends on it. The result reports the sensitivity

$$
S = \frac{\mathrm{d} \ln M_\mathrm{O}}{\mathrm{d} \log_{10} f_{\mathrm{O}_2}}
$$

at fixed H, C, N and S budgets as `dlnO_dlog10fO2`, and the offset change that the relative O tolerance allows, `rtol` $/ |S|$, in dex as `fO2_shift_uncertainty`. CALLIOPE computes $S$ from the derivatives of the five residuals at the root by the implicit-function theorem; it agrees with a central difference of two buffered solves at $\pm 0.05$ dex to 0.3 % in the 24 gas-only test cases.

When nearly all O sits in H$_2$O, CO$_2$ and SO$_2$, extra O only adds trace O$_2$, so $S$ is small and the offset is loose. For the gas-only test inventories (O to turn all H, C and S into H$_2$O, CO$_2$ and SO$_2$, so $\Delta\mathrm{IW} \approx +9$ to $+10$ at 1500 K), $S$ falls to about $10^{-5}$, and `rtol` $= 10^{-4}$ allows several dex. For budgets set by a buffered solve at $\Delta\mathrm{IW} = +2$ or $-4$, with 10 to 1000 oceans of H on a 5 Earth-mass planet between 3000 and 1500 K, $S$ lies between 0.026 and 1.15 and the offset is set to better than 0.004 dex at `rtol` $= 10^{-4}$. Check `fO2_shift_uncertainty` before reading meaning into a derived offset, and lower `rtol` where it is large.

## Buffer convention

Like the buffered mode, the authoritative-O mode references $f_{\mathrm{O}_2}$ to the iron-wüstite buffer of Hirschmann (2021)[^cite-hirschmann2021] by default, with the Fischer et al. (2011)[^cite-fischer2011] and O'Neill & Eggins (2002)[^cite-oneilleggins2002] alternatives selectable through the `fO2_model` argument (or `ddict['fO2_model']`). The name `'sastre27'` is accepted too; the solve evaluates the buffer at 1 bar, where it equals `'hirschmann'` ([sastre27](oxygen_fugacity.md#the-iw-buffer-above-100-gpa-sastre27)). The returned `fO2_shift_derived` is the $\Delta\mathrm{IW}$ relative to whichever buffer was chosen.

!!! note "Cross-backend buffer divergence"
    PROTEUS supports a second outgassing backend, [atmodeller](https://atmodeller.readthedocs.io/), whose authoritative-O implementation uses the Hirschmann combined IW buffer. With the default Hirschmann (2021) buffer of CALLIOPE, both codes use the same IW reference at magma-ocean temperatures. With the Fischer buffer, the two parameterisations differ by $0.11$ dex at $T = 3000$ K ($0.95$ dex with the O'Neill & Eggins form). PROTEUS records the derived offset of either code under the helpfile column `fO2_shift_IW_derived`. With a buffer other than the default, the offsets of the two codes differ by the buffer difference above. Both codes use the same chemistry of FeO-O$_2$ equilibrium; only the buffer curve differs. Compare runs of one code only, unless both use the same buffer.

## When to use this mode

The authoritative-O mode is the right tool when atmospheric + dissolved O is a budgeted quantity rather than a derived one. Three typical use cases:

1. **Whole-planet O accounting.** When PROTEUS treats O as one of the five tracked elements (so escape debits it, the mantle initial inventory budgets it, and the structure solver weights it into M_planet), the chemistry must invert against the running O total rather than buffer to a user-prescribed $\Delta\mathrm{IW}$. The PROTEUS `planet.fO2_source = "from_O_budget"` config switch flips outgassing into this mode at runtime.
2. **Inferring $\Delta\mathrm{IW}$ from observed composition.** Given a measured or assumed elemental inventory including O, the authoritative-O mode returns the $\Delta\mathrm{IW}$ consistent with that inventory at the chosen $T_\mathrm{magma}$ and $\Phi_\mathrm{global}$. This complements the buffered-mode forward calculation when the modelling question is "what redox state does this composition imply?".
3. **Sensitivity studies that vary the O reservoir.** When sweeping over a mantle FeO inventory grid, the authoritative-O mode lets you specify the O budget directly rather than having to translate each grid point through a buffer offset first.

For the routine "set $\Delta\mathrm{IW}$, get a self-consistent atmosphere" workflow, the buffered mode is faster and has fewer unknowns. The authoritative-O mode adds one residual equation and one unknown; its cold start runs 6 to 11 buffered solves before the first attempt in the gas-only test cases, and a call with `p_guess` (as PROTEUS makes after its first step) starts from the previous state.

## Limitations

- **Solubility-law calibration.** The Dasgupta N$_2$ and Gaillard S$_2$ solubility laws have explicit $\ln f_{\mathrm{O}_2}$ terms. Outside their calibration footprints the solver still produces a solution, but the implied O partitioning between dissolved S/N and atmospheric SO$_2$/N$_2$ extrapolates the underlying experimental data. The [solubility-laws validity envelope](solubility.md#validity-envelope) gives the temperature, pressure, and fO$_2$ ranges over which each law was fit. The authoritative-O entry point itself does not flag extrapolation; the caller is expected to consult the envelope.
- **Solid-FeO buffering not modelled.** The chemistry assumes a single surface $\Delta\mathrm{IW}$ controls O speciation everywhere in the atmosphere. As $\Phi_\mathrm{global} \to 0$ the melt cannot buffer O against the gas-phase composition, but the entry point still produces a solution: at zero melt fraction the dissolved-mass channel is identically zero and the O constraint reduces to a pure atmospheric balance.
- **Monotonicity not guaranteed pathologically.** For target O budgets so small that O is dominated by dissolved species at strongly reducing $\Delta\mathrm{IW}$, the residual surface can develop a second root in the $\Delta\mathrm{IW}$ direction. The cold-start search needs only a sign change of $g$, so it finds one of the roots; the Monte-Carlo restart with fO2 redraw is the fallback, but for adversarial inputs (sub-trace O at very low $T_\mathrm{magma}$) it may need many restarts or fail. Failure raises `RuntimeError` with the final attempt's pressures and $\Delta\mathrm{IW}$ for diagnosis; the right response is usually to inspect whether the upstream O budget is physical, not to bump `nguess`.
- **No O kinetics.** Like the buffered mode, the authoritative-O mode is a snapshot equilibrium computation. Time-resolved O evolution is the responsibility of the calling code (escape, ingassing, diffusion).

## See also

- [How-to: authoritative oxygen mode](../How-to/authoritative_oxygen.md): the recipe for calling the entry point.
- [Mass balance & solver](mass_balance.md): the four-residual buffered mode.
- [Oxygen fugacity](oxygen_fugacity.md): the IW-buffer parameterisations and the four channels through which $\Delta\mathrm{IW}$ enters the chemistry.
- [Coupling to PROTEUS (theory)](proteus_coupling.md): how the PROTEUS wrapper selects between the two modes.
- [API reference for `calliope.solve`](../Reference/api/calliope.solve.md).

[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract).
[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
