# Authoritative-oxygen mode

This page answers one question: when the O budget of a planet is fixed, what redox state does it set? In authoritative-O mode CALLIOPE takes O as a fifth budget next to H, C, N and S, and solves for $\Delta\mathrm{IW}$: the offset of $f_{\mathrm{O}_2}$ from the iron-wüstite (IW) buffer, in dex (1 dex is a factor of 10 in $f_{\mathrm{O}_2}$). The O budget is the O of the gas and the dissolved volatiles, less the [O that dissolved S and N set free from the silicate](melt_oxygen.md#budget). It can be negative. PROTEUS uses this mode when `planet.fO2_source = "from_O_budget"`, so the derived $\Delta\mathrm{IW}$ sets the redox state and the gas composition of the coupled run.

CALLIOPE has 2 equilibrium-chemistry entry points. They share the same physics but differ in which quantity is the input and which is the unknown:

- `equilibrium_atmosphere` (the [buffered mode](mass_balance.md)) takes the oxygen fugacity $f_{\mathrm{O}_2}$ as an input via `ddict['fO2_shift_IW']` and solves for the four primary partial pressures $(p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2})$ against the H, C, N, S elemental budgets. Oxygen mass is *implicit*: it is whatever the chemistry requires at the prescribed buffer, and it can change freely between calls.
- `equilibrium_atmosphere_authoritative_O` takes the O budget as a fifth budget alongside H, C, N, S, and solves for the four pressures *plus* $\Delta\mathrm{IW}$ as a fifth unknown.

## When the two modes agree

The buffered mode and the authoritative-O mode are dual formulations of the same underlying chemistry. For any pair of $\Delta\mathrm{IW}$ and target H, C, N, S budgets, the buffered mode produces an equilibrium atmosphere whose total O mass can be read off the result dict as `O_kg_total`. Feeding the five-element budget $(H, C, N, S, O)$ to the authoritative-O mode, with the O target taken from the buffered run's `O_kg_total`, reproduces the same partial pressures and recovers the same $\Delta\mathrm{IW}$ to within the solver tolerance, if only 1 $\Delta\mathrm{IW}$ holds this budget ([limitations](#limitations)). The regression test `tests/test_authoritative_O.py::TestRoundTrip::test_round_trip_recovers_fO2_within_tolerance` enforces this round-trip and is the operational definition of "same physics, different unknowns".

The two modes differ only in their degrees-of-freedom accounting:

| Mode | Inputs | Unknowns | Equations |
|---|---|---|---|
| `equilibrium_atmosphere` | $(H, C, N, S)$ targets, $\Delta\mathrm{IW}$ | $(p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2})$ | 4 mass-balance |
| `equilibrium_atmosphere_authoritative_O` | $(H, C, N, S, O)$ targets | $(p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2}, \Delta\mathrm{IW})$ | 5 mass-balance |

## The augmented mass-balance system

Adding an O budget closes the system with one extra constraint. For each element $e \in \{\mathrm{H}, \mathrm{C}, \mathrm{N}, \mathrm{S}, \mathrm{O}\}$:

$$
r_e(\mathbf{x}) = m_e^\mathrm{atm}(\mathbf{x}) + m_e^\mathrm{melt}(\mathbf{x}) - m_e^\mathrm{sil}(\mathbf{x}) - m_e^\mathrm{target} = 0,
$$

where the unknown is the five-vector $\mathbf{x} = (p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2}, \Delta\mathrm{IW})$. The per-species column masses $m_v^\mathrm{atm}$ and dissolved masses $m_v^\mathrm{melt}$ are computed from the [same physics functions](mass_balance.md#atmospheric-column-mass) as the buffered mode; $\Delta\mathrm{IW}$ is read from $\mathbf{x}[4]$, and the residual vector has five entries (one per element in H, C, N, S, O).

$m_e^\mathrm{sil}$ is 0 for H, C, N and S. For O it is the mass that dissolved sulfide and nitride set free from the silicate, `O_kg_from_silicate`: this O is in the gas and the melt, but it comes from the rock and not from the budget. The O budget can therefore be below 0, down to a [lowest value](melt_oxygen.md#budget). The setting `melt_oxygen` selects what counts ([Oxygen from dissolved sulfur and nitrogen](melt_oxygen.md)).

The private versions `_atmosphere_mass` and `_dissolved_mass` accept `fO2_shift` as a positional argument, which lets both solver modes consume identical physics through one set of functions. The five-residual function is `solve.func_authoritative_O`:

```python
def func_authoritative_O(x_arr, ddict, mass_target_d):
    pin_dict = {'H2O': x_arr[0], 'CO2': x_arr[1],
                'N2':  x_arr[2], 'S2':  x_arr[3]}
    fO2_shift = x_arr[4]
    mass_atm_d = _atmosphere_mass(pin_dict, fO2_shift, ddict)
    mass_int_d = _dissolved_mass(pin_dict, fO2_shift, ddict)
    given = {'O': mass_int_d['O_from_silicate']}
    return [mass_atm_d[v] + mass_int_d[v] - given.get(v, 0.0) - mass_target_d[v]
            for v in ('H', 'C', 'N', 'S', 'O')]
```

## How $\Delta\mathrm{IW}$ enters as an unknown

$\Delta\mathrm{IW}$ enters the chemistry through the four channels listed on the [oxygen fugacity page](oxygen_fugacity.md#how-deltamathrmiw-enters-the-chemistry): the free $\mathrm{O_2}$ partial pressure, the modified equilibrium constants $G_\mathrm{eq}$, the Gaillard S$_2$ solubility, and the Dasgupta N$_2$ solubility. In the buffered mode $\Delta\mathrm{IW}$ is an input held fixed during the solve; in the authoritative-O mode it is a variable the solver adjusts in concert with the four pressures to satisfy the five-residual system.

The closure mechanism is intuitive: increasing $\Delta\mathrm{IW}$ (more oxidising) drives more H$_2$O at fixed H, more CO$_2$ at fixed C, and more SO$_2$ and dissolved S at fixed S. The Dasgupta N$_2$ solubility has a factor $\exp(-1.6\,\Delta\mathrm{IW})$ in its first term. This term alone would cut dissolved N by $e^{1.6} \approx 5$ per unit of $\Delta\mathrm{IW}$. Per unit step below $\Delta\mathrm{IW} = -4$ the cut is 4.7 to 4.95; from $-3$ to $-2$ it is 2.7 to 4.7. The second term does not depend on $\Delta\mathrm{IW}$, and from $+1$ to $+2$ it limits the cut to at most 1.1. These ranges hold for the default melt, 2000 to 3000 K, $p_{\mathrm{N_2}}$ of 1 to 100 bar and $p_\mathrm{tot}$ of 10 to 1000 bar. N$_2$ in the atmosphere takes up the slack. The aggregated atmospheric + dissolved O mass therefore monotonically increases with $\Delta\mathrm{IW}$ over the physically relevant range, which gives the 5-residual system a unique root for an O target inside this range (the Limitations give the exception). The `tests/test_authoritative_O_monotonicity.py::TestMonotonicity::test_O_kg_total_strictly_increasing_with_fO2` property test pins this monotonicity over $\Delta\mathrm{IW} \in [-4, +6]$ at two $T_\mathrm{magma}$ values, with a sibling check at $\Phi_\mathrm{global} = 0.3$ over $\Delta\mathrm{IW} \in [-2, +4]$.

## How the solver finds the root

`equilibrium_atmosphere_authoritative_O` uses the same hybrid `fsolve` + `trust-constr` outer loop as the buffered mode (see [Mass balance & solver](mass_balance.md#solver)). It differs in the first attempt of a solve, and it has no fallback: a state that misses the tolerance of any element is refused.

### Per-element tolerance

At planet scale $m_\mathrm{O}^\mathrm{target} \sim 10^{22}\,\mathrm{kg}$ can be 5 orders of magnitude larger than $m_\mathrm{N}^\mathrm{target} \sim 10^{17}\,\mathrm{kg}$. A tolerance scaled to the largest budget would then accept N residuals of order $10^{17}\,\mathrm{kg}$, which is the whole N budget. Both modes therefore test each element against its own budget:

$$
|r_e| \le \max\left(r_\mathrm{tol} \cdot M_e, \mathrm{TRUNC\_MASS}\right) \quad \forall e \in \{\mathrm{H}, \mathrm{C}, \mathrm{N}, \mathrm{S}, \mathrm{O}\}.
$$

Here $r_\mathrm{tol}$ is the relative tolerance `rtol`; PROTEUS passes `outgas.solver_rtol`. $M_e$ is the budget $m_e^\mathrm{target}$ for H, C, N and S. For O it is the larger of 2 masses, the O of gas and melt and the O from the silicate, because a budget near 0 gives no scale. The floor `TRUNC_MASS` ($10\,\mathrm{kg}$, from `solve.py`) stops a target near zero from asking for a residual of exactly zero. The test does not use the absolute tolerance `atol`, which at planet scale ($\sim 10^{16}$ kg in PROTEUS) would let a small budget such as N close only to several percent.

### Why a cold start needs care

A cold start is a call without `p_guess`. At an oxidised root the five unknowns span many orders of magnitude, so a solve from a random start often fails. Example:

- an Earth-mass planet at 1500 K with no melt (melt fraction $\Phi_\mathrm{global} = 0$), on the Fischer et al. (2011)[^cite-fischer2011] buffer;
- H, C and S masses of one tenth of the H in an Earth ocean each, and N half of this mass;
- the O to turn all H, C and S into H$_2$O, CO$_2$ and SO$_2$.

Its root lies at $\Delta\mathrm{IW} \approx +9.5$ with $p_{\mathrm{S}_2} \approx 8 \times 10^{-12}$ bar. If `fsolve` reaches it from a random draw at all, the outcome depends on that one draw. A change of the surface gravity in its last binary digit can then change whether the solve converges.

**Where this is checked.** `tests/test_authoritative_O_cold_start.py::test_derived_offset_independent_of_last_bit_of_gravity` checks that, with the search below, the derived $\Delta\mathrm{IW}$ of this case does not depend on that digit.

### Cold start from the buffered solve

**How does CALLIOPE find $\Delta\mathrm{IW}$ without a previous solution?** It tries values of $\Delta\mathrm{IW}$ one after the other. At each value the buffered solver finds the pressures that hold the H, C, N, S and noble-gas budgets. CALLIOPE then compares the O mass $M_\mathrm{O}(\Delta\mathrm{IW})$ of this gas and melt with the O that is there, the budget plus the O from the silicate, all in kg:

$$
g(\Delta\mathrm{IW}) = \ln\frac{M_\mathrm{O}(\Delta\mathrm{IW})}{M_\mathrm{O}^\mathrm{target} + M_\mathrm{O}^\mathrm{sil}(\Delta\mathrm{IW})}.
$$

A budget below 0 goes to the other side: $g = \ln[(M_\mathrm{O} - M_\mathrm{O}^\mathrm{target}) / M_\mathrm{O}^\mathrm{sil}]$. A negative $g$ means that gas and melt hold too little O, a positive $g$ too much. The search has 3 parts:

1. **Start** at `fO2_hint` (default $+4.0$), or at the nearest value between $-6$ and $+8$ that the [range](#range-of-iw) allows. If the buffered solve fails there, the search tries other values on both sides, the nearest first.
2. **Walk** in steps of 2 dex, up if $g < 0$ and down if $g > 0$, until $g$ changes sign. If it does not, walk to the other side.
3. **Narrow** the interval between the last 2 values until $g$ is zero to a small part of `rtol`.

The pressures and $\Delta\mathrm{IW}$ of the result form one equilibrium, which random draws rarely give. They are the start of the first attempt of the solve with 5 unknowns.

**Why walk to both sides?** Gas and melt normally hold more O at a higher $\Delta\mathrm{IW}$. With a [metal reservoir](metal.md) this can turn around. The metal takes up a part of the C that depends on $\Delta\mathrm{IW}$, so the C that is left in gas and melt, and the O bound to it, change too. (The O of the metal itself comes from the FeO of the silicate and is not part of this budget.) The O mass can then have a minimum inside the range, with a root on each side of it. If the budget lies near this minimum, the search also looks between the steps of the walk.

If the whole [range of $\Delta\mathrm{IW}$](#range-of-iw) gives no sign change, CALLIOPE raises `RuntimeError` at once. The message says that no state was found, and gives the O budget, the number of solved values and the $\Delta\mathrm{IW}$ whose O mass comes nearest to the budget. The solved values are samples, so this is not a proof. If a buffered solve failed on the way, the search logs a warning instead, and the attempts start from random draws. With a metal, CALLIOPE first runs the search again with the metal settled at each value, because the first passes use the partition of a start metal, which can hold another O mass. An O budget of 0 without O from the silicate has no logarithm: the search then goes to the lowest $\Delta\mathrm{IW}$, where at most 10 kg of O can count as 0.

With a `p_guess` the first attempt starts from the guess, and the search gives the second one if the first fails; [the how-to page](../How-to/authoritative_oxygen.md) gives the details. The [solver reference](../Reference/api/calliope.solve.md#search-of-the-buffer-offset) lists the step sizes, the stops and what counts as a failed buffered solve.

**Where this is checked.** `tests/test_authoritative_O_cold_start_unit.py` (steps of the search) and `tests/test_authoritative_O_cold_start.py` (real solves).

### Range of $\Delta\mathrm{IW}$ { #range-of-iw }

The solver accepts $\Delta\mathrm{IW}$ from $-12$ to the $\Delta\mathrm{IW}$ of $10^7$ bar of O$_2$. $10^7$ bar is the largest pressure that the solver accepts for any gas, with a margin of $10^{-6}$ of this value for round-off. The upper limit depends on the temperature: IW+9.6 at 3000 K, IW+14 at 2000 K and IW+40 at 700 K.

The limit rises as the planet cools, because the $f_{\mathrm{O}_2}$ of the IW buffer falls from $10^{-7}$ bar at 2000 K to about $10^{-33}$ bar at 700 K, while the pressure of free O$_2$ follows from its mass alone. An atmosphere of 100 bar of O$_2$ therefore lies at IW+9 at 2000 K, IW+15 at 1400 K and IW+35 at 700 K.

**What is a state at IW+15 or IW+35?** It is an atmosphere of free O$_2$, not a statement about the mantle. It forms in the model when a planet loses its H to space and keeps the O. The iron of the mantle would take up much of this O: turning FeO of the melt into Fe$_2$O$_3$ binds 1 O$_2$ for each 4 FeO. CALLIOPE has no FeO or Fe$_2$O$_3$ reservoir for the O budget, so all O that H, C and S do not bind stays in the gas as O$_2$. The pressure of O$_2$ is therefore an upper limit. [atmodeller finds the same gas](../Validation/solve.md#free-oxygen-in-2-codes) for 3 such states.

What the limits do in the solve:

- `fsolve` ignores the limits, so CALLIOPE refuses a root outside them after the solve ([Mass balance & solver](mass_balance.md#solver), steps 3 and 4).
- `trust-constr` uses the limits as bounds.
- `fO2_hint` must lie in $[-12, +12]$; another value raises `ValueError`. The search goes on from there to the upper limit.
- The random draws of the restarts stay in $[-6, +8]$.

**Where this is checked.** [Free oxygen above the buffer](../Validation/solve.md#free-oxygen-above-the-buffer).

### Reproducibility

A `random_seed` argument (default `None`) seeds a `np.random.default_rng` for the random draws of the restarts, both of the solve and of the buffered solves inside the search. The start in $\ln p$ does not use it: it has a generator with a fixed seed of its own. A solve that needs no restart therefore gives the same result in each call. With the default `None`, restarts draw from the global `np.random` state, so a solve that needs one can differ between calls within the tolerance. Pass an integer to reproduce the draws, for a regression test or to compare 2 runs.

## How well the O budget sets $\Delta\mathrm{IW}$ { #o-budget-conditioning }

How precisely does the O budget fix the derived $\Delta\mathrm{IW}$? As precisely as the O mass changes with $\Delta\mathrm{IW}$: where a large change of $\Delta\mathrm{IW}$ moves the O mass only a little, the solve tolerance leaves $\Delta\mathrm{IW}$ loose.

### The sensitivity of the O mass

`dlnO_dlog10fO2` is the sensitivity $S$: the change of the O budget $m_\mathrm{O}$ \[kg\] per dex of $f_{\mathrm{O}_2}$, at fixed H, C, N and S budgets, relative to the mass $M_\mathrm{O}$ \[kg\] of the [tolerance](#per-element-tolerance):

$$
S = \frac{1}{M_\mathrm{O}} \frac{\mathrm{d} m_\mathrm{O}}{\mathrm{d} \log_{10} f_{\mathrm{O}_2}}
$$

With a budget above 0, $M_\mathrm{O}$ is the O of gas and melt.

CALLIOPE computes $S$ at the root from the derivatives of the residuals by the implicit-function theorem, so the pressures change with $\Delta\mathrm{IW}$ such that the other balances stay closed. With a metal reservoir, $S$ is taken at the metal partition of the last inner solve.

### The bound on the derived $\Delta\mathrm{IW}$

Each budget $M_e$, the mass of element $e$ \[kg\], closes only to the relative tolerance `rtol` (default $10^{-5}$; PROTEUS passes `solver_rtol`, default $10^{-4}$), so each can move $\Delta\mathrm{IW}$:

- The O budget moves it by `rtol` $/|S|$.
- Another budget changes the O budget that fits a fixed $\Delta\mathrm{IW}$ by $\partial m_\mathrm{O} / \partial \ln M_e$ per unit relative change of $M_e$, and $\Delta\mathrm{IW}$ moves to compensate.

`fO2_shift_uncertainty` is the bound from all these tolerances, in dex:

$$
\delta_{\Delta\mathrm{IW}} = \frac{r_\mathrm{tol}}{|S|} \left( 1 + \sum_{e \ne \mathrm{O}} \left| \frac{1}{M_\mathrm{O}} \frac{\partial m_\mathrm{O}}{\partial \ln M_e} \right| \right)
$$

The sum runs over H, C, N, S and each included noble gas. Where nearly all O sits in H$_2$O, CO$_2$ and SO$_2$, the sum is close to 1, so the bound is twice the part from O alone; at a root near $\Delta\mathrm{IW} = -4$ it is 1.6 times that part (grid test below).

Limits of the bound:

- **First order.** At oxidised roots, where $S$ changes fast with $\Delta\mathrm{IW}$, a lower O budget can move $\Delta\mathrm{IW}$ further than the bound says.
- **No mass floor.** The bound leaves out the 10 kg floor of the per-element test. This matters only for budgets below about $10\,\mathrm{kg} / r_\mathrm{tol}$.
- **Metal reservoir.** The bound leaves out how the metal composition responds to the budgets, because the derivatives are taken at the metal partition of the last inner solve.
- **$S$ zero or not computable.** This holds with an O budget of 0 and no O from the silicate. It also holds for a planet with S alone whose melt keeps nearly all of it, because the O from the silicate then does not depend on $\Delta\mathrm{IW}$. `fO2_shift_uncertainty` is then infinite, and `dlnO_dlog10fO2` is 0 or NaN. A melt with N keeps a small part of it as N$_2$, so $S$ is small there but not 0: about $8 \times 10^{-5}$ for N alone at 1500 K and IW-8. With O from the silicate, CALLIOPE returns NaN for $|S| < 10^{-8}$, where the round-off of its derivatives is a part of the value.
- **Not the error of the root.** The bound is not the error of the returned root for the given budgets; `fsolve` usually takes that error far below the tolerance.

### Typical values

For the 1500 K cases of the test grid (Fischer buffer), with and without melt, the roots lie between $\Delta\mathrm{IW} = +9.5$ and $+10.8$, $S$ lies between $10^{-5}$ and $2 \times 10^{-4}$, and the bound is about twice the O part, so at `rtol` $= 10^{-4}$ it is about 1 to 12 dex. For O budgets that a buffered solve sets at $\Delta\mathrm{IW} = +2$ or $-4$, with 10 to 1000 oceans of H on a 5 Earth-mass planet between 3000 and 1500 K, $S$ lies between 0.02 and 1.2, and the bound at `rtol` $= 10^{-4}$ is at most 0.01 dex.

**Where this is checked.** Tests: `test_authoritative_O_cold_start_grid.py` (finite-difference $S$ in 24 cases, the 1500 K values, the round trip, perturbations near $\Delta\mathrm{IW} = -4$), `test_authoritative_O_cold_start.py` (perturbations at an oxidised root) and `test_authoritative_O_cold_start_unit.py` (a linear system with a noble gas).

## Buffer convention

Like the buffered mode, the authoritative-O mode references $f_{\mathrm{O}_2}$ to the iron-wüstite buffer of Hirschmann (2021)[^cite-hirschmann2021] by default, with the Fischer et al. (2011)[^cite-fischer2011] and O'Neill & Eggins (2002)[^cite-oneilleggins2002] alternatives selectable through the `fO2_model` argument (or `ddict['fO2_model']`). The name `'sastre27'` is accepted too; the solve evaluates the buffer at 1 bar, where it equals `'hirschmann'` ([sastre27](oxygen_fugacity.md#the-iw-buffer-above-100-gpa-sastre27)). The returned `fO2_shift_derived` is the $\Delta\mathrm{IW}$ relative to whichever buffer was chosen.

!!! note "Cross-backend buffer divergence"
    PROTEUS supports a second outgassing backend, [atmodeller](https://atmodeller.readthedocs.io/), whose authoritative-O implementation uses the Hirschmann combined IW buffer. With the default Hirschmann (2021) buffer of CALLIOPE, both codes use the same IW reference at magma-ocean temperatures. The Hirschmann (2021) buffer lies above the Fischer buffer by $0.73$ dex at $T = 1500$ K, $0.60$ dex at 2000 K and $0.39$ dex at 3000 K. It lies $0.22$ dex below the O'Neill & Eggins buffer at 1500 K, and $0.35$ and $0.95$ dex above it at 2000 and 3000 K. PROTEUS records the derived offset of either code under the helpfile column `fO2_shift_IW_derived`. With a buffer other than the default, the offsets of the two codes differ by the buffer difference above. Both codes use the same chemistry of FeO-O$_2$ equilibrium; only the buffer curve differs. Compare runs of one code only, unless both use the same buffer.

## When to use this mode

The authoritative-O mode is the right tool when atmospheric + dissolved O is a budgeted quantity rather than a derived one. Three typical use cases:

1. **Whole-planet O accounting.** When PROTEUS treats O as one of the five tracked elements (so escape debits it, the mantle initial inventory budgets it, and the structure solver weights it into M_planet), the chemistry must invert against the running O total rather than buffer to a user-prescribed $\Delta\mathrm{IW}$. The PROTEUS `planet.fO2_source = "from_O_budget"` config switch flips outgassing into this mode at runtime.
2. **Inferring $\Delta\mathrm{IW}$ from observed composition.** Given a measured or assumed elemental inventory including O, the authoritative-O mode returns the $\Delta\mathrm{IW}$ consistent with that inventory at the chosen $T_\mathrm{magma}$ and $\Phi_\mathrm{global}$. This complements the buffered-mode forward calculation when the modelling question is "what redox state does this composition imply?".
3. **Sensitivity studies that vary the O reservoir.** When sweeping over a mantle FeO inventory grid, the authoritative-O mode lets you specify the O budget directly rather than having to translate each grid point through a buffer offset first.

For the routine "set $\Delta\mathrm{IW}$, get a self-consistent atmosphere" workflow, the buffered mode is faster and has fewer unknowns. The authoritative-O mode adds one residual equation and one unknown; its cold start runs up to 40 buffered solves before the first attempt of the five-unknown solve ([cost](../How-to/authoritative_oxygen.md#pitfalls)).

## Limitations

- **Solubility-law calibration.** The Dasgupta N$_2$ and Gaillard S$_2$ solubility laws have explicit $\ln f_{\mathrm{O}_2}$ terms. Outside their calibration footprints the solver still produces a solution, but the implied O partitioning between dissolved S/N and atmospheric SO$_2$/N$_2$ extrapolates the underlying experimental data. The [solubility-laws validity envelope](solubility.md#validity-envelope) gives the temperature, pressure, and fO$_2$ ranges over which each law was fit. The entry point does not flag extrapolation; the caller must consult the envelope.
- **Solid-FeO buffering not modelled.** The chemistry assumes a single surface $\Delta\mathrm{IW}$ controls O speciation everywhere in the atmosphere. As $\Phi_\mathrm{global} \to 0$ the melt cannot buffer O against the gas-phase composition, but the entry point still produces a solution: at zero melt fraction the dissolved-mass channel is identically zero and the O constraint reduces to a pure atmospheric balance.
- **Monotonicity not guaranteed pathologically.** For target O budgets so small that O is dominated by dissolved species at strongly reducing $\Delta\mathrm{IW}$, the residual surface can develop a second root in the $\Delta\mathrm{IW}$ direction. The cold-start search takes the first sign change of $g$ that it meets, so it gives one of the roots. Where nearly all O sits in H$_2$O and CO$_2$, the O mass hardly changes with $\Delta\mathrm{IW}$, and several values can close the balance to the tolerance; the search then takes the one that it meets first from `fO2_hint`. Two roots inside one 2 dex step leave the same sign of $g$ at both ends of that step. The search looks for such a pair only if it has met no sign change, and only beside the solved value where $|g|$ has its smallest local minimum. Failure raises `RuntimeError` with the final attempt's pressures and $\Delta\mathrm{IW}$ for diagnosis; the right response is usually to check the upstream O budget, not to raise `nguess`.
- **O exchange with a metal.** With `O_mode_core = 'partition'` CALLIOPE solves again and again while the O of the metal settles. For an O budget near the minimum of the O mass, one of these solves can have no state although the settled metal has one, and the call then ends with `RuntimeError`. The start metal `w_O_core` decides this. In a test with 3.48 wt% O in the settled metal, a start with that value or 5 % more gives the state, and a start with 1 % less does not.
- **No O kinetics.** Like the buffered mode, the authoritative-O mode is a snapshot equilibrium computation. The calling code handles time-resolved O evolution (escape, ingassing, diffusion).

## See also

- [How-to: authoritative oxygen mode](../How-to/authoritative_oxygen.md): the recipe for calling the entry point.
- [Mass balance & solver](mass_balance.md): the four-residual buffered mode.
- [Oxygen fugacity](oxygen_fugacity.md): the IW-buffer parameterisations and the four channels through which $\Delta\mathrm{IW}$ enters the chemistry.
- [Coupling to PROTEUS (theory)](proteus_coupling.md): how the PROTEUS wrapper selects between the two modes.
- [API reference for `calliope.solve`](../Reference/api/calliope.solve.md).

[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract).
[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
