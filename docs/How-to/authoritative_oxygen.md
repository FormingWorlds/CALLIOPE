# Solve with an oxygen budget (authoritative-O mode)

This page shows how to call `equilibrium_atmosphere_authoritative_O` directly from Python, the inverse of the buffered-mode workflow on the [Usage page](usage.md). Use this entry point when you know the oxygen budget of the planet and want its oxygen fugacity. The budget \[kg\] is the oxygen of the gas and the dissolved volatiles, less the [oxygen from the silicate](melt_oxygen.md). The output `O_kg_total` of a buffered solve is this number.

For the science behind the mode and the augmented mass-balance system, see [Authoritative-oxygen mode](../Explanations/authoritative_oxygen.md).

## Recipe 1 - solve from a 5-element inventory

The minimum call signature: supply a `target_d` with five element keys (H, C, N, S, O in kilograms), the same `ddict` you would build for the buffered mode, and a sensible `fO2_hint`.

```python
from calliope.solve import equilibrium_atmosphere_authoritative_O
from calliope.constants import volatile_species

ddict = {
    'M_mantle': 4.03e24,
    'gravity': 9.81,
    'radius': 6.371e6,
    'Phi_global': 1.0,
    'T_magma': 2500.0,
    # NOTE: fO2_shift_IW is ignored by this entry point; the solver
    # determines it. Provide it only if you also intend to call the
    # buffered entry point against the same ddict.
}
for sp in volatile_species:
    ddict[f'{sp}_included'] = 1
    ddict[f'{sp}_initial_bar'] = 0.0

target_d = {
    'H': 1.55e20,    # ~1 Earth ocean of H
    'C': 1.55e19,    # C/H ~ 0.1
    'N': 8.06e18,    # 2 ppmw vs mantle
    'S': 8.06e20,    # 200 ppmw vs mantle
    'O': 1.4e21,     # the budgeted O
}

result = equilibrium_atmosphere_authoritative_O(
    target_d, ddict, fO2_hint=4.0, print_result=True,
)

print(f"Derived fO2_shift : {result['fO2_shift_derived']:+.3f} dex")
print(f"O residual        : {result['O_res']:.2e} kg")
print(f"Surface pressure  : {result['P_surf']:.2f} bar")
print(f"H2O bar           : {result['H2O_bar']:.2f}")
print(f"dlnO/dlog10fO2    : {result['dlnO_dlog10fO2']:.3g}")
print(f"fO2 uncertainty   : {result['fO2_shift_uncertainty']:.2g} dex")
```

The returned `result` dict carries every field that `equilibrium_atmosphere` returns, except `fallback`:

- per species `<sp>` (for example `H2O_bar`): `<sp>_bar`, `<sp>_vmr`, the masses `<sp>_kg_atm`, `<sp>_kg_liquid`, `<sp>_kg_solid`, `<sp>_kg_total` and the same 4 reservoirs in moles, `<sp>_mol_atm` to `<sp>_mol_total`;
- per element `<el>` (H, C, N, S, O): `<el>_kg_atm`, `<el>_kg_liquid`, `<el>_kg_solid`, `<el>_kg_total`, `<el>_res`;
- element ratios in the atmosphere by mass, such as `C/O_atm`;
- totals: `P_surf`, `M_atm`, `atm_kg_per_mol`;
- `fO2_model`: the name of the IW buffer of the solve, which the solve evaluates at 1 bar;
- the [oxygen from the silicate](configuration.md#optional-oxygen-from-the-silicate), `O_kg_from_silicate`, and the S and N contents of the melt with their limits. `O_kg_total` is `O_kg_atm` plus `O_kg_liquid` less `O_kg_from_silicate`.

It adds 4 keys:

- `fO2_shift_derived`: the converged $\Delta\mathrm{IW}$ \[dex\];
- `O_res`: the residual of the fifth mass balance, for O \[kg\];
- `dlnO_dlog10fO2`: the change of the O budget per dex of $f_{\mathrm{O}_2}$ at fixed H, C, N and S budgets, relative to the O mass of the [tolerance](../Explanations/authoritative_oxygen.md#per-element-tolerance) \[dimensionless\];
- `fO2_shift_uncertainty`: the first-order change of $\Delta\mathrm{IW}$ that the tolerance `rtol` on all budgets allows \[dex\] ([How well the O budget sets $\Delta\mathrm{IW}$](../Explanations/authoritative_oxygen.md#o-budget-conditioning)).

## Recipe 2 - round-trip from buffered mode

The cleanest sanity check on a new dataset is to confirm that the buffered and authoritative-O modes are dual: solve once in buffered mode, take the resulting O total as the new O target, and re-solve in authoritative-O mode. The recovered $\Delta\mathrm{IW}$ should match the original to within solver tolerance.

```python
from calliope.solve import (
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
    get_target_from_params,
)

# The budgets of the planet, added to the ddict of Recipe 1
ddict.update(hydrogen_earth_oceans=1.0, CH_ratio=0.1, nitrogen_ppmw=2.0, sulfur_ppmw=200.0)
target_HCNS = get_target_from_params(ddict)

# Step 1: buffered mode at fO2_shift_IW = +4
ddict['fO2_shift_IW'] = 4.0
result_buffered = equilibrium_atmosphere(target_HCNS, ddict, print_result=False)

# Step 2: take the implied O total and re-solve in authoritative-O mode
target_HCNSO = dict(target_HCNS, O=result_buffered['O_kg_total'])
result_auth = equilibrium_atmosphere_authoritative_O(
    target_HCNSO, ddict, fO2_hint=4.0, print_result=False,
)

assert abs(result_auth['fO2_shift_derived'] - 4.0) < 0.01
```

This pattern is the basis of the round-trip tests `tests/test_authoritative_O.py::TestRoundTrip::test_round_trip_recovers_fO2_within_tolerance` and `tests/test_solve.py::test_round_trip_self_consistency_at_earth_fiducial`. Failing it at non-extreme $\Delta\mathrm{IW}$ typically indicates a bug in one of the solubility laws or the speciation tree.

## Recipe 3 - warm-start the solver via `p_guess`

When you have a converged solution from a previous call (the typical pattern inside an iterative loop), pass it in via `p_guess` to skip the cold-start search:

```python
p_guess = {
    'H2O': result['H2O_bar'],
    'CO2': result['CO2_bar'],
    'N2':  result['N2_bar'],
    'S2':  result['S2_bar'],
    'fO2_shift_IW': result['fO2_shift_derived'],   # optional, defaults to fO2_hint
}

result_new = equilibrium_atmosphere_authoritative_O(
    target_d_new, ddict_new, p_guess=p_guess, print_result=False,
)
```

Add the pressure of each included noble gas, for example `'Ar': result['Ar_bar']`: a missing key raises `ValueError`.

If you omit the `'fO2_shift_IW'` key in `p_guess`, the solver falls back to `fO2_hint` for the fifth unknown. Supply the key from the `fO2_shift_derived` of the previous call when the inputs change slowly between calls (small time step, small budget perturbation): convergence then needs ${\sim}1$ to ${\sim}3$ `fsolve` iterations.

If the first attempt fails, the second attempt starts from the [cold-start search](../Explanations/authoritative_oxygen.md#cold-start-from-the-buffered-solve) if `nguess` is at least 2, with or without the `'fO2_shift_IW'` key. If the guess leads to a state above the [maximum of a carbon law](../Explanations/mass_balance.md#more-than-one-root), the solver runs the search as well, and returns the state of the search if its surface pressure is lower.

## Recipe 4 - reproducibility for regression tests

The start of a solve uses a fixed seed of its own, so a call that needs no restart gives the same result each time. The restarts, of the solve and of the buffered solves inside its search, draw from the global `np.random` state by default. Pass `random_seed=<int>` to make the solver reproducible across runs to solver tolerance:

```python
import math

result_a = equilibrium_atmosphere_authoritative_O(
    target_d, ddict, fO2_hint=4.0, random_seed=42, print_result=False,
)
result_b = equilibrium_atmosphere_authoritative_O(
    target_d, ddict, fO2_hint=4.0, random_seed=42, print_result=False,
)
assert math.isclose(
    result_a['fO2_shift_derived'], result_b['fO2_shift_derived'], abs_tol=1e-8,
)
```

The seed fixes the draws of the random restarts; the inner `fsolve` and `trust-constr` calls are deterministic in their own right, so two seeded runs converge to the same root within `xtol`. For regression tests that compare against checked-in golden values, this is the right level of reproducibility. For production runs, leave `random_seed=None` (the default) so restart draws use the global `np.random` state.

## Pitfalls

- **`ValueError: target_d['O'] must be at least ...`** - the O budget is below the [lowest one of your setting](../Explanations/melt_oxygen.md#budget) by more than its margin: `rtol` of it, at least 10 kg, or nothing where the lowest budget is 0. Check the unit (kg), and take the budget from the `O_kg_total` of a solve with the same `melt_oxygen` ([Much sulfur or nitrogen](melt_oxygen.md)).
- **`KeyError: target_d is missing required element keys: ['O']`** - you forgot to include `'O'` in `target_d`. The four-element dict that `get_target_from_params` returns is the buffered-mode input; in authoritative-O mode you have to add the O budget yourself.
- **`ValueError: fO2_hint=...` outside `[-12, +12]`** - the hint must be a finite real number in this window. The derived $\Delta\mathrm{IW}$ [can lie above it](../Explanations/authoritative_oxygen.md#range-of-iw) in an atmosphere of free O$_2$. Common values lie in $[-4, +6]$; values outside $[-12, +12]$ are rejected up front because they almost always indicate a unit confusion (e.g. passing absolute $\log_{10} f_{\mathrm{O}_2}$ instead of the IW-buffer offset).
- **`RuntimeError: Could not find solution ... (max attempts: N)`** - none of the `N` attempts gave a root that passes the per-element test; where the cold-start search ran, its start was one of these attempts. The integer `N` is whatever `nguess` was set to ($7500$ if the entry point is called directly with defaults; $1000$ if called through the PROTEUS wrapper). The message includes the final-attempt partial pressures and $\Delta\mathrm{IW}$. The diagnostic question is whether the target O budget is physically reachable at the supplied $(H, C, N, S, T_\mathrm{magma}, \Phi_\mathrm{global})$. Bumping `nguess` rarely helps; investigate whether the upstream inventory is consistent first.
- **`NoOffsetHoldsO: no state found that holds the O budget of ... kg`** - the search solved the whole range from IW-12 to the O$_2$ pressure limit of $10^7$ bar, and gas and melt hold more O than the budget at each solved $\Delta\mathrm{IW}$, or less at each. The message says which, and names the nearest $\Delta\mathrm{IW}$. Check the O budget and its unit (kg). If they are right, try another `fO2_hint`, because the search solves samples of the range. With a metal reservoir, the search has already run with the metal settled at each $\Delta\mathrm{IW}$ when this error comes. Without a metal, the search after a `p_guess` needs `nguess` of at least 2.
- **Failure with a metal reservoir at a tight `rtol`** - the metal settles to `tol_w_core` ($10^{-6}$), so the search can end without a state for `rtol` of about $10^{-10}$ or less. Give the $\Delta\mathrm{IW}$ that you expect as `fO2_hint` or in `p_guess`, or raise `rtol`.
- **Slow call** - a cold start makes up to 40 buffered solves, which take a few tenths of a second when they all succeed. With a metal reservoir the solve repeats until the metal settles and can take some seconds. A buffered solve that fails can use up to 200 attempts, and the solve then goes on with up to `nguess` random draws. Check the budgets before you raise `nguess`.
- **Large `fO2_shift_uncertainty`** - the solve converged, but the O budget sets $\Delta\mathrm{IW}$ only loosely, as in cool, oxidised states where nearly all O sits in H$_2$O, CO$_2$ and SO$_2$. The key bounds how far $\Delta\mathrm{IW}$ can move while the budgets stay inside `rtol`, not the error of the returned root. Lower `rtol`, or read the derived $\Delta\mathrm{IW}$ with this bound.
- **Extrapolated solubility laws** - few solubility laws warn: CO$_2$ above the maximum of its law, an H$_2$ law outside its data or with H$_2$ and melt as 1 fluid, S or N above the limit of the melt, and with a metal reservoir any carbon law above its maximum. The Dasgupta N$_2$ law depends on $\Delta\mathrm{IW}$ and the Gaillard S$_2$ law on $\ln f_{\mathrm{O}_2}$, both calibrated over a finite range; outside it the dissolved-N and dissolved-S branches of the O balance are uncertain. Consult the [validity envelope](../Explanations/solubility.md#validity-envelope) before interpreting results at unusual $T_\mathrm{magma}$ or $\Delta\mathrm{IW}$.
- **`p_guess` missing one of `'H2O'`, `'CO2'`, `'N2'`, `'S2'` or an included noble gas** - these keys are required. A missing `'fO2_shift_IW'` is fine and falls back to `fO2_hint`. Non-finite values in any key raise `ValueError`.

## Next step

For the role of this entry point inside a PROTEUS-coupled simulation, see [Coupling to PROTEUS](proteus_coupling.md). For the mathematical setup, see [Authoritative-oxygen mode](../Explanations/authoritative_oxygen.md).
