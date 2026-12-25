# Mass balance & solver

**Which partial pressures hold the elements that a planet has?** CALLIOPE solves 4 nonlinear equations of mass conservation, one each for H, C, N and S. In this "buffered" mode the oxygen fugacity is an input and the oxygen mass is a result. With `gas_model = 'real'` the unknowns are [fugacities](real_gas.md#what-the-solve-does) in place of pressures. This page gives the residual function, the solver, the relation between pressure and mass, and the convergence criterion.

CALLIOPE also has an [authoritative-oxygen mode](authoritative_oxygen.md), where O is a fifth budget and $\Delta\mathrm{IW}$ is an unknown. The 2 modes share all physics functions and differ only in their unknowns.

## The conservation system

For each element $e \in \{\mathrm{H}, \mathrm{C}, \mathrm{N}, \mathrm{S}\}$ the conservation equation reads

$$
m_e^\mathrm{atm}(\mathbf{p}) + m_e^\mathrm{melt}(\mathbf{p}) - m_e^\mathrm{target} = 0,
$$

where $\mathbf{p} = (p_\mathrm{H_2O}, p_\mathrm{CO_2}, p_\mathrm{N_2}, p_\mathrm{S_2})$ is the four-vector of primary partial pressures in bar. The seven secondary partial pressures (and $p_\mathrm{O_2}$) are not independent variables: they are algebraic functions of $\mathbf{p}$ via the [equilibrium chemistry](equilibrium_chemistry.md) speciation tree. Oxygen is *not* conserved; it is set by the $f_{\mathrm{O}_2}$ buffer and is allowed to leak in or out of the system as the speciation requires.

With a metal reservoir (`metal_mass` above zero), each of the 4 equations gains the mass of the element in the metal, $D_e M_\mathrm{metal} w_e^\mathrm{melt}$, with $D_e$ the partition coefficient on the mass basis and $w_e^\mathrm{melt}$ the mass fraction in the melt. `func` adds this term through `_core_masses`, and `_with_metal` repeats the solve until $D_e$ and the metal composition agree. See [Metal reservoir](metal.md).

The four-vector residual function is `solve.func` (shown here without the metal term):

```python
def func(pin_arr, ddict, mass_target_d):
    pin_dict = {'H2O': pin_arr[0], 'CO2': pin_arr[1],
                'N2':  pin_arr[2], 'S2':  pin_arr[3]}
    mass_atm_d = atmosphere_mass(pin_dict, ddict)
    mass_int_d = dissolved_mass(pin_dict, ddict)
    return [mass_atm_d[v] + mass_int_d[v] - mass_target_d[v]
            for v in ('H', 'C', 'N', 'S')]
```

## Atmospheric column mass

The relation between a species' surface partial pressure and its column mass follows directly from hydrostatic equilibrium under the assumption of a well-mixed atmosphere. Bower et al. (2019)[^cite-bower2019] Equation (2) writes it as

$$
m_v^\mathrm{atm} = 4\pi R_p^2 \cdot \frac{\mu_v}{\bar\mu} \cdot \frac{p_v}{g},
$$

where $R_p$ is the planetary surface radius, $\mu_v$ is the species molar mass, $\bar\mu$ is the atmospheric mean molar mass weighted by partial pressure (`atmosphere_mean_molar_mass()` in `solve.py`), and $g$ is the surface gravity. CALLIOPE stores partial pressures in bar, so the implementation carries the conversion factor $1.0 \times 10^5$ Pa/bar:

```python
mass_atm_d[key] = value * 1.0e5 / ddict['gravity']
mass_atm_d[key] *= 4.0 * np.pi * ddict['radius'] ** 2.0
mass_atm_d[key] *= molar_mass[key] / mu_atm
```

The `mu_v / mu_atm` ratio is the part Bower et al. (2019)[^cite-bower2019] §4.1.1 emphasises was missing from the pre-2019 mass-balance formulations of Elkins-Tanton (2008)[^cite-elkinstanton2008], Lebrun et al. (2013)[^cite-lebrun2013], Salvador et al. (2017)[^cite-salvador2017], and Nikolaou et al. (2019)[^cite-nikolaou2019]. Without it, multi-species atmospheres receive an unphysical bias in the inferred reservoir partitioning.

After computing per-species column masses, `atmosphere_mass()` aggregates them into per-element atomic masses by stoichiometric atom-counting:

$$
m_\mathrm{H}^\mathrm{atm} = 2\,\frac{m_\mathrm{H_2O}^\mathrm{atm}}{\mu_\mathrm{H_2O}} + 2\,\frac{m_\mathrm{H_2}^\mathrm{atm}}{\mu_\mathrm{H_2}} + 4\,\frac{m_\mathrm{CH_4}^\mathrm{atm}}{\mu_\mathrm{CH_4}} + 2\,\frac{m_\mathrm{H_2S}^\mathrm{atm}}{\mu_\mathrm{H_2S}} + 3\,\frac{m_\mathrm{NH_3}^\mathrm{atm}}{\mu_\mathrm{NH_3}}
$$

times $\mu_\mathrm{H}$, and analogously for C, N, O, and S. The factor-3 in NH$_3$ and factor-4 in CH$_4$ are exactly the cases the `tests/test_stoichiometry.py::TestAtmosphericStoichiometry` tests pin down (e.g. `test_NH3_contributes_1_N_not_3` verifies that NH$_3$ contributes 1 N atom not 3).

## Dissolved mass

For each solubility-supported species, `dissolved_mass()` evaluates the per-species ppmw concentration via the chosen [solubility law](solubility.md), then converts to absolute mass via the prefactor

$$
m_i^\mathrm{melt} = 10^{-6}\, M_\mathrm{mantle} \cdot \Phi_\mathrm{global} \cdot X_i^\mathrm{melt}\,[\text{ppmw}],
$$

where $M_\mathrm{mantle}$ is the (molten + solid) silicate mantle mass and $\Phi_\mathrm{global}$ is the global melt fraction. Setting $\Phi_\mathrm{global} = 0$ disables solubility entirely; setting $\Phi_\mathrm{global} = 1$ (fully molten) gives the maximum dissolved-mass contribution.

Like for atmospheric mass, the per-species dissolved masses are aggregated into per-element atomic masses. Note the asymmetry with the atmospheric path: CALLIOPE only includes a subset of species in the dissolved-mass tally (H$_2$O, CO$_2$, CO, CH$_4$, N$_2$, S$_2$); the remaining species (H$_2$, NH$_3$, SO$_2$, H$_2$S, O$_2$) are assumed to have negligible solubility, consistent with Bower et al. (2022)[^cite-bower2022] §2.2.3. H$_2$ joins the tally only when `solubility_H2` names a law ([H$_2$ in the melt](h2_melt.md)). It then adds to the H of the melt and brings no O.

## Solver { #solver }

**How does CALLIOPE find the pressures that hold the budgets?** It first solves the balances for the logarithm of the pressures. That gives a start very close to the root. A second solve in bar and kg then confirms the root, and CALLIOPE checks every element before it returns the result.

### The start in ln(p) { #start-in-ln-p }

A **cold start** is a call without `p_guess`. The unknowns of its first stage are $y_i = \ln p_i$ \[$p_i$ in bar\], and the equations are

$$
\ln \frac{M_e(\mathbf{p})}{m_e^\mathrm{target}} = 0,
$$

one for each element $e$ with a budget, with $M_e$ \[kg\] the mass of the element in gas, melt and metal. These equations have the same root as the balances in kg, because the logarithm is zero only where the 2 masses are equal.

The logarithm is needed because the pressures of one root can differ by many powers of 10. A planet with a molten mantle of 9 Earth masses at 2173 K and IW-6, for example, can hold $2.8 \times 10^{-14}$ bar of N$_2$ in a gas of $2.3 \times 10^5$ bar. In bar and kg, the largest budget hides the error of the others, and a step that suits one pressure is far too large for another. In $\ln p$ a step is a factor, and each element has the same weight.

This stage draws the pressures at random, solves, and takes the next draw if an element does not close, up to 20 draws. The draws come from a generator of their own with a fixed seed, so the start depends only on the inputs. The pressure of an element without a budget is zero. The [solver reference](../Reference/api/calliope.solve.md#start-in-ln-p) gives the range of the draws and the tolerances.

**Where this is checked.** [Chosen pressures from their budgets](../Validation/solve.md#chosen-pressures-from-their-budgets).

### More than one root { #more-than-one-root }

**Can 2 different atmospheres hold the same budgets?** With the default laws they can, on a planet that is very rich in carbon, because the laws for [dissolved CO$_2$](solubility.md#co2-law), CO and CH$_4$ have a maximum. The melt holds more CO$_2$ as $p_\mathrm{CO_2}$ rises to

$$
p_\mathrm{max} = \frac{83.15\, T_\mathrm{magma}}{23}\ \text{bar},
$$

which is 7230 bar at 2000 K. Above it the law gives less dissolved CO$_2$ for more pressure. The CO and CH$_4$ laws fall with the total pressure: for a gas of fixed composition they have their maxima at 6993 and 5181 bar. The same carbon then fits several states, with much of it in the melt under a low pressure or nearly all of it in the gas under a high one.

Example: 3 fully molten planets at 2000 K that hold C and no H, N or S.

| Planet | Law that falls | $\Delta\mathrm{IW}$ | C budget \[kg\] | Surface pressure of the 3 states \[bar\] |
|---|---|---|---|---|
| $1.5 \times 10^{26}$ kg of melt, 15 000 km, 65 m s$^{-2}$ | CO$_2$ | +6 | $5.0 \times 10^{22}$ | 4363, 17 707, 39 282 |
| $6 \times 10^{26}$ kg of melt, 15 000 km, 65 m s$^{-2}$ | CO | -4 | $1.15 \times 10^{23}$ | 5484, 12 203, 55 934 |
| $4 \times 10^{24}$ kg of melt, 6400 km, 9.8 m s$^{-2}$, with $1.9 \times 10^{24}$ kg of metal that holds 1000 times the C mass fraction of the melt | CO | -4 | $1.9 \times 10^{23}$ | 1642, 23 367, 67 939 |

With the CO$_2$ law alone, 3 states need a melt whose weight per area, $M_\mathrm{melt}\, g / (4 \pi R^2)$, is above $1.6 \times 10^{12}$ Pa at any temperature. A fully molten Earth without metal has $8 \times 10^{10}$ Pa.

### Several states with a real gas { #several-states-real-gas }

**Can a budget have several states when no law falls?** Yes, with a [real gas](real_gas.md). The laws of the settings `'linear'` and `'paper'` of [`solubility_laws`](paper_laws.md#settings) do not fall when the pressure of a gas of fixed composition rises. But pressure changes the composition. In a dense gas the fugacity of CO$_2$ grows faster than that of CO, and at a fixed $\Delta\mathrm{IW}$ the ratio of the 2 fugacities is fixed. So the gas turns CO$_2$ into CO, which dissolves less, and the melt loses carbon while the pressure rises. The same happens to hydrogen when H$_2$O turns into H$_2$.

Example with `'paper'` and a real gas: a fully molten planet of $2.56 \times 10^{25}$ kg of melt, 10 240 km and 24.5 m s$^{-2}$ at 2173 K and $\Delta\mathrm{IW} = +3$ that holds $1.449 \times 10^{24}$ kg of C and no H, N or S. It has states at 95 012, 150 173 and 291 306 bar. The lowest one has the most carbon in the melt.

After each solve with a real gas and 1 of these 2 settings, CALLIOPE takes 60 gases of 1 to 97 % of the pressure found, with the same ratios of the primary gases. Where the H or the C of such a gas rises above its budget, CALLIOPE solves again. It takes the lowest state found, if its pressure is lower by more than 1 part in $10^4$, and scans again below it. This is a scan along 1 line, not a proof that no lower state exists: of 1840 random planets at 20 to 630 kbar, 18 give another state from a guess at a high state than from a cold start.

A solve that [takes the mass of oxygen](authoritative_oxygen.md) does not run this scan. In 2 such planets, each mass of oxygen had 1 state only. From a cold start this solve can need many attempts, and it raises `RuntimeError` when they are used up; a `p_guess` near the state helps.

**Where this is checked.** [Do the laws stay at their maximum?](../Validation/paper_laws.md#maximum)

### Which state CALLIOPE returns { #which-state }

At a given $\Delta\mathrm{IW}$, CALLIOPE looks for the state of lowest pressure. This is the state that a small carbon budget reaches as it grows. With the default laws, the start in $\ln p$ looks for it in 3 steps:

1. Solve with each of the 3 laws held at its maximum. The melt then holds at least the carbon of the real laws, so this state lies at or below every real one. Go on from there with the real laws. A state found in this step ends the search.
2. If this finds no state, solve without C in the melt, a state above every real one, and go on from there with the real laws.
3. If this fails too, solve with the real laws from the random draw.

A state from step 2 or 3 can be a high one. CALLIOPE then repeats step 3 with the rest of the 20 draws and takes the state of lowest surface pressure.

A `p_guess` is used as it is. With the default laws, if its state lies above one of the maxima, CALLIOPE also makes the start in $\ln p$, or with an O budget the [search in $\Delta\mathrm{IW}$](authoritative_oxygen.md#cold-start-from-the-buffered-solve). It returns the state of that search only if its surface pressure is lower than that of the guess.

### Limits of this choice { #limits-of-this-choice }

The rules above have 5 limits:

- The start in $\ln p$ is a sample, so it does not prove that no state of lower pressure exists. This matters most with C in a [metal](metal.md): step 1 then often finds no state, and one of the random draws must reach the low one. If the state of a solve with metal lies above one of the maxima, and this changes the C of the melt by more than 1 part in $10^9$, CALLIOPE logs a warning, once per process.
- A state counts if each element closes to `rtol`. On the first planet of the table, a budget that is $10^{-9}$ above the largest C mass of the low states gives this largest state, 8811 bar, at `rtol` $10^{-5}$. At `rtol` $10^{-10}$ it gives the high state, 49 200 bar.
- With an O budget, 2 values of $\Delta\mathrm{IW}$ can hold the same O. Without a `p_guess`, `fO2_hint` then decides which one the search returns. On the first planet of the table, $8.58038 \times 10^{22}$ kg of C and $1.95075 \times 10^{23}$ kg of O fit IW+1.0 at 17 200 bar and IW+2.02 at 63 000 bar.
- The O mass of the lowest state can jump between 2 neighbouring values of $\Delta\mathrm{IW}$, where the lowest state changes from one branch to another. A search that ends at such a jump logs a warning, and the attempts start from random draws.
- The laws are far outside their calibration there ($\le 815$ bar for CO$_2$), so the split of carbon between gas and melt is uncertain. If the result has $p_\mathrm{CO_2} > p_\mathrm{max}$ over a melt, CALLIOPE logs a warning.

**Where this is checked.** [Lowest of 3 carbon states](../Validation/solve.md#lowest-of-3-carbon-states).

### The solve and its checks

`equilibrium_atmosphere()` then runs this loop:

1. **Start**: the `p_guess` of the caller, or else the start in $\ln p$.
2. **Inner solve**: `scipy.optimize.fsolve`, the MINPACK Powell hybrid method in bar and kg. With `opt_solver=True` the attempts alternate with `scipy.optimize.minimize` (`method='trust-constr'`, bounds $[0, 10^7]$ bar), which is slower. PROTEUS sets `opt_solver=False`.
3. **Acceptance test**: CALLIOPE computes the residual of the solver's root again and accepts it only if every element closes to its own tolerance, $|r_e| \le \max(r_\text{tol} \cdot m_e^\mathrm{target}, 10\,\mathrm{kg})$, and no gas lies above $10^7$ bar (with a margin of $10^{-6}$ of this value for round-off). This refuses a point where `fsolve` reports success without a zero. The start in $\ln p$ takes the same test, and CALLIOPE returns the one of the 2 that closes better.
4. **Sign check**: `fsolve` has no bounds, so a root can carry a negative pressure. A negative $p_\mathrm{H_2O}$ gives a negative $p_\mathrm{H_2}$ that still forms CH$_4$ and H$_2$S (both use $p_\mathrm{H_2}^2$). CALLIOPE sets the negative pressures, and the pressure of an element without a budget, to zero, computes the residual again and judges that state by step 3. A negative pressure that holds no mass changes nothing; one that carries mass makes the state fail.
5. **Next attempt**: after a failed `p_guess`, the second attempt uses the start in $\ln p$. Every later attempt starts from random pressures, log-uniform over $[10^{-12}, 10^5]$ bar, up to `nguess` attempts.

A budget that is negative or not a finite real number raises `ValueError` before the solve. If all budgets are zero, the result is the O$_2$ of the buffer alone. A $\Delta\mathrm{IW}$ whose O$_2$ pressure exceeds $10^7$ bar raises `RuntimeError`.

### No accepted root, and the fallback { #no-root-and-fallback }

**What happens if no attempt closes every element?** The solve raises `RuntimeError`, or it returns a **fallback**: a state that misses the tolerance of an element but passes a looser test on the largest budget, $\max_e |r_e| \le r_\text{tol} \cdot \max_e m_e^\mathrm{target} + a_\text{tol} + 10$ kg over H, C, N and S, with each noble gas held to its own tolerance.

This looser test does not bound a small budget. For H $10^{12}$ kg, C $5 \times 10^{19}$ kg, no N and S $10^{18}$ kg it allows an H residual up to $5 \times 10^{14}$ kg, 500 times the H budget. Look at `fallback` in the returned dictionary and at the residuals before you use such a state.

- CALLIOPE keeps the best such state: the one with fewer elements over tolerance, then the one with the smaller largest ratio of residual to tolerance.
- After the first fallback the solve makes at most `FALLBACK_ATTEMPTS` (100) more attempts.
- It then solves the fallback once more for its positive pressures, with the zero ones held at zero. If every element now closes, the result is an accepted root with `fallback` False.
- Otherwise `fallback` is True. A warning names each element over its tolerance, with the residual, the tolerance and the budget. The warning comes on every such call.

A fallback or a `RuntimeError` says that the search found no root. It does not prove that none exists.

!!! note "On the iteration caps"
    `nsolve` (1500) limits the calls of one inner solve and `nguess` (7500) the attempts. PROTEUS passes 3000 and 1000. The draws of the start in $\ln p$ do not count as attempts. All states of the tests that have a root need 1 attempt from this start. If a call reaches `nguess`, check first whether the budgets can be held at all.

## Convergence diagnostics

The `result` dictionary returned by `equilibrium_atmosphere()` includes `H_res`, `C_res`, `N_res`, `S_res` (residuals in kg). Their absolute values bound how well the elemental conservation was satisfied; their relative values $|r_e| / m_e^\mathrm{target}$ should be $\lesssim 10^{-5}$ for an `rtol = 1e-5` solve.

The log at DEBUG level gives the number of the last attempt, counted from 0, and the check that each refused candidate failed. An attempt in which the solver itself did not converge leaves no message. A number above 1 means that neither the guess nor the start in $\ln p$ gave a root.

## See also

- [Authoritative-oxygen mode](authoritative_oxygen.md) for the dual five-residual formulation where O is an input budget and $\Delta\mathrm{IW}$ is the additional unknown.
- [Equilibrium chemistry](equilibrium_chemistry.md) for the speciation tree that maps $\mathbf{p}$ to all eleven partial pressures.
- [H$_2$ in the melt](h2_melt.md) for the optional H$_2$ laws.
- [Real gas](real_gas.md) for a solve whose unknowns are fugacities.
- [Solubility laws](solubility.md) for the form of $X_i^\mathrm{melt}(p_i)$ in `dissolved_mass()`.
- [Coupling to PROTEUS (theory)](proteus_coupling.md) for how the wrapper builds `target` and `ddict` from `hf_row`.
- [API reference for `calliope.solve`](../Reference/api/calliope.solve.md).

[^cite-bower2019]: D. J. Bower, D. Kitzmann, A. S. Wolf, P. Sanan, C. Dorn, A. V. Oza, *[Linking the evolution of terrestrial interiors and an early outgassed atmosphere to astrophysical observations](https://doi.org/10.1051/0004-6361/201935710)*, Astronomy & Astrophysics, 631, A103, 2019. [SciX](https://scixplorer.org/abs/2019A%26A...631A.103B/abstract).
[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-elkinstanton2008]: L. T. Elkins-Tanton, *[Linked magma ocean solidification and atmospheric growth for Earth and Mars](https://doi.org/10.1016/j.epsl.2008.03.062)*, Earth and Planetary Science Letters, 271, 181-191, 2008. [SciX](https://scixplorer.org/abs/2008E%26PSL.271..181E/abstract).
[^cite-lebrun2013]: T. Lebrun, H. Massol, E. Chassefière, A. Davaille, E. Marcq, P. Sarda, F. Leblanc, G. Brandeis, *[Thermal evolution of an early magma ocean in interaction with the atmosphere](https://doi.org/10.1002/jgre.20068)*, Journal of Geophysical Research: Planets, 118, 1155-1176, 2013. [SciX](https://scixplorer.org/abs/2013JGRE..118.1155L/abstract).
[^cite-salvador2017]: A. Salvador, H. Massol, A. Davaille, E. Marcq, P. Sarda, E. Chassefière, *[The relative influence of H$_2$O and CO$_2$ on the primitive surface conditions and evolution of rocky planets](https://doi.org/10.1002/2017JE005286)*, Journal of Geophysical Research: Planets, 122, 1458-1486, 2017. [SciX](https://scixplorer.org/abs/2017JGRE..122.1458S/abstract).
[^cite-nikolaou2019]: A. Nikolaou, N. Katyal, N. Tosi, M. Godolt, J. L. Grenfell, H. Rauer, *[What factors affect the duration and outgassing of the terrestrial magma ocean?](https://doi.org/10.3847/1538-4357/ab08ed)*, The Astrophysical Journal, 875, 11, 2019. [SciX](https://scixplorer.org/abs/2019ApJ...875...11N/abstract).
