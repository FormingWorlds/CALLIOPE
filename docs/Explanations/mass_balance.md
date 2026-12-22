# Mass balance & solver

CALLIOPE's prognostic equations are four nonlinear elemental mass-conservation constraints, one per solved element (H, C, N, S). This page documents the residual function, the solver strategy, the mass-from-pressure relations, and the convergence criterion of this "buffered" mode, where the oxygen fugacity is an input and oxygen mass is derived. CALLIOPE also offers an [authoritative-oxygen mode](authoritative_oxygen.md) where the system is closed by adding O as a fifth budget and treating $\Delta\mathrm{IW}$ as an unknown; the two modes share all the physics functions and differ only in their unknown set.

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

Like for atmospheric mass, the per-species dissolved masses are aggregated into per-element atomic masses. Note the asymmetry with the atmospheric path: CALLIOPE only includes a subset of species in the dissolved-mass tally (H$_2$O, CO$_2$, CO, CH$_4$, N$_2$, S$_2$); the remaining species (H$_2$, NH$_3$, SO$_2$, H$_2$S, O$_2$) are assumed to have negligible solubility, consistent with Bower et al. (2022)[^cite-bower2022] §2.2.3.

## Solver { #solver }

**How does CALLIOPE find the pressures that hold the budgets?** It first solves the balances for the logarithm of the pressures. That gives a start very close to the root. A second solve in bar and kg then confirms the root, and CALLIOPE checks every element before it returns the result.

### The start in ln(p) { #start-in-ln-p }

A **cold start** is a call without `p_guess`. The unknowns of its first stage are $y_i = \ln p_i$ [$p_i$ in bar], and the equations are

$$
\ln \frac{M_e(\mathbf{p})}{m_e^\mathrm{target}} = 0,
$$

one for each element $e$ with a budget, with $M_e$ [kg] the mass of the element in gas, melt and metal. These equations have the same root as the balances in kg, because the logarithm is zero only where the 2 masses are equal.

The logarithm is needed because the pressures of one root can differ by many powers of 10. A planet with a molten mantle of 9 Earth masses at 2173 K and IW-6, for example, can hold $2.8 \times 10^{-14}$ bar of N$_2$ in a gas of $2.3 \times 10^5$ bar. In bar and kg, the largest budget hides the error of the others, and a step that suits one pressure is far too large for another. In $\ln p$ a step is a factor, and each element has the same weight.

`_log_pressure_start` does this stage:

- It draws each pressure log-uniformly between $10^{-12}$ and $10^5$ bar and solves with the MINPACK routine `hybr`.
- If a draw does not close every element to a relative $10^{-8}$, it takes the next draw, up to 20 draws.
- The draws come from a generator of their own with a fixed seed. The start therefore depends only on the inputs.
- The pressure of an element without a budget stays at zero.

**Where this is checked.** [Chosen pressures from their budgets](../Validation/solve.md#chosen-pressures-from-their-budgets).

### The solve and its checks

`equilibrium_atmosphere()` then runs this loop:

1. **Start**: the `p_guess` of the caller, or else the start in $\ln p$.
2. **Inner solve**: `scipy.optimize.fsolve`, the MINPACK Powell hybrid method in bar and kg. With `opt_solver=True` the attempts alternate with `scipy.optimize.minimize` (`method='trust-constr'`, bounds $[0, 10^7]$ bar), which is slower. PROTEUS sets `opt_solver=False`. If the inner solve does not improve the start in $\ln p$, the start itself goes to the checks.
3. **Acceptance test**: even if the solver flags `success`, CALLIOPE re-evaluates the residual. A state is accepted only if every element closes to its own tolerance, $|r_e| \le \max(r_\text{tol} \cdot m_e^\mathrm{target}, 10\,\mathrm{kg})$, as in the authoritative-O path. This catches the "false convergence" failure mode where `fsolve` lands on a stationary point of the residual norm rather than a true zero. A looser scalar mass test, $\max_e |r_e| \le r_\text{tol} \cdot \max_e m_e^\mathrm{target} + a_\text{tol} + 10$ kg over the CHNOS elements (with each noble gas held to its own tolerance), decides which refused states may still return [as a fallback](#no-root-and-fallback). The scalar test alone does not bound a budget far below the largest one: for H $10^{12}$ kg, C $5 \times 10^{19}$ kg, no N and S $10^{18}$ kg it allows an H residual up to $5 \times 10^{14}$ kg, 500 times the H budget.
4. **Sign check**: `fsolve` has no bounds, so a root can carry a negative pressure. A negative $p_\mathrm{H_2O}$ gives a negative $p_\mathrm{H_2}$ that still forms CH$_4$ and H$_2$S (both use $p_\mathrm{H_2}^2$). CALLIOPE sets the negative pressures to zero, computes the residual again and judges that state by step 3. A negative pressure that holds no mass changes nothing; one that carries mass makes the state fail.
5. **Next attempt**: after a failed `p_guess`, the second attempt uses the start in $\ln p$. Every later attempt starts from random pressures, log-uniform over $[10^{-12}, 10^5]$ bar, up to `nguess` attempts.

### No root, and the fallback { #no-root-and-fallback }

If all attempts fail, the solve raises `RuntimeError`, or it returns a **fallback**: a state that passes the scalar test of step 3 but misses the tolerance of an element.

- CALLIOPE keeps the best such state: the one with fewer elements over tolerance, then the one with the smaller largest ratio of residual to tolerance.
- After the first fallback the solve makes at most `FALLBACK_ATTEMPTS` (100) more attempts.
- It then solves the fallback once more for its positive pressures, with the zero ones held at zero. If every element now closes, the result is an accepted root with `fallback` False.
- Otherwise `fallback` is True in the returned dictionary. A warning names each element over its tolerance, with the residual, the tolerance and the budget. The warning comes on every such call.

A fallback is normal where no root exists. The S$_2$ solubility law gives no dissolved S below $10^{-20}$ bar of S$_2$, so a reduced melt cannot hold a very small S budget. Example: $10^{15}$ kg of S with $10^{20}$ kg of H, $5 \times 10^{19}$ kg of C and $10^{17}$ kg of N in an Earth-mass planet with a molten mantle at 1500 K and IW-4. The solve returns the other elements closed, no S, and a warning that names S.

!!! note "On the iteration caps"
    `nsolve` (1500) limits the calls of one inner solve and `nguess` (7500) the attempts. PROTEUS passes 3000 and 1000. A state with a root needs 1 attempt from the start in $\ln p$ in all states of the tests. If a call reaches `nguess`, check first whether the budgets can be held at all.

## Convergence diagnostics

The `result` dictionary returned by `equilibrium_atmosphere()` includes `H_res`, `C_res`, `N_res`, `S_res` (residuals in kg). Their absolute values bound how well the elemental conservation was satisfied; their relative values $|r_e| / m_e^\mathrm{target}$ should be $\lesssim 10^{-5}$ for an `rtol = 1e-5` solve.

`solve.equilibrium_atmosphere` also logs the chosen restart count `count` at DEBUG level. If `count` is above 2, neither the guess nor the start in $\ln p$ gave a root; switch on `print_result=True` and re-run the failing case in isolation to inspect the convergence trajectory.

## See also

- [Authoritative-oxygen mode](authoritative_oxygen.md) for the dual five-residual formulation where O is an input budget and $\Delta\mathrm{IW}$ is the additional unknown.
- [Equilibrium chemistry](equilibrium_chemistry.md) for the speciation tree that maps $\mathbf{p}$ to all eleven partial pressures.
- [Solubility laws](solubility.md) for the form of $X_i^\mathrm{melt}(p_i)$ in `dissolved_mass()`.
- [Coupling to PROTEUS (theory)](proteus_coupling.md) for how the wrapper builds `target` and `ddict` from `hf_row`.
- [API reference for `calliope.solve`](../Reference/api/calliope.solve.md).

[^cite-bower2019]: D. J. Bower, D. Kitzmann, A. S. Wolf, P. Sanan, C. Dorn, A. V. Oza, *[Linking the evolution of terrestrial interiors and an early outgassed atmosphere to astrophysical observations](https://doi.org/10.1051/0004-6361/201935710)*, Astronomy & Astrophysics, 631, A103, 2019. [SciX](https://scixplorer.org/abs/2019A%26A...631A.103B/abstract).
[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-elkinstanton2008]: L. T. Elkins-Tanton, *[Linked magma ocean solidification and atmospheric growth for Earth and Mars](https://doi.org/10.1016/j.epsl.2008.03.062)*, Earth and Planetary Science Letters, 271, 181-191, 2008. [SciX](https://scixplorer.org/abs/2008E%26PSL.271..181E/abstract).
[^cite-lebrun2013]: T. Lebrun, H. Massol, E. Chassefière, A. Davaille, E. Marcq, P. Sarda, F. Leblanc, G. Brandeis, *[Thermal evolution of an early magma ocean in interaction with the atmosphere](https://doi.org/10.1002/jgre.20068)*, Journal of Geophysical Research: Planets, 118, 1155-1176, 2013. [SciX](https://scixplorer.org/abs/2013JGRE..118.1155L/abstract).
[^cite-salvador2017]: A. Salvador, H. Massol, A. Davaille, E. Marcq, P. Sarda, E. Chassefière, *[The relative influence of H$_2$O and CO$_2$ on the primitive surface conditions and evolution of rocky planets](https://doi.org/10.1002/2017JE005286)*, Journal of Geophysical Research: Planets, 122, 1458-1486, 2017. [SciX](https://scixplorer.org/abs/2017JGRE..122.1458S/abstract).
[^cite-nikolaou2019]: A. Nikolaou, N. Katyal, N. Tosi, M. Godolt, J. L. Grenfell, H. Rauer, *[What factors affect the duration and outgassing of the terrestrial magma ocean?](https://doi.org/10.3847/1538-4357/ab08ed)*, The Astrophysical Journal, 875, 11, 2019. [SciX](https://scixplorer.org/abs/2019ApJ...875...11N/abstract).
