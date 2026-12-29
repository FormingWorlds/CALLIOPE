# First run

This tutorial walks an Earth-like volatile inventory through CALLIOPE and visualises the resulting atmosphere. By the end of it you will have called the equilibrium solver, read the output dictionary, and produced a partial-pressure plot you can adapt for your own work.

You should already have CALLIOPE installed (see [Installation](../How-to/installation.md)) and have read the [Configuration](../How-to/configuration.md) page so the dictionary keys feel familiar.

## Step 1: build the input

Open a fresh Python script (or notebook) and assemble the magma-ocean state:

```python
import numpy as np
import matplotlib.pyplot as plt

from calliope.constants import volatile_species, dict_colors
from calliope.solve import equilibrium_atmosphere, get_target_from_params

ddict = {
    # planet
    'M_mantle': 4.03e24,    # kg, Earth mantle mass
    'gravity':  9.81,       # m s-2
    'radius':   6.371e6,    # m

    # magma ocean state
    'T_magma':      2500.0,  # K, hot magma ocean
    'Phi_global':   1.0,     # fully molten
    'fO2_shift_IW': 0.5,     # illustrative value: between IW (Bower+2022 use
                             # IW and IW+4 in their grid) and Sossi+2020's
                             # +3.5 estimate for Earth's surface mantle

    # bulk composition (Earth-ocean H, Earth-like C/H, primitive N and S)
    'hydrogen_earth_oceans': 1.0,
    'CH_ratio':              0.1,
    'nitrogen_ppmw':         2.0,
    'sulfur_ppmw':           200.0,
}

for sp in volatile_species:
    ddict[f'{sp}_included']    = 1     # include all 11 species
    ddict[f'{sp}_initial_bar'] = 0.0   # zero, not used in this mode (only
                                       # consulted by get_target_from_pressures)
```

!!! note "What these numbers mean"
    `hydrogen_earth_oceans = 1.0` corresponds to $\sim 1.55 \times 10^{20}$ kg of H, which the wrapper translates via `H_kg = N_ocean_moles * ocean_moles * molar_mass['H2']`. `CH_ratio = 0.1` is a mass ratio chosen to roughly match estimates of Earth's bulk silicate Earth C/H. `nitrogen_ppmw = 2.0` matches the Wang et al. (2018)[^cite-wang2018] primitive-mantle estimate that Nicholls et al. (2024)[^cite-nicholls2024] used as their fiducial value.

## Step 2: build the elemental targets and solve

```python
target = get_target_from_params(ddict)
print('Target inventories [kg]:')
for el, kg in target.items():
    print(f'  {el}: {kg:.3e}')

result = equilibrium_atmosphere(target, ddict, print_result=False)
```

The call takes a few milliseconds. CALLIOPE first solves the balances for the [logarithm of the pressures](../Explanations/mass_balance.md#start-in-ln-p), then confirms the root in bar and kg. Later calls with `p_guess=` from the previous result skip the first stage.

## Step 3: read the result

```python
print(f"Surface pressure : {result['P_surf']:8.2f} bar")
print(f"Atmosphere mass  : {result['M_atm']:.3e} kg")
print(f"Mean mol. mass   : {result['atm_kg_per_mol'] * 1e3:6.3f} g/mol\n")

print('Surface partial pressures:')
for sp in sorted(volatile_species, key=lambda s: -result[f'{s}_bar']):
    p = result[f'{sp}_bar']
    x = result[f'{sp}_vmr']
    if p > 1e-6:
        print(f'  {sp:5s}: {p:9.3e} bar  (VMR {x:.3e})')
```

For the inputs above (1 ocean H, $\Delta\mathrm{IW} = +0.5$, $T = 2500$ K, $\Phi = 1$) you should see an atmosphere of about 8 bar with CO dominant (about 4 bar), then N$_2$ and CO$_2$ at the bar level, H$_2$O and H$_2$ below 1 bar, and traces of the S species, NH$_3$ and CH$_4$. The exact values depend on the solubility-law defaults; see [Solubility laws](../Explanations/solubility.md) for what each species uses.

## Step 4: verify mass balance

The solver returns the final residual for each element (in kg). They should be small relative to the input target:

```python
print('\nMass-balance residuals:')
for el in ['H', 'C', 'N', 'S']:
    res = result[f'{el}_res']
    rel = res / target[el]
    print(f'  {el}: {res:+.3e} kg  ({rel:+.2e} relative)')
```

A successful solve has $|\text{res}_e| / \text{target}_e \lesssim 10^{-5}$ for every element. Larger residuals mean the tolerance was loose or the solver bottomed out on a local minimum; tighten `rtol` and re-run, or pass a `p_guess` from a known-good run.

## Step 5: plot

O$_2$ is set diagnostically by the $f_{\mathrm{O}_2}$ buffer (it is not solved for), so the bar chart focuses on the ten reactive species:

```python
species_to_plot = ['H2O', 'CO2', 'H2', 'CO', 'CH4', 'N2', 'NH3', 'S2', 'SO2', 'H2S']
pressures = np.array([result[f'{sp}_bar'] for sp in species_to_plot])
colors = [dict_colors[sp] for sp in species_to_plot]

fig, ax = plt.subplots(figsize=(7, 4))
ax.bar(species_to_plot, pressures, color=colors, edgecolor='black', linewidth=0.5)
ax.set_yscale('log')
ax.set_ylabel('Surface partial pressure (bar)')
ax.set_title(rf'$T = {ddict["T_magma"]:.0f}$ K, $\Phi = {ddict["Phi_global"]}$, $\Delta$IW $ = {ddict["fO2_shift_IW"]:+.1f}$')
ax.set_ylim(1e-6, 1e4)
ax.grid(axis='y', which='both', alpha=0.3)
fig.tight_layout()
fig.savefig('first_run.pdf')
plt.show()
```

`dict_colors` from `calliope.constants` is the colour scheme used across the PROTEUS ecosystem so figures stay visually consistent.

### Compare your output against the reference

The figure below is the same Earth-like inputs run through `equilibrium_atmosphere` on a clean CALLIOPE install. Your numbers should reproduce these to within a few percent (the solve itself gives the same result in each call).

![First-run reference](../assets/figures/tutorials/firstrun_reference.png)

*Reference output for the first-run inputs. Species ordered top-to-bottom by partial pressure. The summary box top-right shows the three aggregate diagnostics from Step 3 ($P_\mathrm{surf}$, $M_\mathrm{atm}$, mean molar mass).*

The 5 most abundant gases (CO, N$_2$, CO$_2$, H$_2$, H$_2$O, each between $\sim 0.1$ and $\sim 5$ bar) make up almost all of the $\sim 8$ bar atmosphere; the four trace species (SO$_2$, H$_2$S, S$_2$, NH$_3$) sit two to seven orders of magnitude lower; CH$_4$ is effectively absent at this temperature. If your output disagrees by more than a factor of $\sim 2$ on a major species or by orders of magnitude on the speciation ordering, recheck the `ddict` keys against the snippet above. The script that produces this reference figure is checked in at [`scripts/tutorials/fig_firstrun_reference.py`](https://github.com/FormingWorlds/CALLIOPE/blob/main/scripts/tutorials/fig_firstrun_reference.py) and can be re-run with `python -m scripts.tutorials.fig_firstrun_reference` from the repository root.

## Step 6: sweep one parameter

Repeat the solve along a grid of $\Delta\mathrm{IW}$ to see the redox dependence directly. Reuse the previous solution as the warm start each time:

```python
diw_grid = np.linspace(-5, +5, 21)
p_dict = {sp: [] for sp in species_to_plot}
p_guess = None

for diw in diw_grid:
    ddict['fO2_shift_IW'] = diw
    target = get_target_from_params(ddict)
    result = equilibrium_atmosphere(target, ddict, p_guess=p_guess, print_result=False)
    for sp in species_to_plot:
        p_dict[sp].append(result[f'{sp}_bar'])
    # warm start the next solve with the four primaries
    p_guess = {s: result[f'{s}_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')}

fig, ax = plt.subplots(figsize=(7, 5))
for sp in species_to_plot:
    ax.plot(diw_grid, p_dict[sp], color=dict_colors[sp], label=sp, lw=2)
ax.set_yscale('log')
ax.set_xlabel(r'$\Delta\mathrm{IW}$ ($\log_{10}$ shift from iron-wüstite)')
ax.set_ylabel('Partial pressure (bar)')
ax.set_ylim(1e-6, 1e4)
ax.legend(ncol=2, fontsize=8, loc='best')
ax.grid(which='both', alpha=0.3)
fig.tight_layout()
fig.savefig('redox_sweep.pdf')
plt.show()
```

What the sweep shows (compare Bower et al. (2022)[^cite-bower2022], Section 3, and Nicholls et al. (2024)[^cite-nicholls2024], Figure 6):

- At $\Delta\mathrm{IW} = -3$ and below (reducing), H$_2$ is the largest gas and CO the second, and CO$_2$ falls to $10^{-2}$ bar and less;
- At $\Delta\mathrm{IW} = 0$, H$_2$O and H$_2$ have about the same pressure, and CO has 5 times the pressure of CO$_2$;
- At $\Delta\mathrm{IW} = +2$ (oxidising), CO$_2$ (36 %), SO$_2$ (27 %) and CO (19 %) are the largest gases. From IW$+2.5$ up, SO$_2$ is the largest gas, with 94 % of the surface pressure at IW$+5$.

S$_2$ rises from $2 \times 10^{-9}$ bar at IW$-5$ to 0.1 bar at IW$+3$ and then falls, because the sulfur leaves the melt and goes into SO$_2$. SO$_2$ rises over the full sweep. H$_2$S stays near $7 \times 10^{-4}$ bar from IW$-3$ to IW$+2.5$ and falls above. H$_2$O changes little from IW$+5$ to IW$-2$ (about 0.27 bar) and falls to 0.07 bar at IW$-5$, because most of the H$_2$O is in the melt.

## Carbon in dissolved CO

**How much carbon does the dissolved CO hold?** CALLIOPE gives dissolved CO as the mass of the whole molecule, carbon and oxygen together. Laboratory papers often give the mass of carbon alone. To compare the two, multiply by the molar mass of C over that of CO.

This example uses the [CO law](../Explanations/solubility.md#co-law) for pure ideal CO at 1000 bar. Both arguments are in bar: first the partial pressure, then the total pressure.

```python
from calliope.constants import molar_mass
from calliope.solubility import SolubilityCO

co = SolubilityCO()(1000.0, 1000.0)
carbon = co * molar_mass['C'] / molar_mass['CO']
print(f'{co:.2f} ppmw CO contains {carbon:.2f} ppmw C')
```

This gives 159.71 ppmw CO and 68.49 ppmw C. The difference is the mass of oxygen. The [glass comparison](../Validation/solubility.md#carbon-in-mafic-glasses) uses the same conversion at the experimental pressure of 12000 bar.

## Where to go next

- For the equations behind the redox couples, read [Equilibrium chemistry](../Explanations/equilibrium_chemistry.md).
- For the solubility laws and their references, read [Solubility laws](../Explanations/solubility.md).
- For the mass-balance system that ties the partial pressures to the elemental inventory, read [Mass balance & solver](../Explanations/mass_balance.md).
- For the PROTEUS-coupled invocation pattern, read [Coupling to PROTEUS (how-to)](../How-to/proteus_coupling.md).

[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-nicholls2024]: H. Nicholls, T. Lichtenberg, D. J. Bower, R. Pierrehumbert, *[Magma ocean evolution at arbitrary redox state](https://doi.org/10.1029/2024JE008576)*, Journal of Geophysical Research: Planets, 129, e2024JE008576, 2024. [SciX](https://scixplorer.org/abs/2024JGRE..12908576N/abstract).
[^cite-wang2018]: H. S. Wang, C. H. Lineweaver, T. R. Ireland, *[The elemental abundances (with uncertainties) of the most Earth-like planet](https://doi.org/10.1016/j.icarus.2017.08.024)*, Icarus, 299, 460-474, 2018. [SciX](https://scixplorer.org/abs/2018Icar..299..460W/abstract).
