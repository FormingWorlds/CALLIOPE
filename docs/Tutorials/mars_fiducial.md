# Mars-like atmosphere

CALLIOPE is not Earth-specific. Anything in the planet parameter dictionary (`M_mantle`, `gravity`, `radius`) is a parameter the user can change, and the solubility laws are calibrated on terrestrial and synthetic melts (peridotite for the default H$_2$O law) and are extrapolated to other rocky bodies. This tutorial swaps in Mars-like planetary parameters and a mass-scaled inventory, runs the same chemistry, and reads off how the atmosphere differs.

By the end of it you will:

- have run CALLIOPE on a non-Earth planet;
- have a side-by-side comparison of Earth-BSE and Mars-scaled atmospheres at the same redox and temperature;
- know which gases follow the weight of the atmosphere (CO, CO$_2$, N$_2$) and which follow the water content of the melt (H$_2$O, H$_2$).

You should already have completed [First run](firstrun.md). The other tutorials are not strictly required but make the figure easier to interpret.

!!! note "On the choice of 'Mars-scaled' inventory"
    The Mars BSE H/C/N/S inventory is much less well-constrained than Earth's. To keep this tutorial reproducible without committing to a specific Mars-petrology estimate, we scale the Krijt et al. (2023)[^cite-krijt2023] Earth BSE inventory uniformly by Mars's mass-ratio to Earth ($0.107$). The result is a "Mars-mass terrestrial body with Earth-like volatile fractions". The contrast you read off the figure is therefore primarily driven by Mars's smaller gravity and mantle mass, not by a fundamentally different chemistry. For real Mars BSE work, swap in a literature Mars-mantle composition (e.g. the classical Wänke & Dreibus (1988)[^cite-waenkedreibus1988] reduced-chondrite estimate) using the same workflow.

## Step 1: define both planets

```python
import warnings

import numpy as np

from calliope.constants import volatile_species
from calliope.solve import equilibrium_atmosphere

earth = {
    'name': 'Earth',
    'planet': {'M_mantle': 4.03e24, 'gravity': 9.81, 'radius': 6.371e6},
    'hcns':   {'H': 5.6e20, 'C': 3.1e21, 'N': 3.7e19, 'S': 1.0e21},
}

mass_ratio = 0.107  # Mars / Earth
mars = {
    'name': 'Mars-scaled',
    'planet': {'M_mantle': 5.03e23, 'gravity': 3.71, 'radius': 3.39e6},
    'hcns':   {k: v * mass_ratio for k, v in earth['hcns'].items()},
}

T_magma = 2500.0
diw     = 0.5
phi     = 1.0
```

## Step 2: solve each planet's atmosphere

```python
def solve_atmosphere(cfg):
    ddict = {**cfg['planet'], 'T_magma': T_magma, 'Phi_global': phi,
             'fO2_shift_IW': diw}
    for sp in volatile_species:
        ddict[f'{sp}_included']    = 1
        ddict[f'{sp}_initial_bar'] = 0.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return equilibrium_atmosphere(cfg['hcns'], ddict, print_result=False)

earth_out = solve_atmosphere(earth)
mars_out  = solve_atmosphere(mars)

print(f'Earth: P_surf = {earth_out["P_surf"]:6.1f} bar, M_atm = {earth_out["M_atm"]:.2e} kg')
print(f'Mars : P_surf = {mars_out["P_surf"]:6.1f} bar, M_atm = {mars_out["M_atm"]:.2e} kg')
```

You should see (default Hirschmann (2021)[^cite-hirschmann2021] IW buffer):

```
Earth: P_surf = 1374.8 bar, M_atm = 7.15e+21 kg
Mars : P_surf =  221.8 bar, M_atm = 8.63e+20 kg
```

With `'fO2_model': 'fischer'` added to `ddict` you get $1333.0$ and $212.6$ bar instead, because at $T = 2500$ K the Fischer buffer is $0.49$ dex more reducing.

Two things are worth noticing:

- The Mars atmosphere has about $1/8$ the mass of Earth's, close to the $0.107$ inventory scaling. The chemistry is roughly mass-linear at this regime.
- The Mars surface pressure is $\sim 1/6$ of Earth's, not $1/8$, because $P_\mathrm{surf} = g M_\mathrm{atm} / (4\pi R^2)$. The mass ratio ($0.12$) and the gravity ratio ($0.38$; $3.71$ m s$^{-2}$ against $9.81$ m s$^{-2}$) both lower the pressure, and the smaller surface area (ratio $0.28$) raises it by a factor of $3.5$.

## Step 3: plot the comparison

```python
import matplotlib.pyplot as plt

from calliope.constants import dict_colors

species = ['H2O', 'CO2', 'H2', 'CO', 'CH4',
           'N2', 'NH3', 'S2', 'SO2', 'H2S']

# Sort by Earth pressure descending; Mars uses the same order so the
# comparison is bar-by-bar.
order = sorted(species, key=lambda sp: -earth_out[f'{sp}_bar'])
earth_p = np.array([earth_out[f'{sp}_bar'] for sp in order])
mars_p  = np.array([mars_out[f'{sp}_bar']  for sp in order])

fig, ax = plt.subplots(figsize=(8.0, 5.4))
y = np.arange(len(order)) * 1.8
h = 0.7
ax.barh(y - h / 2, earth_p, height=h,
        color=[dict_colors[sp] for sp in order],
        edgecolor='black', linewidth=0.5, label='Earth-BSE')
ax.barh(y + h / 2, mars_p, height=h,
        color=[dict_colors[sp] for sp in order], alpha=0.45,
        edgecolor='black', linewidth=0.5, hatch='///',
        label='Mars-scaled (0.107 x Earth inventory)')
ax.set_xscale('log')
ax.set_yticks(y)
ax.set_yticklabels(order)
ax.invert_yaxis()
ax.set_xlabel('Surface partial pressure (bar)')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False)
fig.tight_layout()
fig.savefig('mars_vs_earth.pdf')
```

## The goal of this tutorial

![Earth vs Mars-scaled comparison](../assets/figures/tutorials/mars_fiducial.png)

*Surface partial pressures at $T_\mathrm{magma} = 2500$ K, $\Delta\mathrm{IW} = +0.5$, $\Phi = 1$ on two bodies. Solid bars: Earth-BSE Krijt et al. (2023) inventory on Earth planetary parameters. Hatched bars: same inventory scaled by Mars / Earth mass ratio (0.107) on Mars planetary parameters. Species ordered top-to-bottom by Earth partial pressure. Summary box top-right reports the three aggregate diagnostics for both bodies.*

At the same redox and temperature, the species do not all scale by the same factor. The figure shows 2 groups:

- **CO, CO$_2$ and N$_2$ stay mostly in the atmosphere.** The melt holds 14 % of the C and 4 % of the N on the Earth-scale body, and less on the smaller one. Their pressures follow the weight of the atmosphere on each unit of surface area, so the smaller mass and the lower gravity both reduce them. On the Mars-scaled body they are 0.159 (CO and CO$_2$) and 0.146 (N$_2$) times those on Earth.
- **H is almost all in the melt**, more than 98 % on both bodies. The water content of the melt sets the pressure of H$_2$O, and this content is similar: 1240 ppmw on Earth and 1050 ppmw on the Mars-scaled body. It is lower there because the inventory is scaled by 0.107 and the mantle mass by 0.125. The pressures of H$_2$O and of H$_2$ are 0.717 times those on Earth. Both have the same factor because the redox state fixes their ratio.

CO dominates on both bodies, but the order changes below CO$_2$: N$_2$ is the third gas on Earth and lies below H$_2$O and H$_2$ on the Mars-scaled body. So a smaller planet with the same ratios of H, C, N and S has another mixture in its gas, through the share of each element that the melt holds. A different composition, for example another ratio of C to H or a depleted N or S budget, shifts the species further.

The mantle redox state changes more. Wadhwa (2001)[^cite-wadhwa2001] finds $\Delta\mathrm{IW} \approx -1$ to $+2$ for the parent melts of shergottites, and a mantle source near IW: the melts became more oxidised in contact with the crust. This tutorial uses $+0.5$, the value of Sossi et al. (2020)[^cite-sossi2020] for the Earth's magma ocean; the Earth's upper mantle today lies near $+3.5$. On the Mars-scaled body, a step from $+0.5$ to $-1$ raises H$_2$ from 1.2 to 6.6 bar and lowers CO$_2$ from 54 to 11 bar. H$_2$O stays between 2.4 and 2.5 bar, because its content in the melt hardly changes. The [Speciation phase diagram](phase_diagram.md) tutorial shows where the dominant species flips from CO$_2$ to CO.

## Where to go next

- Swap in a literature Mars BSE inventory (Wänke & Dreibus (1988)[^cite-waenkedreibus1988]) in the `mars['hcns']` dict and re-run; compare the per-species shift to the uniform-scaling result.
- Reduce the redox to $\Delta\mathrm{IW} = -3$ to look at a Mercury-like reducing endmember on the same Mars-mass body: CO stays the main gas, and H$_2$ becomes the second one.
- Read [Equilibrium chemistry](../Explanations/equilibrium_chemistry.md) for the reactions that hold across all of these scenarios.

## Reproducing the figure

Generated by [`scripts/tutorials/fig_mars_fiducial.py`](https://github.com/FormingWorlds/CALLIOPE/blob/main/scripts/tutorials/fig_mars_fiducial.py). Re-run with `python -m scripts.tutorials.fig_mars_fiducial` from the repository root.

[^cite-krijt2023]: S. Krijt, M. Kama, M. McClure, J. Teske, E. A. Bergin, O. Shorttle, K. J. Walsh, S. N. Raymond, *Chemical habitability: supply and retention of life's essential elements during planet formation*, in Protostars and Planets VII, S. Inutsuka, Y. Aikawa, T. Muto, K. Tomida, M. Tamura, eds., Astronomical Society of the Pacific Conference Series, 534, 1031, 2023. [SciX](https://scixplorer.org/abs/2023ASPC..534.1031K/abstract).
[^cite-waenkedreibus1988]: H. Wänke, G. Dreibus, *[Chemical composition and accretion history of terrestrial planets](https://doi.org/10.1098/rsta.1988.0067)*, Philosophical Transactions of the Royal Society A, 325, 545, 1988. [SciX](https://scixplorer.org/abs/1988RSPTA.325..545W/abstract).
[^cite-wadhwa2001]: M. Wadhwa, *[Redox state of Mars' upper mantle and crust from Eu anomalies in shergottite pyroxenes](https://doi.org/10.1126/science.1057594)*, Science, 291, 1527-1530, 2001. [SciX](https://scixplorer.org/abs/2001Sci...291.1527W/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-sossi2020]: P. A. Sossi, A. D. Burnham, J. Badro, A. Lanzirotti, M. Newville, H. St. C. O'Neill, *[Redox state of Earth's magma ocean and its Venus-like early atmosphere](https://doi.org/10.1126/sciadv.abd1387)*, Science Advances, 6, eabd1387, 2020. [SciX](https://scixplorer.org/abs/2020SciA....6.1387S/abstract).
