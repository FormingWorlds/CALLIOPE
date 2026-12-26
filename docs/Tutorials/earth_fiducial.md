# Reproducing the Earth fiducial

The [Backend comparison](../Explanations/cross_backend_comparison.md) explanation page builds its Figures 3 to 5 on one shared Earth scenario: Krijt et al. (2023)[^cite-krijt2023] BSE H/C/N/S, $T_\mathrm{magma} = 2000$ K (Figure 3 varies it from 1800 to 3000 K), $\Phi = 1$, and a volatile O reference of $1.241 \times 10^{22}$ kg that puts CALLIOPE close to the Sossi et al. (2020)[^cite-sossi2020] $\Delta\mathrm{IW} = +3.5$ Earth upper-mantle anchor with the O'Neill & Eggins (2002)[^cite-oneilleggins2002] IW buffer. This tutorial walks you through reproducing those numbers from scratch so you can verify the docs are still consistent with the current solver, and so you have the workflow on hand when you want to anchor your own runs to a literature value.

By the end of it you will:

- have derived the volatile-O budget of this scenario, $1.237 \times 10^{22}$ kg, from the Krijt H/C/N/S budget, and compared it with the $1.241 \times 10^{22}$ kg of the comparison page;
- have verified that the authoritative-O entry point recovers $\Delta\mathrm{IW} = +3.5$ from the derived $1.237 \times 10^{22}$ kg to within solver tolerance;
- know why the buffered call needs no `p_guess`, although its inventory is rich in carbon.

You should already have completed [Two-mode round-trip](two_modes.md), which introduces both entry points.

## Step 1: pin the Krijt et al. (2023) H/C/N/S budget

```python
import warnings

from calliope.constants import volatile_species
from calliope.solve import (
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
)

planet  = {'M_mantle': 4.03e24, 'gravity': 9.81, 'radius': 6.371e6}
T_magma = 2000.0
diw_anchor = 3.5   # Sossi et al. 2020 Earth upper-mantle estimate

# Krijt et al. 2023 PPVII Tables 1 and 2 BSE row (kg).
earth_hcns = {'H': 5.6e20, 'C': 3.1e21, 'N': 3.7e19, 'S': 1.0e21}
```

## Step 2: derive the volatile-O reference via buffered mode

At high $\Delta\mathrm{IW}$, this carbon-rich inventory gives an atmosphere of CO$_2$ at $P_\mathrm{surf} \approx 1693$ bar with only $p_\mathrm{H_2O} \approx 3.5$ bar. A solve in bar and kg from a random start can miss the small H$_2$O pressure. CALLIOPE [starts in $\ln p$](../Explanations/mass_balance.md#start-in-ln-p) instead, where each element has the same weight. The call therefore needs no `p_guess`:

```python
# The O budget of the backend-comparison page comes from the O'Neill 2002 buffer,
# so pin it here. The library default is Hirschmann 2021 (see note below).
ddict = {**planet, 'T_magma': T_magma, 'Phi_global': 1.0,
         'fO2_shift_IW': diw_anchor, 'fO2_model': 'oneill',
         'melt_oxygen': 'none'}  # the O of gas and melt, as atmodeller counts it
for sp in volatile_species:
    ddict[f'{sp}_included']    = 1
    ddict[f'{sp}_initial_bar'] = 0.0

with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    buf = equilibrium_atmosphere(earth_hcns, ddict, print_result=False)

print(f'derived O_kg_total = {buf["O_kg_total"]:.3e} kg')
print(f'P_surf            = {buf["P_surf"]:.0f} bar')
print(f'H2O               = {buf["H2O_bar"]:.2f} bar')
print(f'CO2               = {buf["CO2_bar"]:.0f} bar')
```

Expected output:

```
derived O_kg_total = 1.237e+22 kg
P_surf            = 1693 bar
H2O               = 3.50 bar
CO2               = 1484 bar
```

This is the Earth volatile-O budget at IW+3.5 under the O'Neill & Eggins (2002) buffer. The backend-comparison page uses $1.241 \times 10^{22}$ kg, 0.3 % more, because its stored atmodeller results belong to that budget. Without the line `'melt_oxygen': 'none'` the budget is $1.192 \times 10^{22}$ kg: it then leaves out the O that [dissolved sulfur and nitrogen](../Explanations/melt_oxygen.md) set free from the silicate. The gas is the same with both settings, because $\Delta\mathrm{IW}$ is fixed.

!!! note "Running with the default buffer"
    The library default IW buffer is Hirschmann (2021)[^cite-hirschmann2021]; dropping `'fO2_model': 'oneill'` from `ddict` does not reproduce the backend-comparison numbers. At $T = 2000$ K Hirschmann sits $0.35$ dex above O'Neill, so the same $\Delta\mathrm{IW} = +3.5$ is more oxidising and Step 2 prints `O_kg_total = 1.265e+22 kg`, `P_surf = 1763 bar`, `H2O = 3.50 bar`, `CO2 = 1566 bar`. Step 3 still closes the round trip, because the buffered and authoritative-O calls share the same `ddict` and therefore the same buffer. Never mix buffers between the two steps: the derived O budget is only meaningful on the buffer that produced it. See [Oxygen fugacity](../Explanations/oxygen_fugacity.md) for how the three buffers compare.

!!! note "Why a CO$_2$-dominated atmosphere here, not steam?"
    The cause is melt solubility, not bulk inventory. Earth's BSE inventory contains $\sim 5.6 \times 10^{23}$ mol H and $\sim 2.6 \times 10^{23}$ mol C, so hydrogen atoms outnumber carbon atoms by a factor of two. But at $\Phi = 1$ most of the H stays *dissolved* in the silicate melt because H$_2$O is roughly two orders of magnitude more soluble in basalt than CO$_2$ is; most of the C outgases. The atmosphere therefore looks CO$_2$-dominated even though the bulk volatile budget is H-rich. See [Speciation phase diagram](phase_diagram.md) for the same regime mapped across $(T, \Delta\mathrm{IW})$.

## Step 3: round-trip through authoritative-O

Feed the derived O budget into the authoritative-O entry point and verify that it recovers the input $\Delta\mathrm{IW}$ within solver tolerance:

```python
target = dict(earth_hcns); target['O'] = buf['O_kg_total']
p_guess = {s: float(buf[f'{s}_bar']) for s in ('H2O', 'CO2', 'N2', 'S2')}

with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    auth = equilibrium_atmosphere_authoritative_O(
        target, ddict, p_guess=p_guess, fO2_hint=diw_anchor,
        print_result=False,
    )

residual = auth['fO2_shift_derived'] - diw_anchor
print(f'recovered Delta-IW = {auth["fO2_shift_derived"]:+.4f}')
print(f'residual           = {residual:+.2e} dex')
```

Expected output: `residual` $\lesssim 10^{-9}$ dex, i.e. essentially zero (the exact value depends on solver tolerance and starting point). The full provenance chain (Krijt H/C/N/S $\to$ buffered mode $\to$ derived O $\to$ authoritative-O $\to$ $\Delta\mathrm{IW}$) closes at the Sossi et al. (2020) anchor.

## The goal of this tutorial

![Earth fiducial closure](../assets/figures/tutorials/earth_fiducial.png)

*Earth fiducial reproduced from scratch. The cream band represents the Frost & McCammon (2008)[^cite-frostmccammon2008] empirical Earth-mantle range, $\Delta\mathrm{IW} \in [+1, +5]$ (a conversion of their stated FMQ $\pm 2$ dex upper-mantle window onto the IW reference). The dotted vertical is the Sossi et al. (2020)[^cite-sossi2020] upper-mantle anchor, $\Delta\mathrm{IW} = +3.50$. The solid line is the CALLIOPE recovered value after the buffered $\to$ authoritative-O round-trip. The summary box reports the derived O budget, the closure residual (about $-9 \times 10^{-12}$ dex), and the converged surface pressure. The reproduced CALLIOPE line sits exactly on the Sossi anchor, as it should: the entire workflow is constructed to land on this value.*

If your reproduced figure does not show the CALLIOPE line on the Sossi anchor, compare `P_surf` and the $p_\mathrm{H_2O}$ of Step 2 with the values above, and check that both steps use the same `fO2_model`.

## Where to go next

- For the full atmosphere-side details (every partial pressure at this fiducial), open the [First-run reference figure](firstrun.md#compare-your-output-against-the-reference) and substitute these inputs.
- For how this fiducial sits inside the cross-backend story (CALLIOPE vs atmodeller at the same inputs), read the [Backend comparison](../Explanations/cross_backend_comparison.md) explanation page.
- For the planetary case study that contrasts Earth-BSE with a very different inventory, read the next tutorial: [Mars-like atmosphere](mars_fiducial.md).

## Reproducing the figure

Generated by [`scripts/tutorials/fig_earth_fiducial.py`](https://github.com/FormingWorlds/CALLIOPE/blob/main/scripts/tutorials/fig_earth_fiducial.py). Re-run with `python -m scripts.tutorials.fig_earth_fiducial` from the repository root.

[^cite-frostmccammon2008]: D. J. Frost, C. A. McCammon, *[The redox state of Earth's mantle](https://doi.org/10.1146/annurev.earth.36.031207.124322)*, Annual Review of Earth and Planetary Sciences, 36, 389-420, 2008. [SciX](https://scixplorer.org/abs/2008AREPS..36..389F/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-krijt2023]: S. Krijt, M. Kama, M. McClure, J. Teske, E. A. Bergin, O. Shorttle, K. J. Walsh, S. N. Raymond, *Chemical habitability: supply and retention of life's essential elements during planet formation*, in Protostars and Planets VII, S. Inutsuka, Y. Aikawa, T. Muto, K. Tomida, M. Tamura, eds., Astronomical Society of the Pacific Conference Series, 534, 1031, 2023. [SciX](https://scixplorer.org/abs/2023ASPC..534.1031K/abstract).
[^cite-sossi2020]: P. A. Sossi, A. D. Burnham, J. Badro, A. Lanzirotti, M. Newville, H. St. C. O'Neill, *[Redox state of Earth's magma ocean and its Venus-like early atmosphere](https://doi.org/10.1126/sciadv.abd1387)*, Science Advances, 6, eabd1387, 2020. [SciX](https://scixplorer.org/abs/2020SciA....6.1387S/abstract).
