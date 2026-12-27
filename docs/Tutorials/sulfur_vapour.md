# Sulfur vapour while a planet cools

Sulfur vapour holds molecules of 2 to 8 atoms, and the mix changes with temperature. The mix sets the mean molar mass of a sulfur-rich atmosphere, and with it how thick the atmosphere is. This tutorial cools a sulfur-rich planet with the size of the Earth from 2200 to 1400 K, once with S$_2$ alone and once with S$_2$ to S$_8$. [Sulfur vapour](../Explanations/equilibrium_chemistry.md#sulfur-vapour) explains the equations.

The constants of sulfur vapour are fits to data between 473 and 1273 K, and the gas is ideal. Most temperatures here are higher and the pressures reach 3900 bar, so the numbers show the trend and not a measured gas.

By the end of it you will:

- know how temperature decides which molecules sulfur vapour holds;
- have switched on the setting `sulfur_vapour`;
- have seen why the surface pressure stays the same while the molar mass doubles;
- know what the setting changes in the oxygen balance.

## Step 1: the split at 1 bar of S$_2$

`allotrope_pressures` takes the pressure of S$_2$ in bar and the temperature in K. The 7 numbers of a line are the percentages of the sulfur atoms that are in S$_2$, S$_3$, up to S$_8$.

```python
from calliope.sulfur import allotrope_pressures

for temp in (2000.0, 1500.0, 1000.0):
    gas = {'S2': 1.0} | allotrope_pressures(1.0, temp)
    atoms = sum(int(s[1]) * p for s, p in gas.items())
    share = {s: 100 * int(s[1]) * p / atoms for s, p in gas.items()}
    print(f'{temp:.0f} K' + ''.join(f'{share[s]:8.2f}' for s in gas) + '  %')
```

```text
2000 K   99.19    0.80    0.01    0.00    0.00    0.00    0.00  %
1500 K   97.71    2.18    0.11    0.00    0.00    0.00    0.00  %
1000 K   68.50   12.66    5.72    1.94    5.70    4.23    1.25  %
```

At 2000 K almost all sulfur is S$_2$. At 1000 K the larger molecules hold nearly a third of it.

## Step 2: cool the planet

The planet has $2 \times 10^{22}$ kg of sulfur, 0.5 % of the mass of its mantle, and little hydrogen, carbon and nitrogen. Its mantle is solid, so all of this is in the gas. The key `sulfur_vapour` switches the larger molecules on. The key `fO2_shift_IW` sets the oxygen fugacity of the gas, in log$_{10}$ units above the iron-wüstite buffer (IW), the fugacity at which iron and its oxide FeO coexist. In the output, `False` and `True` are the values of `sulfur_vapour`.

```python
from calliope.constants import sulfur_allotropes, volatile_species
from calliope.solve import equilibrium_atmosphere

planet = {
    'M_mantle': 4.03e24,  # kg
    'gravity': 9.81,
    'radius': 6.371e6,
    'Phi_global': 0.0,  # no melt is left
    'fO2_shift_IW': 0.0,
}
planet |= {f'{s}_included': 1 for s in volatile_species}
budget = {'H': 1e20, 'C': 1e20, 'N': 1e19, 'S': 2e22}  # kg
for temp in (2200.0, 1700.0, 1400.0):
    for vapour in (False, True):
        state = planet | {'T_magma': temp, 'sulfur_vapour': vapour}
        out = equilibrium_atmosphere(budget, state, print_result=False)
        large = sum(out[f'{s}_bar'] for s in sulfur_allotropes) if vapour else 0.0
        print(
            f"{temp:.0f} K {vapour!s:5}  S2 {out['S2_bar']:6.0f} bar  S3-S8 {large:5.0f} bar  "
            f"H2S {out['H2S_bar']:4.0f} bar  total {out['P_surf']:5.0f} bar  "
            f"{1e3 * out['atm_kg_per_mol']:5.1f} g/mol"
        )
```

```text
2200 K False  S2   3263 bar  S3-S8     0 bar  H2S  509 bar  total  3926 bar   58.7 g/mol
2200 K True   S2   2417 bar  S3-S8   755 bar  H2S  572 bar  total  3926 bar   66.9 g/mol
1700 K False  S2   3258 bar  S3-S8     0 bar  H2S  550 bar  total  3919 bar   58.9 g/mol
1700 K True   S2   1439 bar  S3-S8  1482 bar  H2S  823 bar  total  3920 bar   89.1 g/mol
1400 K False  S2   3257 bar  S3-S8     0 bar  H2S  560 bar  total  3918 bar   59.0 g/mol
1400 K True   S2    498 bar  S3-S8  2040 bar  H2S 1160 bar  total  3919 bar  123.2 g/mol
```

Four things to see:

- The larger molecules take over as the planet cools: from 755 bar at 2200 K to 2040 bar at 1400 K, while S$_2$ falls to 498 bar.
- The total pressure changes by 1 bar at most with the setting, because this planet has no melt and the pressure is the weight of the gas above each square metre. The small difference is oxygen, because this solve fixes the oxygen fugacity and not the mass of oxygen: with the setting, H$_2$S holds less of the hydrogen and H$_2$O holds more, and each H$_2$O brings 1 oxygen atom. A more oxidised planet, whose sulfur is largely SO$_2$, can lose a large part of its pressure.
- The pressure of H$_2$S rises, although the pressure of S$_2$ falls and the mass of H$_2$S changes little. Step 3 gives the reason.
- The mean molar mass at 1400 K doubles, from 59.0 to 123.2 g/mol. A gas with a higher molar mass has a smaller scale height, so the atmosphere is thinner.

## Step 3: the oxygen balance

A planet that conserves its oxygen has a fixed O budget, and the oxygen fugacity follows from it ([two-mode round-trip](two_modes.md)). This step takes the O budget of the planet with S$_2$ to S$_8$ at 1700 K and solves for the oxygen fugacity with both settings.

```python
from calliope.solve import equilibrium_atmosphere_authoritative_O

state = planet | {'T_magma': 1700.0}
start = equilibrium_atmosphere(budget, state | {'sulfur_vapour': True}, print_result=False)
budget_o = budget | {'O': start['O_kg_total']}
for vapour in (True, False):
    out = equilibrium_atmosphere_authoritative_O(
        budget_o, state | {'sulfur_vapour': vapour}, print_result=False, random_seed=1
    )
    print(
        f"{vapour!s:5}  IW{out['fO2_shift_derived']:+.3f}  H2S {out['H2S_bar']:.0f} bar  "
        f"{out['H2S_kg_atm']:.3g} kg  {1e3 * out['atm_kg_per_mol']:.1f} g/mol"
    )
```

```text
True   IW+0.000  H2S 823 bar  1.64e+21 kg  89.1 g/mol
False  IW+0.085  H2S 549 bar  1.65e+21 kg  58.9 g/mol
```

The first line returns the IW+0 of step 2. Without S$_3$ to S$_8$, the same O budget gives an oxygen fugacity that is 0.085 log units higher. The H$_2$S pressure is then 549 bar in place of 823 bar, but the planet does not hold less H$_2$S: its mass changes by about 1 %. The pressure differs because the mean molar mass differs, 58.9 against 89.1 g/mol. In a gas with a lower mean molar mass, the same mass of H$_2$S has a lower partial pressure.

## Where next

- [Sulfur vapour](../Explanations/equilibrium_chemistry.md#sulfur-vapour): the equations, their source and their limits.
- [Validation](../Validation/chemistry.md#atoms-per-molecule-of-sulfur-vapour): the comparison with measured vapour densities.
- [Configuration](../How-to/configuration.md#optional-sulfur-vapour): the key and its output fields.
