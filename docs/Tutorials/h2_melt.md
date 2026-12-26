# Hydrogen in a hot magma ocean

This tutorial puts a hydrogen-rich planet through CALLIOPE 3 times: with no H$_2$ in the melt, with the law of cool basalt, and with the law that also covers hot melt. The [explanation](../Explanations/h2_melt.md) says where the laws come from.

By the end of it you will:

- know how much H$_2$ silicate melt holds at different temperatures;
- have switched the H$_2$ law of a solve with 1 key;
- have seen why the law changes the pressure and the oxygen fugacity of a hot planet;
- know how to find a state in which gas and melt are 1 fluid.

## Step 1: the law

`h2_ppmw` takes the H$_2$ pressure and the total pressure in bar and the temperature in K. Here the gas is pure H$_2$ at 10, 1000 and 10 000 bar.

```python
from calliope.h2_melt import h2_ppmw

for temp in (1673.0, 2500.0, 3500.0):
    row = [h2_ppmw(p, p, temp) for p in (10.0, 1.0e3, 1.0e4)]
    print(f'{temp:5.0f} K' + ''.join(f'{c:12.4g}' for c in row) + '  ppmw')
```

```text
 1673 K      0.5325       52.65       474.7  ppmw
 2500 K       4.178       389.1        2782  ppmw
 3500 K       13.86        1319   1.257e+04  ppmw
```

At 1673 K the melt holds about 0.05 ppmw per bar, as measured in basalt. At 3500 K and 10 000 bar it holds more than 1 % of its mass. Only the last number of the first row lies in the range of the data; the others are extrapolated. A direct call like this logs no warning, while a solve does (step 2).

## Step 2: 1 planet, 3 settings

The planet has a molten mantle with the mass of the Earth's mantle and 5000 ppmw of H, at 2173 K and 2 log units below the iron-wüstite buffer (IW-2). The key `solubility_H2` selects the law.

```python
from calliope.constants import volatile_species
from calliope.solve import equilibrium_atmosphere

mantle = 4.03e24  # kg
planet = {
    'M_mantle': mantle,
    'gravity': 9.81,
    'radius': 6.371e6,
    'T_magma': 2173.0,
    'Phi_global': 1.0,
    'fO2_shift_IW': -2.0,
}
planet |= {f'{s}_included': 1 for s in volatile_species}
budget = {
    'H': 5.0e-3 * mantle,  # 5000 ppmw of the mantle
    'C': 1.0e-4 * mantle,
    'N': 2.0e-6 * mantle,
    'S': 2.0e-4 * mantle,
}
start = {}
for law in ('none', 'basalt_chaudhari25', 'basalt_gilmore26'):
    out = equilibrium_atmosphere(budget, planet | {'solubility_H2': law}, print_result=False)
    start[law] = out
    print(
        f"{law:20s} P {out['P_surf']:7.0f} bar  H2 gas {out['H2_kg_atm']:.2e} kg"
        f"  H2 melt {out['H2_kg_liquid']:.2e} kg"
    )
```

```text
solubility_H2 'basalt_chaudhari25' is extrapolated at 2173.0 K and 4537 bar; it rests on 0.5-2 GPa at 1673 K
solubility_H2 'basalt_gilmore26' is extrapolated at 2173.0 K and 4017 bar; it rests on 0.5-3 GPa at 1673-1723 K and 2-10 GPa at 2500-3500 K
none                 P    4770 bar  H2 gas 1.23e+22 kg  H2 melt 0.00e+00 kg
basalt_chaudhari25   P    4537 bar  H2 gas 1.17e+22 kg  H2 melt 8.46e+20 kg
basalt_gilmore26     P    4017 bar  H2 gas 1.03e+22 kg  H2 melt 2.76e+21 kg
```

The 2 warnings say that 2173 K lies outside the measured and the simulated range. Each comes once per Python process. No data test a law at this state, so the difference between the settings shows how uncertain the result is.

## Step 3: heat the planet

A planet that heats up keeps its oxygen budget, so the next solve takes this budget from step 2 and lets CALLIOPE find the oxygen fugacity ([authoritative-oxygen mode](../Explanations/authoritative_oxygen.md)). The budget is the oxygen of gas and melt less the oxygen that [dissolved sulfur and nitrogen](../Explanations/melt_oxygen.md) set free from the silicate. The 3 settings have different budgets, because step 2 gave them the same oxygen fugacity and not the same oxygen.

```python
from calliope.solve import equilibrium_atmosphere_authoritative_O

hot = {}
for law, out in start.items():
    hot[law] = equilibrium_atmosphere_authoritative_O(
        budget | {'O': out['O_kg_total']},
        planet | {'solubility_H2': law, 'T_magma': 4000.0},
        fO2_hint=-2.0,
        print_result=False,
    )
    print(
        f"{law:20s} P {hot[law]['P_surf']:7.0f} bar  H2 {hot[law]['H2_bar']:6.0f} bar"
        f"  H2O {hot[law]['H2O_bar']:5.0f} bar  IW{hot[law]['fO2_shift_derived']:+.2f}"
    )
```

```text
none                 P    4821 bar  H2   4344 bar  H2O   453 bar  IW-2.06
basalt_chaudhari25   P    4585 bar  H2   4130 bar  H2O   431 bar  IW-2.06
basalt_gilmore26     P    1801 bar  H2   1327 bar  H2O   433 bar  IW-1.07
```

With `'basalt_gilmore26'` the hot melt holds 84 % of the H$_2$, and the pressure is 63 % lower than without H$_2$ in the melt. The water pressure changes by only 4 %. The ratio of water to H$_2$ sets the oxygen fugacity, so the gas becomes 1 log unit more oxidised while the planet heats up.

Each run keeps the oxygen of its own start: $6.10\times10^{22}$ kg without H$_2$ in the melt and $5.51\times10^{22}$ kg with `'basalt_gilmore26'`. With the oxygen of the first run, the second one ends at 1855 bar and IW-0.9, so the dissolved H$_2$ causes most of the change.

## Step 4: is there still a surface?

Above the critical temperature, H$_2$ and silicate melt mix in any proportion. The output `H2_miscible` is 1 where this holds. Below 2 GPa the melt must also hold an H$_2$ mole fraction above about 0.717, a rule added for CALLIOPE. Only `'basalt_gilmore26'` gives this output.

```python
from calliope.h2_melt import critical_temperature, h2_mole_fraction, is_miscible

print(f'{critical_temperature(2.0e4):.0f} K at 2 GPa, {critical_temperature(1.0e5):.0f} K at 10 GPa')
for pressure in (1801.0, 1.6e4, 2.0e4):  # bar of pure H2
    x = h2_mole_fraction(pressure, pressure, 4000.0)
    print(f'{pressure:.0f} bar: H2 fraction {x:.3f}, 1 fluid: {is_miscible(pressure, 4000.0, x)}')
print(hot['basalt_gilmore26']['H2_miscible'])
print('H2_miscible' in hot['basalt_chaudhari25'])
```

```text
3487 K at 2 GPa, 2642 K at 10 GPa
1801 bar: H2 fraction 0.086, 1 fluid: False
16000 bar: H2 fraction 0.731, 1 fluid: True
20000 bar: H2 fraction 0.915, 1 fluid: True
0
False
```

Under pure H$_2$ at 4000 K, gas and melt are 1 fluid at 16 000 bar (1.6 GPa) and at 2 GPa. The planet of step 3 is as hot, but its gas has only 1801 bar. Even pure H$_2$ at this pressure gives an H$_2$ fraction of 0.086 in the melt, so its flag is 0. The last `False` means that `'basalt_chaudhari25'` has no such output. Where the flag is 1, use the total mass of H and not its split between gas and melt.

## Where next

- [H$_2$ in the melt](../Explanations/h2_melt.md): the equations, the uncertainty and the limits.
- [Validation](../Validation/h2_melt.md): the checks against experiments, simulations and a second code.
- [Two-mode round-trip](two_modes.md): how the 2 solves of steps 2 and 3 fit together.
