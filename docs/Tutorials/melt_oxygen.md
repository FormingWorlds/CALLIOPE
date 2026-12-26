# A freezing magma ocean with much sulfur

This tutorial freezes a planet that is rich in sulfur and nitrogen, 3 times: without the oxygen that these 2 elements set free from the melt, with that of sulfur, and with both. The [explanation](../Explanations/melt_oxygen.md) says where this oxygen comes from.

By the end of it you will:

- know how much oxygen dissolved sulfur and nitrogen set free;
- have followed the oxygen fugacity of a planet from molten to 1 % melt;
- have seen how the setting `melt_oxygen` changes the gas;
- know how to read the marks of a melt with too much sulfur.

## Step 1: the molten planet

The planet has a molten mantle with the mass of the Earth's mantle. It is at 2800 K and 3 log units below the iron-wüstite buffer (IW-3).

```python
from calliope.constants import volatile_species
from calliope.solve import equilibrium_atmosphere

mantle = 4.03e24  # kg
planet = {f'{s}_included': 1 for s in volatile_species}
planet |= {'M_mantle': mantle, 'gravity': 9.81, 'radius': 6.371e6}
molten = planet | {'T_magma': 2800.0, 'Phi_global': 1.0, 'fO2_shift_IW': -3.0}
budget = {
    'H': 1.0e-4 * mantle,  # 100 ppmw of the mantle
    'C': 1.0e-4 * mantle,
    'N': 3.0e-4 * mantle,
    'S': 1.0e-3 * mantle,
}
start = equilibrium_atmosphere(budget, molten, print_result=False)
volatiles = start['O_kg_atm'] + start['O_kg_liquid']
print(f"O of gas, H2O, CO2 and CO   {volatiles:.3e} kg")
print(f"O from the silicate         {start['O_kg_from_silicate']:.3e} kg")
print(f"O budget                    {start['O_kg_total']:.3e} kg")
```

```text
O of gas, H2O, CO2 and CO   3.495e+21 kg
O from the silicate         2.177e+21 kg
O budget                    1.318e+21 kg
```

More than half of the oxygen in the gas and in the dissolved H$_2$O, CO$_2$ and CO came out of the silicate. The budget is what is left when the silicate has taken it back. This is the number that stays constant when the planet cools.

## Step 2: where the oxygen comes from

Each sulfur ion in the melt sets 1 oxygen atom free, each nitride ion 1.5. In mass this is the ratio of the atomic masses:

```python
by_s = 15.999 / 32.06 * start['S_kg_liquid']
by_n = 1.5 * 15.999 / 14.007 * start['N_kg_nitride']
print(
    f"{start['S_kg_liquid'] / budget['S']:.1%} of the S and "
    f"{start['N_kg_nitride'] / budget['N']:.1%} of the N are ions in the melt"
)
print(f"O set free by S {by_s:.3e} kg, by N {by_n:.3e} kg")
```

```text
100.0% of the S and 8.0% of the N are ions in the melt
O set free by S 2.011e+21 kg, by N 1.661e+20 kg
```

The sum is the oxygen from the silicate of step 1. Sulfur gives 92 % of it. On a more reduced planet with more nitrogen, the nitride gives most.

## Step 3: freeze the planet

Now the planet cools at a constant oxygen budget. `equilibrium_atmosphere_authoritative_O` finds the oxygen fugacity ([authoritative-oxygen mode](../Explanations/authoritative_oxygen.md)). The budget of each setting comes from a molten start with the same setting. The `path` holds pairs of melt fraction and temperature \[K\]. It is a simple choice for this tutorial. For a real planet, use the temperature at which the mantle has this melt fraction at the surface pressure.

```python
from calliope.solve import equilibrium_atmosphere_authoritative_O

path = ((0.5, 2250.0), (0.3, 2000.0), (0.1, 1850.0), (0.05, 1750.0), (0.01, 1650.0))
for law in ('none', 'sulfide', 'sulfide_nitride'):
    molten['melt_oxygen'] = law
    first = equilibrium_atmosphere(budget, molten, print_result=False)
    offsets, last = [], -3.0
    for melt, temp in path:
        out = equilibrium_atmosphere_authoritative_O(
            budget | {'O': first['O_kg_total']},
            planet | {'melt_oxygen': law, 'Phi_global': melt, 'T_magma': temp},
            fO2_hint=last,
            print_result=False,
        )
        last = out['fO2_shift_derived']
        offsets.append(f'{last:+6.2f}')
    print(
        f"{law:16s}{' '.join(offsets)}   "
        f"SO2 {out['SO2_bar']:8.2g} bar  H2 {out['H2_bar']:5.0f} bar"
    )
```

```text
the melt holds 0.915 wt% S at 1850 K, above the limit of 0.83 wt%: a separate sulfide would form, which the solve leaves out, so the split of S between gas and melt is uncertain (melt_overfull = 1)
none             -1.80  -0.97  +0.62  +1.98  +3.11   SO2       65 bar  H2    19 bar
sulfide          -1.81  -0.99  +0.26  +0.61  +0.73   SO2    0.045 bar  H2   141 bar
sulfide_nitride  -2.19  -1.37  -0.04  +0.35  +0.48   SO2     0.02 bar  H2   170 bar
```

The columns are the offsets from the buffer at 50, 30, 10, 5 and 1 % melt. All 3 rows rise. The melt holds 99.7 % of the water at the start and gives it back to the gas while it freezes, and a gas with more water per H$_2$ is more oxidised. Without the oxygen from the silicate (`'none'`) the planet ends at IW+3.1 with 65 bar of SO$_2$. With it, the silicate takes back most of the oxygen, and the gas stays rich in H$_2$.

## Step 4: too much sulfur for the melt

The warning in step 3 comes from the first setting, `'none'`, at 10 % melt and 1850 K. It says that the melt holds more sulfur than it can. CALLIOPE logs it once per Python process, so read the outputs of the later states. The last state of the loop, `'sulfide_nitride'` at 1 % melt, has these numbers:

```python
print(f"S {out['S_ppmw_melt']:.0f} ppmw, limit {out['S_ppmw_limit']:.0f} ppmw")
print(f"N {out['N_ppmw_melt']:.0f} ppmw, limit {out['N_ppmw_limit']:.0f} ppmw")
print(f"melt_overfull {out['melt_overfull']}")
```

```text
S 28211 ppmw, limit 3374 ppmw
N 9 ppmw, limit 95000 ppmw
melt_overfull 1
```

The sulfur is above its limit, the nitrogen is not. In a real planet the extra sulfur would form a separate sulfide. The oxygen count stays right, because such a sulfide sets the same 1 O per S free. The split of the sulfur between gas and mantle is uncertain. [How to run a planet with much sulfur or nitrogen](../How-to/melt_oxygen.md) says what to do with such a result.

## Where next

- [Oxygen from dissolved sulfur and nitrogen](../Explanations/melt_oxygen.md): the reactions, the evidence and the limits.
- [Validation](../Validation/melt_oxygen.md): the checks against experiments and a separate count of the atoms.
- [Two-mode round-trip](two_modes.md): how the 2 solves of steps 1 and 3 fit together.
