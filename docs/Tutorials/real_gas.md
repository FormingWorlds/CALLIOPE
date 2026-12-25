# A thick atmosphere as a real gas

This tutorial solves 1 water-rich planet twice, with an ideal gas and with a real gas, and then lets it cool. The [explanation](../Explanations/real_gas.md) says where the numbers come from.

By the end of it you will:

- know how far the fugacity of a gas can lie from its pressure;
- have switched the gas model of a solve with 1 key;
- have seen why the real gas holds more H$_2$ and less H$_2$O;
- know how to find a state whose fugacities are extrapolated;
- have seen how much more carbon a melt holds with other solubility laws.

## Step 1: fugacity coefficients

The fugacity coefficient $\varphi$ is the fugacity of a gas over its pressure. It is 1 for an ideal gas. `fugacity_coefficients` takes the temperature in K and the total pressure in bar.

```python
from calliope.real_gas import fugacity_coefficients

gases = ('H2', 'H2O', 'CO2', 'SO2')
print('   bar' + ''.join(f'{gas:>9s}' for gas in gases))
for pressure in (1.0, 1.0e3, 1.0e4, 5.0e4):
    phi = fugacity_coefficients(2000.0, pressure)
    print(f'{pressure:6.0f}' + ''.join(f'{phi[gas]:9.3g}' for gas in gases))
```

```text
   bar       H2      H2O      CO2      SO2
     1        1        1        1        1
  1000     1.08     1.04     1.19     1.22
 10000        2     1.82     6.56     10.1
 50000     20.2     41.5  4.6e+03  3.5e+04
```

Up to 1000 bar the gases differ from an ideal gas by about 20 % at most. At 50 000 bar the fugacity of SO$_2$ is 35 000 times its pressure, while that of the small molecule H$_2$ is 20 times its pressure.

## Step 2: 1 planet, 2 gas models

The planet has a molten mantle with the mass of the Earth's mantle at 3000 K. It holds 2 % of H and 0.2 % of C and is 2 log units above the iron-wüstite buffer (IW+2). The key `gas_model` selects the gas.

```python
from calliope.constants import volatile_species
from calliope.solve import equilibrium_atmosphere

mantle = 4.03e24  # kg
planet = {
    'M_mantle': mantle,
    'gravity': 9.81,
    'radius': 6.371e6,
    'T_magma': 3000.0,
    'Phi_global': 1.0,
    'fO2_shift_IW': 2.0,
    'solubility_H2': 'basalt_gilmore26',
}
planet |= {f'{s}_included': 1 for s in volatile_species}
budget = {
    'H': 2.0e-2 * mantle,  # 2 % of the mantle
    'C': 2.0e-3 * mantle,
    'N': 2.0e-6 * mantle,
    'S': 2.0e-4 * mantle,
}
hot = {}
for model in ('ideal', 'real'):
    out = equilibrium_atmosphere(budget, planet | {'gas_model': model}, print_result=False)
    hot[model] = out
    print(
        f"{model:5s} P {out['P_surf']:6.0f} bar  H2O {out['H2O_bar']:6.0f}  H2 {out['H2_bar']:5.0f}"
        f"  CO2 {out['CO2_bar']:5.0f}  CO {out['CO_bar']:4.0f}  CH4 {out['CH4_bar']:4.1f}"
    )
```

```text
ideal P  47079 bar  H2O  41347  H2  3565  CO2  1293  CO  829  CH4  0.8
real  P  43691 bar  H2O  35767  H2  5847  CO2   984  CO  989  CH4 61.3
```

The key `solubility_H2` lets the melt dissolve H$_2$, as in the [tutorial on hydrogen](h2_melt.md), and its solves can log warnings of their own.

The real gas has a pressure that is 7 % lower. The partial pressure of H$_2$ is 1.6 times as high, that of H$_2$O 13 % lower, and there is CH$_4$, which the ideal gas hardly forms. In mass, the gas holds 1.7 times as much H$_2$ and 8 % less H$_2$O.

The first solve with `'real'` also logs this line, 1 time per Python process:

```text
gas_model 'real' at 3000 K and 4.37e+04 bar: the solubility laws take partial pressures, and those of H2O, S2 and the noble gases have no volume term; above about 1 kbar the dissolved masses and the total pressure are uncertain
```

This is the [largest known error](../Explanations/real_gas.md#solubility-laws) of a real gas over a melt. Read the numbers of this tutorial with it in mind.

## Step 3: why there is more H$_2$

With `'real'` the result also has the fugacity of each gas.

```python
real = hot['real']
for gas in ('H2O', 'H2', 'CO2', 'CO', 'CH4'):
    f, p = real[f'{gas}_fugacity_bar'], real[f'{gas}_bar']
    print(f'{gas:4s} f {f:9.0f} bar  p {p:6.0f} bar  phi {f / p:6.2f}')
print(f"H2/H2O: pressures {real['H2_bar'] / real['H2O_bar']:.4f}, "
      f"fugacities {real['H2_fugacity_bar'] / real['H2O_fugacity_bar']:.4f}, "
      f"ideal gas {hot['ideal']['H2_bar'] / hot['ideal']['H2O_bar']:.4f}")
```

```text
H2O  f    358802 bar  p  35767 bar  phi  10.03
H2   f     30935 bar  p   5847 bar  phi   5.29
CO2  f    184040 bar  p    984 bar  phi 187.08
CO   f    117954 bar  p    989 bar  phi 119.27
CH4  f      8110 bar  p     61 bar  phi 132.31
H2/H2O: pressures 0.1635, fugacities 0.0862, ideal gas 0.0862
```

The reaction of H$_2$O to H$_2$ and O$_2$ fixes the ratio of the 2 **fugacities**. It is 0.0862 in both solves, because temperature and oxygen fugacity are the same. H$_2$O is squeezed harder than H$_2$, so its $\varphi$ is larger, and the ratio of the **pressures** must rise to 0.1635. CO$_2$, CO and CH$_4$ have a $\varphi$ above 100. For example, 984 bar of CO$_2$ push like 184 000 bar of an ideal gas.

## Step 4: cool the planet

A planet that cools keeps its mass of oxygen. The next solve takes this mass from step 2 and finds the oxygen fugacity ([authoritative-oxygen mode](../Explanations/authoritative_oxygen.md)). It starts from the pressures of step 2: with both models a guess is a set of partial pressures. Give those of all gases.

```python
from calliope.solve import equilibrium_atmosphere_authoritative_O

for model, start in hot.items():
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']},
        planet | {'gas_model': model, 'T_magma': 2000.0},
        p_guess={s: start[f'{s}_bar'] for s in volatile_species},
        fO2_hint=2.0,
        print_result=False,
    )
    print(f"{model:5s} P {out['P_surf']:6.0f} bar  IW{out['fO2_shift_derived']:+.2f}  P_mark {out.get('P_mark')}")
```

```text
ideal P  49229 bar  IW+1.48  P_mark None
real  P  45803 bar  IW+1.75  P_mark 0
```

The real gas ends 0.3 log units more oxidised. Each run keeps the oxygen mass of its own start from step 2. `P_mark` is 0, so the pressure is below 50 000 bar, the end of the experiments. The ideal gas has no such output.

## Step 5: more gas, and the marks

The next planets have 1, 2 and 5 times all 4 budgets. The label shows their share of H.

```python
for factor in (1.0, 2.0, 5.0):
    more = {element: factor * mass for element, mass in budget.items()}
    out = equilibrium_atmosphere(more, planet | {'gas_model': 'real'}, print_result=False)
    print(f"H {factor * 2:4.0f} %  P {out['P_surf']:7.0f} bar  P_mark {out['P_mark']}")
```

```text
H    2 %  P   43691 bar  P_mark 0
H    4 %  P   86766 bar  P_mark 1
H   10 %  P  150307 bar  P_mark 1
```

Above 50 000 bar `P_mark` is 1 and CALLIOPE logs a line, 1 time per Python process:

```text
gas_model 'real' at 3000 K and 8.68e+04 bar: above 5e+04 bar the fugacity coefficients are extrapolated
```

No experiment on a gas reaches these pressures. The fugacities are then an estimate from the same equation. Above 400 000 bar the mark is 2, and above 1 000 000 bar a solve stops with an error.

## Step 6: how much CO$_2$ the melt holds

The default law of dissolved CO$_2$ takes the partial pressure. The law of the setting `'paper'` takes the fugacity ([explanation](../Explanations/paper_laws.md)). Compare both under pure CO$_2$ at 3000 K:

```python
from calliope import paper_laws
from calliope.solubility import SolubilityCO2

print('   bar  default    paper')
for pressure in (1.0e2, 1.0e3, 1.0e4, 5.0e4):
    fugacity = pressure * fugacity_coefficients(3000.0, pressure)['CO2']
    default = SolubilityCO2()(pressure, 3000.0)
    paper = paper_laws.carbon_ppmw('CO2', fugacity, pressure, 3000.0)
    print(f'{pressure:6.0f} {default:8.0f} {paper:8.0f}')
```

```text
   bar  default    paper
   100       45       46
  1000      417      472
 10000     1820     6657
 50000      227    89467
```

The numbers are ppmw, micrograms of CO$_2$ per gram of dry melt. `carbon_ppmw` is the formula alone. Above its maximum, 143 kbar at 3000 K, a solve [keeps the content constant](../Explanations/paper_laws.md#maximum). At 100 bar both agree. At 10 000 bar the default law gives less than a third, and above 11 000 bar it falls.

## Step 7: change the laws of a solve

The key `solubility_laws` changes the laws of a solve. `'linear'` leaves out both the fugacity and the volume of the gas in the melt. `'paper'` has both, also for [water](../Explanations/paper_laws.md#water) and sulfur. The next planet has little H (0.01 % of the mantle) and much C (0.5 %):

```python
dry = {'H': 1.0e-4 * mantle, 'C': 5.0e-3 * mantle, 'N': 2.0e-6 * mantle, 'S': 2.0e-4 * mantle}
for laws in ('partial_pressure', 'linear', 'paper'):
    out = equilibrium_atmosphere(
        dry, planet | {'gas_model': 'real', 'solubility_laws': laws}, print_result=False
    )
    share = 100.0 * out['C_kg_liquid'] / out['C_kg_total']
    print(f"{laws:16s} P {out['P_surf']:6.0f} bar  carbon in the melt {share:4.1f} %")
```

```text
partial_pressure P  10815 bar  carbon in the melt 10.3 %
linear           P   9726 bar  carbon in the melt 19.4 %
paper            P   9035 bar  carbon in the melt 25.2 %
```

With `'linear'` the melt holds nearly twice as much carbon, and the pressure is 10 % lower. With `'paper'` it holds 2.4 times as much, and the pressure is 16 % lower. CALLIOPE logs 1 line, because 9 kbar is above the pressures at which the water law was measured:

```text
gas_model 'real' at 3000 K and 9.03e+03 bar: the solubility law is above the pressures of its data for H2O
```

## Where next

- [Solubility under high pressure](../Explanations/paper_laws.md): the 3 settings of `solubility_laws` and their limits.
- [Real gas](../Explanations/real_gas.md): the equations, the sources and the limits.
- [Validation](../Validation/real_gas.md): each gas against its reference equation, and [the solubility laws](../Validation/paper_laws.md) against experiments.
- [Hydrogen in a hot magma ocean](h2_melt.md): the H$_2$ law `'basalt_gilmore26'` that this planet uses.
