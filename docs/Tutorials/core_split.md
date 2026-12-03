# Core and mantle split

When a planet forms its core, the metal takes part of the H, C, N and S with it. This tutorial divides the bulk mass of these elements between the core and the mantle with `calliope.core_split.split_core_mantle`. The split happens once, at one pressure and one temperature, the equilibration point, and at one redox state. In Steps 1 to 5 you give the redox state; in Step 6 the split computes it.

By the end of it you will:

- have split an Earth-like bulk at the default point, 60 GPa and 4000 K;
- know how to read the out-of-range flag and the distance outside each range;
- have seen how $\Delta\mathrm{IW}$ sets the S split and what the metal flag says;
- have seen what a point at a core-mantle boundary pressure does to the S split;
- have added a simple S law of your own and used it in the split;
- have checked the element ledger, bulk = core + mantle;
- have let the metal take O and Si from the silicate, read the redox state that results, and used an exchange law of your own.

You should already have done the [metal reservoir tutorial](metal_reservoir.md). The physics is in the section [Core and mantle split at an equilibration point](../Explanations/core_split.md). Every input and output is on the [partition file reference](../Reference/partition_file.md#named-laws-and-the-core-split). Run the steps in order in one Python session. The whole tutorial runs in a few seconds.

## Step 1: split at the default point

The bulk masses are example values. The metal and silicate masses are those of the Earth's core and mantle. The metal holds 2 wt% O and 3 wt% Si, which the split does not change.

```python
from calliope.core_split import split_core_mantle
from calliope.metal import register_law

bulk = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}  # kg
M_metal, M_silicate = 1.94e24, 4.03e24  # kg, Earth's core and mantle
metal = {'O': 0.02, 'Si': 0.03}  # metal mass fractions of O and Si

core, mantle, flags = split_core_mantle(
    bulk, M_metal, M_silicate, dIW=-1.5, w_fixed=metal
)
for el in bulk:
    print(
        f'{el}: core {core[el]:.3e} kg, mantle {mantle[el]:.3e} kg, '
        f'core share {core[el] / bulk[el]:.3f}, '
        f'out of range {flags[el]["out_of_range"]}'
    )
```

```console
H: core 1.423e+20 kg, mantle 7.705e+18 kg, core share 0.949, out of range 1
C: core 1.396e+18 kg, mantle 1.360e+19 kg, core share 0.093, out of range 1
N: core 7.285e+18 kg, mantle 7.146e+17 kg, core share 0.911, out of range 1
S: core 7.795e+20 kg, mantle 2.047e+19 kg, core share 0.974, out of range 0
```

Most of the H, N and S goes into the core, and most of the C stays in the mantle.

The H, C and N laws are flagged, and each logs one warning with its distance outside the range:

```console
H partition law tagawa2021_eq2 evaluated outside its range: P_eq 60 GPa, T_eq 4000 K, dIW -1.5 (distance {'P_GPa': 0.0, 'T_K': 0.0, 'dIW': 0.17})
C partition law fischer2020_eq1 evaluated outside its range: P_eq 60 GPa, T_eq 4000 K, dIW -1.5 (distance {'P_GPa': 1.0, 'T_K': 0.0, 'dIW': 0.0})
N partition law suer2023_line evaluated outside its range: P_eq 60 GPa, T_eq 4000 K, dIW -1.5 (distance {'P_GPa': 40.0, 'T_K': 1000.0, 'dIW': 0.0})
```

**How to read the flags.** Each distance says how far the point is outside the data of the law:

- The H law comes from runs at dIW -1.33 to -0.88, so dIW -1.5 is 0.17 log10 units outside.
- The C law has data up to 59 GPa, 1 GPa below the point.
- The N law is a line at 20 GPa and 3000 K only, so every other point is outside.

The split still uses each law at the given point. A flag tells you to read the result with care; it does not change the result.

## Step 2: the redox state

$\Delta\mathrm{IW}$ is the one redox input of the split. The S law depends on the FeO of the melt. The split computes that FeO from $\Delta\mathrm{IW}$ and the iron of the metal, $X_\mathrm{FeO} = x'_\mathrm{Fe}\,10^{\Delta\mathrm{IW}/2}$. A more oxidised equilibrium therefore has more FeO and puts more S into the core:

```python
for diw in (-3.0, -0.5):
    c, m, f = split_core_mantle(bulk, M_metal, M_silicate, dIW=diw, w_fixed=metal)
    share, beyond = c['S'] / bulk['S'], f['metal']['beyond_FeS']
    print(f'dIW {diw}: S core share {share:.3f}, metal {beyond}')
```

```console
S partition law suer2017_eq7 evaluated outside its range: P_eq 60 GPa, T_eq 4000 K, dIW -3 (distance {'P_GPa': 0.0, 'T_K': 0.0, 'dIW': 1.3})
dIW -3.0: S core share 0.871, metal 0
dIW -0.5: S core share 0.992, metal 0
```

At dIW -1.5 (Step 1) the share is 0.974. Both points lie outside the dIW range of the S law (-1.7 to -1.0), so each is flagged. The warning comes once per law and process.

`flags['metal']` describes the metal:

- `x_light` and `x_S` are the mole fractions of all light elements and of S;
- `S_over_Fe` is the S to Fe mole ratio;
- `beyond_FeS` is 1 when the metal holds more S than Fe, past FeS. A large bulk S on a small metal mass can give this;
- `root_rule` is 1 when such a split returns a root with more Fe than the first one it found (see [how the solver finds the split](../Explanations/core_split.md#how-the-solver-finds-the-split)).

## Step 3: a point at a core-mantle boundary pressure

```python
core2, mantle2, flags2 = split_core_mantle(
    bulk, M_metal, M_silicate, dIW=-1.5, P_eq=300.0, T_eq=5500.0, w_fixed=metal
)
print('S at 300 GPa, 5500 K: core share', f'{core2["S"] / bulk["S"]:.3f}', flags2['S'])
```

```console
S at 300 GPa, 5500 K: core share 0.998 {'out_of_range': 1, 'P_GPa': 209.0, 'T_K': 1400.0, 'dIW': 0.0, 'D_residual': 0.0}
```

The S law now runs 209 GPa and 1400 K beyond its data. From 60 GPa and 4000 K to this point, the $cP/T$ term of the law rises by 1.31 and the $b/T$ term falls by 0.20. So $D_\mathrm{S}$ rises, and the core takes 99.8 % of the S. No measurement backs this number. This is why the default point is 60 GPa and 4000 K, and not the core-mantle boundary.

## Step 4: your own S law

Register a law under a new name. This one is a constant, $D_\mathrm{S} = 100$ on the mass basis. Its result then has a closed form: the core takes $Dx/(1 + Dx)$ of the bulk, with $x = M_\mathrm{metal}/M_\mathrm{silicate}$.

```python
register_law(
    'S',
    'my_constant',
    lambda p, t, diw, x_metal, x_sil, nbo: 2.0,
    basis='mass',
    P_range_GPa=(0.0, 400.0),
    T_range_K=(1000.0, 6000.0),
    dIW_range=(-5.0, 0.0),
    source='a constant for this tutorial',
    doi='10.0000/none',
)
core3, mantle3, _ = split_core_mantle(
    bulk, M_metal, M_silicate, dIW=-1.5, w_fixed=metal, laws={'S': 'my_constant'}
)
x = M_metal / M_silicate
print(
    f'S with D = 100: core share {core3["S"] / bulk["S"]:.4f}, '
    f'closed form {100 * x / (1 + 100 * x):.4f}'
)
```

```console
S with D = 100: core share 0.9796, closed form 0.9796
```

A function law gets the pressure in GPa, the temperature in K, $\Delta\mathrm{IW}$, the metal mole fractions, the melt oxide fractions and the NBO/T of the melt. It returns $\log_{10} D$. A second `register_law` under the same name needs `replace=True`. To add a law from a paper, as a file entry or as a function, follow [Add a partition law to the core split](../How-to/core_split_law.md).

## Step 5: the element ledger

```python
print(max(abs(core[el] + mantle[el] - bulk[el]) / bulk[el] for el in bulk) < 1e-12)
```

```console
True
```

The split checks this ledger itself on every call and raises `RuntimeError` above $10^{-12}$ of the bulk. Here the largest error is of the order of 1e-16 of the bulk, the round-off of one addition.

## Step 6: let the metal take O and Si

So far the metal O and Si were fixed values. With `exchange`, the metal takes them from the FeO and SiO2 of the silicate until the laws of Fischer et al. (2015)[^cite-fischer2015] hold ([O and Si exchange](../Explanations/core_split_exchange.md)). The redox state $\Delta\mathrm{IW}$ is then a result, so the split takes no `dIW`.

```python
laws = {'O': 'fischer2015_t2', 'Si': 'fischer2015_t2'}
core6, mantle6, flags6 = split_core_mantle(bulk, M_metal, M_silicate, exchange=laws)
bal = flags6['balance']
print(f"metal O {100 * bal['w_O']:.2f} wt%, metal Si {100 * bal['w_Si']:.2f} wt%")
print(f"dIW {bal['dIW_eq']:.2f}, silicate FeO {bal['oxides_end']['FeO']:.2f} wt%")
print(f"start metal {bal['M_metal_start']:.4e} kg, S core share {core6['S'] / bulk['S']:.3f}")
print(f"O out of range {flags6['O']['out_of_range']}, Si out of range {flags6['Si']['out_of_range']}")
```

```console
metal O 4.86 wt%, metal Si 7.21 wt%
dIW -1.65, silicate FeO 15.38 wt%
start metal 1.9325e+24 kg, S core share 0.899
O out of range 0, Si out of range 0
```

The Si reaction gives FeO to the silicate, so the silicate FeO rises from the 8.1 wt% of KLB1 to 15.4 wt%. The metal starts with $1.9325 \times 10^{24}$ kg of Fe and ends with the mass `M_metal`. The S share differs from Step 1, because the S law reads the metal composition and $\Delta\mathrm{IW}$, and both differ here. A `dIW` with `exchange` is refused:

```python
try:
    split_core_mantle(bulk, M_metal, M_silicate, dIW=-1.5, exchange=laws)
except ValueError as err:
    print(err)
```

```console
dIW is a result of the exchange balance; leave it out with exchange
```

`register_law` does not take O or Si laws, so give your own exchange law as an entry in place of its name. `get_law` returns a copy of the packaged law, so a change to the copy does not change the packaged law. Here the Si law is 0.1 higher in $\log_{10} K_\mathrm{D}$:

```python
from calliope.metal import get_law

own_si = get_law('Si', 'fischer2015_t2')
own_si['a'] += 0.1  # a Si law 0.1 higher in log10 K_D
laws = {'O': 'fischer2015_t2', 'Si': own_si}
_, _, flags7 = split_core_mantle(bulk, M_metal, M_silicate, exchange=laws)
bal = flags7['balance']
print(f"metal O {100 * bal['w_O']:.2f} wt%, metal Si {100 * bal['w_Si']:.2f} wt%")
print(f"dIW {bal['dIW_eq']:.2f}, silicate FeO {bal['oxides_end']['FeO']:.2f} wt%")
```

```console
metal O 5.29 wt%, metal Si 7.86 wt%
dIW -1.59, silicate FeO 16.05 wt%
```

The metal takes more Si, and the silicate gets more FeO.

[^cite-fischer2015]: R. A. Fischer, Y. Nakajima, A. J. Campbell, D. J. Frost, D. Harries, F. Langenhorst, N. Miyajima, K. Pollok, D. C. Rubie, *[High pressure metal-silicate partitioning of Ni, Co, V, Cr, Si, and O](https://doi.org/10.1016/j.gca.2015.06.026)*, Geochimica et Cosmochimica Acta, 167, 177-194, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.167..177F/abstract).
