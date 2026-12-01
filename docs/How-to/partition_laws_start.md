# Start here: add your own partition laws

This page is for a student who has fitted metal-silicate partition coefficients and wants to use the fits in CALLIOPE. A partition coefficient $D$ is the ratio of the concentration of an element in the liquid metal to its concentration in the silicate melt. The page says which pages to read, what a law must look like, how to add and check one, and what CALLIOPE cannot do yet.

**The short answer.** A law for H, C, N or S goes into CALLIOPE as a partition file entry or as a Python function, without a change to the code. One registered law can serve both places that use a law: the core and mantle split and the metal reservoir of the solve. O and Si work only in the metal reservoir, through an exchange law of a partition file, and the core split does not split them.

## Read the pages in this order

1. [Metal reservoir](../Explanations/metal.md): what $D$ is, the bases of $D$, and how the solve puts volatiles into the metal.
2. [Core and mantle split](../Explanations/core_split.md): how a bulk inventory is split between core and mantle at one equilibration point.
3. [Metal reservoir tutorial](../Tutorials/metal_reservoir.md) and [core split tutorial](../Tutorials/core_split.md): both in use, with the default laws.
4. [Add a partition law to the core split](core_split_law.md): a law as a file entry (Example A) and as a function (Example B), each checked against a value by hand.
5. [Add a new partition law](../Tutorials/partition_law.md): your own partition file for the metal reservoir, and what to change in the code for a law in a new form.
6. [Partition file reference](../Reference/partition_file.md): every field, input, output and error.

## Two places that use a law

| | Core and mantle split | Metal reservoir |
|---|---|---|
| Function | `calliope.core_split.split_core_mantle` | `equilibrium_atmosphere` with `metal_mass` above 0 |
| What it computes | core and mantle masses of a bulk inventory | gas, melt and metal masses at chemical equilibrium |
| Elements with a $D$ law | H, C, N, S | H, C, N, S |
| O and Si | fixed metal mass fractions (`w_fixed`) | fixed (`w_O_core`, `w_Si_core`) or an exchange law (`O_mode_core`, `Si_mode_core` = `'partition'`) |
| How it takes a law | `laws={'S': name}`, or a law entry | the table in `ddict['partition_table']` |
| Default laws | `DEFAULT_LAWS` in `calliope/core_split.py` | the packaged file `partition_coefficients_placeholder.toml` |

The default S law is not the same in the 2 places. The split takes `suer2017_eq7`, which has a pressure and a temperature term; the metal reservoir takes `suer2023_line`, a line in $\Delta\mathrm{IW}$ at one pressure and one temperature. The [core split explanation](../Explanations/core_split.md#the-laws) gives the reason. Print the defaults yourself:

```python
from calliope.core_split import DEFAULT_LAWS
from calliope.metal import get_law, law_names, load_partition_table

table = load_partition_table()  # the packaged file of the metal reservoir
print('core split:', DEFAULT_LAWS)
print('metal reservoir:', {el: table[el]['source'][:24] for el in ('H', 'C', 'N', 'S')})
print('S laws held:', law_names('S'))
```

```console
core split: {'H': 'tagawa2021_eq2', 'C': 'fischer2020_eq1', 'N': 'suer2023_line', 'S': 'suer2017_eq7'}
metal reservoir: {'H': 'Tagawa et al. 2021, Nat.', 'C': 'Fischer et al. 2020, PNA', 'N': 'Suer et al. 2023, Front.', 'S': 'Suer et al. 2023, Front.'}
S laws held: ['suer2017_eq7', 'suer2023_line']
```

## What a law gets and what it gives

A law gives $\log_{10} D$ at one point. CALLIOPE gives it these inputs:

| Input | Meaning | Unit |
|---|---|---|
| $P$ | pressure of the metal-melt equilibrium | GPa |
| $T$ | temperature of the metal-melt equilibrium | K |
| $\Delta\mathrm{IW}$ | oxygen fugacity relative to the iron-wüstite (IW) buffer | log10 units |
| $x'_j$ | mole fraction of light element $j$ in the metal, over the metal without H and C | none |
| $x_\mathrm{oxide}$ | mole fraction of each oxide of the melt on the single-cation basis (one cation per unit, so Al$_2$O$_3$ counts as 2 units of AlO$_{1.5}$) | none |
| NBO/T | non-bridging O atoms per tetrahedral cation of the melt | none |

The law declares the basis of its $D$:

- `mass`: a ratio of mass fractions;
- `mole`: a ratio of mole fractions over the whole metal;
- `mole_xprime_noHC`: a ratio of mole fractions over the metal without H and C.

CALLIOPE converts a mole-basis $D$ to the mass basis with the moles per kg of the metal and of the melt. The melt composition for this conversion is `oxides` in the split and `silicate_oxides` in the metal reservoir.

A law also declares the ranges of $P$, $T$ and $\Delta\mathrm{IW}$ of the data of its fit. Outside these ranges CALLIOPE still evaluates the law, and it flags the result as out of range.

## The standard form, and what a function can add

A partition file entry has the form `log10_linear`:

$$
\log_{10} D = a + \frac{b}{T} + c\,\frac{P}{T} + d \cdot \mathrm{dIW\_factor} \cdot \Delta\mathrm{IW} + e \cdot \mathrm{NBO/T} + \sum_j \varepsilon_j \log_{10}(1 - x'_j),
$$

with an optional term $f \log_{10} X_\mathrm{FeO} - \log_{10} C_\mathrm{S}$ for a sulfide capacity law. The [partition file reference](../Reference/partition_file.md#file-schema) lists each field.

Write the law as a Python function when it has a term that this form does not hold. Examples are a term in $P^2$, a product of 2 terms, a melt term other than NBO/T, or a metal term other than $\log_{10}(1 - x'_j)$. A function gets all the inputs of the table above. The function gets the melt oxides as they are given; a function that needs the melt FeO of the $\Delta\mathrm{IW}$ rule computes it from $x'$ and $\Delta\mathrm{IW}$, as [Example B](core_split_law.md#step-b2-write-the-function) shows.

## Add a law and check it

The steps in short; [the guide](core_split_law.md) shows each one in full.

1. From the paper, write down the element, what the fit gives ($D$ or $K_D$), the basis, the units, the ranges of the data, and the source with its DOI.
2. Write the law as a file entry (`load_partition_table`) or as a function.
3. Register it under a name with `calliope.metal.register_law`. The name is held for one Python session: run the registration again in each new session.
4. Compute the law by hand at one point and compare it with `log10_D`. A wrong number in a file entry loads without an error, so this check is the one that finds it.
5. Use the law by its name.

An example law, registered and checked:

```python
from calliope.metal import register_law, log10_D


def my_s_law(p_gpa, t_k, d_iw, x_metal, x_silicate, nbo_t):
    """log10 D_S on the mass basis: an example law, not a published fit."""
    return 1.0 + 1000.0 / t_k - 0.5 * d_iw


register_law(
    'S',
    'example_s',
    my_s_law,
    basis='mass',
    P_range_GPa=(0.0, 100.0),
    T_range_K=(2000.0, 5000.0),
    dIW_range=(-3.0, 0.0),
    source='Example law of the start-here page',
    doi='none',
)
by_hand = 1.0 + 1000.0 / 3500.0 - 0.5 * (-1.0)
by_law = log10_D(get_law('S', 'example_s'), 50.0, 3500.0, -1.0)
print(f'by hand {by_hand:.6f}, by the law {by_law:.6f}')
```

```console
by hand 1.785714, by the law 1.785714
```

Use it in the core split:

```python
from calliope.core_split import split_core_mantle

bulk = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}  # kg
M_metal, M_silicate = 1.94e24, 4.03e24  # kg, the Earth's core and mantle
core, mantle, flags = split_core_mantle(
    bulk, M_metal, M_silicate, dIW=-1.0, w_fixed={'O': 0.02, 'Si': 0.03},
    laws={'S': 'example_s'},
)
print(f"S core share {core['S'] / bulk['S']:.4f}")
```

```console
S core share 0.9644
```

## Use the same law in the metal reservoir

The metal reservoir reads its laws only from `ddict['partition_table']`. A registered name alone does not reach it. Start from the packaged table, put your law in place of one element, and pass the table:

```python
import numpy as np

from calliope.constants import M_core_earth, volatile_species
from calliope.solve import equilibrium_atmosphere, get_target_from_params

ddict = {
    'M_mantle': 4.03e24, 'gravity': 9.81, 'radius': 6.371e6, 'T_magma': 2500.0,
    'Phi_global': 1.0, 'fO2_shift_IW': 0.5, 'hydrogen_earth_oceans': 1.0,
    'CH_ratio': 0.1, 'nitrogen_ppmw': 2.0, 'sulfur_ppmw': 200.0,
}
for sp in volatile_species:
    ddict[f'{sp}_included'] = 1
    ddict[f'{sp}_initial_bar'] = 0.0
metal = {'metal_mass': M_core_earth, 'P_eq': 50.0, 'T_eq': 3500.0, 'dIW_eq': -1.0}
target = get_target_from_params(ddict)

table = load_partition_table()  # the packaged laws
table['S'] = get_law('S', 'example_s')  # your law replaces one element
for name, tab in (('packaged', load_partition_table()), ('example_s', table)):
    np.random.seed(0)
    out = equilibrium_atmosphere(
        target, {**ddict, **metal, 'partition_table': tab}, print_result=False
    )
    print(f"{name}: D_S {out['S_D_metal']:.3f}, S core share "
          f"{out['S_kg_core'] / (out['S_kg_total'] + out['S_kg_core']):.4f}")
```

```console
packaged: D_S 173.000, S core share 0.9881
example_s: D_S 61.054, S core share 0.9671
```

The example law is on the mass basis, so `S_D_metal` is $10^{1.785714} = 61.054$, the value of the check above. Keep these points in mind:

- The other elements keep the packaged laws, which are placeholders. The solve logs the placeholder warning once per process for any table whose `meta` marks it as a placeholder, and a table copied from the packaged file keeps that mark.
- The solve does not check the entries of `partition_table` again. Put in only laws from `load_partition_table` or `get_law`, which are checked.
- The 2 places do not evaluate a law at the same point. The split takes $\Delta\mathrm{IW}$ as its input `dIW`; the metal reservoir takes `dIW_eq`, or the $\Delta\mathrm{IW}$ of the melt FeO with `dIW_eq_mode = 'from_FeO'`.

## Make your law a default of CALLIOPE

A registered law lasts one Python session. A law that comes with CALLIOPE needs 3 edits:

1. A TOML entry in a file under `src/calliope/data/`. A file holds one law per element, so a second law of an element that a file already holds goes into a new file.
2. A line in `_PACKAGED` in `src/calliope/metal.py`, which gives the law its name, its file and its element.
3. For a default of the core split: the name in `DEFAULT_LAWS` in `src/calliope/core_split.py`. For a default of the metal reservoir: the section of the element in `partition_coefficients_placeholder.toml`.

A new default changes the results that tests pin. The test `test_core_split.py` asserts `DEFAULT_LAWS` by name, and the reference values of the tests and of the docs change with the law. `AGENTS.md` lists what to update when a default changes.

## What works today and what does not

- H, C, N and S take a law in the standard form or as a function, in the split and in the metal reservoir.
- O and Si in the metal reservoir take an exchange law (`exchange_KD`, $K_D$ on the mole basis, with only the $a$, $b$ and $c$ terms) in a partition file, used with `O_mode_core` or `Si_mode_core` = `'partition'`. The activities in metal and melt are ideal; activity coefficients are not included. `register_law` does not take O or Si.
- The split does not split O and Si. Their bulk is the O and Si of the rock, and CALLIOPE does not hold the silicate FeO and SiO$_2$ of the mantle. The split takes their metal mass fractions as `w_fixed`, and an O or Si in the bulk raises `ValueError`.

## Uncertainty of a fit

A partition file entry can store the covariance matrix of its coefficients (`covariance`). CALLIOPE checks the matrix, but no calculation reads it: the split and the solve give the same result with and without it. A function law has no covariance field. CALLIOPE has no field for the scatter between data sets of a fit.

To propagate the uncertainty of a fit through the split today, draw coefficient sets, register each draw under one name with `replace=True`, and run the split once per draw. The example draws the constant term $a$ of the default H law with an assumed 1-sigma of 0.2:

```python
rng = np.random.default_rng(1)
law = get_law('H', 'tagawa2021_eq2')
shares = []
for a in rng.normal(law['a'], 0.2, size=200):  # assumed 1-sigma 0.2 of a
    register_law('H', 'h_draw', {**law, 'a': float(a)}, replace=True)
    core, mantle, flags = split_core_mantle(
        bulk, M_metal, M_silicate, dIW=-1.0, w_fixed={'O': 0.02, 'Si': 0.03},
        laws={'H': 'h_draw'},
    )
    shares.append(core['H'] / bulk['H'])
lo, mid, hi = np.percentile(shares, [16, 50, 84])
print(f'H core share: median {mid:.3f}, 16-84 % range {lo:.3f} to {hi:.3f}')
```

```console
H core share: median 0.933, 16-84 % range 0.896 to 0.952
```

With a full covariance matrix, draw all coefficients together with `rng.multivariate_normal`.

## CALLIOPE in PROTEUS

PROTEUS does not call the core split, and it does not pass `metal_mass`, so its runs have no metal reservoir. No PROTEUS config option selects a partition law. The core composition reaches the interior model only through 2 numbers that the user sets in the config of the aragog core module (`interior_energetics.aragog.core_module`):

- `light_element_fraction`: the mole fraction of light elements that lowers the melting curve of the iron core;
- `c_light`: the light-element mass fraction of the outer core, which sets the compositional buoyancy at the inner-core boundary.

A link from the split to these numbers, and to the core density of the structure model, is not part of PROTEUS yet.

## Where to go next

- [Add a partition law to the core split](core_split_law.md): the full steps for a file entry and a function.
- [Add a new partition law](../Tutorials/partition_law.md): a partition file of your own, and a law in a new form.
- [Partition file reference](../Reference/partition_file.md): every field, argument and output.
