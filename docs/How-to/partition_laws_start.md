# Start here: add your own partition laws

This page is for you if you have fitted metal-silicate partition coefficients and want to use the fits in CALLIOPE. A partition coefficient $D$ is the ratio of the concentration of an element in the liquid metal to its concentration in the silicate melt. A partition law gives $D$ as a function of pressure, temperature, oxygen fugacity and, for some laws, the composition of the metal and the melt. In the example of this page, a law of your own with $D_\mathrm{S}$ = 61 instead of the 173 of the packaged S law of the metal reservoir lowers the share of S in the core of an Earth-like case from 0.9881 to 0.9671. This page lists the pages to read, says what a law must look like, shows how to add and check one, and states what CALLIOPE cannot do.

**The short answer.** You can add a law for H, C, N or S as a partition file entry or as a Python function. You do not edit the CALLIOPE source code. The core split (`split_core_mantle`) uses a registered law by its name. The metal reservoir is part of the equilibrium solve (`equilibrium_atmosphere`, a call named "the solve" below). It uses the same law through its partition table, which `partition_table(laws=...)` builds. An O or Si fit goes into the metal reservoir as an exchange law of your own partition file, or into the core split as an entry in `exchange`: see [What works and what does not](#what-works-and-what-does-not).

Run the code blocks on this page in order, in one Python session. Each block uses the names of the blocks before it.

## Pages on partition laws

1. [Metal reservoir](../Explanations/metal.md): what $D$ is, the 3 bases of $D$, and how the solve puts volatiles into the metal.
2. [Core and mantle split](../Explanations/core_split.md): how a bulk inventory (the total mass of each element in the planet) is split between core and mantle at one point of pressure, temperature and oxygen fugacity.
3. [Metal reservoir tutorial](../Tutorials/metal_reservoir.md) and [core split tutorial](../Tutorials/core_split.md): both run the default laws, and the core split tutorial also registers a simple law.
4. [Add a partition law to the core split](core_split_law.md): a law as a file entry (Example A) and as a function (Example B), each checked against a value by hand.
5. [Add a new partition law](../Tutorials/partition_law.md): your own partition file, a law in a new form, and how to make a law a default of CALLIOPE.
6. [Partition file reference](../Reference/partition_file.md): every field, input, output and error.

## Two places that use a law

| | Core and mantle split | Metal reservoir |
|---|---|---|
| Function | `calliope.core_split.split_core_mantle` | `equilibrium_atmosphere` or `equilibrium_atmosphere_authoritative_O` with `metal_mass` above 0 |
| What it computes | core and mantle masses of a bulk inventory | gas, melt and metal masses at chemical equilibrium |
| O and Si | fixed metal mass fractions (`w_fixed`) or exchange laws (`exchange`) | fixed (`w_O_core`, `w_Si_core`) or an exchange law (`O_mode_core`, `Si_mode_core` = `'partition'`) |
| How it takes a law | `laws={'S': name}`, or a law entry | `ddict['partition_table'] = partition_table(laws={'S': name})` |
| Default laws | `DEFAULT_LAWS` in `calliope/core_split.py` | the packaged file `partition_coefficients_placeholder.toml` |
| Point of evaluation | `P_eq` and `T_eq` (default 60 GPa and 4000 K), and `dIW` (required without `exchange`, refused with it) | `P_eq` and `T_eq` of `ddict` (required), and `dIW_eq` (required unless `dIW_eq_mode = 'from_FeO'`, which takes the $\Delta\mathrm{IW}$ of the melt FeO and the metal) |

The default S law is not the same in the 2 places. The core split uses `suer2017_eq7` by default, which has a pressure and a temperature term. The metal reservoir uses `suer2023_line`, a linear function of $\Delta\mathrm{IW}$ at one pressure and one temperature. The [core split explanation](../Explanations/core_split.md#the-laws) gives the reason. The packaged laws are placeholders. Each is a published fit, or a line through published table values (the N and S laws of the metal reservoir). CALLIOPE uses them until better laws replace them. To print the defaults:

```python
from calliope.core_split import DEFAULT_LAWS
from calliope.metal import law_names, load_partition_table

table = load_partition_table()  # the packaged file of the metal reservoir
print('core split:', DEFAULT_LAWS)
print('metal reservoir:', {el: table[el]['source'][:24] for el in ('H', 'C', 'N', 'S')})
print('S laws in the registry:', law_names('S'))
```

```console
core split: {'H': 'tagawa2021_eq2', 'C': 'fischer2020_eq1', 'N': 'suer2023_line', 'S': 'suer2017_eq7'}
metal reservoir: {'H': 'Tagawa et al. 2021, Nat.', 'C': 'Fischer et al. 2020, PNA', 'N': 'Suer et al. 2023, Front.', 'S': 'Suer et al. 2023, Front.'}
S laws in the registry: ['suer2017_eq7', 'suer2023_line']
```

## Inputs and output of a law

A law returns $\log_{10} D$ at one point. CALLIOPE passes it these inputs:

| Input | Meaning | Unit |
|---|---|---|
| $P$ | pressure of the metal-melt equilibrium | GPa |
| $T$ | temperature of the metal-melt equilibrium | K |
| $\Delta\mathrm{IW}$ | oxygen fugacity relative to the iron-wüstite (IW) buffer | log10 units |
| $x'_j$ | mole fraction of light element $j$ (H, C, N, S, O, Si) in the metal, over the metal without H and C | none |
| NBO/T | non-bridging O atoms per tetrahedral cation of the melt; an input (`nbo_t` of the core split, `silicate_nbo_t` of the metal reservoir, default 2.6), not computed from the oxides | none |
| $x_\mathrm{oxide}$ | mole fraction of each oxide of the melt on the single-cation basis, from the oxides alone (without the H and C dissolved in the melt); a function law only | none |

On the single-cation basis each unit holds one cation, so 1 mole of Al$_2$O$_3$ counts as 2 units of AlO$_{1.5}$.

The law declares the metal basis of its $D$:

- `mass`: a ratio of mass fractions;
- `mole`: a ratio of mole fractions over the whole metal;
- `mole_xprime_noHC`: a ratio of mole fractions over the metal without H and C.

CALLIOPE converts a mole-basis $D$ to the mass basis with the moles per kg of the metal and of the melt. The melt composition for this conversion is `oxides` in the core split and `silicate_oxides` in the metal reservoir, both in oxide wt%.

A law also declares the ranges of $P$, $T$ and $\Delta\mathrm{IW}$ of the data of its fit. Outside these ranges CALLIOPE still evaluates the law and flags the result as out of range: `flags[el]['out_of_range']` in the core split, `<el>_D_out_of_range` in the solve. It also logs a warning, once per process. The core split logs once per law. The metal reservoir logs once per element, so a second law of the same element can run out of range there without a new warning. Read the flags, not the log.

## The standard form, and what a function can add

A partition file entry for H, C, N or S has the form `log10_linear` (an entry for O has the form `exchange_KD`, one for Si has that form or `log10_linear` on the mole basis, see [What works and what does not](#what-works-and-what-does-not)):

$$
\log_{10} D = a + \frac{b}{T} + c\,\frac{P}{T} + d \cdot \mathrm{dIW\_factor} \cdot \Delta\mathrm{IW} + e \cdot \mathrm{NBO/T} + \sum_j \varepsilon_j \log_{10}(1 - x'_j),
$$

with $\varepsilon_j$ the interaction term of light element $j$ in the metal, and `dIW_factor` a fixed factor on the $\Delta\mathrm{IW}$ term (usually 1). An entry can add a term $f \log_{10} X_\mathrm{FeO} - \log_{10} C_\mathrm{S}$ for a law with the sulfide capacity $C_\mathrm{S}$ of the melt. The [partition file reference](../Reference/partition_file.md#file-schema) lists each field.

Write the law as a Python function when it has a term that this form cannot express. Examples are a term in $T$ or $P$ instead of $1/T$ or $P/T$, a term in $P^2$, a product of 2 terms, or a melt term other than NBO/T. CALLIOPE calls the function as `law(p_gpa, t_k, d_iw, x_metal, x_silicate, nbo_t)`. `x_metal` is a dict of $x'_j$ by element, and `x_silicate` a dict of $x_\mathrm{oxide}$ by oxide; [Example B](core_split_law.md#step-b1-the-arguments-of-a-function-law) gives the full table. CALLIOPE computes `x_silicate` from the melt oxides in wt% and does not change it. A function that needs the melt FeO of the $\Delta\mathrm{IW}$ rule computes it from $x'$ and $\Delta\mathrm{IW}$, as [Example B](core_split_law.md#step-b2-write-the-function) shows.

## Add a law and check it

The steps are short here; [Add a partition law to the core split](core_split_law.md) shows each one in full.

1. From the paper or your fit, write down:

    - the element;
    - what the fit gives, $D$ or the exchange coefficient $K_D$ (set `quantity` to it);
    - the basis and the units;
    - the ranges of the data;
    - the source with its DOI.

    For H, C, N and S the law always returns $D$, and CALLIOPE does not read `quantity`. So write a $K_D$ fit as a law for $D$, with the relation between $K_D$ and $D$ that the paper of the fit gives. The packaged H law is an example: it fits $K_D$ on the mole basis without H and C, and its $d = -0.25$ gives $\log_{10} D_\mathrm{H} = \log_{10} K_D - 0.25\,\Delta\mathrm{IW}$.

2. Write the law as a partition file entry (a dict, or a table in a TOML file that `load_partition_table` reads), or as a function.

3. Register it under a name with `calliope.metal.register_law`. The name lasts for one Python session: run the registration again in each new session.

4. Compute the law by hand at one point and compare the result with the value that `log10_D` returns. A wrong number in a file entry loads without an error, so you need a check by hand or against the paper to find it.

5. Use the law by its name: in the core split with `laws={'S': name}`, and in the metal reservoir with `partition_table(laws={'S': name})` ([next section](#use-the-same-law-in-the-metal-reservoir)).

An example law on the mass basis, as a partition file entry, registered and checked:

```python
from calliope.metal import get_law, log10_D, register_law

law = {
    'element': 'S',
    'form': 'log10_linear',
    'quantity': 'D',  # the fit gives D
    'basis': 'mass',  # D is a ratio of mass fractions
    'a': 1.0, 'b': 1000.0, 'c': 0.0, 'd': -0.5, 'e': 0.0, 'dIW_factor': 1.0,
    'eps': {},  # no interaction terms
    'covariance': [],
    'P_unit': 'GPa',
    'P_range_GPa': [0.0, 100.0],  # ranges of the data of the fit
    'T_range_K': [2000.0, 5000.0],
    'dIW_range': [-3.0, 0.0],
    'source': 'Example law, not a published fit',
    'doi': 'none',
}
register_law('S', 'example_s', law)
by_hand = 1.0 + 1000.0 / 3500.0 - 0.5 * (-1.0)
by_law = log10_D(get_law('S', 'example_s'), 50.0, 3500.0, -1.0)
print(f'by hand {by_hand:.6f}, by the law {by_law:.6f}')
```

```console
by hand 1.785714, by the law 1.785714
```

A law on the `mole` or `mole_xprime_noHC` basis also needs `'silicate_basis': 'single_cation'`. A second run of this block raises `PartitionTableError`, because the name `example_s` is taken; pass `replace=True` to store the law over it.

Use it in the core split, at the point of the check. `w_fixed` gives the metal mass fractions of O and Si, which the core split computes only with `exchange`:

```python
from calliope.core_split import split_core_mantle

bulk = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}  # kg
M_metal, M_silicate = 1.94e24, 4.03e24  # kg, the Earth's core and mantle
core, mantle, flags = split_core_mantle(
    bulk, M_metal, M_silicate, P_eq=50.0, T_eq=3500.0, dIW=-1.0,
    w_fixed={'O': 0.02, 'Si': 0.03}, laws={'S': 'example_s'},
)
print(f"S core share {core['S'] / bulk['S']:.4f}, out of range {flags['S']['out_of_range']}")
```

```console
S core share 0.9671, out of range 0
```

At this point only the default N law is outside its range, so the core split logs a warning for N.

## Use the same law in the metal reservoir

The metal reservoir reads its laws only from `ddict['partition_table']`. A registered name alone does not reach it. `calliope.metal.partition_table` builds the table: it loads the packaged file and puts your law in place of the law of its element. Pass that table:

```python
import numpy as np

from calliope.constants import M_core_earth, volatile_species
from calliope.metal import load_partition_table, partition_table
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

table = partition_table(laws={'S': 'example_s'})  # your law replaces one element
for name, tab in (('packaged', load_partition_table()), ('example_s', table)):
    np.random.seed(0)  # the solver draws random start guesses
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

The example law is on the mass basis, so `S_D_metal` is $10^{1.785714} = 61.054$, where 1.785714 is the $\log_{10} D$ of the check above. The packaged S law gives `D_S 173.000`. It is outside its range at this point, and so is the packaged N law.

The point (50 GPa, 3500 K, `dIW_eq` = -1) is a free choice for the check. `fO2_shift_IW` = +0.5 sets only the gas and the melt at the surface. With `dIW_eq_mode = 'from_FeO'`, the default melt `silicate_oxides` (the KLB-1 peridotite) and this metal give $\Delta\mathrm{IW}$ = -2.48 instead.

### Why the 2 shares agree

The S core share of the solve and of the core split agree for 3 reasons:

- the example law is on the mass basis and has no metal or melt term, so its $D$ does not change with the O and Si of the metal (2 and 3 wt% in the core split, 0 in the solve);
- both use 1.94e24 kg of metal and 4.03e24 kg of molten silicate;
- the gas holds less than 1e-5 of the S.

A law with a mole basis or an $\varepsilon_j$ term, a partly molten mantle, or a large share of S in the gas gives different shares.

### Placeholder laws and the check of the table

- The other elements keep the packaged laws, which are placeholders. The solve logs one warning per process for each set of placeholder laws that it uses. In the run above, the packaged table gives "the metal partition laws are placeholders" and the table with `example_s` gives "the metal partition laws of H, C, N are placeholders".
- A law is a placeholder exactly when its entry has `placeholder = true`. A law that you write and register, or give without the flag, is not a placeholder, also when you put it into a table by hand. A copy of a packaged law keeps `placeholder = true`, also when you change it or register it under a new name, until you set it to false. The `placeholder` of the `meta` table of a partition table does not decide: changing it has no effect on the warning ([placeholder warning](../Reference/partition_file.md#placeholder-warning)).
- Before its first pass, the solve checks each law that it uses. A bad law raises `PartitionTableError` with the element and the field ([checks](../Reference/partition_file.md#checks-before-the-first-pass)).
- A table built by hand works too: `table = load_partition_table()`, then `table['S'] = get_law('S', 'example_s')`. For an entry that you write or change by hand, put `check_law(entry, 'S')` into the table, not the raw entry: `table['S'] = check_law(entry, 'S')`. `check_law` reports a bad field at once and fills in the fields that the solve reads, such as an empty `eps`. The entry must name its element (`'element': 'S'`).

## What works and what does not

- H, C, N and S take a law in the standard form or as a function, in the core split and in the metal reservoir.
- O and Si: `register_law` takes no law of O or Si. The core split takes one as an entry in `exchange` ([O and Si exchange](../Explanations/core_split_exchange.md)). In the metal reservoir, an O or Si fit goes in as an `exchange_KD` entry of your own partition file, read with `load_partition_table(path)`: $\log_{10} K_D = a + b/T + c\,P/T$ of the exchange with FeO or SiO$_2$, on the mole basis, with activity coefficients of 1. Set `O_mode_core` or `Si_mode_core` to `'partition'` to use it; the [partition file reference](../Reference/partition_file.md#file-schema) gives the reactions, and [Add a new partition law](../Tutorials/partition_law.md) shows how to write your own file. The exchange law gives the metal mole fraction itself: $x'_\mathrm{O} = K_D\,10^{\Delta\mathrm{IW}/2}$ and $x'_\mathrm{Si} = K_D\,x_\mathrm{SiO_2}\,10^{-\Delta\mathrm{IW}}$, with $x'$ over the metal without H and C and $x_\mathrm{SiO_2}$ on the single-cation basis of the melt. So a fit of $D$ for O or Si, for example on the mass basis with its own fO$_2$ term, does not go in as it is. You must rewrite it as $\log_{10} K_D = a + b/T + c\,P/T$ of this reaction on these mole fractions, and that holds only when the $\Delta\mathrm{IW}$ dependence of the fit is the one of the reaction ($+1/2$ in $\log_{10} x'_\mathrm{O}$, $-1$ in $\log_{10} x'_\mathrm{Si}$). This page has no worked conversion and no worked example for O or Si. The exchange does not change the melt FeO or `dIW_eq` of the solve; when it takes more than 10 % of the melt FeO, the solve warns and sets `FeO_exchange_out_of_range` to 1 ([Limits of the metal reservoir](../Explanations/metal.md#the-solve)). Otherwise, give their metal mass fractions as fixed numbers (`w_fixed` in the core split, `w_O_core` and `w_Si_core` in the metal reservoir).
- O and Si are not bulk elements of the core split: an O or Si in the bulk raises `ValueError`. Give their metal mass fractions as `w_fixed`, or let `exchange` take them from the FeO and SiO$_2$ of the silicate.

A law that comes with CALLIOPE as a default needs changes to the code: [Make a law a default of CALLIOPE](../Tutorials/partition_law.md#make-a-law-a-default-of-calliope) lists them.

## Uncertainty of a fit

A partition file entry can store the covariance matrix of its coefficients $a$, $b$, $c$, $d$, $e$ and the $\varepsilon_j$ (`covariance`). CALLIOPE checks the matrix, but no calculation reads it: the core split and the solve give the same result with and without it. A function law has no covariance field. CALLIOPE has no field for the scatter between the data sets of a fit.

To propagate the uncertainty of a fit through the core split, sample coefficient sets and run the core split once per sample, with each sample given as a law entry in `laws`. The example samples the constant term $a$ of the example law with an assumed 1-sigma of 0.2:

```python
rng = np.random.default_rng(1)
law = get_law('S', 'example_s')
shares = []
for a in rng.normal(law['a'], 0.2, size=200):  # assumed 1-sigma 0.2 of a
    core, mantle, flags = split_core_mantle(
        bulk, M_metal, M_silicate, P_eq=50.0, T_eq=3500.0, dIW=-1.0,
        w_fixed={'O': 0.02, 'Si': 0.03}, laws={'S': {**law, 'a': float(a)}},
    )
    shares.append(core['S'] / bulk['S'])
lo, mid, hi = np.percentile(shares, [16, 50, 84])
print(f'S core share: median {mid:.4f}, 16-84 % range {lo:.4f} to {hi:.4f}')
```

```console
S core share: median 0.9671, 16-84 % range 0.9480 to 0.9768
```

With a full covariance matrix, sample all its coefficients together with `rng.multivariate_normal`.

## CALLIOPE in PROTEUS

PROTEUS does not call the core split, and it does not pass `metal_mass`, so its runs have no CALLIOPE metal reservoir. No PROTEUS config option selects a metal-silicate partition law, so a law that you register has no effect in a PROTEUS run.

The user sets the core composition by hand. In PROTEUS 26.10.16 and later, the config section `interior_energetics.aragog.core_module` holds 2 numbers for it, which PROTEUS passes to aragog only when `core_bc = 'core_module'`:

- `light_element_fraction`: the mole fraction of light elements in the iron core. It lowers the melting curve by the factor $1 - \mathrm{depression} \cdot x$, so it acts only with `melting_curve = 'iron'` and `depression` above 0 (default 0); the `'quadratic'` curve does not read it.
- `c_light`: the light-element mass fraction of the outer core. It sets the compositional buoyancy at the inner-core boundary, multiplied by `alpha_c`, so it acts only with `alpha_c` above 0 (default 0).

With `core_bc = 'core_module'`, aragog fits the density profile of the core to the core mass and the central pressure of the structure model, and it does not read `interior_struct.core_density`. With the other values of `core_bc`, the interior model takes one core density: the number in `interior_struct.core_density`, or with `'self'` the mean density of the Zalmoxis core. The core split result sets none of these values.
