# API overview

This is the auto-generated API reference for CALLIOPE's public interface. For the underlying physics, see the [model overview](../../Explanations/model.md); for the package layout in detail, see [code architecture](../../Explanations/code_architecture.md).

## Module overview

```
src/calliope/
├── __init__.py          # version string only
├── constants.py         # molar masses, element list, plotting colours
├── oxygen_fugacity.py   # OxygenFugacity (IW buffer parameterisations)
├── iw_pressure.py       # sastre27 IW buffer above 100 GPa, sastre27_flags
├── data/                # paleos_fe_volumes.npz (iron volume table of sastre27), h_he_densities.npz (H2 and He of real_gas)
├── chemistry.py         # ModifiedKeq (six redox couples)
├── solubility.py        # Solubility{H2O,CO2,CO,CH4,N2,S2,H2,NobleGas}
├── h2_melt.py           # H2 in silicate melt: h2_ppmw, h2_mole_fraction, critical_temperature, is_miscible
├── real_gas.py          # real gas: fugacity_coefficients, partial_pressures, pressure_mark
├── paper_laws.py        # solubility under high pressure: dissolved_ppmw, water_ppmw, carbon_ppmw, pressure_of_maximum
├── solve.py             # equilibrium_atmosphere() and supporting functions
├── metal.py             # partition file reader, partition laws, named laws, metal reservoir masses
├── core_split.py        # split_core_mantle() core and mantle split of a bulk inventory
└── structure.py         # calculate_mantle_mass() simple core/mantle split
```

## API reference

### Solver

- [`calliope.solve`](calliope.solve.md) - two public entry points:
    - `equilibrium_atmosphere()` (buffered mode): takes $\Delta\mathrm{IW}$ as input and solves the four-residual H/C/N/S mass-balance system.
    - `equilibrium_atmosphere_authoritative_O()` (authoritative-O mode): takes a five-element target including O and solves a five-residual system with $\Delta\mathrm{IW}$ as the additional unknown. See [Authoritative-oxygen mode](../../Explanations/authoritative_oxygen.md) for the augmented mass balance.

    Plus supporting functions: the residual functions `func` / `func_authoritative_O`, the L2-norm objectives `obj` / `obj_authoritative_O`, the speciation tree `get_partial_pressures`, the column-mass aggregation `atmosphere_mass`, the dissolved-mass aggregation `dissolved_mass`, the cold-start guess generators `get_initial_pressures` / `get_initial_pressures_with_fO2`, and the elemental-target builders `get_target_from_params` / `get_target_from_pressures`.

### Chemistry

- [`calliope.chemistry`](calliope.chemistry.md) - `ModifiedKeq` class with eight model methods (`schaefer_C`, `schaefer_H`, `schaefer_CH4`, `janaf_CO`, `janaf_H2`, `janaf_SO2`, `janaf_H2S`, `janaf_NH3`) returning the modified equilibrium constant $G_\mathrm{eq}(T, f_{\mathrm{O}_2})$.

### Solubility

- [`calliope.solubility`](calliope.solubility.md) - `Solubility` base class plus eight concrete subclasses, 7 for reactive gases and 1 for the noble gases. Returns dissolved-volatile concentration in ppmw given partial pressure (and, where relevant, $T_\mathrm{magma}$, $p_\mathrm{tot}$, $\Delta\mathrm{IW}$).

- [`calliope.h2_melt`](calliope.h2_melt.md) - the H$_2$ law `'basalt_gilmore26'`: H$_2$ content of the melt, critical temperature and miscibility flag. See [H$_2$ in the melt](../../Explanations/h2_melt.md).

- [`calliope.paper_laws`](calliope.paper_laws.md) - the laws of `solubility_laws = 'paper'`: contents of H$_2$O, CO$_2$, CO, CH$_4$ and S$_2$ with the fugacity and the volume of the gas in the melt, and of N$_2$ with the partial pressure. See [Solubility under high pressure](../../Explanations/paper_laws.md).

### Real gas

- [`calliope.real_gas`](calliope.real_gas.md) - the gas of `gas_model = 'real'`: fugacity coefficients of 16 gases and the total pressure of a set of fugacities. See [Real gas](../../Explanations/real_gas.md).

### Oxygen fugacity

- [`calliope.oxygen_fugacity`](calliope.oxygen_fugacity.md) - `OxygenFugacity` class with four model methods (`hirschmann` default, `fischer`, `oneill`, `sastre27`). Returns $\log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T) + \Delta\mathrm{IW}$.
- [`calliope.iw_pressure`](calliope.iw_pressure.md) - the `sastre27` IW buffer above 100 GPa: the Fe-FeO volume term on the anchor of Hirschmann (2021)[^cite-hirschmann2021], the volumes of Fe (PALEOS) and FeO (Komabayashi (2014)[^cite-komabayashi2014]), the melting curve of Anzellini et al. (2013)[^cite-anzellini2013], and the flags of the limits a value passes.

### Metal and core split

- [`calliope.metal`](calliope.metal.md) - partition file reader, the partition laws, named laws (`get_law`, `register_law`) and the metal reservoir masses.
- [`calliope.core_split`](calliope.core_split.md) - `split_core_mantle()`, the core and mantle split of a bulk inventory at one equilibration point.

### Structure

- [`calliope.structure`](calliope.structure.md) - `calculate_mantle_mass(radius, mass, core_frac)` simple Earth-density core/mantle split. Provided for standalone runs; PROTEUS does not call it and passes the mantle mass of its interior steps ([code architecture](../../Explanations/code_architecture.md#structurepy)).

### Constants

- [`calliope.constants`](calliope.constants.md) - Static reference values: planetary masses and radii, ocean-of-H scale, molar masses, the eleven-species `volatile_species` list, the five-element `element_list`, and the PROTEUS-shared plotting colour scheme `dict_colors`.

## What is not in the public API

CALLIOPE intentionally has a flat module structure with no underscore-prefixed sub-packages or private submodules. Every function or class declared in the modules above is part of the public API. The exception is `solve.func` and `solve.obj` (the residual and objective functions passed to `scipy.optimize`); these are public for testing and inspection purposes but should not be called directly outside of an `equilibrium_atmosphere` flow because they assume the input dict is in a particular state (e.g. zero-clipped, IW-shifted, included-flagged).

[^cite-anzellini2013]: S. Anzellini, A. Dewaele, M. Mezouar, P. Loubeyre, G. Morard, *[Melting of Iron at Earth’s Inner Core Boundary Based on Fast X-ray Diffraction](https://doi.org/10.1126/science.1233514)*, Science, 340, 464-466, 2013. [SciX](https://scixplorer.org/abs/2013Sci...340..464A/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-komabayashi2014]: T. Komabayashi, *[Thermodynamics of melting relations in the system Fe-FeO at high pressure: Implications for oxygen in the Earth's core](https://doi.org/10.1002/2014JB010980)*, Journal of Geophysical Research: Solid Earth, 119, 4164-4177, 2014. [SciX](https://scixplorer.org/abs/2014JGRB..119.4164K/abstract).
