# Configuration

CALLIOPE is a library, not an application: there is no TOML or YAML configuration file at the CALLIOPE level. Instead, the public function `calliope.solve.equilibrium_atmosphere(target, ddict, ...)` takes two dictionaries that the caller assembles. This page documents what those dictionaries must contain.

For the PROTEUS-side TOML schema (`[outgas]` and `[outgas.calliope]`), which is the form most users will encounter, see [Coupling to PROTEUS (how-to)](proteus_coupling.md).

## The `ddict` dictionary

`ddict` collects everything CALLIOPE needs to know about the planet, the magma ocean state, and which volatiles to include. Every key listed below is **required** unless flagged otherwise.

### Planet properties

| Key | Type | Units | Meaning |
|---|---|---|---|
| `M_mantle` | float | kg | Mass of the (molten + solid) silicate mantle. Used as the reservoir for ppmw conversions. |
| `gravity` | float | m s$^{-2}$ | Surface gravity. Used to convert column mass to partial pressure. |
| `radius` | float | m | Planetary surface radius. Used to convert column mass to total atmospheric mass. |

### Magma ocean state

| Key | Type | Units | Meaning |
|---|---|---|---|
| `T_magma` | float | K | Magma ocean temperature at the surface. Used in equilibrium constants and solubility laws. |
| `Phi_global` | float | dimensionless | Global melt fraction of the mantle, $0 \le \Phi \le 1$. Set to $0$ to disable solubility (no melt to dissolve into). |
| `fO2_shift_IW` | float | $\log_{10}$ units | Oxygen fugacity expressed as $\Delta\mathrm{IW} = \log_{10} f_{\mathrm{O}_2} - \log_{10} f_{\mathrm{O}_2}^{\mathrm{IW}}(T)$. Negative is reducing; positive is oxidising. |
| `fO2_model` | str | n/a | Optional. IW buffer that `fO2_shift_IW` is referenced to: `'hirschmann'` (default), `'fischer'`, `'oneill'` or `'sastre27'`. A solve evaluates the buffer at 1 bar, where `'sastre27'` equals `'hirschmann'` ([sastre27](../Explanations/oxygen_fugacity.md#the-iw-buffer-above-100-gpa-sastre27)). Sets the O$_2$ pressure, the equilibrium constants and the S$_2$ solubility; the Dasgupta N$_2$ solubility takes the shift itself as its $\Delta\mathrm{IW}$ on any buffer. The `fO2_model=` argument of `equilibrium_atmosphere` and `equilibrium_atmosphere_authoritative_O` sets the same thing; giving both with different values raises `ValueError`. |

### Per-species inclusion flags

For every species in `calliope.constants.volatile_species` (i.e. H$_2$O, CO$_2$, O$_2$, H$_2$, CH$_4$, CO, N$_2$, S$_2$, SO$_2$, H$_2$S, NH$_3$):

| Key | Type | Meaning |
|---|---|---|
| `<species>_included` | int (0 or 1) | If `1`, the species participates in the speciation. If `0`, its partial pressure is forced to zero. |
| `<species>_initial_bar` | float, bar | Optional. Used by `get_target_from_pressures()` when the elemental inventory is specified as initial partial pressures rather than masses. |

The four primary species (H$_2$O, CO$_2$, N$_2$, S$_2$) **must** be included; CALLIOPE will raise if any of them is flagged `0`. The seven secondary species (H$_2$, CH$_4$, CO, NH$_3$, SO$_2$, H$_2$S, O$_2$) are optional, but excluding them removes their contribution to gas-phase equilibrium and to dissolved-mass mass balance.

### Optional: elemental-budget inputs

If the calling code uses `calliope.solve.get_target_from_params(ddict)` to build the `target` dictionary (the typical workflow), the following four extra keys are also required:

| Key | Type | Units | Meaning |
|---|---|---|---|
| `hydrogen_earth_oceans` | float | Earth-ocean equivalents | Total H inventory, expressed as multiples of one present-day Earth ocean ($1.39 \times 10^{21}\,\mathrm{kg}$ of H$_2$O, equivalently $1.55 \times 10^{20}\,\mathrm{kg}$ of H). |
| `CH_ratio` | float | mass ratio | Total C / total H mass ratio (Earth value $\approx 0.1$). |
| `nitrogen_ppmw` | float | ppmw | Total N inventory in parts per million by mass, relative to `M_mantle`. |
| `sulfur_ppmw` | float | ppmw | Total S inventory in ppmw relative to `M_mantle`. |

When CALLIOPE is called from PROTEUS, the wrapper in `proteus.outgas.calliope` sets these four fields automatically based on the `[planet.elements]` block of the PROTEUS config.

### Optional: H$_2$ in the melt { #optional-h2-in-the-melt }

| Key | Type | Units | Meaning |
|---|---|---|---|
| `solubility_H2` | str | n/a | Law of the H$_2$ dissolved in the melt: `'none'` (default), `'basalt_chaudhari25'` or `'basalt_gilmore26'`. Any other value raises `ValueError` before the solve. [H$_2$ in the melt](../Explanations/h2_melt.md) explains the laws and their limits. |

With a law, `H2_kg_liquid` in the result is the mass of dissolved H$_2$ \[kg\], and it is part of `H_kg_liquid`. `'basalt_gilmore26'` also adds the output `H2_miscible`: 1 where the melt holds H$_2$, the gas has at least 2 GPa and the magma ocean is above the critical temperature, so that H$_2$ and melt are 1 fluid, else 0. The flag uses the solved pressure. Close to one of these 2 limits, the small error that the solver leaves in the pressure can decide its value. With `'none'`, `H2_kg_liquid` is 0 and the result has no `H2_miscible`.

The solve checks each accepted state and raises `RuntimeError` if the H or O of the melt is not the sum over its species, or if `'basalt_gilmore26'` gives more H$_2$ than the melt holds under pure H$_2$. A state with dissolved H$_2$ outside the [data of its law](../Explanations/h2_melt.md#limits) logs 1 warning per law and Python process, and so does a state with `H2_miscible` 1.

### Optional: real gas { #optional-real-gas }

| Key | Type | Units | Meaning |
|---|---|---|---|
| `gas_model` | str | n/a | `'ideal'` (default) or `'real'`. Any other value raises `ValueError` before the solve. [Real gas](../Explanations/real_gas.md) explains the model and its limits. |

With `'real'`, `T_magma` must lie between 700 and 6000 K (else `ValueError`), and a solve that ends above 1e6 bar of total pressure raises `RuntimeError`. The result has 2 more kinds of output:

| Output | Units | Meaning |
|---|---|---|
| `<species>_fugacity_bar` | bar | Fugacity of the gas; `<species>_bar` stays its partial pressure. |
| `P_mark` | n/a | 0 up to 5e4 bar, 1 above it, where the fugacities are extrapolated, 2 above 4e5 bar, where the volume of each gas is constant. |

A `p_guess` holds partial pressures with both models; with `'real'`, give those of all gases. CALLIOPE logs 1 line per Python process for each of these states:

- for each value of `solubility_laws`, the first over a melt where a [solubility law](../Explanations/real_gas.md#solubility-laws) takes partial pressures and has no volume term. With `'partial_pressure'` these are the laws of H$_2$O, S$_2$ and the noble gases, and with `'linear'` also those of CO$_2$, CO and CH$_4$. With `'paper'` the line comes only if a noble gas is included;
- the first with `P_mark` 1, and the first with `P_mark` 2;
- the first with S$_2$ below 1300 K.

### Optional: solubility laws { #optional-solubility-laws }

| Key | Type | Units | Meaning |
|---|---|---|---|
| `solubility_laws` | str | n/a | `'partial_pressure'` (default): the default laws. `'linear'`: CO$_2$, CO and CH$_4$ as $c\,p^n$ without a volume term. `'paper'`: fugacity and volume term. Any other value raises `ValueError` before the solve. [Solubility under high pressure](../Explanations/paper_laws.md) explains the laws and their limits. |
| `solubility_H2O` | str | n/a | Only with `solubility_laws = 'paper'`: `'fit_molecular'` (default) or `'fit_hydroxyl'`, the constant of the water law that is [fitted to mantle rock](../Explanations/paper_laws.md#water-in-peridotite). Any other value raises `ValueError`, and so does the key without `'paper'`. |

`'linear'` works with both gas models. `'paper'` needs `gas_model = 'real'`, else it raises `ValueError`. With `'paper'` the result has 1 more output:

| Output | Units | Meaning |
|---|---|---|
| `solubility_mark` | n/a | 0 where the laws are inside the pressures of their data, 1 where a law is above them, 2 where a content is held at its maximum. |

The mark looks at the gases that bring more than 1 % of the H, C or N of the melt. It does not look at S or at the temperature, so 0 does not say that these are inside the data. The first state with each mark logs 1 line per Python process that names the gases. A dissolved mass that is negative or infinite raises `RuntimeError`.

### Optional: metal reservoir

These keys add a metal reservoir in equilibrium with the melt ([Metal reservoir](../Explanations/metal.md)). What the solve checks depends on `metal_mass`:

- Key absent: no metal. The solve does not read the other keys.
- `metal_mass` is 0: no metal. The solve checks every metal key that is present, except `partition_table`, and raises `ValueError` for a bad value.
- `metal_mass` above 0: the solve checks the same keys. Before the first pass it also checks the laws of `partition_table` that it uses, and a bad law raises `PartitionTableError`.

The [partition file reference](../Reference/partition_file.md#inputs-in-ddict) gives the default, the allowed range and the rules of each key.

| Key | Type | Units | Meaning |
|---|---|---|---|
| `metal_mass` | float | kg | Mass of the metal in equilibrium with the present melt. Above 0 turns the reservoir on and needs `Phi_global` above 0. |
| `P_eq`, `T_eq` | float | GPa, K | Pressure and temperature of the metal-melt equilibrium. Required with metal. |
| `dIW_eq_mode` | str | n/a | `'parameter'` (default) or `'from_FeO'`. |
| `dIW_eq` | float | $\log_{10}$ units | $\Delta\mathrm{IW}$ of the metal-melt equilibrium. Required in `'parameter'` mode. |
| `O_mode_core`, `Si_mode_core` | str | n/a | `'fixed'` (default) or `'partition'`. |
| `w_O_core`, `w_Si_core` | float | mass fraction | O and Si of the metal in `'fixed'` mode, and the start metal in `'partition'` mode. Default 0. |
| `silicate_oxides` | dict | wt% | Melt composition by oxide. Default KLB-1. |
| `silicate_nbo_t` | float | n/a | NBO/T of the melt. Default 2.6. |
| `partition_table` | dict | n/a | A table from `calliope.metal.partition_table` or `load_partition_table`. With `metal_mass` above 0, the solve checks the laws that it uses before the first pass. Default: the packaged placeholder file. To use your own law, see [Start here](partition_laws_start.md#use-the-same-law-in-the-metal-reservoir). |
| `tol_w_core` | float | n/a | Relative change of each metal mass fraction between 2 passes at which the loop on the metal composition stops. Default 1e-6. |

## The `target` dictionary

`target` carries the elemental conservation constraints, in kilograms. For the buffered-mode entry point [`equilibrium_atmosphere`](usage.md), the dict has four keys:

```python
target = {
    'H': 1.0e20,    # total H mass [kg]
    'C': 1.0e17,    # total C mass [kg]
    'N': 1.0e17,    # total N mass [kg]
    'S': 1.0e16,    # total S mass [kg]
}
```

In this mode, CALLIOPE solves a four-equation system requiring the sum of dissolved + atmospheric mass of each element to equal the target value. Oxygen is **not** a free constraint: it is set by the user-supplied $\Delta\mathrm{IW}$ and the speciation of the H/C/N/S equilibria.

For the [authoritative-oxygen entry point](../Explanations/authoritative_oxygen.md), the dict has a fifth key:

```python
target = {
    'H': 1.0e20,    # total H mass [kg]
    'C': 1.0e17,
    'N': 1.0e17,
    'S': 1.0e16,
    'O': 1.4e21,    # total O mass [kg]
}
```

CALLIOPE then solves a five-equation system for the four primary pressures plus $\Delta\mathrm{IW}$; the value in `ddict['fO2_shift_IW']` is ignored.

You can build the four-key `target` two ways:

- `get_target_from_params(ddict)`: derives it from `hydrogen_earth_oceans`, `CH_ratio`, `nitrogen_ppmw`, `sulfur_ppmw`. Used when you specify the planet's bulk composition as an inventory.
- `get_target_from_pressures(ddict)`: derives it from `<species>_initial_bar` by computing the implied dissolved + atmospheric masses at $t=0$. Used when you want to specify the planet by its initial atmospheric composition.

The PROTEUS-side `volatile_mode` config option switches between these two paths. For the authoritative-O mode, the caller is responsible for supplying the O budget alongside the H/C/N/S targets.

## Solver tuning options

Optional keyword arguments to `equilibrium_atmosphere()`:

| Argument | Default | Meaning |
|---|---|---|
| `rtol` | `1e-5` | Relative mass-balance tolerance. A root is accepted if every element closes to $\max(\text{rtol} \cdot \text{budget}, 10\,\mathrm{kg})$. |
| `atol` | `1e10` | Absolute tolerance \[kg\] of the looser test that a [fallback state](../Explanations/mass_balance.md#no-root-and-fallback) must pass. PROTEUS uses `mass_thresh` ($10^{16}$ kg). |
| `xtol` | `1e-8` | Relative tolerance on partial-pressure updates passed to `fsolve`. |
| `nsolve` | `1500` | Maximum function calls or iterations per `fsolve` / `trust-constr` invocation. |
| `nguess` | `7500` | Maximum number of attempts: the start in $\ln p$, then random restarts. |
| `p_guess` | `None` | Optional dict `{'H2O': p, 'CO2': p, 'N2': p, 'S2': p}` \[bar\], with a key for each included noble gas, used as the first start. PROTEUS warm-starts from the previous-iteration partial pressures via this argument. |
| `opt_solver` | `True` | If `True`, alternate between `fsolve` and `trust-constr` on failure. If `False` (PROTEUS default), use `fsolve` only. |
| `hide_warnings` | `True` | Suppress the `RuntimeWarning`/`UserWarning` floods from `scipy` when the solver evaluates physically nonsensical guesses. |
| `print_result` | `True` | If `True`, log the final partial pressures at INFO level. PROTEUS sets this to `False`. |

A result with `fallback` True misses the tolerance of an element. Check the warning and the residuals before you use it.

## Next step

Now you know what to put in. See [Usage](usage.md) for the calling patterns, or jump straight to the [First run tutorial](../Tutorials/firstrun.md) for a full walkthrough.
