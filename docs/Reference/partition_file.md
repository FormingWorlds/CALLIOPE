# Metal reservoir and partition file

With `metal_mass` above zero, `equilibrium_atmosphere` and `equilibrium_atmosphere_authoritative_O` add a metal reservoir in equilibrium with the melt. The element balance of H, C, N and S gains a core term $D_i M_\mathrm{metal} w_i^\mathrm{melt}$, with $D_i$ the mass-basis metal over melt partition coefficient. O and Si in the metal are set by a mass fraction or by their exchange reaction. The partition laws come from a TOML file; CALLIOPE ships a placeholder file. The validation cases are on the [metal reservoir validation page](../Validation/metal.md).

This page has 5 parts:

- [Inputs in `ddict`](#inputs-in-ddict): the keys, the checks before the first pass, the placeholder warning, the fixed point on the metal composition, and dIW, the IW buffer and the masses from the caller;
- [Outputs](#outputs);
- [File schema](#file-schema): the fields of a partition file;
- [Placeholder laws](#placeholder-laws): the laws that come with CALLIOPE;
- [Named laws and the core split](#named-laws-and-the-core-split): the registry, `split_core_mantle` and `partition_table`.

## Inputs in `ddict`

| Key | Unit | Default | Meaning |
|---|---|---|---|
| `metal_mass` | kg | absent (no metal) | Mass of the metal that equilibrates with the present melt; 0 is the solve without metal; above 0 needs melt (`Phi_global` above 0) |
| `P_eq`, `T_eq` | GPa, K | required | Pressure and temperature of the metal-melt equilibrium |
| `dIW_eq_mode` | | `'parameter'` | `'parameter'` reads `dIW_eq`; `'from_FeO'` uses $2\log_{10}(x_\mathrm{FeO}/x'_\mathrm{Fe})$ with ideal activities, $x_\mathrm{FeO}$ on the single-cation basis of the melt and $x'_\mathrm{Fe}$ over the metal without H and C (needs FeO above 0) |
| `dIW_eq` | log10 units | required for `'parameter'` | Oxygen fugacity of the equilibrium relative to the iron-wustite buffer |
| `O_mode_core`, `Si_mode_core` | | `'fixed'` | `'fixed'` reads `w_O_core`, `w_Si_core`; `'partition'` uses the exchange $K_D$ of the file (for Si also a mole-basis $D$ law) at the dIW of each pass |
| `w_O_core`, `w_Si_core` | mass fraction | 0 | Metal O and Si in `'fixed'` mode, and the start metal of the passes in `'partition'` mode; at least 0, each and their sum below 1 |
| `silicate_oxides` | wt% | KLB-1 (7 major oxides, Takahashi (1986)[^cite-takahashi1986]) | Melt composition for the mole basis of $D$; sums to 95-101 wt% and is used as given, not normalised; Si `'partition'` needs SiO2 above 0 |
| `silicate_nbo_t` | | 2.6 | NBO/T of the melt |
| `partition_table` | | packaged placeholder (key absent or `None`) | A table from `calliope.metal.partition_table` or `load_partition_table`; the only way a law reaches the metal reservoir. `partition_table(laws={'S': name})` puts a registered law into the table ([Start here](../How-to/partition_laws_start.md#use-the-same-law-in-the-metal-reservoir)) |
| `tol_w_core` | | 1e-6 | Relative stop of the fixed point on each metal mass fraction, above 0 and below 1 |

### Checks before the first pass

Every key of the table above except `partition_table` is checked before the first solve. A value of the wrong type, NaN, infinity or a value out of range raises `ValueError` naming the key. With `metal_mass` above zero, `P_eq`, `T_eq` and, in `'parameter'` mode, `dIW_eq` are required.

`calliope.metal.check_partition_table(table, elements)` checks `partition_table` once per solve, before the first pass and before any warning of the metal reservoir. `elements` are the elements whose laws the solve uses: H, C, N and S, and O or Si in `'partition'` mode. The check raises `PartitionTableError` with the element and the field when:

- `table` is not None and not a dict (`False`, `0` or `''` included), or its `meta` table is missing or has no `placeholder` that is true or false (an empty dict fails here);
- an element has no law, or its entry does not carry `element` set to that element (a law of another element, or an entry built by hand without `element`);
- O has an entry that is not `exchange_KD`, or Si has an entry that is neither `exchange_KD` nor a `log10_linear` $D$ law on the mole basis over single cations with `e` 0, no `eps` and `d` times `dIW_factor` at most 0 (the root count of [O and Si exchange](#o-and-si-exchange) belongs to the core split, not to this check);
- an entry lacks a range field, or a `log10_linear` or exchange entry lacks `eps` (reported as missing), or a field breaks the rules of a partition file ([File schema](#file-schema));
- `P_range_GPa` is not 2 values, or `T_range_K` or `dIW_range` is neither `None` nor 2 values. A loaded table holds `None` for an unknown T or dIW range, so write `None` in a table that you build by hand, not `[]`.

The check does not change the table and does not read `covariance`. A callable law is checked as `check_law` checks it: its function, `basis`, `silicate_basis`, ranges, `source`, `doi` and `placeholder`; its other keys are not checked. A number may be a numpy scalar, and a range a 1-D numpy array of 2 values.

### Placeholder warning

A placeholder law is a law that CALLIOPE uses until a better one replaces it. Each law entry carries a `placeholder` flag, true or false:

- `load_partition_table` sets the flag of each law from the `meta` table of the file, unless the law has its own `placeholder` field.
- A law keeps its flag when you take it with `get_law`, when you pass that entry or its name to `partition_table`, and when you register a copy of it under a new name. A copy of a packaged law that you change keeps `placeholder = true` until you set it to false.
- A law that you give to `register_law` or `partition_table` without the flag, a callable law included, gets `placeholder = false`.

The solve warns for the laws that it uses whose entry has `placeholder = true`; an entry without the flag, also one built by hand, is not a placeholder. The `placeholder` of the `meta` table of a partition table does not decide, so changing it on a loaded table has no effect on the warning. When all laws used are placeholders, the warning reads "the metal partition laws are placeholders"; when only some are, it names them. The solve logs each of these warnings once per process.

### The fixed point on the metal composition

The solve runs a fixed point: it evaluates $D$ on the metal and melt of the previous pass with the O and Si of the present pass, solves at fixed $D$, and stops when each metal mass fraction moves by at most `tol_w_core` of its value plus 1e-15 (at most 30 passes). A partitioned O or Si moves by $1/(1 - s)$ of its exchange step, with $s$ the secant slope of the exchange value against the metal value of the last 2 passes when $s < 0$, and 1 otherwise: with dIW from FeO, more metal Si raises dIW and lowers the exchange Si, and whole steps alternate about the solution; with O and Si both partitioned each secant also holds the move of the other element. The moves of a pass are halved until they take at most half of the iron left in the metal. A first exchange from pure Fe metal may leave no iron (Si at 4800 K with dIW from FeO, x_Si 1.10); the pass then takes its step, and with O and Si at 5000 K the halving keeps the metal in the range of the laws. An exchange that leaves no iron and does not fall from the previous pass raises `ValueError` naming the partitioned elements and their mode fields: no fixed point was reached from the start metal (`w_O_core`, `w_Si_core`), and another start metal can reach one; with Si from FeO at 6500 K the sum stays above 1 for 2 passes while it falls to its fixed point. This refusal is a stop rule, not a proof that no metal with iron solves the exchange; with dIW from FeO and the input of the worked example on the [metal reservoir page](../Explanations/metal.md#worked-example) (`metal_mass` 1.94e24 kg, P_eq 50 GPa, KLB-1 melt), O and Si both partitioned converge at 5500 K and raise this `ValueError` at 6000, 6500, 7000 and 7500 K. O alone partitioned converges up to 8480 K, ends at the 30-pass cap with `RuntimeError` from 8490 to 9700 K, and raises the `ValueError` from 9720 K (at 9720, 9740, 9780 and 9800-10000 K; other solves between 9710 and 9790 K ran longer than 300 s). For O alone in a metal of Fe and O, the exchange asks for $x_\mathrm{O} = K_D(\mathrm{O})\,x_\mathrm{FeO}/(1 - x_\mathrm{O})$, which has a root only while $K_D(\mathrm{O})\,x_\mathrm{FeO} \le 1/4$ (here up to 9470 K); the passes stop converging already at $K_D(\mathrm{O})\,x_\mathrm{FeO} = 0.228$. For these elements the stop reads the whole step. A law whose $D$ or $K_D$ is beyond the float range raises `ValueError` that names the law and gives its P, T and dIW; an O and Si exchange that is not finite raises its own `ValueError`. The dIW term of each pass uses the metal before the O and Si of that pass move, one pass behind, which is below `tol_w_core` at convergence. `tol_w_core` bounds the last step of the passes, not the error of the result; when the passes contract slowly the error can be larger than the last step. The metal takes the H, C, N and S of the melt in proportion to `metal_mass`, so the caller sets `metal_mass` to the metal that equilibrates with the present melt.

### dIW, the IW buffer and the masses from the caller

`dIW_eq` and the `'from_FeO'` dIW enter only the partition laws and the O and Si exchange, and neither is converted to an absolute fO2. The IW buffer of the solve (`fO2_model`) turns `fO2_shift_IW` into the absolute fO2 of the gas and melt chemistry. It reaches the metal through the metal and melt composition that the solve returns, so a solved `'from_FeO'` dIW changes with the buffer, and with it the $D$ of each law with a dIW term; the $D$ of a law with a composition term or a mole basis changes with the buffer in either mode. With a fixed composition the dIW is the same on every buffer.

The metal O comes from the silicate FeO, not from the volatile O budget: in the authoritative-O solve the O of gas and melt, less the [O from the silicate](../Explanations/melt_oxygen.md), closes on the O budget, and `O_kg_core` is reported apart. CALLIOPE does not hold the silicate FeO reservoir; the caller applies the exchange from `n_FeO_exchange`. `metal_mass` is held fixed while Fe moves into or out of the metal.

`M_mantle` and `metal_mass` come from the caller. Inside PROTEUS `M_mantle` is the mantle mass that its interior steps set ([code architecture](../Explanations/code_architecture.md#structurepy)). PROTEUS does not pass `metal_mass`, so its runs have no metal reservoir. A caller that takes `M_mantle` from a structure model takes the metal from the same model: `metal_mass` is the part of its core that equilibrates with the present melt.

## Outputs

| Key | Unit | Meaning |
|---|---|---|
| `<e>_kg_core` | kg | Element mass in the metal, for H, C, N, S, O and Si |
| `w_<e>_core` | mass fraction | Element mass fraction of the metal |
| `<e>_D_metal` | | Mass-basis $D$ of H, C, N and S in the last pass |
| `<e>_D_out_of_range` | | 1 when the law of the element runs outside its (P, T, dIW) range or on an unknown range; O and Si only in `'partition'` mode |
| `dIW_eq` | log10 units | dIW of the equilibrium in the last pass |
| `n_FeO_exchange`, `FeO_kg_exchange` | mol, kg | Silicate FeO taken by the metal, $n_\mathrm{O} - 2 n_\mathrm{Si}$ of the metal (FeO = Fe + O takes 1 FeO per O; SiO$_2$ + 2 Fe = Si + 2 FeO gives back 2 per Si); negative when the metal returns FeO |
| `n_FeO_silicate` | mol | FeO of the melt, from `M_mantle * Phi_global` and the FeO of `silicate_oxides` |
| `FeO_exchange_out_of_range` | | 1 when the exchange is more than 10 % of the melt FeO, in either sign; the melt FeO and `dIW_eq` of the solve do not follow the exchange |

With `metal_mass` equal to 0 the result carries only `<e>_kg_core` = 0 for H, C, N and S; the other keys above come with `metal_mass` above zero. `<e>_kg_total` stays gas plus melt and excludes the core; the bulk inventory of H, C, N or S is `<e>_kg_total + <e>_kg_core`. The metal O comes from the rock, so it is no part of the O budget; `O_kg_total` is the O of gas and melt less `O_kg_from_silicate`. A law outside its range, the `'partition'` mode and an exchange above 10 % of the melt FeO each log a warning once per process.

## File schema

The file has `schema_version = 1`, a `[meta]` table with a non-empty `name` and a boolean `placeholder`, and one table for each element that it gives a law for, out of H, C, N, S, O and Si. A file can hold some of the elements; the metal reservoir raises `PartitionTableError` that names the missing elements when its table has no law for H, C, N or S, or for O or Si in `'partition'` mode. A law is

$$
\log_{10} D = a + \frac{b}{T} + c\,\frac{P}{T} + d \cdot \mathrm{dIW\_factor} \cdot \Delta\mathrm{IW} + e\,(\mathrm{NBO/T}) + \sum_j \varepsilon_j \log_{10}(1 - X_j)
$$

with $T$ in K, $P$ in GPa, NBO/T the ratio of non-bridging O to tetrahedral cations of the melt, and $X_j$ the mole fraction of element $j$ over the metal without H and C, $x'_j = N_j / \sum_{k \ne \mathrm{H,C}} N_k$ (Tagawa et al. (2021)[^cite-tagawa2021], Methods Eq. 4, p. 5). Fischer et al. (2020, p. 8744)[^cite-fischer2020] fit $X_\mathrm{O}$ and $X_\mathrm{S}$ as mole fractions in metal without H and do not name the elements of the denominator; $x'$ is the choice of CALLIOPE, the metal basis of the H law. The O and Si exchange uses the same $x'$ in the metal and the single-cation basis in the melt, as the fO2 path of the Tagawa et al. (2021)[^cite-tagawa2021] multi-stage model (p. 6).

| Field | Values | Meaning |
|---|---|---|
| `form` | `log10_linear` for H, C, N, S; `exchange_KD` for O; `exchange_KD` or a mole-basis `log10_linear` $D$ for Si | The law above, or the exchange $K_D$ of O and Si |
| `quantity` | `D` or `K_D` for `log10_linear`; `K_D` for `exchange_KD` | What the source fits; a `log10_linear` law always gives $D$ in `basis` (the dIW term of a $K_D$ fit carries the conversion) |
| `basis` | `mass`, `mole`, `mole_xprime_noHC`; `mole` for `exchange_KD` | Metal basis of $D$; `mole_xprime_noHC` is the mole fraction over the metal without H and C |
| `silicate_basis` | `single_cation` | Melt basis of a mole-basis law (not read for `mass`) |
| `a`, `b`, `c`, `d`, `e`, `dIW_factor` | finite numbers | Coefficients of the law; an `exchange_KD` law uses a, b and c only, with d and e 0 and `dIW_factor` 1 |
| `f`, `log10_C_S` | finite numbers, optional | Add $f \log_{10} X_\mathrm{FeO} - \log_{10} C_\mathrm{S}$, with $X_\mathrm{FeO} = x'_\mathrm{Fe}\,10^{\Delta\mathrm{IW}/2}$ of the metal and dIW (`mass_D`; dIW above $-2\log_{10} x'_\mathrm{Fe}$ raises `ValueError`); without the keys the law has no such terms; refused for O and Si |
| `eps` | table of element to number | The $\varepsilon_j$ terms; empty for `exchange_KD` |
| `covariance` | empty, or a square matrix | Covariance of a, b, c, d, e and the eps terms in name order; symmetric and positive semidefinite; stored, not used by the solve |
| `P_range_GPa`, `T_range_K`, `dIW_range` | `[low, high]` | Range of the source data, P and T at 0 or above; an empty T or dIW range in a file means unknown, and every use is flagged out of range; a loaded table holds `None` for it |
| `P_unit` | `GPa` | Pressure unit |
| `source`, `doi` | non-empty strings | Origin of the law |
| `placeholder` | `true` or `false`, optional | Marks the law as a placeholder; `load_partition_table` sets it from `[meta]` when absent |

`load_partition_table` raises `PartitionTableError` (a `ValueError`) that names the element and field of a value that breaks the schema or that the evaluator of the element does not read, and the keys of an element table outside the fields above.

## Placeholder laws

The packaged file `src/calliope/data/partition_coefficients_placeholder.toml` has `placeholder = true` in its `[meta]` table, so each of its laws is a placeholder. [Placeholder warning](#placeholder-warning) describes the warning of a solve that uses them.

| Element | Law | Range of the source data | Note |
|---|---|---|---|
| H | Tagawa et al. (2021)[^cite-tagawa2021] Eq. 2, $K_D$ on the metal without H and C | 30-60 GPa, 3080-4560 K, dIW -1.33 to -0.88 | |
| C | Fischer et al. (2020)[^cite-fischer2020] Eq. 1, mass basis, with O and S interaction terms | 1-59 GPa, 1618-5200 K, dIW -3.9 to -0.53 | |
| N | Line in dIW through $D_N$ = 1 at dIW -4 and 39 at dIW -1, the 20 GPa, 3000 K column of Suer et al. (2023)[^cite-suer2023] Table 1 | 20 GPa, 3000 K, dIW -4 to -1 | The 5 GPa, 2000 K column gives 5 and 265 at the same dIW; Table 1 has no N value at 60 GPa |
| S | Line in dIW through $D_S$ = 10 at dIW -4 and 173 at dIW -1, the 60 GPa, 4000 K column of Suer et al. (2023)[^cite-suer2023] Table 1 | 60 GPa, 4000 K, dIW -4 to -1 | The oxidized column spans dIW -1 to about +1.3; the line uses -1 |
| O | Exchange $K_D$ of Tagawa et al. (2021)[^cite-tagawa2021] SI Table 3, a fit to the high-pressure data that the table cites | 35-74 GPa; T and dIW unknown | Always flagged out of range; SI Table 3 states no basis, and the source papers of its data are not read for it |
| Si | As O | 35-74 GPa; T and dIW unknown | Always flagged out of range |

Suer et al. (2023)[^cite-suer2023] give an uncertainty of up to 20 % on their Table 1 values. In `'partition'` mode O and Si use ideal activities in metal and melt. Badro et al. (2015)[^cite-badro2015] fit their Si law together with activity coefficients from interaction parameters; leaving those terms out changes $D_\mathrm{Si}$ by about an order of magnitude at the end of their accretion paths, so the Si mode gives a first estimate, not a calibrated value.

## Named laws and the core split

`calliope.metal.get_law(element, name)` returns a law by name; `law_names(element)` lists the names held. The packaged names:

| Element | Name | Law |
|---|---|---|
| H | `tagawa2021_eq2` | the H law above |
| C | `fischer2020_eq1` | the C law above |
| N | `suer2023_line` | the N law above |
| S | `suer2023_line` | the S law above |
| O | `fischer2015_t2` | exchange law of Fischer et al. (2015)[^cite-fischer2015] Table 2 (p. 184): a 0.6, b -3800, c 22; mole basis, single-cation silicate; 5-100 GPa, 2073-5700 K, dIW -4.04 to -0.59 (fit rows of supplement Table A3); covariance of supplement Table A8; used only by `exchange` |
| Si | `fischer2015_t2` | exchange law of Fischer et al. (2015)[^cite-fischer2015] Table 2: a 1.3, b -13500, c 0; 6-100 GPa, 2273-5700 K, dIW -4.04 to -0.59; covariance of supplement Table A7; used only by `exchange` |
| S | `suer2017_eq7` | Suer et al. (2017)[^cite-suer2017] Eq. 7 with log10 in every term: a -3.50, b 3000, c 33 (Table 3), f 1, `log10_C_S` -5.372 (Fig. 6, pyrolite), eps O 14; mole basis (their Eq. 1), single-cation melt basis assumed; 1-91 GPa, 1873-4100 K (p. 91), dIW -1.7 to -1.0 (p. 90) |

The file `partition_coefficients_placeholder.toml` holds the first 4 laws. The file `partition_laws_core.toml` holds `suer2017_eq7` and the 2 `fischer2015_t2` laws.

`calliope.metal.register_law(element, name, law, ...)` adds a law of H, C, N or S under a new name. The core split takes it by name; for the metal reservoir, see [Use a registered law in the metal reservoir](#use-a-registered-law-in-the-metal-reservoir). The guide [Add a partition law to the core split](../How-to/core_split_law.md) shows both kinds of law in full.

| Argument | Rule |
|---|---|
| `element` | H, C, N or S; O and Si raise `PartitionTableError` |
| `name` | a non-empty name not yet held for the element; `replace=True` stores the law over a registered law of the same name; a packaged law cannot be replaced |
| `law` | a `log10_linear` entry of a loaded partition file, or a function `f(p_gpa, t_k, d_iw, x_metal, x_silicate, nbo_t)` that returns $\log_{10} D$ |
| `basis`, `silicate_basis` | function only: the metal basis of $D$ (`mass`, `mole`, `mole_xprime_noHC`) and, for a mole basis, `single_cation` |
| `P_range_GPa`, `T_range_K`, `dIW_range` | function only: the ranges of the source data; an empty T or dIW range is unknown |
| `source`, `doi` | function only: non-empty strings |

The arguments of a function law:

| Argument | Holds | Unit |
|---|---|---|
| `p_gpa`, `t_k`, `d_iw` | pressure, temperature and $\Delta\mathrm{IW}$ of the point | GPa, K, log10 units |
| `x_metal` | mole fractions of the light elements of the metal over the metal without H and C ($x'$ basis); Fe is not in the dict, it is the rest, $x'_\mathrm{Fe} = 1 - \sum x'_j$ over the elements other than H and C | none |
| `x_silicate` | oxide mole fractions of the melt on the single-cation basis | none |
| `nbo_t` | NBO/T of the melt | none |

Rules of the registry:

- The registry keeps a checked copy of an entry, and `get_law` returns a copy of the entry. A function is kept and returned as it is, so its state is shared.
- A taken name, an unknown element or basis, O or Si, an entry field that breaks the schema (as in a partition file), or a declaration that breaks its rule raises `PartitionTableError`.
- A function that returns a value that is not a finite real number (a bool, a complex or an int past the float range included) raises `ValueError` with the law name and the point.
- A function must raise `ValueError` for a point that it cannot evaluate. The core split handles that error; inside the damped passes of the iron-rich root rule it keeps the first root. Any other exception from the function ends the split, also inside the damped passes.
- `calliope.metal.check_law(entry, element)` gives the same check for an entry passed to the split.

`calliope.core_split.split_core_mantle(bulk_kg, M_metal, M_silicate, *, dIW=None, P_eq=60.0, T_eq=4000.0, laws=None, w_fixed=None, oxides=KLB1, nbo_t=2.6, exchange=None)` returns `(core_kg, mantle_kg, flags)`.

| Input | Unit | Rule |
|---|---|---|
| `bulk_kg` | kg | bulk mass per element of H, C, N, S; finite and >= 0; O and Si raise `ValueError` |
| `M_metal`, `M_silicate` | kg | finite; `M_metal` >= 0, `M_silicate` > 0; with `M_metal` 0 no law is evaluated, the core is 0 and the mantle the bulk; with `exchange` `M_metal` > 0, and both are end masses |
| `dIW` | log10 units | required without `exchange` and refused with it (`ValueError`); finite; with a law that has an FeO term (the default S law) at most $-2\log_{10} x'_\mathrm{Fe}$ of the start metal (`w_fixed`; +0.06 for 2 wt% O, +0.11 for 2 wt% O and 3 wt% Si), else `ValueError`; below about -600 `ValueError` (X_FeO underflows) |
| `P_eq`, `T_eq` | GPa, K | finite and > 0 |
| `laws` | | law per element of `bulk_kg`, a name or a D-law entry of that element; elements not given take `tagawa2021_eq2`, `fischer2020_eq1`, `suer2023_line`, `suer2017_eq7`; `laws` itself must be a dict, and a key outside `bulk_kg` raises `ValueError`; a value that is not a law name or an entry that passes `check_law` raises `PartitionTableError` |
| `w_fixed` | kg per kg | metal mass fractions of those of H, C, N, S, O and Si that are not in `bulk_kg`, each from 0 to below 1, sum below 1; an element of `exchange` raises `ValueError` |
| `oxides`, `nbo_t` | wt%, none | a dict (another type raises `ValueError`) of the melt composition in wt% of SiO2, TiO2, Al2O3, FeO, MgO, CaO and Na2O (silicate units of the mole bases) and NBO/T; each value finite and at least 0, and another oxide raises `ValueError`; with `exchange`, `oxides` is the start silicate, used as given (not scaled to 100 wt%) and at least 95 and at most 100 wt% in sum, while without it the sum is not checked (the metal reservoir takes up to 101 wt%); the FeO of a law with `f` comes from `dIW`, $X_\mathrm{FeO} = x'_\mathrm{Fe}\,10^{\mathrm{dIW}/2}$ |

| Output | Unit | Meaning |
|---|---|---|
| `core_kg[e]`, `mantle_kg[e]` | kg | core and mantle mass of element `e`; their sum is the bulk to 1e-12 relative (plus 1e-323 kg for the round-off of a subnormal bulk) |
| `flags[e]['out_of_range']` | | 1 when the law of `e` runs outside a range or on an unknown range |
| `flags['metal']['x_light']`, `['x_S']` | | mole fractions of all light elements and of S over the whole metal |
| `flags['metal']['S_over_Fe']` | | S to Fe mole ratio of the metal |
| `flags['metal']['beyond_FeS']` | | 1 when the metal holds more S than Fe, past FeS (flag only, no clamp) |
| `flags['metal']['root_rule']` | | 1 when the damped passes of a relaxed split past FeS replaced the first root with one that holds more Fe, else 0 |
| `flags[e]['P_GPa']`, `['T_K']`, `['dIW']` | GPa, K, log10 units | distance outside each range, 0 inside, NaN for an unknown range |
| `flags['O']`, `flags['Si']` | | with `exchange`: `out_of_range`, `P_GPa`, `T_K` and `dIW` of the exchange law, at `dIW_eq` |
| `flags['balance']` | | with `exchange` only, see [O and Si exchange](#o-and-si-exchange) |
| `flags[e]['D_residual']` | | relative difference between the core mass fraction of `e` in the metal and $D$ at the returned split times its silicate mass fraction, 0 for no core mass |

Errors of the split (the [core split solver](core_split_solver.md) gives the steps):

- A bool, a string, NaN or inf as an input raises `ValueError` with the name of the input.
- Relaxed passes that leave Fe below $10^{-8}$ by mass start again as common passes.
- The split raises `ValueError` (the iron runs out) when the common passes leave Fe below $10^{-8}$, or when they do not settle after the first passes ran out of iron.
- A relaxed return with more S than Fe in moles runs up to 20000 damped passes from the start metal (20000 more evaluations of the laws when they do not settle). The split takes their root when it holds more Fe and is another metal.
- A metal composition that does not settle in 50 plain and 2 x 1000 relaxed passes, or a broken ledger, raises `RuntimeError`.

### O and Si exchange

`exchange` is a dict of `'O'` and/or `'Si'` to a law: a name of `get_law` (`fischer2015_t2`) or an entry. With it, the metal takes O and Si from the silicate in a closed Fe-O-Si balance, and `dIW` is a result ([O and Si exchange](../Explanations/core_split_exchange.md)).

| Refused | Error |
|---|---|
| `exchange` that is not a dict, is empty, or has a key other than `'O'` and `'Si'` | `ValueError` |
| a law that is not an `exchange_KD` entry of its element; for Si, a `log10_linear` $D$ law that is not on the mole basis over single cations, or that has `e` other than 0, `eps` terms, or `d` times `dIW_factor` above 0 ($\log_{10} K_\mathrm{D} = \log_{10} D + \Delta\mathrm{IW}$, so the $\Delta\mathrm{IW}$ slope of $\log_{10} K_\mathrm{D}$ is at most 1) | `PartitionTableError` naming the field |
| a `dIW` argument, an `M_metal` of 0, or an exchanged element in `w_fixed` | `ValueError` |
| `oxides` that sums below 95 or above 100 wt% (each 1e-9 relative), has cations other than Fe and Si of at most 1e-12 of its cation units, or lacks FeO or SiO2 above 0 (the rules of `oxides` without `exchange` hold too) | `ValueError`, naming the oxide where one is at fault |
| no start Fe gives the end metal (`M_metal` without its H, C, N and S and without the elements of `w_fixed`): the lowest start Fe with a balance already ends above it, or no start Fe up to the end Fe-O-Si metal plus `M_silicate` reaches it. The search is in [O and Si exchange](../Explanations/core_split_exchange.md#how-the-code-finds-the-start-fe) (from 1e-9 of the end Fe-O-Si metal; factor-10 steps, then a log bisection to a relative 1e-9) | `ValueError` |
| with O and Si exchanged and a Si slope other than 0, a returned balance whose count finds 0 roots or more than 1 root, a lowest start Fe that ends above the end metal with a balance whose count finds 0 roots or more than 1 root, or a root count past `ROOT_BOXES` (5e7 boxes). The count groups kept boxes in neighbouring rows of the logit of the moved Si share and counts the sign changes of the Si miss at up to `ROOT_SAMPLES` (4096) box centres of each group and 1 box side outside its ends; only the returned balance and that lowest start Fe are counted. The [explanation](../Explanations/core_split_exchange.md#why-the-balance-has-1-root-and-when-the-code-counts) gives the resolution | `ValueError` naming the Si law, `P_eq` and `T_eq`, and for more than 1 root each root as moved Si over start SiO2; for the lowest start Fe also `M_metal` |
| a balance residual with no sign change in its bracket | `ValueError` |
| an end silicate FeO cation fraction below `FEO_FLOOR` (1e-6), or end metal iron below `IRON_FLOOR` (1e-8 by mass) | `ValueError` |
| a law residual of the balance above `BALANCE_TOL` (1e-10, log10); an Fe, O or Si ledger, the end metal or the end silicate mass off by more than 1e-12 relative; a `D_residual` of H, C, N or S above `EXCHANGE_D_RESIDUAL_TOL` (1e-9) | `RuntimeError` |

`flags['balance']`:

| Key | Unit | Meaning |
|---|---|---|
| `dIW_eq` | log10 units | $2\log_{10}(X_\mathrm{FeO}/x_\mathrm{Fe})$ of the end state; the H, C, N and S laws read it |
| `n_O`, `n_Si` | mol | O and Si moved into the metal |
| `w_O`, `w_Si` | kg per kg | metal mass fractions of O and Si at the end, exchanged or held fixed by `w_fixed` |
| `x_FeO` | | end silicate FeO cation fraction |
| `oxides_end` | wt% | end silicate oxides over the end silicate mass, the oxides of `oxides` with FeO and SiO2 replaced |
| `M_metal_start`, `M_silicate_start` | kg | start Fe of the metal (pure Fe, without the H, C, N and S of the split) and start silicate; the end masses are `M_metal` and `M_silicate` |
| `ledger_Fe`, `ledger_O`, `ledger_Si` | | relative miss of each ledger, start minus end over start |
| `residual_O`, `residual_Si` | log10 | miss of each exchange law at the end state |

`calliope.core_split.exchange_balance(fe0, units0, feo0, sio20, log10_k, n_other=0.0, si_diw_slope=0.0, count_roots=True)` solves the balance alone for given $\log_{10} K_\mathrm{D}$: start metal Fe, silicate cation units, FeO and SiO2 in mol, `log10_k` a dict of `'O'` and/or `'Si'` to $\log_{10} K_\mathrm{D}$, `n_other` the mol of S and N in the metal and of an O or Si held by `w_fixed`. `si_diw_slope` is the slope of $\log_{10} K_\mathrm{D}(\mathrm{Si})$ in $\Delta\mathrm{IW}$: 0 for an `exchange_KD` law, $1 + d \cdot$ `dIW_factor` for a mole-basis $D$ law of Si; at most 1; `count_roots=False` skips the root count. It returns the moved and end moles, the mole fractions, `dIW` and the residuals. An input outside its domain (FeO plus SiO2 that leave no other cation in `units0` included), a residual with no sign change in its bracket, a balance with more than 1 root, or a root count that finds no root or goes past `ROOT_BOXES` raises `ValueError`; a residual above `BALANCE_TOL` raises `RuntimeError`.

### Use a registered law in the metal reservoir

The metal reservoir does not read the registry. `calliope.metal.partition_table(laws=None, path=None)` returns the table of a partition file with your laws in place, for `ddict['partition_table']` ([Start here](../How-to/partition_laws_start.md#use-the-same-law-in-the-metal-reservoir)).

| Argument | Rule |
|---|---|
| `laws` | a dict of element (H, C, N or S) to a law name of `get_law` or a law entry, which `check_law` checks; the other elements keep the law of the file; O and Si take the laws of the file |
| `path` | a partition file; None reads the packaged file |

Each law keeps its `placeholder` flag ([Placeholder warning](#placeholder-warning)). A name that is not held, an element other than H, C, N and S, a law of another element or form, `laws` that is not a dict, or a file that breaks the schema raises `PartitionTableError`. A table built by hand from `load_partition_table` and `get_law` works the same way.

[^cite-takahashi1986]: E. Takahashi, *[Melting of a dry peridotite KLB-1 up to 14 GPa: implications on the origin of peridotitic upper mantle](https://doi.org/10.1029/JB091iB09p09367)*, Journal of Geophysical Research: Solid Earth, 91(B9), 9367-9382, 1986. [SciX](https://scixplorer.org/abs/1986JGR....91.9367T/abstract).
[^cite-tagawa2021]: S. Tagawa, N. Sakamoto, K. Hirose, S. Yokoo, J. Hernlund, Y. Ohishi, H. Yurimoto, *[Experimental evidence for hydrogen incorporation into Earth's core](https://doi.org/10.1038/s41467-021-22035-0)*, Nature Communications, 12, 2588, 2021. [SciX](https://scixplorer.org/abs/2021NatCo..12.2588T/abstract).
[^cite-fischer2020]: R. A. Fischer, E. Cottrell, E. Hauri, K. K. M. Lee, M. Le Voyer, *[The carbon content of Earth and its core](https://doi.org/10.1073/pnas.1919930117)*, Proceedings of the National Academy of Sciences, 117, 8743-8749, 2020. [SciX](https://scixplorer.org/abs/2020PNAS..117.8743F/abstract).
[^cite-suer2023]: T.-A. Suer, C. Jackson, D. S. Grewal, C. Dalou, T. Lichtenberg, *[The distribution of volatile elements during rocky planet formation](https://doi.org/10.3389/feart.2023.1159412)*, Frontiers in Earth Science, 11, 1159412, 2023. [SciX](https://scixplorer.org/abs/2023FrEaS..1159412S/abstract).
[^cite-badro2015]: J. Badro, J. P. Brodholt, H. Piet, J. Siebert, F. J. Ryerson, *[Core formation and core composition from coupled geochemical and geophysical constraints](https://doi.org/10.1073/pnas.1505672112)*, Proceedings of the National Academy of Sciences, 112, 12310-12314, 2015. [SciX](https://scixplorer.org/abs/2015PNAS..11212310B/abstract).
[^cite-suer2017]: T.-A. Suer, J. Siebert, L. Remusat, N. Menguy, G. Fiquet, *[A sulfur-poor terrestrial core inferred from metal-silicate partitioning experiments](https://doi.org/10.1016/j.epsl.2017.04.016)*, Earth and Planetary Science Letters, 469, 84-97, 2017. [SciX](https://scixplorer.org/abs/2017E%26PSL.469...84S/abstract).
[^cite-fischer2015]: R. A. Fischer, Y. Nakajima, A. J. Campbell, D. J. Frost, D. Harries, F. Langenhorst, N. Miyajima, K. Pollok, D. C. Rubie, *[High pressure metal-silicate partitioning of Ni, Co, V, Cr, Si, and O](https://doi.org/10.1016/j.gca.2015.06.026)*, Geochimica et Cosmochimica Acta, 167, 177-194, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.167..177F/abstract).
