# Oxygen fugacity

CALLIOPE parameterises the redox state of the magma ocean through the oxygen fugacity $f_{\mathrm{O}_2}$ at the surface, expressed in $\log_{10}$ units relative to the iron-wüstite (IW) mineral buffer:

$$
\Delta\mathrm{IW} \equiv \log_{10} f_{\mathrm{O}_2} - \log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T).
$$

A difference of 1 in $\log_{10}$ units is called 1 dex, a factor of 10 in $f_{\mathrm{O}_2}$.

Under the buffered-mode entry point [`equilibrium_atmosphere`](mass_balance.md), the user supplies `fO2_shift_IW = ` $\Delta\mathrm{IW}$ as a scalar input and CALLIOPE computes the absolute $\log_{10} f_{\mathrm{O}_2}$ at $T = T_\mathrm{magma}$ by adding the buffer value to the shift. Under the [authoritative-oxygen mode](authoritative_oxygen.md), $\Delta\mathrm{IW}$ is instead a solver unknown that closes the system against a user-supplied total oxygen mass. Both modes share the parameterisations, conventions, and chemistry channels documented on this page; they differ only in whether $\Delta\mathrm{IW}$ is an input or an output.

## The IW mineral buffer

Iron in equilibrium with wüstite (FeO) in the presence of O$_2$ obeys

$$
\mathrm{Fe} + \tfrac{1}{2}\,\mathrm{O_2} \rightleftharpoons \mathrm{FeO},
$$

which fixes a single curve $\log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T)$ in $T$-$f_{\mathrm{O}_2}$ space. CALLIOPE supports three parameterisations of this curve, and `sastre27`, an extension of the first above 100 GPa ([below](#the-iw-buffer-above-100-gpa-sastre27)).

### Hirschmann (2021)[^cite-hirschmann2021], `hirschmann` (default)

An empirical fit to a thermodynamic model of iron coexisting with wüstite of equilibrium stoichiometry $\mathrm{Fe}_{1-y}\mathrm{O}$, valid from 1000 to 3000 K and from 1 bar to 100 GPa. Hirschmann (2021)[^cite-hirschmann2021] finds that the IW buffer computed from the JANAF properties of stoichiometric FeO is too reducing, by 1.1 dex at 1000 K and 0.2 dex at 3000 K. The `fischer` law below rests on JANAF properties too: at 1 bar the Hirschmann fit lies $0.92$ dex above it at 1000 K and $0.39$ dex above it at 3000 K. The fit (their Table 1) is

$$
\log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T, P) = a + b\,T + c\,T \ln T + \frac{d}{T},
\qquad m = m_0 + m_1 P + m_2 P^2 + m_3 P^3 + m_4 P^{1/2},
$$

for each parameter $m \in \{a, b, c, d\}$, with $P$ in GPa. Separate coefficient sets apply in the fcc/bcc and hcp iron fields (fcc and bcc are the cubic phases of iron at low pressure, hcp the hexagonal phase at high pressure), divided by $P_\mathrm{GPa} = -18.64 + 0.04359\,T - 5.069 \times 10^{-6}\,T^2$ (their Eq. 18). CALLIOPE evaluates this boundary at $T$ held to 1000-4300 K: the parabola falls below 1 bar under about 451 K and above about 8148 K, which would otherwise put the 1 bar buffer on the hcp branch. The boundary is unchanged between the calibration floor (1000 K) and the parabola's vertex (4300 K, 75 GPa).

Implemented as `OxygenFugacity.hirschmann(T, P_bar=1.0)`. The `OxygenFugacity('hirschmann')` dispatcher evaluates the buffer at the 1 bar reference, like the other two buffers, so that $\Delta\mathrm{IW}$ keeps the same meaning. To get the buffer at a given pressure, call the method directly with `P_bar`. Below 1000 K and above 100 GPa the fit is an extrapolation that the paper advises against. Above 3000 K it is not calibrated, though the paper finds that it extrapolates smoothly; magma-ocean runs hotter than 3000 K use the default buffer outside its calibrated range. Above 30 to 50 GPa, the effects of FeO metallisation and low-spin Fe$^{2+}$ are not included, so the buffer there should be treated as a metastable reference.

### Fischer et al. (2011)[^cite-fischer2011], `fischer`

The 1 bar part of a P-T polynomial. Fischer et al. (2011)[^cite-fischer2011] calculate the 1 bar Fe-FeO curve of their Fig. 6 from Chase (1998)[^cite-chase1998] and add the pressure integral of their Eq. 2. Their supplementary Table S2 lists the result from 1000 to 2500 K and 0 to 200 GPa, with a polynomial fitted from 5 to 200 GPa. CALLIOPE uses the terms of this polynomial without pressure, so its value at 1 bar lies 0.12 to 0.13 dex below the 0 GPa column of the table ([validation case](../Validation/oxygen_fugacity.md#fischer-buffer-against-table-s2)). The pressure terms are not in CALLIOPE.

$$
\log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T) = 6.44059 - \frac{28180.8}{T}.
$$

Implemented as `OxygenFugacity.fischer(T)`.

### O'Neill & Eggins (2002)[^cite-oneilleggins2002], `oneill` (legacy)

A thermochemically-constrained fit derived from low-temperature equilibrium data, expressed as Bower et al. (2022)[^cite-bower2022] Equation (7):

$$
\log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T) = \frac{2\left[-244118 + 115.559\,T - 8.474\,T \ln T\right]}{\ln(10)\, R\, T},
$$

with $R = 8.31441$ J K$^{-1}$ mol$^{-1}$. Bower et al. (2022)[^cite-bower2022] adopted this as the "IW buffer to which $f_{\mathrm{O}_2}$ is referenced". CALLIOPE retains it under the model name `oneill` (function `OxygenFugacity.oneill(T)` in `oxygen_fugacity.py`); keep it as the choice when you need to reproduce results from the older literature line.

!!! note "Choice of buffer"
    CALLIOPE defaults to Hirschmann (2021) because it accounts for the variable stoichiometry of wüstite, which the JANAF-based stoichiometric-FeO fits do not, and because it is the calibration that atmodeller's Hirschmann composite uses above 1000 K. At 1 bar the three buffers differ as follows: Hirschmann is more oxidising than Fischer from 1000 to 3000 K, the range of its calibration, by $0.73$ dex at $T = 1500$ K, $0.60$ dex at 2000 K, $0.49$ dex at 2500 K and $0.39$ dex at 3000 K; the two curves cross near 5017 K, and above it Hirschmann is more reducing. Against O'Neill, Hirschmann is $0.22$ dex more reducing at 1500 K, $0.35$ dex more oxidising at 2000 K, and $0.95$ dex more oxidising at 3000 K. The choice therefore matters at a level of a few tenths of a dex up to about 1 dex for inferred partial pressures across most of the magma-ocean range. Fischer and O'Neill are available as `OxygenFugacity('fischer')` and `OxygenFugacity('oneill')`, or as `fO2_model='fischer'` and `fO2_model='oneill'` on a solve. See [Backend comparison](cross_backend_comparison.md) for the cross-backend comparison.

## The IW buffer below the wüstite stability limit

What does $\Delta\mathrm{IW}$ measure when the surface is too cool for wüstite to be stable? Below Chaudron's point, where iron, wüstite and magnetite (Fe$_3$O$_4$) coexist, wüstite breaks down to iron and magnetite, so iron with wüstite is a metastable pair. CALLIOPE keeps the Hirschmann fit at every temperature, so there $\Delta\mathrm{IW}$ is measured from the metastable Fe-FeO equilibrium.

The sources place the change at different temperatures:

- 864.73 K (591.6 °C), Chaudron's point: the last row of Table 4 of Vallet & Carel (1989)[^cite-valletcarel1989].
- 838 K (565 °C): the change from the IW to the IM buffer in Table 1 of Frost (1991)[^cite-frost1991].

The 833 K of O'Neill & Pownceby (1993)[^cite-oneillpownceby1993] is the lower end of the temperature range of their Fe-FeO fit (Eq. 8a), not a stability limit. At the 7 temperatures of Vallet & Carel Table 4, from 865 to 1000 K, the Hirschmann fit lies within 0.08 dex of all 3 sources.

The stable reference below the limit is iron with magnetite, the iron-magnetite (IM) buffer. The table gives how far the IM buffer lies below the Hirschmann fit at the same temperature:

| $T$ (K) | IM of Frost (1991), Table 1 | IM from Fe$_3$O$_4$ of Chase (1998), [table Fe-032](https://janaf.nist.gov/tables/Fe-032.txt) |
|---|---|---|
| 700 | 0.18 dex | 0.30 dex |
| 600 | 0.42 dex | 0.60 dex |

Frost's IM line crosses the Hirschmann fit at 802 K, and between 802 and 838 K it lies up to 0.06 dex above the fit. Frost derives the IM line from the quartz-iron-fayalite (QIF) and fayalite-magnetite-quartz (FMQ) lines of his table, $\log_{10} K_\mathrm{IM} = \tfrac{1}{4}(\log_{10} K_\mathrm{FMQ} + 3 \log_{10} K_\mathrm{QIF})$ (Table 1, note 3, p. 5). The Chase column uses $\log_{10} f_{\mathrm{O}_2}^\mathrm{IM} = -\tfrac{1}{2}\log_{10} K_f$, with $K_f$ the formation constant of Fe$_3$O$_4$ from 3 Fe and 2 O$_2$.

For example, $\Delta\mathrm{IW} = -2$ at 700 K gives $\log_{10} f_{\mathrm{O}_2} = -34.67$. This is 1.82 dex below the IM buffer of Frost, or 1.70 dex below that of Chase.

### Where CALLIOPE evaluates the buffer below 1000 K

- In PROTEUS the outgassing solve uses the larger of the magma temperature and `outgas.T_floor`, 700 K by default ([PROTEUS coupling](proteus_coupling.md)), so by default it reaches 700 K, below every value of the limit.
- A solve evaluates `OxygenFugacity(fO2_model)(T, fO2_shift)`. For `hirschmann` and `sastre27` this is the 1 bar Hirschmann fit, with no warning and no flag below 1000 K.
- A direct call `OxygenFugacity().sastre27(T, P_bar)` below 1000 K logs a warning, once per process, that the buffer is used outside its well-constrained range. `sastre27_flags` then returns flag value 1, `FLAG_T_EXTRAPOLATED` ([Limits and flags](#limits-and-flags)).

**Where this is checked.** No test pins the IM values, the limit temperatures or the crossing at 802 K. They come from Frost (1991) Table 1 and JANAF table Fe-032. `test_flags_mark_each_limit` in `tests/test_iw_pressure.py` checks that `sastre27_flags` returns `FLAG_T_EXTRAPOLATED` at 700 K.

## The IW buffer above 100 GPa: `sastre27`

How does the IW buffer behave at the base of a super-Earth magma ocean, far above the 100 GPa where the Hirschmann fit is calibrated?

The buffer `sastre27` keeps the Hirschmann fit where it is calibrated. Above that range it adds the pressure term of the reaction itself, so its slope follows the volume change of the reaction. That slope is positive up to 4 TPa ([limits](#limits-and-flags)).

The fit alone is a polynomial outside its data above 100 GPa. Its pressure slope turns negative at a pressure that falls as the temperature rises: about 300 GPa at 1000 K, 250 GPa at 2000 K, 165 GPa at 5000 K and 120 GPa at 8428 K.

### The pressure term

For Fe + 1/2 O$_2$ = FeO with pure phases, the pressure acts only on the condensed phases, because the O$_2$ standard state is the gas at 1 bar. The slope of the buffer is

$$
\frac{\partial \log_{10} f_{\mathrm{O}_2}}{\partial P} = \frac{2\,(V_\mathrm{FeO} - V_\mathrm{Fe})}{R\,T \ln 10},
$$

Here $V$ is the molar volume \[cm$^3$/mol\] at pressure $P$ \[GPa\] and temperature $T$ \[K\] (1 cm$^3$ GPa = 1000 J). Above an anchor pressure $P_a$, `sastre27` adds the integral of this slope to the Hirschmann value at $P_a$.

The volumes come from 3 sources:

- FeO: the equation of state (EOS) of Komabayashi (2014)[^cite-komabayashi2014], the EOS that the Hirschmann fit itself is built on. Its solid FeO is B1 FeO, the rock-salt crystal structure. At higher pressure FeO takes the B8 and B2 structures, which this EOS does not include.
- Iron: PALEOS (Attia et al. (2026)[^cite-attia2026], [tables](https://doi.org/10.5281/zenodo.19000315)), whose liquid iron is from Luo et al. (2024)[^cite-luo2024].
- The change from solid to liquid: the iron melting curve of Anzellini et al. (2013)[^cite-anzellini2013]. Below it the term uses solid iron and solid FeO; above it, liquid iron and liquid FeO.

### Where the pressure term is uncertain

The code has no FeO melting curve, so FeO also changes to liquid at the iron melting curve. Where the 2 curves differ, solid FeO with liquid iron would give a lower slope: by 7.5 % at 100 GPa, 6.8 % at 136 GPa and 4.9 % at 330 GPa, at the iron melting temperature.

Near the hot anchor solid iron has 2 phases: fcc (gamma iron, cubic) and hcp (epsilon iron, hexagonal). They meet the liquid at the gamma-epsilon-liquid triple point, 98.5 GPa and 3712 K (Anzellini et al. (2013)[^cite-anzellini2013]). Between the hot anchor (66.509 GPa) and that point, stable solid iron below the melting curve is fcc above the fcc/hcp line of the PALEOS iron phase diagram. The term uses hcp iron there, the only solid phase of the iron table. A 1 % larger solid iron volume where fcc is stable lowers `sastre27` by up to 0.026 dex. The shift acts from 3000 K to about 100 K above the melting curve, where the solid-to-liquid blend ends, and it stays the same at higher pressure. The volume step of iron at the fcc/hcp transition is not sourced here, so 0.026 dex is the effect per 1 % of volume step, not a bound.

Above the melting curve the term combines 2 references. The anchor value is the buffer of solid Fe and solid FeO (IW), but the slope above it uses the volumes of the liquids. The buffer of liquid Fe and liquid FeO, which Hirschmann (2022)[^cite-hirschmann2022] calls IW*, differs from IW by -0.63 to +0.66 dex at 100 GPa between 3000 and 8428 K.

**Where this is checked.** The FeO melting limit is a known limit of the [iron melting curve case](../Validation/oxygen_fugacity.md#iron-melting-curve). No test pins the fcc shift or the IW* difference.

### Anchor and blends

The anchor is $P_a$ = 100 GPa at $T \le 3000$ K, and 66.509 GPa above 3000 K.

The reason for the lower anchor is the iron phase boundary in the fit. The fit has one branch for fcc/bcc iron (the low-pressure cubic phases) and one for hcp iron (the hexagonal phase). Above 4300 K CALLIOPE holds the boundary between them at 75 GPa. There the fit has a step down (0.4 dex at 5000 K, 2.6 dex at 8000 K), the [fcc/hcp step](#the-fcchcp-step-of-the-hirschmann-fit) at the held boundary. At 66.509 GPa the fit is still on its fcc/bcc branch, so this step stays out of `sastre27`.

![The Hirschmann buffer from 50 to 150 GPa at 5 temperatures, with the step at its fcc/hcp boundary and the 2 anchor pressures](../assets/validation/iw_pressure_hirschmann_held_boundary_step.svg#only-light){ width="80%" }
![The Hirschmann buffer from 50 to 150 GPa at 5 temperatures, with the step at its fcc/hcp boundary and the 2 anchor pressures](../assets/validation/iw_pressure_hirschmann_held_boundary_step_dark.svg#only-dark){ width="80%" }

The plot shows `hirschmann` from 50 to 150 GPa: above 4300 K each line has a step down at 75 GPa, between the hot anchor (dotted) and the cold anchor (dashed). [Validation](../Validation/oxygen_fugacity.md#the-step-of-the-hirschmann-fit-at-75-gpa-above-4300-k) gives the tested values.

#### The 4 blends

Four blends remove the kinks and steps of the 2-anchor rule, of the melting curve and of the Hirschmann fit at its fcc/hcp boundary. The first 3 are C1 smoothsteps: the value and the slope stay continuous. The fcc/hcp blend is a C2 smoothstep, which also keeps the curvature continuous. It is C2 because the part above the hot anchor starts from the slope of this blend. It starts at 1000 K, where it leaves a small step in $T$.

- The slope changes from the fit to the volume term over the 10 GPa above the anchor (`DP_ANCHOR`).
- The 2 anchors blend over 3000 to 3200 K (`T_ANCHOR_BLEND`).
- Solid changes to liquid over 200 K around the melting curve (`DT_MELT`).
- From 1000 K the fcc/bcc and hcp sets of the Hirschmann fit blend over 4 GPa around its fcc/hcp boundary (`DP_FCC_HCP`).

The widths are a smoothing choice, not physics; their effect on the buffer is checked in [Validation](../Validation/oxygen_fugacity.md#continuity-and-monotonicity-of-sastre27).

### The fcc/hcp step of the Hirschmann fit

The Hirschmann fit has a step where it changes from its fcc/bcc coefficients to its hcp coefficients (their Eq. 18). Below the anchor, `sastre27` equals `hirschmann` bit for bit, also through `OxygenFugacity.sastre27(T, P_bar)`, except near this step:

- From 1000 K, `sastre27` blends the 2 coefficient sets over 2 GPa on each side of the boundary, so it has no step there. The blend changes the buffer by about 0.01 dex at most.
- Below 1000 K the boundary is held at 19.9 GPa, and `sastre27` keeps the step of the fit. It is a rise that grows as $T$ falls: 0.19 dex at 800 K, 0.45 dex at 600 K and 1.5 dex at 300 K. These values have flag value 1, `FLAG_T_EXTRAPOLATED` (see [Limits and flags](#limits-and-flags)).
- Above 4300 K the boundary is held at 75 GPa, above the hot anchor, so that step does not reach `sastre27` ([Anchor and blends](#anchor-and-blends)).

Between 3000 and about 3162 K the blend window covers the hot anchor, and every value above the anchor blend moves by up to 0.013 dex. [Validation](../Validation/oxygen_fugacity.md#continuity-and-monotonicity-of-sastre27) gives the tested bounds, including the step in $T$ of at most 0.0090 dex at 1000 K.

### Limits and flags

`calliope.iw_pressure.sastre27_flags(T, P)` returns a bit mask per point, with $P$ in GPa; `OxygenFugacity.sastre27_flags(T, P_bar)` gives the same mask with $P$ in bar. `sastre27` still returns a value at every flagged point, and the first flagged value of a process logs one warning.

- 1, `FLAG_T_EXTRAPOLATED`, $T < 1000$ K or $T > 3000$ K: the Hirschmann fit is extrapolated in $T$.
- 2, `FLAG_MELT_SIDE`, $P > 136$ GPa: no melt data constrain $\Delta\mathrm{IW}$ there. The FeO to FeO$_{1.5}$ volume change of the melt is measured to about 100 GPa.
- 4, `FLAG_FE2O`, $P > 288$ GPa: Fe$_2$O is stable (Zheng et al. (2022)[^cite-zheng2022] and the earlier prediction cited there), so solid Fe + FeO is a metastable reference.
- 8, `FLAG_K14_RANGE`: the FeO volume is used above the Komabayashi database (350 GPa or 7000 K).
- 16, `FLAG_FEO_B1`: the volume term uses B1 FeO where B8 or B2 FeO is stable, above `p_feo_b1_top(T)`, the lower of the B1/B8 line of Ozawa et al. (2010)[^cite-ozawa2010] and the B1/B2 line of Ozawa et al. (2011)[^cite-ozawa2011]. The bit is clear more than 100 K (half of `DT_MELT`) above the iron melting curve, where the term has no B1 part. Where the bit is set, `sastre27` rises too slowly: from 300 to 664 GPa by 0.3 to 3.5 dex less than with B2 FeO data of Coppari et al. (2021)[^cite-coppari2021] ([field](../Validation/oxygen_fugacity.md#top-of-the-b1-feo-field), [error](../Validation/oxygen_fugacity.md#b1-feo-against-b2-feo-data-above-300-gpa)).
- 32, `FLAG_NOT_MONOTONIC`, $P > 4$ TPa: the extrapolated FeO becomes denser than iron, and the buffer can fall with pressure.
- 64, `FLAG_OUTSIDE_TABLE`: the point is above the anchor and outside the iron table (above 10 TPa, or outside 300 to 30000 K). The iron volume of the nearest table edge is used.

The bits 8, 16 and 64 apply only above the anchor in use: 100 GPa at $T \le 3000$ K and 66.509 GPa above 3000 K. The [API reference](../Reference/api/calliope.iw_pressure.md) lists the input checks.

### Example

At the base of the magma ocean of an 8.6 Earth-mass planet, 1230 GPa and 8428 K, `OxygenFugacity('sastre27').sastre27(8428.0, 1.23e7)` gives 37.85, where `hirschmann` gives -14455. Its flag mask is 31, the sum of the bits 1, 2, 4, 8 and 16 (see [Limits and flags](#limits-and-flags)). At the Earth's core-mantle boundary, 136 GPa and 5000 K, it gives 13.78 against 12.38.

**Where this is checked.** [Validation: the high-pressure buffer](../Validation/oxygen_fugacity.md#the-high-pressure-buffer-sastre27-summary-of-the-cases). The tutorial [The IW buffer at depth](../Tutorials/iw_buffer_at_depth.md) evaluates `sastre27` along a profile and reads its flags.

## Selecting the buffer

Both solver entry points take the buffer as an argument:

```python
out = equilibrium_atmosphere(target, ddict, fO2_model='fischer')
```

The same choice can be made with the `ddict['fO2_model']` key, which the lower-level helpers (`get_partial_pressures`, `atmosphere_mass`, `dissolved_mass`) also read. The rules:

- The buffer applies to the whole solve: the O$_2$ partial pressure, every modified equilibrium constant and the S$_2$ solubility use it, so a solve never mixes two buffers.
- The Dasgupta N$_2$ law is the exception. It takes the shift itself as its $\Delta\mathrm{IW}$ without converting it (see [Solubility](solubility.md)), so at a fixed absolute $f_{\mathrm{O}_2}$ the dissolved N depends on the buffer chosen.
- Without the argument and the key, the solve uses the default `DEFAULT_FO2_MODEL = 'hirschmann'`. A `None` argument or a `None` in `ddict['fO2_model']` also selects the default at the solver entry points.
- The solver entry points raise `ValueError` for an unknown name, or for an argument that contradicts `ddict['fO2_model']`. The helpers raise `ValueError` for an unknown name or a `None` in `ddict['fO2_model']`.
- `fO2_model='sastre27'` gives the same solve as `'hirschmann'`, because the two are equal at the 1 bar reference. It differs only when a caller asks for the buffer at depth with `OxygenFugacity.sastre27(T, P_bar)`.

## How $\Delta\mathrm{IW}$ enters the chemistry

The shift $\Delta\mathrm{IW}$ feeds the equilibrium chemistry through four channels:

### 1. The free $\mathrm{O_2}$ partial pressure

In `solve.get_partial_pressures`:

```python
p_d['O2'] = 10.0 ** OxygenFugacity(buffer)(ddict['T_magma'], fO2_shift)
```

where `buffer` is the IW buffer of the solve (see [Selecting the buffer](#selecting-the-buffer)).

This is what makes O$_2$ a *derived*, not a solved, quantity. The mantle redox state pins $p_\mathrm{O_2}$ at the surface, and through the speciation tree it pins the equilibrium between every oxidised/reduced couple.

### 2. The modified equilibrium constants

For every reaction $A \to B + n_\mathrm{O_2}\,\mathrm{O_2}$, the equilibrium ratio $G_\mathrm{eq} = p_B / p_A$ depends on $f_{\mathrm{O}_2}$ as

$$
G_\mathrm{eq}(T, f_{\mathrm{O}_2}) = 10^{\,\log_{10} K_\mathrm{eq}(T) - n_\mathrm{O_2}\,\log_{10} f_{\mathrm{O}_2}}.
$$

For the H$_2$O-H$_2$ couple ($n_\mathrm{O_2} = +0.5$), reducing conditions ($f_{\mathrm{O}_2}$ smaller, $\Delta\mathrm{IW}$ more negative) drive $G_\mathrm{eq}$ larger, which in turn drives more H$_2$O to dissociate into H$_2$. This is the redox dependence visible in the redox-sweep tutorial, and it is the mechanism behind the H$_2$-dominated, long-lived magma-ocean atmospheres found in Nicholls et al. (2024)[^cite-nicholls2024] Figure 6 at $\Delta\mathrm{IW} \le -1$.

### 3. The S$_2$ Gaillard solubility

The Gaillard et al. (2022)[^cite-gaillard2022] sulfide solubility carries an explicit $\ln f_{\mathrm{O}_2}$ term, so $\Delta\mathrm{IW}$ enters the dissolved-S inventory directly. The implementation in `solubility.SolubilityS2.gaillard` calls back into `OxygenFugacity` with the buffer of the solve to compute the absolute $f_{\mathrm{O}_2}$.

### 4. The N$_2$ Dasgupta solubility

Similarly, the Dasgupta et al. (2022)[^cite-dasgupta2022] N$_2$ solubility includes a $-1.6\,\Delta\mathrm{IW}$ term in its exponent, so reducing conditions sharply increase the dissolved-N inventory. `solubility.SolubilityN2.dasgupta` takes the solve's shift as this $\Delta\mathrm{IW}$ directly, on whichever buffer the solve uses. Dasgupta et al. (2022) define $\Delta\mathrm{IW}$ by the Fe-FeO activity ratio of the melt (their Eq. 2) and name no IW buffer curve, so there is no buffer to convert to. This is the one channel that the `fO2_model` setting does not reach: at a fixed absolute $f_{\mathrm{O}_2}$, switching buffers moves the shift and with it the dissolved N. This is one mechanism by which planet-scale N partitioning is tied to mantle redox; see Nicholls et al. (2026)[^cite-nicholls2026] for an application to L 98-59 d, where the inferred H$_2$-dominated atmosphere with photochemical SO$_2$ implies $\Delta\mathrm{IW}$ between IW-4 and IW-1.

## The oxygen fugacity of the metal reservoir

The optional [metal reservoir](metal.md) has its own $\Delta\mathrm{IW}$, `dIW_eq`: the oxygen fugacity at which the metal and the melt equilibrate, at the pressure `P_eq` and temperature `T_eq` of that equilibrium. It is a separate input from `fO2_shift_IW`, which sets the gas and the melt at the surface. `dIW_eq` enters only the partition laws and the O and Si exchange; CALLIOPE does not convert it to an absolute $f_{\mathrm{O}_2}$, so the IW buffer of the solve does not apply to it. With `dIW_eq_mode = 'from_FeO'` CALLIOPE computes it from the FeO of the melt and the Fe of the metal; the buffer then reaches it only through the composition that the solve returns. See [Metal reservoir](metal.md#the-oxygen-fugacity-of-the-metal-melt-equilibrium).

## Reference values for $\Delta\mathrm{IW}$

| Reservoir | $\Delta\mathrm{IW}$ | Source |
|---|---|---|
| Mercury surface | IW-2.8 to IW-5.4 (Fe-based: IW-2.8 to IW-4.5; sulphur-based: IW-5.4 via Namur et al. (2016)[^cite-namur2016]) | Cartier & Wood (2019)[^cite-cartierwood2019] |
| Mars upper mantle (shergottite source) | $\approx$ IW (specifically IW-1.0 to IW-0.3 for QUE 94201) | Wadhwa (2001)[^cite-wadhwa2001] |
| Mars shergottite parent melts | IW-1.0 to IW+1.9 (variation from crust assimilation) | Wadhwa (2001)[^cite-wadhwa2001] |
| Iron-wüstite buffer | $0$ | by definition |
| Earth's upper mantle (modern) | $\approx$ IW+3.5 | Sossi et al. (2020)[^cite-sossi2020] |
| Earth upper mantle (range) | FMQ$\,\pm\,2$ ($\approx$ IW+1.5 to IW+5.5) | Frost & McCammon (2008)[^cite-frostmccammon2008] |
| Earth mantle at $\sim 8$ GPa | $\approx$ FMQ$-5$ ($\approx$ IW-1.5) | Frost & McCammon (2008)[^cite-frostmccammon2008] |
| Earth transition zone ($\sim$14-23 GPa) | just below IW | Frost & McCammon (2008)[^cite-frostmccammon2008] |
| Earth lower mantle ($>$23 GPa) | metal-saturated ($\sim$1 wt% Fe$^0$); at or below IW | Frost & McCammon (2008)[^cite-frostmccammon2008] |

The PROTEUS default is `outgas.fO2_shift_IW = 2.0`. With the default `planet.fO2_source = "from_O_budget"` and `O_mode = "ic_chemistry"` it is the offset of the solve that sets the O budget at the start of the run ([Coupling to PROTEUS](../How-to/proteus_coupling.md#selecting-the-fo2-dispatch)). Nicholls et al. (2024)[^cite-nicholls2024] Table 2 explored $\Delta\mathrm{IW} \in \{-5, -3, -1, 0, +1, +3, +5\}$ on a 7-point grid and demonstrated that the resulting atmospheric composition spans the full range from H$_2$-dominated reduced atmospheres (TRAPPIST-1 c-like) to H$_2$O/CO$_2$-dominated oxidised atmospheres (Earth-like).

## Limitations

- **No $f_{\mathrm{O}_2}$ evolution in time**: each call solves for one state. In the buffered mode $\Delta\mathrm{IW}$ is an input, and the user is responsible for choosing a representative value or sweeping over a grid. In the authoritative-O mode it follows from the O budget, which the caller changes between calls, for example after escape. In reality the mantle $f_{\mathrm{O}_2}$ should also evolve with the degree of crystallisation and the fractional crystallisation depth; CALLIOPE does not capture this.
- **No $f_{\mathrm{O}_2}$ depth profile**: the surface $f_{\mathrm{O}_2}$ alone enters the chemistry. Bower et al. (2022)[^cite-bower2022] §2.3 and Sossi et al. (2020)[^cite-sossi2020] discuss why the *interface* fugacity (rather than the deep-mantle value) is the relevant choice; this assumption is consistent with CALLIOPE's ideal-gas, single-temperature treatment but breaks down if a Fe-FeO equilibrium curve in the deep mantle differs by more than a few dex.
- **No solid-FeO buffering**: when $\Phi_\mathrm{global} \to 0$, there is no melt to buffer $f_{\mathrm{O}_2}$ against the user-prescribed value. CALLIOPE keeps using the shift regardless of melt fraction, which is a reasonable bookkeeping choice but should not be over-interpreted physically.

## See also

- [Authoritative-oxygen mode](authoritative_oxygen.md): how $\Delta\mathrm{IW}$ is recovered as a solver unknown when O is supplied as a budget instead.
- [Equilibrium chemistry](equilibrium_chemistry.md): the species-by-species speciation tree
- [Solubility laws](solubility.md): where $f_{\mathrm{O}_2}$ enters the S and N solubility paths
- [API reference for `calliope.oxygen_fugacity`](../Reference/api/calliope.oxygen_fugacity.md)
- [API reference for `calliope.iw_pressure`](../Reference/api/calliope.iw_pressure.md): `sastre27`, `sastre27_flags` and the module constants.

[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-cartierwood2019]: C. Cartier, B. J. Wood, *[The role of reducing conditions in building Mercury](https://doi.org/10.2138/gselements.15.1.39)*, Elements, 15, 39-45, 2019. [SciX](https://scixplorer.org/abs/2019Eleme..15...39C/abstract).
[^cite-chase1998]: M. W. Chase, *[NIST-JANAF Thermochemical Tables, 4th edition](https://janaf.nist.gov/)*, Journal of Physical and Chemical Reference Data Monograph 9, 1998.
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
[^cite-frost1991]: B. R. Frost, *[Introduction to oxygen fugacity and its petrologic importance](https://doi.org/10.1515/9781501508684-004)*, Reviews in Mineralogy, 25, 1-10, 1991.
[^cite-frostmccammon2008]: D. J. Frost, C. A. McCammon, *[The redox state of Earth's mantle](https://doi.org/10.1146/annurev.earth.36.031207.124322)*, Annual Review of Earth and Planetary Sciences, 36, 389-420, 2008. [SciX](https://scixplorer.org/abs/2008AREPS..36..389F/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-namur2016]: O. Namur, B. Charlier, F. Holtz, C. Cartier, C. McCammon, *[Sulfur solubility in reduced mafic silicate melts: implications for the speciation and distribution of sulfur on Mercury](https://doi.org/10.1016/j.epsl.2016.05.024)*, Earth and Planetary Science Letters, 448, 102-114, 2016. [SciX](https://scixplorer.org/abs/2016E%26PSL.448..102N/abstract).
[^cite-nicholls2024]: H. Nicholls, T. Lichtenberg, D. J. Bower, R. Pierrehumbert, *[Magma ocean evolution at arbitrary redox state](https://doi.org/10.1029/2024JE008576)*, Journal of Geophysical Research: Planets, 129, e2024JE008576, 2024. [SciX](https://scixplorer.org/abs/2024JGRE..12908576N/abstract).
[^cite-nicholls2026]: H. Nicholls, T. Lichtenberg, R. D. Chatterjee, C. M. Guimond, E. Postolec, R. T. Pierrehumbert, *[Volatile-rich evolution of molten super-Earth L 98-59 d](https://doi.org/10.1038/s41550-026-02815-8)*, Nature Astronomy, 10, 809-817, 2026. [SciX](https://scixplorer.org/abs/2026NatAs..10..809N/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract).
[^cite-oneillpownceby1993]: H. St. C. O'Neill, M. I. Pownceby, *[Thermodynamic data from redox reactions at high temperatures. I. An experimental and theoretical assessment of the electrochemical method using stabilized zirconia electrolytes, with revised values for the Fe-"FeO", Co-CoO, Ni-NiO and Cu-Cu$_2$O oxygen buffers, and new data for the W-WO$_2$ buffer](https://doi.org/10.1007/bf01046533)*, Contributions to Mineralogy and Petrology, 114, 296-314, 1993. [SciX](https://scixplorer.org/abs/1993CoMP..114..296O/abstract).
[^cite-sossi2020]: P. A. Sossi, A. D. Burnham, J. Badro, A. Lanzirotti, M. Newville, H. St. C. O'Neill, *[Redox state of Earth's magma ocean and its Venus-like early atmosphere](https://doi.org/10.1126/sciadv.abd1387)*, Science Advances, 6, eabd1387, 2020. [SciX](https://scixplorer.org/abs/2020SciA....6.1387S/abstract).
[^cite-valletcarel1989]: P. Vallet, C. Carel, *[The Fe-O (iron-oxygen) phase diagram in the range of the nonstoichiometric monoxide and magnetite at the Fe-rich limit: reduction diagrams](https://doi.org/10.1007/bf02877494)*, Bulletin of Alloy Phase Diagrams, 10, 209-218, 1989.
[^cite-wadhwa2001]: M. Wadhwa, *[Redox state of Mars' upper mantle and crust from Eu anomalies in shergottite pyroxenes](https://doi.org/10.1126/science.1057594)*, Science, 291, 1527-1530, 2001. [SciX](https://scixplorer.org/abs/2001Sci...291.1527W/abstract).
[^cite-komabayashi2014]: T. Komabayashi, *[Thermodynamics of melting relations in the system Fe-FeO at high pressure: Implications for oxygen in the Earth's core](https://doi.org/10.1002/2014JB010980)*, Journal of Geophysical Research: Solid Earth, 119, 4164-4177, 2014. [SciX](https://scixplorer.org/abs/2014JGRB..119.4164K/abstract).
[^cite-luo2024]: H. Luo, C. Dorn, J. Deng, *[The interior as the dominant water reservoir in super-Earths and sub-Neptunes](https://doi.org/10.1038/s41550-024-02347-z)*, Nature Astronomy, 8, 1399-1407, 2024. [SciX](https://scixplorer.org/abs/2024NatAs...8.1399L/abstract).
[^cite-anzellini2013]: S. Anzellini, A. Dewaele, M. Mezouar, P. Loubeyre, G. Morard, *[Melting of Iron at Earth’s Inner Core Boundary Based on Fast X-ray Diffraction](https://doi.org/10.1126/science.1233514)*, Science, 340, 464-466, 2013. [SciX](https://scixplorer.org/abs/2013Sci...340..464A/abstract).
[^cite-zheng2022]: F. Zheng, Y. Sun, R. Wang, Y. Fang, F. Zhang, B. Da, S. Wu, C.-Z. Wang, R. M. Wentzcovitch, K.-M. Ho, *[Structure and motifs of iron oxides from 1 to 3 TPa](https://doi.org/10.1103/PhysRevMaterials.6.043602)*, Physical Review Materials, 6, 043602, 2022. [SciX](https://scixplorer.org/abs/2022PhRvM...6d3602Z/abstract).
[^cite-ozawa2010]: H. Ozawa, K. Hirose, S. Tateno, N. Sata, Y. Ohishi, *[Phase transition boundary between B1 and B8 structures of FeO up to 210 GPa](https://doi.org/10.1016/j.pepi.2009.11.005)*, Physics of the Earth and Planetary Interiors, 179, 157-163, 2010. [SciX](https://scixplorer.org/abs/2010PEPI..179..157O/abstract).
[^cite-ozawa2011]: H. Ozawa, F. Takahashi, K. Hirose, Y. Ohishi, N. Hirao, *[Phase transition of FeO and stratification in Earth’s outer core](https://doi.org/10.1126/science.1208265)*, Science, 334, 792-794, 2011. [SciX](https://scixplorer.org/abs/2011Sci...334..792O/abstract).
[^cite-hirschmann2022]: M. M. Hirschmann, *[Magma oceans, iron and chromium redox, and the origin of comparatively oxidized planetary mantles](https://doi.org/10.1016/j.gca.2022.04.005)*, Geochimica et Cosmochimica Acta, 328, 221-241, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.328..221H/abstract).
[^cite-coppari2021]: F. Coppari, R. F. Smith, J. Wang, M. Millot, D. Kim, J. R. Rygg, S. Hamel, J. H. Eggert, T. S. Duffy, *[Implications of the iron oxide phase transition on the interiors of rocky exoplanets](https://doi.org/10.1038/s41561-020-00684-y)*, Nature Geoscience, 14, 121-126, 2021. [SciX](https://scixplorer.org/abs/2021NatGe..14..121C/abstract).
[^cite-attia2026]: M. Attia, T. Lichtenberg, E. Jungová, M. Sastre, *[PALEOS: Multiphase equations of state and mass-radius relations for exoplanet interiors](https://doi.org/10.1051/0004-6361/202660790)*, Astronomy & Astrophysics, 713, A225, 2026. [SciX](https://scixplorer.org/abs/2026A%26A...713A.225A/abstract).
