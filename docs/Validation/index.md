# Validation

## What this tab checks

Validation means that we run the code on a case where another source gives the right answer, and check that the code gives that answer within a stated tolerance.
The other source is a published equation, table or measurement, an analytical result, or a second, independent code.
This tab has one page per process of CALLIOPE, in the menu on the left: chemistry, oxygen fugacity, solubility, the equilibrium solve, the metal reservoir and the mantle mass.
The table below lists every tested case once, so you can find a case and open its page.

**How to read the table.** Each row is one case. "Process" links to the page of the case, "Case" says what is checked, and "Test id" names the test that runs it. "Reference" is the source of the right answer, and "Status" says which test tier runs the case and whether it has a plot.

**How the case pages are laid out.** On each page, every case says why the check exists, what it tests, how we know the right answer and why it matters, with the test details in a box. Where a case has worked numbers, a second box gives them.

Each case is a test that has the `reference_pinned` marker, so the CI fails when the code leaves its tolerance. There are 2 kinds of exception. The [sweep of random inputs](metal.md#core-and-mantle-split-over-random-inputs) is a recorded run with no test. The [identities of `sastre27`](oxygen_fugacity.md#sastre27-leaves-hirschmann-and-the-solve-unchanged), its [continuity and monotonicity checks](oxygen_fugacity.md#continuity-and-monotonicity-of-sastre27) and the [drop of the Hirschmann fit at 75 GPa](oxygen_fugacity.md#the-drop-of-the-hirschmann-fit-at-75-gpa-above-4300-k) check properties of the code, not a reference value; their tests do not have the `reference_pinned` marker, so they are not in the table below. Each page names the test ids and the references of its process.

This command runs every case:

```console
pytest -m reference_pinned tests
```

## Cases by process

| Process | Case | Test id | Reference | Status |
|---|---|---|---|---|
| [Chemistry](chemistry.md) | H2O = H2 + 0.5 O2 at 2000 K | `tests/test_chemistry.py::test_modified_keq_janaf_H2_matches_closed_form_at_2000K_with_oneill` | NIST-JANAF tables, closed-form constant | unit tier; plot pair |
| [Chemistry](chemistry.md) | H2S and NH3 constants over 700-5000 K | `tests/test_chemistry.py::test_janaf_constant_matches_janaf_rows_over_fit_range` | NIST-JANAF rows | unit tier; plot pair |
| [Chemistry](chemistry.md) | H2S and NH3 fit coefficients | `tests/test_chemistry.py::test_janaf_coefficients_are_least_squares_fit_of_janaf_rows` | least-squares fit of the NIST-JANAF rows | unit tier; plot pair |
| [Chemistry](chemistry.md) | Equilibrium constants and reaction quotients | `tests/test_cross_code_consistency.py::test_calliope_equilibrium_constants_and_reaction_quotients_vs_nasa_glenn` | NASA Glenn thermodynamic data (cross-code check) | integration tier, nightly cross-code job; needs atmodeller; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#hirschmann-buffer-at-1473-k) | Hirschmann IW buffer at 1473 K and 1 bar | `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_hirschmann_value_at_1473K_matches_published_figure` | Hirschmann (2021)[^cite-hirschmann2021], Table 1 and Fig. 5 | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md) | Low-pressure slope of the Hirschmann buffer | `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_hirschmann_low_pressure_slope_matches_volume_change` | volume change of Fe + 1/2 O2 = FeO (analytical) | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md) | Fischer IW buffer at 2000 K | `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_fischer_value_at_2000K_cross_check_and_regression` | Fischer et al. (2011)[^cite-fischer2011]; O'Neill & Eggins (2002)[^cite-oneilleggins2002] | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#feo-volumes-at-core-pressures) | FeO volumes for the high-pressure buffer `sastre27` | `tests/test_iw_pressure.py::test_feo_volumes_match_komabayashi_2014_table_3` | Komabayashi (2014)[^cite-komabayashi2014], Table 3 | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#top-of-the-b1-feo-field) | Top of the B1 FeO field (flag 16 of `sastre27`) | `tests/test_iw_pressure.py::test_bit_16_against_the_ozawa_2010_b1_and_b8_observations` | Ozawa et al. (2010)[^cite-ozawa2010], Table 1 | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#b1-feo-against-b2-feo-data-above-300-gpa) | B1 FeO of `sastre27` against B2 FeO data | `tests/test_iw_pressure.py::test_komabayashi_b1_feo_against_coppari_b2_data_above_300_gpa` | Coppari et al. (2021)[^cite-coppari2021], Supplementary Table 3 | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#iron-melting-curve) | Iron melting curve of `sastre27` | `tests/test_iw_pressure.py::test_iron_melting_curve_matches_anzellini_2013_and_the_paleos_table` | Anzellini et al. (2013)[^cite-anzellini2013]; PALEOS curve (cross-code check) | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#hirschmann-slope-and-the-volume-term-below-3000-k) | Hirschmann slope against the volume term | `tests/test_iw_pressure.py::test_hirschmann_slope_equals_the_komabayashi_solid_volume_term_below_3000_k` | Hirschmann (2021)[^cite-hirschmann2021] p. 78; Komabayashi (2014) Table 2 | unit tier; plot pair |
| [Oxygen fugacity](oxygen_fugacity.md#iron-volumes-from-paleos-against-other-data) | PALEOS (Attia et al. (2026)[^cite-attia2026]) iron volumes | `tests/test_iw_pressure.py::test_paleos_iron_against_komabayashi_smith_and_xie` | Komabayashi (2014); Smith et al. (2018)[^cite-smith2018]; Xie et al. (2025)[^cite-xie2025] (cross-code check) | unit tier; plot pair |
| [Solubility](solubility.md) | H2O in peridotite | `tests/test_solubility.py::TestSolubilityH2O::test_peridotite_default_matches_sossi_2023_fit` | Sossi et al. (2023)[^cite-sossi2023] | unit tier; plot pair |
| [Solubility](solubility.md) | S2 with the Earth-mantle FeO | `tests/test_solubility.py::TestSolubilityS2_xFeO::test_default_call_matches_gaillard_2022_earth_mantle_value` | Gaillard et al. (2022)[^cite-gaillard2022] | unit tier; plot pair |
| [Solubility](solubility.md) | Noble gas Henry constants | `tests/test_solubility.py::TestSolubilityNobleGas::test_every_gas_constant_pinned_to_independent_literal`, `::test_helium_constant_matches_jambon_1986` | Jambon et al. (1986)[^cite-jambon1986] | unit tier; plot pair |
| [Solubility](solubility.md) | Noble gas constants in atmodeller | `tests/test_solubility.py::TestSolubilityNobleGas::test_noble_constants_cross_check_against_atmodeller` | atmodeller (cross-code check) | unit tier; skips without atmodeller; plot pair |
| [Solve](solve.md) | Forward and authoritative-O round trip | `tests/test_solve.py::test_round_trip_self_consistency_at_earth_fiducial` | self-consistency of the 2 entry points | smoke tier; plot pair |
| [Solve](solve.md) | Noble gas partition | `tests/test_noble_gases.py::test_partition_ratio_matches_henry_versus_hydrostatic_column` | Henry constant against the hydrostatic column (analytical) | smoke tier; plot pair |
| [Solve](solve.md) | Gas-only grid of 72 cases | `tests/test_cross_code_consistency.py::test_calliope_vs_atmodeller_72_case_gas_only_grid` | atmodeller (cross-code check) | integration tier, nightly cross-code job; needs atmodeller; plot pair |
| [Metal reservoir](metal.md#gas-free-core-fraction) | Gas-free core fraction | `tests/test_metal.py::test_gas_free_core_fraction_curve`, `tests/test_metal.py::TestMetalReservoir::test_gas_free_core_fraction_is_dx_over_one_plus_dx` | mass balance of melt and metal (analytical) | unit tier; plot pair |
| [Metal reservoir](metal.md#equal-d-is-a-larger-melt) | Equal D is a larger melt | `tests/test_metal_solve.py::test_metal_with_equal_d_is_a_larger_melt`, `::test_equal_d_identity_plot` | identity of the element balance (analytical) | smoke tier; plot pair |
| [Metal reservoir](metal.md#o-budget-with-metal-o) | O budget with metal O | `tests/test_metal_solve.py::test_authoritative_o_budget_excludes_the_metal_o` | round trip of the buffered and the authoritative-O solve | smoke tier |
| [Metal reservoir](metal.md#equal-d-is-a-larger-melt-with-an-o-budget) | Equal D with an O budget | `tests/test_metal_solve.py::test_authoritative_o_with_equal_d_is_a_larger_melt` | identity of the element balance (analytical) | smoke tier |
| [Metal reservoir](metal.md#tagawa-et-al-2021-h-runs) | H runs of Tagawa et al. (2021)[^cite-tagawa2021] | `tests/test_metal.py::test_tagawa_runs_lie_within_one_sigma_of_eq2` | Tagawa et al. (2021)[^cite-tagawa2021], SI Table 1 | unit tier; plot pair |
| [Metal reservoir](metal.md#tsutsumi-et-al-2025-single-stage-cores) | Single-stage cores of Tsutsumi et al. (2025)[^cite-tsutsumi2025] | `tests/test_metal.py::TestBasis::test_tsutsumi_single_stage_core`, `tests/test_metal.py::test_tsutsumi_core_values_plot` | Tsutsumi et al. (2025)[^cite-tsutsumi2025], SI Table 1 | unit tier; plot pair |
| [Metal reservoir](metal.md#published-law-values) | Published law values | `tests/test_metal.py::TestLaw::test_tagawa_eq2_values`, `::test_fischer_eq1_single_stage_value`, `::test_suer_lines`, `tests/test_metal.py::TestExchange::test_ideal_exchange_mole_fractions` | Tagawa et al. (2021)[^cite-tagawa2021], Fischer et al. (2020)[^cite-fischer2020], Suer et al. (2023)[^cite-suer2023] | unit tier |
| [Metal reservoir](metal.md#suer-et-al-2017-s-runs) | S runs of Suer et al. (2017)[^cite-suer2017] | `tests/test_metal.py::TestSuer2017::test_runs_of_table_1_against_eq7`, `::test_eq7_value_at_the_default_point` | Suer et al. (2017)[^cite-suer2017], Table 1 and Eq. 7 | unit tier; plot pair |
| [Metal reservoir](metal.md#core-and-mantle-split) | Core and mantle split | `tests/test_core_split.py::test_constant_d_gives_the_closed_form_core_fraction` | mass balance of metal and silicate (analytical) | unit tier; plot pair |
| [Structure](structure.md) | Earth core mass fraction | `tests/test_structure.py::test_calculate_mantle_mass_recovers_wang_2018_earth_core_fraction` | Wang et al. (2018)[^cite-wang2018] | unit tier; plot pair |

The CI job of the pull requests runs the unit and smoke tiers. The nightly workflow runs all tiers, and its cross-code job installs atmodeller and runs `tests/test_cross_code_consistency.py`. That file also holds `test_required_env_guards`, which has the marker of the file but checks only the `CHEM_CROSS_CODE_REQUIRED` setting.

## Plots written by the tests

A case with a plot pair shows the tested values against their reference in a light and a dark version. The test writes the pair with the same numbers it asserts, through the `validation_plot` fixture of proteus-mpl. This command writes all pairs to `docs/assets/validation/` except 2:

```console
pytest -m reference_pinned tests --validation-plots
```

The test of the `sastre27` blends is not `reference_pinned`, so this command writes its 2 pairs (`iw_pressure_sastre27_profiles`, `iw_pressure_hirschmann_held_boundary_step`):

```console
pytest tests/test_iw_pressure.py -k blends_move --validation-plots
```

Without `--validation-plots` the tests write nothing: each compares the data of its plot with the committed pair, and a missing or stale file fails the test.

[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract). The IW expression of the code uses the free energy of Fe + 0.5 O$_2$ = FeO(liquid) in their Table 6, p. 163.
[^cite-sossi2023]: P. A. Sossi, P. M. E. Tollan, J. Badro, D. J. Bower, *[Solubility of water in peridotite liquids and the prevalence of steam atmospheres on rocky planets](https://doi.org/10.1016/j.epsl.2022.117894)*, Earth and Planetary Science Letters, 601, 117894, 2023. [SciX](https://scixplorer.org/abs/2023E%26PSL.60117894S/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-jambon1986]: A. Jambon, H. Weber, O. Braun, *[Solubility of He, Ne, Ar, Kr and Xe in a basalt melt in the range 1250-1600 °C. Geochemical implications](https://doi.org/10.1016/0016-7037(86)90193-6)*, Geochimica et Cosmochimica Acta, 50, 401-408, 1986. [SciX](https://scixplorer.org/abs/1986GeCoA..50..401J/abstract).
[^cite-tagawa2021]: S. Tagawa, N. Sakamoto, K. Hirose, S. Yokoo, J. Hernlund, Y. Ohishi, H. Yurimoto, *[Experimental evidence for hydrogen incorporation into Earth's core](https://doi.org/10.1038/s41467-021-22035-0)*, Nature Communications, 12, 2588, 2021. [SciX](https://scixplorer.org/abs/2021NatCo..12.2588T/abstract).
[^cite-tsutsumi2025]: Y. Tsutsumi, N. Sakamoto, K. Hirose, S. Mita, S. Yokoo, H. Hsu, H. Yurimoto, *[Origin of Earth's hydrogen and carbon constrained by their core-mantle partitioning and bulk Earth abundance](https://doi.org/10.1038/s41467-025-65729-5)*, Nature Communications, 16, 10038, 2025. [SciX](https://scixplorer.org/abs/2025NatCo..1610038T/abstract).
[^cite-fischer2020]: R. A. Fischer, E. Cottrell, E. Hauri, K. K. M. Lee, M. Le Voyer, *[The carbon content of Earth and its core](https://doi.org/10.1073/pnas.1919930117)*, Proceedings of the National Academy of Sciences, 117, 8743-8749, 2020. [SciX](https://scixplorer.org/abs/2020PNAS..117.8743F/abstract).
[^cite-suer2023]: T.-A. Suer, C. Jackson, D. S. Grewal, C. Dalou, T. Lichtenberg, *[The distribution of volatile elements during rocky planet formation](https://doi.org/10.3389/feart.2023.1159412)*, Frontiers in Earth Science, 11, 1159412, 2023. [SciX](https://scixplorer.org/abs/2023FrEaS..1159412S/abstract).
[^cite-suer2017]: T.-A. Suer, J. Siebert, L. Remusat, N. Menguy, G. Fiquet, *[A sulfur-poor terrestrial core inferred from metal-silicate partitioning experiments](https://doi.org/10.1016/j.epsl.2017.04.016)*, Earth and Planetary Science Letters, 469, 84-97, 2017. [SciX](https://scixplorer.org/abs/2017E%26PSL.469...84S/abstract).
[^cite-wang2018]: H. S. Wang, C. H. Lineweaver, T. R. Ireland, *[The elemental abundances (with uncertainties) of the most Earth-like planet](https://doi.org/10.1016/j.icarus.2017.08.024)*, Icarus, 299, 460-474, 2018. [SciX](https://scixplorer.org/abs/2018Icar..299..460W/abstract).
[^cite-komabayashi2014]: T. Komabayashi, *[Thermodynamics of melting relations in the system Fe-FeO at high pressure: Implications for oxygen in the Earth's core](https://doi.org/10.1002/2014JB010980)*, Journal of Geophysical Research: Solid Earth, 119, 4164-4177, 2014. [SciX](https://scixplorer.org/abs/2014JGRB..119.4164K/abstract).
[^cite-anzellini2013]: S. Anzellini, A. Dewaele, M. Mezouar, P. Loubeyre, G. Morard, *[Melting of Iron at Earth’s Inner Core Boundary Based on Fast X-ray Diffraction](https://doi.org/10.1126/science.1233514)*, Science, 340, 464-466, 2013. [SciX](https://scixplorer.org/abs/2013Sci...340..464A/abstract).
[^cite-smith2018]: R. F. Smith, D. E. Fratanduono, D. G. Braun, T. S. Duffy, J. K. Wicks, P. M. Celliers, S. J. Ali, A. Fernandez-Pañella, R. G. Kraus, D. C. Swift, G. W. Collins, J. H. Eggert, *[Equation of state of iron under core conditions of large rocky exoplanets](https://doi.org/10.1038/s41550-018-0437-9)*, Nature Astronomy, 2, 452-458, 2018. [SciX](https://scixplorer.org/abs/2018NatAs...2..452S/abstract).
[^cite-xie2025]: M. Xie, J. Fu, A. B. Belonoshko, *[Equation of state and thermodynamic properties of liquid Fe-O in the Earth's outer core](https://doi.org/10.1016/j.gsf.2024.101847)*, Geoscience Frontiers, 16, 101847, 2025. [SciX](https://scixplorer.org/abs/2025GeoFr..1601847X/abstract).
[^cite-ozawa2010]: H. Ozawa, K. Hirose, S. Tateno, N. Sata, Y. Ohishi, *[Phase transition boundary between B1 and B8 structures of FeO up to 210 GPa](https://doi.org/10.1016/j.pepi.2009.11.005)*, Physics of the Earth and Planetary Interiors, 179, 157-163, 2010. [SciX](https://scixplorer.org/abs/2010PEPI..179..157O/abstract).
[^cite-coppari2021]: F. Coppari, R. F. Smith, J. Wang, M. Millot, D. Kim, J. R. Rygg, S. Hamel, J. H. Eggert, T. S. Duffy, *[Implications of the iron oxide phase transition on the interiors of rocky exoplanets](https://doi.org/10.1038/s41561-020-00684-y)*, Nature Geoscience, 14, 121-126, 2021. [SciX](https://scixplorer.org/abs/2021NatGe..14..121C/abstract).
[^cite-attia2026]: M. Attia, T. Lichtenberg, E. Jungová, M. Sastre, *[PALEOS: Multiphase equations of state and mass-radius relations for exoplanet interiors](https://doi.org/10.1051/0004-6361/202660790)*, Astronomy & Astrophysics, 713, A225, 2026. [SciX](https://scixplorer.org/abs/2026A%26A...713A.225A/abstract).
