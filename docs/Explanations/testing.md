# Testing suite

[![codecov](https://img.shields.io/codecov/c/github/FormingWorlds/CALLIOPE?label=coverage&logo=codecov&color=brightgreen)](https://app.codecov.io/gh/FormingWorlds/CALLIOPE)
[![Unit Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/CALLIOPE/tests.yaml?branch=main&label=Unit%20Tests&color=brightgreen)](https://github.com/FormingWorlds/CALLIOPE/actions/workflows/tests.yaml)
[![Integration Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/CALLIOPE/nightly.yml?branch=main&label=Integration%20Tests&color=brightgreen)](https://github.com/FormingWorlds/CALLIOPE/actions/workflows/nightly.yml)
[![tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/CALLIOPE/badges/tests-total.json)](https://proteus-framework.org/testing)
[![unit tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/CALLIOPE/badges/tests-unit.json)](https://proteus-framework.org/testing)
[![integration tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/CALLIOPE/badges/tests-integration.json)](https://proteus-framework.org/testing)

Tests verify that the code does what was written; physical correctness is judged by data, not by tests.
The suite catches regressions in equilibrium chemistry, solubility laws, oxygen-fugacity buffers, and the hybrid solver, but it cannot certify that those formulae match nature.
That judgement belongs to the validation runs and the published comparisons against measured magma-ocean outgassing data.

This page describes the suite as a whole.
Contributors writing or modifying tests should read it together with the [Build a new test](../How-to/build_tests.md) how-to.

## Test quality contract

Five layers enforce test rigor across the suite:

1. A four-marker tier scheme (`unit`, `smoke`, `integration`, `slow`) selects what runs in the PR job `CALLIOPE-check` versus the nightly.
2. Two validation markers (`physics_invariant`, `reference_pinned`) tag tests that carry physical meaning beyond pure code coverage.
3. A 1:1 mirroring rule pairs every physics source with a same-named test file.
4. An AST linter (`tools/check_test_quality.py`) rejects seven weak-test patterns on every PR.
5. A coverage ratchet capped at 90 % keeps the threshold moving upward over time.

Layers 1, 4, and 5 are blocking on PRs.
Layers 2 and 3 are advisory: the linter reports gaps but does not fail the build.

## The four-marker tier scheme

Every test in the suite carries exactly one tier marker, applied either at module level (`pytestmark = [pytest.mark.X, pytest.mark.timeout(<budget>)]`) or per class (`@pytest.mark.X`).

| Marker | What it tests | Per-test budget | CI surface |
|---|---|---|---|
| `unit` | Python logic, individual helpers, equilibrium-constant fits, solubility laws, structure formulae. No real `equilibrium_atmosphere` call. | < 100 ms | PR + nightly |
| `smoke` | Real `equilibrium_atmosphere` invocations on minimal configurations (single composition, default species set, one solve). | < 30 s | PR + nightly |
| `integration` | Full multi-species CHNS solves with mass-conservation invariants, all eleven species active. | minutes | Nightly only |
| `slow` | Long parameter sweeps and convergence studies (authoritative-O monotonicity regimes, hypothesis fuzz, cross-buffer property checks, the oxygen from the silicate on 143 planets). | up to an hour | Nightly only |
| `skip` | Placeholder, deliberately disabled. | n/a | Never |

Live counts per tier are shown by the `tests` badge at the top of this page (the total) and by `pytest -m <tier> --collect-only -q` locally.

Tests without a tier marker are invisible to CI.
The PR job runs `pytest -m "(unit or smoke) and not skip"`; the nightly runs everything in `(unit or smoke or integration or slow) and not skip`.

## Module-level marker and timeout

Every test file declares its tier and its wall-time ceiling at module top:

```python
pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
```

| Tier | Timeout |
|---|---|
| `unit` | 30 s |
| `smoke` | 60 s |
| `integration` | 300 s |
| `slow` | 3600 s |

A module whose slowest test takes 7.5 s or more in CI (the four PR jobs and the nightly) uses four times that duration, rounded up to a full minute, in place of the tier value; the solver tests vary several fold between runs. pytest-timeout is a required plugin, so a run without it stops. A collection hook in `tests/conftest.py` stops the run when the timeout mark that applies to a test has no positive budget.

The timeout is a defensive ceiling, not a target.
A unit test that takes 25 s of wall time has either picked the wrong tier or has a leak somewhere; the ceiling catches future regressions that introduce a hang.
Per-function markers (for example `@pytest.mark.skip` on one stale parametrisation) are additive and do not replace the module-level marker.

## Physics-invariant tiering

A unit test on any physics source must assert at least one of four invariant families:

- **Conservation**: per-species mass closure (`kg_atm + kg_liquid + kg_solid ≈ kg_total` within rtol), stoichiometric closure (`sum(mole_fractions) == 1.0`), element closure across the H/C/N/O/S budgets.
- **Positivity or boundedness**: `T > 0`, `P > 0`, mole fractions in `[0, 1]`, `log10(fO2)` finite over the calibration window, partial pressures non-negative.
- **Monotonicity or symmetry**: `log10(fO2)` decreasing with `1/T` along an isobaric buffer; CO$_2$ solubility increasing with $P$ at fixed $T$; swapping two non-reacting species leaving outputs unchanged.
- **Pinned numeric value with a discrimination guard**: a closed-form value or published table entry pinned via `pytest.approx`, plus an explicit follow-up assertion showing that the most plausible wrong formula would differ from the correct one by more than the tolerance.

Tests that meet one or more of these are tagged `@pytest.mark.physics_invariant`.
The marker is per-function, not module-level: structural tests in the same file (for example, an ordering or pass-through-assignment check) should not carry it.

Physics sources in CALLIOPE are the eleven files `chemistry.py`, `core_split.py`, `h2_melt.py`, `iw_pressure.py`, `melt_oxygen.py`, `metal.py`, `oxygen_fugacity.py`, `solubility.py`, `solve.py`, `structure.py`, `sulfur.py`.
Utility sources (`__init__.py`, `_version.py`, `constants.py`) are exempt from the invariant requirement but remain subject to the anti-happy-path rules below.

## Reference-pinned validation

Tests that pin behaviour against an external anchor are tagged `@pytest.mark.reference_pinned`.
The anchor is one of:

- a **published benchmark** (cite paper + figure + table),
- an **analytical limit** (for example, the ideal-gas limit at low pressure, or the Stefan-Boltzmann black-body limit),
- a **cross-implementation check** (CALLIOPE vs atmodeller at a shared Earth fiducial).

Each physics source carries at least one reference-pinned test, recorded in a section on a page in `docs/Validation/`; the [Validation overview](../Validation/index.md) lists every case.
The current anchors:

| Source | Anchor | Test |
|---|---|---|
| `chemistry.py` | JANAF Thermochemical Tables[^cite-chase1998] (4th ed.), $K_{eq}$ for $\mathrm{H_2O} \to \mathrm{H_2} + 0.5\,\mathrm{O_2}$ at 2000 K with the O'Neill & Eggins (2002)[^cite-oneilleggins2002] buffer | `tests/test_chemistry.py::test_modified_keq_janaf_H2_matches_closed_form_at_2000K_with_oneill` |
| `core_split.py` | Mass balance of metal and silicate: the core fraction $Dx/(1 + Dx)$ at constant $D$ | `tests/test_core_split.py::test_constant_d_gives_the_closed_form_core_fraction` |
| `h2_melt.py` | 15 basalt runs of Hirschmann et al. (2012)[^cite-hirschmann2012] and Chaudhari et al. (2025)[^cite-chaudhari2025]; simulated phase pairs of Gilmore & Stixrude (2026)[^cite-gilmore2026] | `tests/test_h2_melt.py::test_basalt_measurements_scatter_around_the_law` and `::test_simulated_phases_lie_on_the_coexistence_curve` |
| `iw_pressure.py` | Komabayashi (2014)[^cite-komabayashi2014] Table 3: the FeO volumes of the `sastre27` buffer | `tests/test_iw_pressure.py::test_feo_volumes_match_komabayashi_2014_table_3` |
| `melt_oxygen.py` | O'Neill & Mavrogenes (2002)[^cite-oneillmavrogenes2002]: 133 S contents of 13 melts test 1 O per S; Libourel et al. (2003)[^cite-libourel2003] and Boulliung et al. (2020)[^cite-boulliung2020]: the N contents of 5 melts test 1.5 O per nitride N | `tests/test_melt_oxygen.py::test_each_sulfur_takes_the_place_of_1_oxygen` and `::test_each_nitrogen_takes_the_place_of_1_5_oxygen` |
| `metal.py` | Tagawa et al. (2021)[^cite-tagawa2021]: the H law of their Eq. 2 against the 6 runs of their SI Table 1 | `tests/test_metal.py::test_tagawa_runs_lie_within_one_sigma_of_eq2` |
| `oxygen_fugacity.py` | IW buffer of Fischer et al. (2011)[^cite-fischer2011] (EPSL 304, 496) at 1 bar against the 0 GPa column of their supplementary Table S2 | `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_fischer_matches_table_s2_of_fischer_2011_at_1_bar` |
| `solubility.py` | Sossi et al. (2023)[^cite-sossi2023] peridotite glass beads with the absorption coefficient of Bondar et al. (2026)[^cite-bondar2026]; Gaillard et al. (2022)[^cite-gaillard2022] (EPSL 117255) S$_2$ fit | `tests/test_solubility.py::TestSolubilityH2O::test_peridotite_default_lies_on_the_glass_beads` and `TestSolubilityS2_xFeO::test_default_call_matches_gaillard_2022_earth_mantle_value` |
| `solve.py` | Self-consistency between `equilibrium_atmosphere` (buffered) and `equilibrium_atmosphere_authoritative_O` (the authoritative-O entry point) at the Earth fiducial | `tests/test_solve.py::test_round_trip_self_consistency_at_earth_fiducial` |
| `structure.py` | Wang et al. (2018)[^cite-wang2018] (arxiv:1708.08718) Earth core mass fraction 0.325 | `tests/test_structure.py::test_calculate_mantle_mass_recovers_wang_2018_earth_core_fraction` |
| `sulfur.py` | Braune et al. (1951)[^cite-braune1951]: 103 vapour densities; Rau et al. (1973)[^cite-rau1973]: 40 vapour densities below 5 atm | `tests/test_sulfur.py::test_atoms_per_molecule_match_the_vapour_densities` and `::test_density_matches_the_measured_vapour` |

The marker is not the same thing as physical correctness: a reference-pinned test certifies that *this implementation* reproduces *that anchor*; it does not certify that the anchor is the right physics for every astrophysical regime.

## One-to-one source-to-test mirroring

Each source file in `src/calliope/` has a same-named companion in `tests/`:

| Source | Test |
|---|---|
| `src/calliope/chemistry.py` | `tests/test_chemistry.py` |
| `src/calliope/core_split.py` | `tests/test_core_split.py` |
| `src/calliope/h2_melt.py` | `tests/test_h2_melt.py` |
| `src/calliope/iw_pressure.py` | `tests/test_iw_pressure.py` |
| `src/calliope/melt_oxygen.py` | `tests/test_melt_oxygen.py` |
| `src/calliope/metal.py` | `tests/test_metal.py` |
| `src/calliope/oxygen_fugacity.py` | `tests/test_oxygen_fugacity.py` |
| `src/calliope/solubility.py` | `tests/test_solubility.py` |
| `src/calliope/solve.py` | `tests/test_solve.py` |
| `src/calliope/structure.py` | `tests/test_structure.py` |
| `src/calliope/sulfur.py` | `tests/test_sulfur.py` |
| `src/calliope/__init__.py` | `tests/test_init.py` |
| `src/calliope/constants.py` | (covered in `tests/test_core.py`; constants are imported across many sources) |

Cross-cutting tests are the documented exception, not the rule:

- `tests/test_invariants.py`, `tests/test_invariants_hypothesis.py`: contract clauses that span multiple sources (mass closure across the full solve, partial-species behaviour, stoichiometry of an arbitrary recipe).
- `tests/test_authoritative_O.py`, `tests/test_authoritative_O_validation.py`, `tests/test_authoritative_O_monotonicity.py`: the authoritative-O entry point, which touches `solve.py`, `chemistry.py`, and `oxygen_fugacity.py` together.
- `tests/test_equilibrium_paths.py`, `tests/test_partial_species.py`, `tests/test_stoichiometry.py`, `tests/test_targets.py`: solver-architecture tests that span the same three files.
- `tests/test_metal_solve.py`, `tests/test_metal_fields.py`: the metal reservoir in the full solve and the checks of its `ddict` keys, which span `metal.py` and `solve.py`.
- `tests/test_melt_oxygen_solve.py`, `tests/test_melt_oxygen_checks.py`, `tests/test_melt_oxygen_planets.py`, `tests/test_melt_oxygen_grid.py`, `tests/test_melt_oxygen_properties.py`: the oxygen from the silicate in the full solve, which spans `melt_oxygen.py` and `solve.py`.
- `tests/test_sulfur_solve.py`: S$_3$ to S$_8$ in the full solve. `tests/test_sulfur_properties.py`: the pressures of S$_3$ to S$_8$ over a wide domain and the check of the `sulfur_vapour` setting. Both span `sulfur.py` and `solve.py`.

When a new physics source is added, its 1:1 test file is created at the same time; its cases get a section on a page of the Validation tab when the first reference-pinned test for that source lands.

## AST test-quality linter

`tools/check_test_quality.py` walks `tests/test_*.py` as an AST and enforces seven rules:

| Rule | What it flags |
|---|---|
| `missing_module_pytestmark` | Test file with no module-level `pytestmark` (a tier marker is required). |
| `missing_docstring` | Test function with no docstring. |
| `single_assert` | Function with exactly one assertion (anti-happy-path: a single assert is rarely enough to discriminate the correct formula from plausible wrong ones). |
| `no_assertions` | Function with zero assertions (only valid for tests that exercise an exception path with `pytest.raises`). |
| `weak_assert_*` (three sub-rules) | Standalone `assert result is not None`, `assert result > 0`, `assert len(result) > 0`, etc., as the sole meaningful check. A weak assertion *alongside* a strong primary one (the sign guard in a discrimination pattern, for example) is not flagged. |
| `float_eq_literal` | `==` adjacent to a numeric literal in a test body (use `pytest.approx`). |
| `missing_importorskip` | An optional dependency (`hypothesis`, `atmodeller`) imported at module top without a preceding `pytest.importorskip('<name>')`. The PR Docker image uses `pip install --no-deps`; without `importorskip`, collection fails. |

The linter runs in two modes:

- `python tools/check_test_quality.py --baseline` walks the suite and writes the per-rule violation counts to `tools/test_quality_baseline.json`.
  This is the floor.
  Regenerate the baseline only after a deliberate sweep that reduced violations.
- `python tools/check_test_quality.py --check` (CI mode) walks the suite, compares the current counts to the baseline, and exits non-zero if any rule's count exceeds the baseline.
  The CI workflow runs this and blocks the PR on regression.

The baseline ratchets one way: the linter refuses to regenerate it if the new total exceeds the old.
Override with `CALLIOPE_TEST_QUALITY_ALLOW_REGRESS=1` only when a new rule was added that surfaces pre-existing violations.

Two advisory modes report gaps without failing CI:

- `python tools/check_test_quality.py --reference-pinned-status`: lists physics sources whose matching `tests/test_<source>.py` has no `@pytest.mark.reference_pinned` test.
- `python tools/check_test_quality.py --physics-invariant-status`: lists physics-source tests that assert no invariant and are not tagged `@pytest.mark.physics_invariant`.

## Local commands

```console
pytest -m unit                              # fast unit tests
pytest -m smoke                             # minimal-config solver tests
pytest -m integration                       # full multi-species CHNS solves
pytest -m slow                              # sweeps and hypothesis fuzz
pytest -m "(unit or smoke) and not skip"    # PR-job selection
pytest -m "not skip"                        # everything that should ever run
```

Coverage:

```console
pytest --cov=calliope --cov-report=term -m "not skip"
pytest --cov=calliope --cov-report=html -m "not skip"   # htmlcov/
```

Lint and structure:

```console
bash tools/validate_test_structure.sh         # module-level marker validator
python tools/check_test_quality.py --check    # AST linter against baseline
python tools/check_test_quality.py --reference-pinned-status
python tools/check_test_quality.py --physics-invariant-status
```

## Public-facing badges versus internal taxonomy

Public-facing badges (README, project website) collapse `smoke + integration + slow` into a single `Integration Tests` category, because a four-way taxonomy is confusing to non-developer readers.
The four-marker internal scheme remains for CI infrastructure granularity: the PR job runs `(unit or smoke)`, the nightly runs everything, and the test-count badge reads the JSON files published on the repository's `badges` branch.

## Badge system

The `Refresh test count badges` workflow (`.github/workflows/publish-test-badges.yml`) regenerates three JSON files, `tests-{total,unit,integration}.json`, from `pytest --collect-only` and publishes them to the root of a dedicated `badges` branch.
The `main` branch requires review for direct pushes, so the badge JSON lives on that separate branch, which shields.io reads by raw URL.
The counts refresh whenever the test suite or source changes on `main`, so they track the suite without running it.

## Coverage thresholds

Two coverage thresholds are declared in `pyproject.toml`:

| Threshold | Tests included | Threshold key | Where it runs |
|---|---|---|---|
| Fast | `unit + smoke` | `[tool.calliope.coverage_fast].fail_under` | PR `Run unit + smoke tests` step |
| Full | `unit + smoke + integration + slow` | `[tool.coverage.report].fail_under` | Nightly `pytest --cov-fail-under=90` |

The nightly run passes `--cov-fail-under=90` as a fixed value and does not read `[tool.coverage.report].fail_under`; the PR pre-flight check guards that key against a decrease.
Both thresholds ratchet toward 90 %, capped at 90 % (`tools/update_coverage_threshold.py` enforces `ECOSYSTEM_CEILING = 90.0`); neither may be manually decreased.
The PR job has a pre-flight step that fetches the base branch's `pyproject.toml` and rejects any PR that drops `[tool.coverage.report].fail_under` below `min(base, 90.0)`.
A one-time ratchet down to the 90 % ceiling is allowed; any drop below 90 % is blocked.

## PR validation pipeline

`.github/workflows/tests.yaml` runs the job `CALLIOPE-check` on every pull request to `main` (opened, reopened, updated or marked ready for review), on every push to `main` and on a manual dispatch.
A draft pull request runs only `ubuntu-latest` with Python 3.12; every other event runs a 2-OS by 2-Python matrix (`ubuntu-latest`, `macos-latest` x `3.12`, `3.13`).
The steps after the setup:

1. **Validate test markers** (`bash tools/validate_test_structure.sh`): rejects a test function with no tier marker (`unit`, `smoke`, `integration`, `slow`) and no `skip`, or with more than one tier marker. The marker can sit on the function, its class or the module.
2. **Run test-quality lint** (`python tools/check_test_quality.py --check`): blocking; rejects regression against `tools/test_quality_baseline.json`.
3. **Check agent instruction files** (`python tools/agents/check_agents_md.py`).
4. **Pre-flight fail_under ratchet check**: rejects any PR that drops `[tool.coverage.report].fail_under` below `min(base, 90.0)`.
5. **Run unit + smoke tests**: `pytest -m "(unit or smoke) and not skip" --cov=calliope --cov-fail-under=${FAST_FAIL_UNDER}`, where `FAST_FAIL_UNDER` is read live from `[tool.calliope.coverage_fast].fail_under`.

Steps 1 to 4 run only on `ubuntu-latest` with Python 3.12, to avoid four redundant runs; step 5 runs on every matrix entry.

Nightly (`.github/workflows/nightly.yml`) runs the full suite, uploads coverage to Codecov, and enforces `--cov-fail-under=90`.

## Canonical specification

The repository-wide rules that every PROTEUS-ecosystem submodule follows are at [proteus-framework.org/PROTEUS/Explanations/ecosystem_testing_standard/](https://proteus-framework.org/PROTEUS/Explanations/ecosystem_testing_standard/).

## References

[^cite-bondar2026]: D. Bondar, A. C. Withers, D. Di Genova, A. Zandonà, H. Bureau, H. Khodja, A. Kurnosov, H. Fei, T. Katsura, *[Compositional dependence of molar absorptivities for infrared absorption bands of H2O in rhyolitic to peridotitic glasses](https://doi.org/10.1016/j.chemgeo.2026.123668)*, Chemical Geology, 722, 123668, 2026.
[^cite-chase1998]: M. W. Chase, *[NIST-JANAF Thermochemical Tables, 4th edition](https://janaf.nist.gov/)*, Journal of Physical and Chemical Reference Data Monograph 9, 1998.
[^cite-chaudhari2025]: A. Chaudhari, M. Masotta, S. Shcheka, H. Keppler, *[The solubility of molecular hydrogen in silicate melts and the origin of hydrogen in the interiors of terrestrial planets](https://doi.org/10.1007/s00410-025-02272-y)*, Contributions to Mineralogy and Petrology, 180, 84, 2025.

[^cite-komabayashi2014]: T. Komabayashi, *[Thermodynamics of melting relations in the system Fe-FeO at high pressure: Implications for oxygen in the Earth's core](https://doi.org/10.1002/2014JB010980)*, Journal of Geophysical Research: Solid Earth, 119, 4164-4177, 2014. [SciX](https://scixplorer.org/abs/2014JGRB..119.4164K/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract). The IW expression of the code uses the free energy of Fe + 0.5 O$_2$ = FeO(liquid) in their Table 6, p. 163.
[^cite-tagawa2021]: S. Tagawa, N. Sakamoto, K. Hirose, S. Yokoo, J. Hernlund, Y. Ohishi, H. Yurimoto, *[Experimental evidence for hydrogen incorporation into Earth's core](https://doi.org/10.1038/s41467-021-22035-0)*, Nature Communications, 12, 2588, 2021. [SciX](https://scixplorer.org/abs/2021NatCo..12.2588T/abstract).
[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
[^cite-sossi2023]: P. A. Sossi, P. M. E. Tollan, J. Badro, D. J. Bower, *[Solubility of water in peridotite liquids and the prevalence of steam atmospheres on rocky planets](https://doi.org/10.1016/j.epsl.2022.117894)*, Earth and Planetary Science Letters, 601, 117894, 2023. [SciX](https://scixplorer.org/abs/2023E%26PSL.60117894S/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-gilmore2026]: T. Gilmore, L. Stixrude, *[Core-envelope miscibility in sub-Neptunes and super-Earths](https://doi.org/10.1038/s41586-025-09970-4)*, Nature, 650, 60-64, 2026.
[^cite-hirschmann2012]: M. M. Hirschmann, A. C. Withers, P. Ardia, N. T. Foley, *[Solubility of molecular hydrogen in silicate melts and consequences for volatile evolution of terrestrial planets](https://doi.org/10.1016/j.epsl.2012.06.031)*, Earth and Planetary Science Letters, 345-348, 38-48, 2012. [SciX](https://scixplorer.org/abs/2012E%26PSL.345...38H/abstract).
[^cite-wang2018]: H. S. Wang, C. H. Lineweaver, T. R. Ireland, *[The elemental abundances (with uncertainties) of the most Earth-like planet](https://doi.org/10.1016/j.icarus.2017.08.024)*, Icarus, 299, 460-474, 2018. [SciX](https://scixplorer.org/abs/2018Icar..299..460W/abstract).
[^cite-libourel2003]: G. Libourel, B. Marty, F. Humbert, *[Nitrogen solubility in basaltic melt. Part I. Effect of oxygen fugacity](https://doi.org/10.1016/S0016-7037(03)00259-X)*, Geochimica et Cosmochimica Acta, 67, 4123-4135, 2003. [SciX](https://scixplorer.org/abs/2003GeCoA..67.4123L/abstract).
[^cite-boulliung2020]: J. Boulliung, E. Füri, C. Dalou, L. Tissandier, L. Zimmermann, Y. Marrocchi, *[Oxygen fugacity and melt composition controls on nitrogen solubility in silicate melts](https://doi.org/10.1016/j.gca.2020.06.020)*, Geochimica et Cosmochimica Acta, 284, 120-133, 2020. [SciX](https://scixplorer.org/abs/2020GeCoA.284..120B/abstract).
[^cite-oneillmavrogenes2002]: H. St. C. O'Neill, J. A. Mavrogenes, *[The sulfide capacity and the sulfur content at sulfide saturation of silicate melts at 1400 °C and 1 bar](https://doi.org/10.1093/petrology/43.6.1049)*, Journal of Petrology, 43, 1049-1087, 2002. [SciX](https://scixplorer.org/abs/2002JPet...43.1049O/abstract).
[^cite-braune1951]: H. Braune, S. Peter, V. Neveling, *[Die Dissoziation des Schwefeldampfes](https://doi.org/10.1515/zna-1951-0105)*, Zeitschrift für Naturforschung A, 6, 32-37, 1951.
[^cite-rau1973]: H. Rau, T. R. N. Kutty, J. R. F. Guedes de Carvalho, *[Thermodynamics of sulphur vapour](https://doi.org/10.1016/S0021-9614(73)80045-X)*, The Journal of Chemical Thermodynamics, 5, 833-844, 1973.
