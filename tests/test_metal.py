"""Tests for `src/calliope/metal.py`: the metal-silicate partition coefficient file.

Contract clauses: a file with schema_version 1 and one section per element (H, C, N,
S, O, Si) loads with every field typed and checked; each malformed field (a TOML
boolean or string where a number belongs, NaN, inf, an unknown form, quantity or
basis, a mole basis without its silicate basis, a reversed or non-finite range, a
pressure unit other than GPa, an interaction term for an unknown element, a
covariance that is not square, not symmetric, not positive semidefinite or of the
wrong size) raises PartitionTableError naming the element and field; the packaged
placeholder file loads and says that it is a placeholder.
"""

from __future__ import annotations

import json
import math
import platform
from importlib import resources
from pathlib import Path

import numpy as np
import pytest

from calliope import metal
from calliope.metal import (
    ELEMENTS,
    PartitionTableError,
    check_law,
    core_light_elements,
    exchange_metal,
    get_law,
    law_names,
    load_partition_table,
    log10_D,
    mass_D,
    metal_masses,
    out_of_range,
    range_distance,
    register_law,
)

hypothesis = pytest.importorskip('hypothesis')
from hypothesis import given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

# stored outputs of the solve and the packaged laws (commit and platform in the file meta)
REFERENCE_OUTPUTS = Path(__file__).parent / 'data' / 'reference_outputs.json'

# Tagawa et al. 2021 Eq. 2 for H, the shape every entry of the file has
_H = {
    'form': '"log10_linear"',
    'quantity': '"K_D"',
    'basis': '"mole_xprime_noHC"',
    'silicate_basis': '"single_cation"',
    'a': '2.42',
    'b': '-2892.0',
    'c': '-32.0',
    'd': '-0.25',
    'e': '0.0',
    'dIW_factor': '1.0',
    'eps': '{}',
    'covariance': '[]',
    'P_range_GPa': '[30.0, 60.0]',
    'T_range_K': '[3080.0, 4560.0]',
    'dIW_range': '[-1.33, -0.88]',
    'P_unit': '"GPa"',
    'source': '"Tagawa et al. 2021, Nat. Commun. 12, 2588, Eq. 2"',
    'doi': '"10.1038/s41467-021-22035-0"',
}


def _text(entries=None, header='schema_version = 1'):
    """TOML text with a meta table and one section per element of `entries`."""
    entries = {'H': _H} if entries is None else entries
    out = [header, '[meta]', 'name = "test"', 'placeholder = true']
    for el, fields in entries.items():
        out.append(f'[{el}]')
        out += [f'{k} = {v}' for k, v in fields.items()]
    return '\n'.join(out) + '\n'


def _write(tmp_path, text):
    path = tmp_path / 'partition.toml'
    path.write_text(text)
    return path


def _with(**changes):
    """The H entry with fields replaced (value None removes the field)."""
    fields = dict(_H)
    for k, v in changes.items():
        if v is None:
            fields.pop(k)
        else:
            fields[k] = v
    return {'H': fields}


def _as(el, **changes):
    """The changed H entry of :func:`_with` under the section of element ``el``."""
    return {el: _with(**changes)['H']}


class TestValidFile:
    """A well-formed file loads with typed fields."""

    def test_tagawa_entry_loads_with_numbers_and_ranges(self, tmp_path):
        """Every coefficient is a float, the ranges are pairs and the meta table is kept."""
        table = load_partition_table(_write(tmp_path, _text()))
        h = table['H']
        assert h['a'] == pytest.approx(2.42)
        assert h['c'] == pytest.approx(-32.0)
        assert h['P_range_GPa'] == (pytest.approx(30.0), pytest.approx(60.0))
        assert h['eps'] == {}
        assert table['meta']['placeholder'] is True
        assert set(table) == {'schema_version', 'meta', 'H'}

    def test_interaction_terms_and_matching_covariance_load(self, tmp_path):
        """Two eps terms need a 7 x 7 covariance in the order a, b, c, d, e, eps by name."""
        cov = [[1.0 if i == j else 0.0 for j in range(7)] for i in range(7)]
        entry = _with(eps='{ S = 9.6, O = -19.5 }', covariance=str(cov))
        table = load_partition_table(_write(tmp_path, _text(entry)))
        assert table['H']['eps'] == {'O': pytest.approx(-19.5), 'S': pytest.approx(9.6)}
        assert len(table['H']['covariance']) == 7

    def test_empty_range_means_an_unknown_range(self, tmp_path):
        """An empty list is a range the source does not give: it loads as None."""
        table = load_partition_table(
            _write(tmp_path, _text(_with(T_range_K='[]', dIW_range='[]')))
        )
        assert table['H']['T_range_K'] is None
        assert table['H']['dIW_range'] is None
        assert table['H']['P_range_GPa'] == (pytest.approx(30.0), pytest.approx(60.0))

    def test_packaged_placeholder_covers_every_element(self):
        """The default file is the placeholder set, flagged as such, with all 6 elements."""
        table = load_partition_table()
        assert table['meta']['placeholder'] is True
        assert set(ELEMENTS) <= set(table)
        assert ELEMENTS == ('H', 'C', 'N', 'S', 'O', 'Si')
        for el in ELEMENTS:
            assert table[el]['source'] and math.isfinite(table[el]['a'])


class TestMalformedFile:
    """Each malformed field raises PartitionTableError with the element and the field."""

    @pytest.mark.parametrize(
        'entry, field',
        [
            (_with(a='true'), 'a'),
            (_with(b='"-2892"'), 'b'),
            (_with(c='nan'), 'c'),
            (_with(d='inf'), 'd'),
            (_with(e=None), 'e'),
            (_with(dIW_factor='-inf'), 'dIW_factor'),
            (_with(form='"power_law"'), 'form'),
            (_with(quantity='"Kd"'), 'quantity'),
            (_with(basis='"molar"'), 'basis'),
            (_with(silicate_basis=None), 'silicate_basis'),
            (_with(silicate_basis='"oxide"'), 'silicate_basis'),
            (_with(P_range_GPa='[60.0, 30.0]'), 'P_range_GPa'),
            (_with(T_range_K='[3100.0, nan]'), 'T_range_K'),
            (_with(dIW_range='[-1.0]'), 'dIW_range'),
            (_with(P_unit='"Pa"'), 'P_unit'),
            (_with(eps='{ Xe = 1.0 }'), 'eps'),
            (_with(eps='{ S = true }'), 'eps'),
            (_with(covariance='[[1.0, 0.0], [0.0, 1.0]]'), 'covariance'),
            (_with(covariance='[[1.0, 2.0, 0.0, 0.0, 0.0]]'), 'covariance'),
            (_with(covariance='[1.0, 2.0]'), 'covariance'),
            (_with(covariance='[[1.0, 0.0], [0.0]]'), 'covariance'),
            (_with(source='""'), 'source'),
        ],
        ids=[
            'bool_coefficient',
            'string_coefficient',
            'nan_coefficient',
            'inf_coefficient',
            'missing_coefficient',
            'infinite_diw_factor',
            'unknown_form',
            'unknown_quantity',
            'unknown_basis',
            'mole_basis_without_silicate_basis',
            'unknown_silicate_basis',
            'reversed_pressure_range',
            'nan_temperature_range',
            'short_diw_range',
            'pressure_in_pa',
            'eps_unknown_element',
            'eps_bool',
            'covariance_wrong_size',
            'covariance_not_square',
            'covariance_flat_list',
            'covariance_ragged',
            'empty_source',
        ],
    )
    def test_malformed_field_raises_with_its_name(self, tmp_path, entry, field):
        """The error names the element and the field, and is a ValueError."""
        with pytest.raises(PartitionTableError) as exc:
            load_partition_table(_write(tmp_path, _text(entry)))
        assert "'H'" in str(exc.value) and f"'{field}'" in str(exc.value)
        assert isinstance(exc.value, ValueError)

    @pytest.mark.parametrize(
        'el, changes, field',
        [
            ('H', {'form': '"exchange_KD"'}, 'form'),
            ('O', {'form': '"log10_linear"', 'quantity': '"D"', 'basis': '"mass"'}, 'form'),
            ('O', {'quantity': '"D"'}, 'quantity'),
            ('Si', {'basis': '"mass"'}, 'basis'),
            ('Si', {'basis': '"mole_xprime_noHC"'}, 'basis'),
            ('O', {'d': '0.5'}, 'd'),
            ('O', {'e': '-0.1'}, 'e'),
            ('Si', {'eps': '{ O = -5.0 }'}, 'eps'),
            ('O', {'dIW_factor': '2.0'}, 'dIW_factor'),
        ],
        ids=[
            'H_exchange_form',
            'O_linear_form',
            'exchange_quantity_D',
            'exchange_basis_mass',
            'exchange_basis_xprime',
            'exchange_d_term',
            'exchange_e_term',
            'exchange_eps_term',
            'exchange_diw_factor',
        ],
    )
    def test_unread_field_values_are_refused(self, tmp_path, el, changes, field):
        """A value the evaluator of the element does not read is refused, naming the field."""
        exchange = {
            **_H,
            'form': '"exchange_KD"',
            'quantity': '"K_D"',
            'basis': '"mole"',
            'a': '0.986',
            'b': '-3275.0',
            'c': '0.0',
            'd': '0.0',
        }
        entry = dict(_H if el == 'H' else exchange)
        entry.update(changes)
        with pytest.raises(PartitionTableError) as exc:
            load_partition_table(_write(tmp_path, _text({el: entry})))
        assert f"'{el}'" in str(exc.value) and f"'{field}'" in str(exc.value)
        # the unchanged entry of the same element loads
        base = _H if el == 'H' else exchange
        assert load_partition_table(_write(tmp_path, _text({el: base})))[el]['form']

    def test_evaluators_refuse_an_entry_of_the_other_form(self):
        """A table built in code bypasses the loader: mass_D and exchange_metal check the form."""
        table = load_partition_table()
        exchange_h = dict(table['H'], form='exchange_KD')
        with pytest.raises(PartitionTableError, match="'form'"):
            mass_D(exchange_h, 50.0, 3500.0, -2.0, {}, {})
        linear_o = dict(table, O=dict(table['O'], form='log10_linear'))
        with pytest.raises(PartitionTableError, match="'form'"):
            exchange_metal(linear_o, 50.0, 3500.0, -2.0)
        assert mass_D(table['H'], 50.0, 3500.0, -2.0, {}, {}) > 0
        assert 0 < exchange_metal(table, 50.0, 3500.0, -2.0, elements=('Si',))['Si'] < 1

    def test_element_entry_must_be_a_table(self, tmp_path):
        """An element given as a value instead of a table is refused with its name."""
        text = 'schema_version = 1\nH = 3.0\n[meta]\nname = "x"\nplaceholder = true\n'
        with pytest.raises(PartitionTableError) as exc:
            load_partition_table(_write(tmp_path, text))
        assert "'H'" in str(exc.value) and 'table' in str(exc.value)
        assert isinstance(exc.value, ValueError)

    @pytest.mark.parametrize(
        'cov, reason',
        [
            (
                [
                    [1.0, 0.5, 0, 0, 0],
                    [0.4, 1.0, 0, 0, 0],
                    [0, 0, 1.0, 0, 0],
                    [0, 0, 0, 1.0, 0],
                    [0, 0, 0, 0, 1.0],
                ],
                'symmetric',
            ),
            (
                [
                    [1.0, 2.0, 0, 0, 0],
                    [2.0, 1.0, 0, 0, 0],
                    [0, 0, 1.0, 0, 0],
                    [0, 0, 0, 1.0, 0],
                    [0, 0, 0, 0, 1.0],
                ],
                'semidefinite',
            ),
        ],
        ids=['asymmetric', 'negative_eigenvalue'],
    )
    def test_covariance_must_be_a_covariance(self, tmp_path, cov, reason):
        """An asymmetric matrix or one with a negative eigenvalue (here -1) is refused."""
        with pytest.raises(PartitionTableError) as exc:
            load_partition_table(_write(tmp_path, _text(_with(covariance=str(cov)))))
        assert reason in str(exc.value)
        assert "'covariance'" in str(exc.value)

    @pytest.mark.parametrize(
        'header, message',
        [
            ('', 'schema_version'),
            ('schema_version = 2', 'schema_version'),
            ('schema_version = true', 'schema_version'),
            ('schema_version = 1.0', 'schema_version'),
        ],
        ids=['missing_version', 'future_version', 'bool_version', 'float_version'],
    )
    def test_schema_version_must_be_one(self, tmp_path, header, message):
        """Only schema version 1 (an integer, not a boolean) is read."""
        with pytest.raises(PartitionTableError) as exc:
            load_partition_table(_write(tmp_path, _text(header=header)))
        assert message in str(exc.value)
        assert load_partition_table(_write(tmp_path, _text()))['schema_version'] == 1

    def test_unknown_element_section_and_missing_meta_raise(self, tmp_path):
        """A section that is no element is refused, as is a file without its meta table."""
        with pytest.raises(PartitionTableError, match="'Xe'"):
            load_partition_table(_write(tmp_path, _text({'Xe': _H})))
        with pytest.raises(PartitionTableError, match='meta'):
            load_partition_table(_write(tmp_path, 'schema_version = 1\n[H]\na = 1.0\n'))

    def test_meta_needs_a_name(self, tmp_path):
        """A [meta] table without a non-empty name or without its placeholder flag is refused."""
        text = _text().replace('name = "test"\n', '')
        with pytest.raises(PartitionTableError, match='name'):
            load_partition_table(_write(tmp_path, text))
        no_flag = _text().replace('placeholder = true\n', '')
        with pytest.raises(PartitionTableError, match='placeholder'):
            load_partition_table(_write(tmp_path, no_flag))

    @pytest.mark.parametrize('key', ['esp', 'g'])
    def test_unknown_key_in_an_entry_is_refused(self, tmp_path, key):
        """A key outside the schema (a misspelt eps, an extra coefficient) is refused."""
        entry = dict(_H, **{key: '{ O = 1.0 }' if key == 'esp' else '7.0'})
        with pytest.raises(PartitionTableError) as exc:
            load_partition_table(_write(tmp_path, _text({'H': entry})))
        assert repr(key) in str(exc.value) and "'H'" in str(exc.value)

    @pytest.mark.parametrize(
        'field, pair', [('P_range_GPa', '[-30.0, 60.0]'), ('T_range_K', '[-5.0, 4560.0]')]
    )
    def test_negative_pressure_or_temperature_range_is_refused(self, tmp_path, field, pair):
        """P and T ranges start at 0 or above; a negative dIW range is valid."""
        with pytest.raises(PartitionTableError, match=field):
            load_partition_table(_write(tmp_path, _text(_with(**{field: pair}))))
        table = load_partition_table(_write(tmp_path, _text(_with(dIW_range='[-3.0, -1.0]'))))
        assert table['H']['dIW_range'] == (-3.0, -1.0)

    def test_missing_file_raises_file_not_found(self, tmp_path):
        """A path that does not exist is an OSError, not a malformed table."""
        with pytest.raises(FileNotFoundError):
            load_partition_table(tmp_path / 'none.toml')
        assert not (tmp_path / 'none.toml').exists()


@settings(derandomize=True, max_examples=100, deadline=None)
@given(st.floats(allow_nan=True, allow_infinity=True))
def test_any_float_coefficient_loads_only_when_finite(tmp_path_factory, value):
    """Over every float, a coefficient loads exactly when it is finite."""
    path = tmp_path_factory.mktemp('h') / 'partition.toml'
    path.write_text(_text(_with(a=repr(value))))
    if math.isfinite(value):
        assert load_partition_table(path)['H']['a'] == value
    else:
        with pytest.raises(PartitionTableError, match="'a'"):
            load_partition_table(path)


class TestLaw:
    """The log10 D law of an entry and its range flag."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    @pytest.mark.parametrize(
        'p_gpa, t_k, expected',
        [(20.0, 3000.0, 1.2427), (135.0, 4000.0, 0.6170), (300.0, 5000.0, -0.0784)],
    )
    def test_tagawa_eq2_values(self, p_gpa, t_k, expected):
        """Tagawa et al. 2021 Eq. 2: log10 K_D = 2.42 - 2892/T - 32.0 P/T (dIW 0), 4 decimals."""
        h = load_partition_table()['H']
        val = log10_D(h, p_gpa, t_k, 0.0)
        assert val == pytest.approx(expected, abs=5e-5)
        # the dIW term is -dIW/4: one log unit more reduced raises log10 D by 0.25
        assert log10_D(h, p_gpa, t_k, -1.0) - val == pytest.approx(0.25, abs=1e-12)
        # Tagawa Eq. 10 (0.692 - 4590/T + 141 P/T) differs by more than 0.3 at each point
        assert abs(val - (0.692 - 4590 / t_k + 141 * p_gpa / t_k)) > 0.3

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_fischer_eq1_single_stage_value(self):
        """Fischer et al. 2020 p3: Eq. 1 gives D_C = 0.550 at 54 GPa, 4100 K, NBO/T 2.6, IW-2.2, X_O 0.06, X_S 0.03."""
        c = load_partition_table()['C']
        d_c = 10 ** log10_D(c, 54.0, 4100.0, -2.2, x_metal={'O': 0.06, 'S': 0.03}, nbo_t=2.6)
        assert d_c == pytest.approx(0.550, abs=5e-4)
        # Suer SA prints the dIW coefficient as 0.328: that law lands far outside
        wrong = 10 ** (log10_D(c, 54.0, 4100.0, -2.2, {'O': 0.06, 'S': 0.03}, 2.6) + 0.09 * 2.2)
        assert abs(wrong - d_c) > 0.1
        # without the O and S terms D_C is 0.447
        assert 10 ** log10_D(c, 54.0, 4100.0, -2.2, nbo_t=0.0) == pytest.approx(0.447, abs=2e-3)

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    @pytest.mark.parametrize(
        'el, p_gpa, t_k, d_lo, d_hi',
        [('N', 20.0, 3000.0, 1.0, 39.0), ('S', 60.0, 4000.0, 10.0, 173.0)],
    )
    def test_suer_lines(self, el, p_gpa, t_k, d_lo, d_hi):
        """Suer et al. 2023 Table 1: D_N 1 and 39, D_S 10 and 173 at dIW -4 and -1."""
        entry = load_partition_table()[el]
        assert 10 ** log10_D(entry, p_gpa, t_k, -4.0) == pytest.approx(d_lo, rel=1e-5)
        assert 10 ** log10_D(entry, p_gpa, t_k, -1.0) == pytest.approx(d_hi, rel=1e-5)

    def test_diw_factor_multiplies_the_diw_term(self):
        """dIW_factor 2 doubles the d dIW term."""
        entry = load_partition_table()['N']
        one = log10_D(entry, 20.0, 3000.0, -2.0)
        two = log10_D(dict(entry, dIW_factor=2.0), 20.0, 3000.0, -2.0)
        assert two - one == pytest.approx(entry['d'] * -2.0, rel=1e-12)
        zero = log10_D(dict(entry, dIW_factor=0.0), 20.0, 3000.0, -2.0)
        assert zero == pytest.approx(one + 2.0 * entry['d'], rel=1e-12)

    def test_out_of_range_flags_each_axis_and_unknown_ranges(self):
        """A point outside any range, or on an axis whose range is unknown, is flagged."""
        table = load_partition_table()
        h, o = table['H'], table['O']
        assert not out_of_range(h, 45.0, 4000.0, -1.0)
        assert out_of_range(h, 135.0, 4000.0, -1.0)
        assert out_of_range(h, 45.0, 2500.0, -1.0)
        assert out_of_range(h, 45.0, 4000.0, -2.3)
        assert out_of_range(o, 50.0, 4000.0, -2.0)

    def test_non_finite_condition_raises(self):
        """A NaN pressure, a non-positive temperature or a metal fraction of 1 is refused."""
        c = load_partition_table()['C']
        for args in ((math.nan, 4000.0, -2.0), (50.0, 0.0, -2.0), (50.0, 4000.0, math.inf)):
            with pytest.raises(ValueError):
                log10_D(c, *args)
        with pytest.raises(ValueError, match='X_O'):
            log10_D(c, 50.0, 4000.0, -2.0, x_metal={'O': 1.0})


class TestBasis:
    """Molar D on the H- and C-free metal basis converted to core mass fractions."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    @pytest.mark.parametrize(
        'd_h, d_c, w_o, w_si, w_s, core_h, core_c',
        [
            (92, 67, 0.00, 3.43, 2.00, 0.68, 0.75),
            (56, 96, 2.52, 4.42, 2.00, 0.45, 1.15),
            (44, 107, 1.49, 7.78, 2.00, 0.35, 1.29),
        ],
        ids=['wade_wood_40gpa', 'siebert_50gpa', 'fischer_54gpa'],
    )
    def test_tsutsumi_single_stage_core(self, d_h, d_c, w_o, w_si, w_s, core_h, core_c):
        """Tsutsumi et al. 2025 SI Table 1: BSE 710 ppm H2O, 120 ppm C, KLB-1 melt (Takahashi 1986)."""
        w_melt = {'H': 710e-6 * 2 * 1.008 / 18.01528, 'C': 120e-6}
        fixed = {'O': w_o / 100, 'Si': w_si / 100, 'S': w_s / 100}
        w = core_light_elements({'H': d_h, 'C': d_c}, w_melt, fixed)
        assert round(100 * w['H'], 2) == pytest.approx(core_h, abs=1e-9)
        assert round(100 * w['C'], 2) == pytest.approx(core_c, abs=1e-9)
        assert 0 < w['H'] < 0.01 and 0 < w['C'] < 0.02

    def test_plain_mass_d_misses_the_wade_wood_case(self):
        """Without the basis conversion, D times the melt H gives 0.73 wt%, not 0.68 (40 GPa case)."""
        w_melt = {'H': 710e-6 * 2 * 1.008 / 18.01528, 'C': 120e-6}
        plain = 92 * w_melt['H'] * 100
        w = core_light_elements({'H': 92, 'C': 67}, w_melt, {'Si': 0.0343, 'S': 0.02})
        assert round(plain, 2) != pytest.approx(0.68, abs=1e-9)
        assert abs(plain / (100 * w['H']) - 1) > 0.06

    def test_elements_outside_their_roles_are_refused(self):
        """D_x is for H and C, the fixed fractions for O, Si, S and N; anything else raises."""
        w_melt = {'H': 7.94e-5, 'C': 1.2e-4}
        for d_x, fixed in (
            ({'H': 50, 'N': 5}, {}),
            ({'H': 50}, {'C': 0.01}),
            ({}, {'H': 0.01}),
        ):
            with pytest.raises(ValueError, match='d_x takes H and C'):
                core_light_elements(d_x, w_melt, fixed)
        # the edge: every allowed role filled is accepted and leaves iron
        w = core_light_elements(
            {'H': 50, 'C': 50}, w_melt, {'O': 0.01, 'Si': 0.01, 'S': 0.01, 'N': 0.01}
        )
        assert 0 < w['H'] < 0.01 and 0 < w['C'] < 0.01

    def test_lighter_metal_holds_more_h_and_c_at_fixed_mole_ratio(self):
        """O and Si are lighter than Fe: a kg of metal holds more H- and C-free moles, so more H."""
        w_melt = {'H': 7.94e-5, 'C': 1.2e-4}
        clean = core_light_elements({'H': 50, 'C': 50}, w_melt, {})
        loaded = core_light_elements({'H': 50, 'C': 50}, w_melt, {'O': 0.05, 'Si': 0.05})
        assert loaded['H'] > clean['H'] and loaded['C'] > clean['C']
        # the ratio is the moles per kg of the H- and C-free metal, about 1.17 here
        assert loaded['H'] / clean['H'] == pytest.approx(loaded['C'] / clean['C'], rel=1e-3)
        with pytest.raises(ValueError, match='no iron'):
            core_light_elements({'H': 50, 'C': 50}, w_melt, {'O': 0.6, 'Si': 0.5})


class TestMetalReservoir:
    """The metal term of the element balance: core_i = D_i M_metal w_i(melt)."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    @pytest.mark.parametrize('d', [0.1, 1.0, 10.0, 30.0, 100.0])
    def test_gas_free_core_fraction_is_dx_over_one_plus_dx(self, d):
        """Melt and metal alone: the core holds f = Dx/(1 + Dx) of an element, x = 0.325/0.675."""
        m_planet, x = 6e24, 0.325 / 0.675
        ddict = {
            'M_mantle': 0.675 * m_planet,
            'Phi_global': 1.0,
            'metal_mass': 0.325 * m_planet,
        }
        total = 1e20
        melt = total / (1 + d * x)  # the gas-free balance melt + core = total
        core = metal_masses({'H': melt}, ddict, {'H': d})['H']
        f = core / (melt + core)
        assert f == pytest.approx(d * x / (1 + d * x), rel=1e-12)
        assert melt + core == pytest.approx(total, rel=1e-12)
        # f = Dx (no melt back-reaction) would exceed the right value by a factor 1 + Dx
        if d >= 1.0:
            assert abs(f - d * x) > 0.3 * f

    def test_no_metal_gives_no_core_term_and_no_melt_raises(self):
        """metal_mass 0 gives zero core masses; metal with Phi_global 0 has no melt to equilibrate."""
        ddict = {'M_mantle': 4e24, 'Phi_global': 1.0, 'metal_mass': 0.0}
        assert metal_masses({'H': 1e20, 'C': 1e19}, ddict, {'H': 50.0, 'C': 5.0}) == {
            'H': 0.0,
            'C': 0.0,
        }
        ddict.update(metal_mass=2e24, Phi_global=0.0)
        with pytest.raises(ValueError, match='melt'):
            metal_masses({'H': 1e20}, ddict, {'H': 50.0})
        ddict.update(Phi_global=0.5)
        with pytest.raises(ValueError, match='D'):
            metal_masses({'H': 1e20}, ddict, {'H': -1.0})
        for bad in (-1.0, math.nan):
            with pytest.raises(ValueError, match='metal_mass'):
                metal_masses({'H': 1e20}, {**ddict, 'metal_mass': bad}, {'H': 50.0})


class TestMassD:
    """The mass-basis D that the element balance uses."""

    @staticmethod
    def _const(log10_d, basis):
        entry = dict(load_partition_table()['H'])
        entry.update(a=log10_d, b=0.0, c=0.0, d=0.0, e=0.0, eps={}, basis=basis)
        return entry

    @pytest.mark.physics_invariant
    def test_xprime_basis_reproduces_the_closed_form_core(self):
        """On the self-consistent metal, D_w times the melt H equals the closed-form core H."""
        w_melt = {'H': 710e-6 * 2 * 1.008 / 18.01528, 'C': 120e-6}
        fixed = {'Si': 0.0343, 'S': 0.02}
        core = core_light_elements({'H': 92, 'C': 67}, w_melt, fixed)
        w_metal = {**fixed, **core}
        d_w = mass_D(
            self._const(math.log10(92), 'mole_xprime_noHC'), 45.0, 3750.0, -2.3, w_metal, w_melt
        )
        assert d_w * w_melt['H'] == pytest.approx(core['H'], rel=1e-12)
        # the conversion factor is not 1: plain D would put 7 % more H in the core
        assert abs(92 / d_w - 1) > 0.06

    def test_mass_basis_is_the_law_itself(self):
        """A mass-basis entry gives 10**log10_D whatever the metal and melt."""
        entry = self._const(1.5, 'mass')
        d_w = mass_D(entry, 45.0, 3750.0, -2.3, {'O': 0.05}, {'H': 1e-4})
        assert d_w == pytest.approx(10**1.5, rel=1e-15)
        assert mass_D(entry, 45.0, 3750.0, -2.3, {}, {}) == pytest.approx(d_w, rel=1e-15)

    @pytest.mark.physics_invariant
    def test_eps_terms_take_x_over_the_h_and_c_free_metal(self):
        """X_O, X_S of the C law are mole fractions over the metal without H and C (x')."""
        from calliope.constants import molar_mass, molar_mass_rock
        from calliope.metal import KLB1

        c = load_partition_table()['C']
        w = {'H': 0.003, 'C': 1e-4, 'O': 0.05, 'S': 0.02}
        n = {el: w[el] / molar_mass[el] for el in w}
        free = (1 - sum(w.values())) / molar_mass_rock['Fe'] + n['O'] + n['S']
        x = {el: n[el] / free for el in ('O', 'S')}
        expected = 10 ** log10_D(c, 50.0, 3500.0, -2.0, x, 2.6)
        got = mass_D(c, 50.0, 3500.0, -2.0, w, {}, KLB1, 2.6)
        assert got == pytest.approx(expected, rel=1e-12)
        # H and C in the denominator dilute X_O, and eps_O = -19.5 then lowers D_C
        every = free + n['H'] + n['C']
        diluted = 10 ** log10_D(c, 50.0, 3500.0, -2.0, {el: n[el] / every for el in x}, 2.6)
        assert got / diluted > 1.3

    def test_mole_basis_counts_every_metal_element(self):
        """A 'mole' entry converts with the moles of the whole metal, H included."""
        from calliope.constants import molar_mass, molar_mass_rock

        w = {'H': 0.003, 'O': 0.05}
        n_fe = (1 - sum(w.values())) / molar_mass_rock['Fe']
        free = n_fe + w['O'] / molar_mass['O']
        args = (45.0, 3750.0, -2.3, w, {'H': 1e-4})
        ratio = mass_D(self._const(1.0, 'mole'), *args) / mass_D(
            self._const(1.0, 'mole_xprime_noHC'), *args
        )
        assert ratio == pytest.approx((free + w['H'] / molar_mass['H']) / free, rel=1e-12)
        assert ratio > 1.1

    def test_nbo_t_defaults_to_the_documented_2_6(self):
        """mass_D and log10_D without NBO/T use 2.6, the solve default."""
        c = load_partition_table()['C']
        args = (50.0, 3500.0, -2.0)
        assert log10_D(c, *args) == log10_D(c, *args, nbo_t=2.6)
        w = {'O': 0.05, 'S': 0.02}
        assert mass_D(c, *args, w, {}) == mass_D(c, *args, w, {}, nbo_t=2.6)

    def test_law_that_overflows_raises_a_named_value_error(self):
        """A D or K_D beyond the float range raises ValueError with the conditions."""
        table = load_partition_table()
        with pytest.raises(ValueError, match='H law: .* dIW -2000 overflows'):
            mass_D(table['H'], 50.0, 3500.0, -2000.0, {}, {})
        # log10 D_N = 2.12 + 0.530 dIW = 310.3, just above the float range
        with pytest.raises(ValueError, match='N law: 10\\*\\*310'):
            mass_D(table['N'], 20.0, 3000.0, 581.0, {}, {})
        with pytest.raises(ValueError, match='O exchange: .* overflows'):
            exchange_metal(table, 50.0, 3500.0, 2000.0)
        # each factor of x_O stays below 1e308, their product does not
        with pytest.raises(ValueError, match='exchange is not finite .* dIW 615.9'):
            exchange_metal(table, 50.0, 5000.0, 615.9, elements=('O',), check=False)

    def test_metal_with_no_iron_raises(self):
        """Light elements that sum to 1 leave no iron for the metal basis."""
        entry = self._const(1.0, 'mole_xprime_noHC')
        with pytest.raises(ValueError, match='no iron'):
            mass_D(entry, 45.0, 3750.0, -2.3, {'O': 0.6, 'Si': 0.4}, {'H': 1e-4})
        assert mass_D(entry, 45.0, 3750.0, -2.3, {'O': 0.1}, {'H': 1e-4}) > 0


class TestExchange:
    """O and Si in the metal from the exchange K_D of FeO = Fe + O and SiO2 + 2 Fe = Si + 2 FeO."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_ideal_exchange_mole_fractions(self):
        """x_O = K_D 10^(dIW/2) and x_Si = K_D x_SiO2 10^(-dIW), Tagawa SI Table 3 (refs. 2, 57)."""
        table = load_partition_table()
        t_k, d_iw = 4000.0, -2.0
        x = exchange_metal(table, 50.0, t_k, d_iw)
        k_o = 10 ** (0.986 - 3275.0 / t_k)
        k_si = 10 ** (0.549 - 12324.0 / t_k)
        x_sio2 = (44.48 / 60.083) / 1.96965  # KLB-1 single-cation basis, mol per 100 g
        assert x['O'] == pytest.approx(k_o * 10 ** (d_iw / 2), rel=1e-12)
        assert x['Si'] == pytest.approx(k_si * x_sio2 * 10 ** (-d_iw), rel=1e-3)
        # read as the K of the half reaction, K_D is squared: x_Si about 3e-4, not 0.11
        assert x['Si'] > 100 * k_si**2 * x_sio2 * 10 ** (-d_iw)

    def test_more_oxidised_metal_takes_more_o_and_less_si(self):
        """Raising dIW by 1 multiplies x_O by 10^0.5 and x_Si by 10^-1; too much raises."""
        table = load_partition_table()
        lo = exchange_metal(table, 50.0, 4000.0, -2.0)
        hi = exchange_metal(table, 50.0, 4000.0, -1.0)
        assert hi['O'] / lo['O'] == pytest.approx(10**0.5, rel=1e-12)
        assert hi['Si'] / lo['Si'] == pytest.approx(0.1, rel=1e-12)
        with pytest.raises(ValueError, match='no iron'):
            exchange_metal(table, 50.0, 4000.0, -6.0)

    def test_one_partitioned_element_ignores_the_other_law(self):
        """With only O partitioned the Si law is not evaluated, so a reduced dIW passes."""
        table = load_partition_table()
        both = exchange_metal(table, 50.0, 4000.0, -2.0)
        only_o = exchange_metal(table, 50.0, 4000.0, -2.0, elements=('O',))
        assert set(only_o) == {'O'}
        assert only_o['O'] == pytest.approx(both['O'], rel=1e-15)
        # at dIW -8 the Si law alone exceeds 1, the O law gives a small x_O
        assert exchange_metal(table, 50.0, 4000.0, -8.0, elements=('O',))['O'] < 1e-3
        with pytest.raises(ValueError, match='no iron'):
            exchange_metal(table, 50.0, 4000.0, -8.0, elements=('Si',))


# Tagawa et al. 2021 SI Table 1: P [GPa], T [K], dIW, measured log10 K_D and its 1 sigma
TAGAWA_RUNS = [
    (46.0, 3920.0, -0.88, 1.32, 0.06),
    (48.0, 3450.0, -0.99, 1.10, 0.06),
    (57.0, 3860.0, -1.08, 1.22, 0.05),
    (60.0, 4560.0, -1.17, 1.37, 0.05),
    (47.0, 4230.0, -1.27, 1.35, 0.06),
    (30.0, 3080.0, -1.33, 1.18, 0.06),
]


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_tagawa_runs_lie_within_one_sigma_of_eq2(validation_plot):
    """Tagawa et al. 2021 SI Table 1: each of the 6 runs within its 1 sigma of the H law."""
    h = load_partition_table()['H']
    fit = [log10_D(h, p, t, 0.0) for p, t, _, _, _ in TAGAWA_RUNS]
    ratio = [(m - f) / s for (_, _, _, m, s), f in zip(TAGAWA_RUNS, fit)]
    assert max(abs(r) for r in ratio) <= 1.0
    # Tagawa Eq. 10 (fit with the multi-anvil data) misses every run by more than 2 sigma
    eq10 = [0.692 - 4590 / t + 141 * p / t for p, t, _, _, _ in TAGAWA_RUNS]
    assert min(abs(m - e) / s for (_, _, _, m, s), e in zip(TAGAWA_RUNS, eq10)) > 2.0
    # the ranges of the H entry are those of the 6 runs, so every run is in range
    assert not any(out_of_range(h, p, t, d) for p, t, d, _, _ in TAGAWA_RUNS)
    assert out_of_range(h, 30.0, 3079.0, -1.33) and out_of_range(h, 60.0, 4561.0, -1.17)

    def figure():
        import matplotlib.pyplot as plt

        meas = [r[3] for r in TAGAWA_RUNS]
        fig, ax = plt.subplots()
        ax.errorbar(fit, meas, yerr=[r[4] for r in TAGAWA_RUNS], fmt='o', label='runs #1-#6')
        ax.plot([1.0, 1.5], [1.0, 1.5], ls='--', color=plt.rcParams['text.color'], label='1:1')
        ax.set(xlabel=r'Eq. 2 $\log_{10} K_D$', ylabel=r'measured $\log_{10} K_D$')
        ax.legend()
        fig.tight_layout()
        return fig

    validation_plot(figure, 'metal_tagawa2021_h_runs')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_gas_free_core_fraction_curve(validation_plot):
    """The core term on a D grid lies on Dx/(1 + Dx); f = Dx lies more than 10 % above it."""
    x = 0.325 / 0.675
    ddict = {'M_mantle': 0.675, 'Phi_global': 1.0, 'metal_mass': 0.325}
    ds = [0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
    f = []
    for d in ds:
        melt = 1.0 / (1 + d * x)
        core = metal_masses({'H': melt}, ddict, {'H': d})['H']
        f.append(core / (melt + core))
    assert f == pytest.approx([d * x / (1 + d * x) for d in ds], rel=1e-12)
    # f = Dx overshoots by (Dx)^2/(1 + Dx): more than 10 % of f from D = 0.3 on
    assert all(d * x - fi > 0.1 * fi for fi, d in zip(f[1:], ds[1:]))

    def figure():
        import matplotlib.pyplot as plt

        grid = [10 ** (k / 20) for k in range(-25, 46)]
        fig, ax = plt.subplots()
        ax.plot(grid, [d * x / (1 + d * x) for d in grid], label=r'$Dx/(1+Dx)$')
        ax.plot(
            grid, [min(d * x, 1.0) for d in grid], ls='--', label=r'$Dx$ (no back-reaction)'
        )
        ax.plot(ds, f, 'o', label='metal_masses')
        ax.set(xscale='log', xlabel='D (metal / melt, mass)', ylabel='core fraction')
        ax.minorticks_off()
        ax.legend()
        fig.tight_layout()
        return fig

    validation_plot(figure, 'metal_gas_free_core_fraction')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_tsutsumi_core_values_plot(validation_plot):
    """Core H and C of the 3 Tsutsumi et al. 2025 single-stage cases against SI Table 1."""
    cases = [
        ((92, 67), (0.00, 3.43), (0.68, 0.75)),
        ((56, 96), (2.52, 4.42), (0.45, 1.15)),
        ((44, 107), (1.49, 7.78), (0.35, 1.29)),
    ]
    w_melt = {'H': 710e-6 * 2 * 1.008 / 18.01528, 'C': 120e-6}
    got = []
    for (d_h, d_c), (o, si), _ in cases:
        w = core_light_elements(
            {'H': d_h, 'C': d_c}, w_melt, {'O': o / 100, 'Si': si / 100, 'S': 0.02}
        )
        got.append((100 * w['H'], 100 * w['C']))
    for (_, _, paper), (h, c) in zip(cases, got):
        assert abs(h - paper[0]) <= 0.005 + 1e-9
        assert abs(c - paper[1]) <= 0.005 + 1e-9
    # D times the melt H without the basis conversion misses the 40 GPa case (0.73 wt%)
    assert abs(100 * 92 * w_melt['H'] - cases[0][2][0]) > 0.005

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        labels = ['40 GPa', '50 GPa', '54 GPa']
        for k, (name, marker) in enumerate((('H', 'o'), ('C', 's'))):
            ax.plot(
                labels,
                [c[2][k] for c in cases],
                marker,
                mfc='none',
                ms=10,
                label=f'{name}, SI Table 1',
            )
            ax.plot(labels, [g[k] for g in got], marker, ms=4, label=f'{name}, CALLIOPE')
        ax.set(ylabel='core mass fraction [wt%]')
        ax.legend(fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'metal_tsutsumi2025_core_h_c')


# Suer et al. 2017 Table 1 (PDF p. 8): run, P [GPa], T [K], D_S (molar), IW, X_FeO, X_Fe, X_O
SUER_RUNS = [
    (1, 46.0, 3100.0, 20.94, -1.66, 0.10, 0.70, 0.11),
    (2, 52.0, 3700.0, 13.59, -1.30, 0.14, 0.61, 0.19),
    (3, 58.0, 3600.0, 10.34, -1.45, 0.13, 0.70, 0.14),
    (4, 59.0, 3500.0, 22.12, -1.08, 0.21, 0.73, 0.13),
    (5, 60.0, 3300.0, 54.47, -1.31, 0.17, 0.78, 0.13),
    (6, 66.0, 3600.0, 13.60, -1.00, 0.17, 0.55, 0.21),
    (7, 74.0, 3700.0, 17.04, -1.06, 0.02, 0.68, 0.14),
    (8, 85.0, 4000.0, 15.30, -1.47, 0.14, 0.74, 0.17),
    (9, 91.0, 4100.0, 7.96, -1.55, 0.12, 0.71, 0.17),
]
# Suer 2017 runs: the 1-sigma of a (Table 3), the X_FeO read for run 7 and the runs stated as misses
SUER_TOL_DEX = 0.47
# Run 7: Table 1 (p. 91) prints X_FeO 0.02, a misprint of 0.20: its IW -1.06 implies 0.2007
# and its Table 2 (p. 92) FeO of 25.62 wt% gives 0.204 on the single-cation basis
SUER_XFEO = {7: 0.20}
SUER_MISSES = {7}


def _suer(entry, p, t, x_feo, x_o):
    return log10_D(entry, p, t, -1.0, {'O': x_o}, x_silicate={'FeO': x_feo})


class TestSuer2017:
    """The S law of Suer et al. 2017 Eq. 7 (log10 in every term, a from Table 3)."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_eq7_value_at_the_default_point(self):
        """60 GPa, 4000 K, X_FeO 0.0572 (KLB-1), X_O 0: -3.50 + 3000/T + 33 P/T + log X_FeO + 5.372."""
        s = get_law('S', 'suer2017_eq7')
        x_feo = 0.05724206711840065
        val = _suer(s, 60.0, 4000.0, x_feo, 0.0)
        assert val == pytest.approx(-3.50 + 0.75 + 0.495 + math.log10(x_feo) + 5.372, rel=1e-12)
        assert 1.5 < val < 2.2  # D_S of 30 to 160 (molar)
        # Eq. 8 as printed (ln on the composition terms) lands more than 1 dex away (5.4 dex higher)
        ln_read = -3.50 + 0.75 + 0.495 + math.log(x_feo) + 5.372 * math.log(10)
        assert abs(ln_read - val) > 1.0
        # X_O 0.1 lowers log10 D by 14 log10(0.9) = -0.641; the dIW argument is not read
        assert _suer(s, 60.0, 4000.0, x_feo, 0.1) - val == pytest.approx(
            14 * math.log10(0.9), rel=1e-12
        )
        assert log10_D(s, 60.0, 4000.0, -3.0, {}, x_silicate={'FeO': x_feo}) == val
        assert s['basis'] == 'mole' and s['quantity'] == 'D'

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_runs_of_table_1_against_eq7(self, validation_plot, legend_clear):
        """8 runs of Suer 2017 Table 1 within 0.47 dex of Eq. 7; run 7 a stated miss at +0.495 dex.

        Run 7 uses X_FeO 0.20, not the printed 0.02 (Table 1, journal p. 91): with X_Fe 0.68 its
        IW of -1.06 implies 0.2007, and its FeO of 25.62 wt% in Table 2 (p. 92) gives 0.204. With
        0.2007 the residual would be +0.497 dex, with the printed 0.02 it is -0.505 dex.
        """
        s = get_law('S', 'suer2017_eq7')
        xs = {run: SUER_XFEO.get(run, x) for run, _, _, _, _, x, _, _ in SUER_RUNS}
        model = [_suer(s, p, t, xs[run], xo) for run, p, t, _, _, _, _, xo in SUER_RUNS]
        resid = {r[0]: m - math.log10(r[3]) for r, m in zip(SUER_RUNS, model)}
        assert {run for run, d in resid.items() if abs(d) > SUER_TOL_DEX} == SUER_MISSES
        assert resid[7] == pytest.approx(0.495, abs=5e-4)
        # the X_FeO read of each run agrees with its IW = 2 log10(X_FeO / X_Fe) to 0.005
        assert all(
            abs(xs[r] - x_fe * 10 ** (iw / 2)) < 0.005
            for r, _, _, _, iw, _, x_fe, _ in SUER_RUNS
        )
        # the model lies above the runs on average (C_S of pyrolite, not of the run melts)
        assert sum(resid.values()) / 9 == pytest.approx(0.2272, abs=1e-4)
        # a = -3.30 of the Eq. 8 print moves every residual by +0.2 dex: 5 runs miss
        assert {r for r, d in resid.items() if abs(d + 0.2) > SUER_TOL_DEX} == {1, 3, 4, 7, 9}

        def figure():
            import matplotlib.pyplot as plt

            meas = [math.log10(r[3]) for r in SUER_RUNS]
            fig, ax = plt.subplots()
            lim = [0.5, 2.25]
            ax.fill_between(
                lim,
                [v - SUER_TOL_DEX for v in lim],
                [v + SUER_TOL_DEX for v in lim],
                alpha=0.15,
                label=f'1:1 $\\pm$ {SUER_TOL_DEX} dex',
            )
            ax.plot(lim, lim, ls='--', color=plt.rcParams['text.color'], label='1:1')
            hit = [k for k, r in enumerate(SUER_RUNS) if r[0] not in SUER_MISSES]
            miss = [k for k, r in enumerate(SUER_RUNS) if r[0] in SUER_MISSES]
            ax.plot([model[k] for k in hit], [meas[k] for k in hit], 'o', label='runs within')
            ax.plot(
                [model[k] for k in miss],
                [meas[k] for k in miss],
                'o',
                mfc='none',
                label=f'run {", ".join(str(SUER_RUNS[k][0]) for k in miss)} (miss)',
            )
            ax.set(
                xlim=lim,
                ylim=lim,
                xlabel=r'Eq. 7 $\log_{10} D_\mathrm{S}$',
                ylabel=r'measured $\log_{10} D_\mathrm{S}$',
            )
            ax.set(xticks=[0.5, 1.0, 1.5, 2.0], yticks=[0.5, 1.0, 1.5, 2.0])
            ax.legend(loc='upper left')
            fig.tight_layout()
            return fig

        legend_clear(figure())
        validation_plot(figure, 'metal_suer2017_s_runs')

    def test_feo_term_needs_a_melt_feo_fraction(self):
        """A law with an X_FeO term refuses a missing, zero or above-1 melt X_FeO."""
        s = get_law('S', 'suer2017_eq7')
        for xsil in (None, {}, {'FeO': 0.0}, {'FeO': 1.5}, {'FeO': math.nan}, {'FeO': True}):
            with pytest.raises(ValueError, match='X_FeO'):
                log10_D(s, 60.0, 4000.0, -1.0, {}, x_silicate=xsil)


class TestOptionalTerms:
    """The f (log10 X_FeO) and log10_C_S keys of a log10_linear entry."""

    def test_entries_without_the_keys_match_the_stored_reference(self):
        """Every packaged law and its mass D on the stored grid equal the stored reference.

        Equal to the bit on the platform that stored them; elsewhere the libm round-off of
        log10 and pow can differ, so there rel 1e-12.
        """
        stored = json.loads(REFERENCE_OUTPUTS.read_text())
        meta = stored['meta']
        same = (platform.system(), platform.machine()) == (meta['platform'], meta['machine'])
        table = load_partition_table()
        w_metal = {'O': 0.02, 'Si': 0.01, 'S': 0.03, 'H': 0.002, 'C': 0.004}
        w_melt = {'H': 1e-4, 'C': 5e-5}
        for el in ('H', 'C', 'N', 'S'):
            got = [
                [
                    log10_D(table[el], p, t, d, {'O': 0.05, 'S': 0.04}),
                    mass_D(table[el], p, t, d, w_metal, w_melt),
                ]
                for p, t, d in stored['meta']['grid']
            ]
            want = stored['law'][el]
            flat = [x for pair in want for x in pair]
            got_flat = [x for pair in got for x in pair]
            assert got_flat == (flat if same else pytest.approx(flat, rel=1e-12, abs=0.0)), el
            assert 'f' not in table[el] and 'log10_C_S' not in table[el]
        got = [
            list(exchange_metal(table, p, t, d, check=False).values())
            for p, t, d in stored['meta']['grid']
        ]
        flat = [x for pair in stored['law']['OSi'] for x in pair]
        got_flat = [x for pair in got for x in pair]
        assert got_flat == (flat if same else pytest.approx(flat, rel=1e-12, abs=0.0))

    @pytest.mark.parametrize(
        'key, value',
        [
            ('f', 'true'),
            ('f', '"1"'),
            ('f', 'nan'),
            ('log10_C_S', 'inf'),
            ('log10_C_S', 'false'),
        ],
    )
    def test_bad_optional_term_is_refused_by_name(self, tmp_path, key, value):
        """A TOML boolean, string or non-finite value of f or log10_C_S raises naming the key."""
        path = _write(tmp_path, _text(_as('S', **{key: value})))
        with pytest.raises(PartitionTableError, match=f"'{key}'"):
            load_partition_table(path)

    @pytest.mark.parametrize('key', ['f', 'log10_C_S'])
    @pytest.mark.parametrize('el', ['O', 'Si'])
    def test_exchange_law_refuses_the_optional_terms(self, tmp_path, el, key):
        """An exchange_KD entry does not read f or log10_C_S, so either key is refused."""
        text = (
            resources.files('calliope.data') / 'partition_coefficients_placeholder.toml'
        ).read_text()
        bad = text.replace(
            f'[{el}]\nform = "exchange_KD"', f'[{el}]\n{key} = 1.0\nform = "exchange_KD"'
        )
        assert bad != text
        with pytest.raises(PartitionTableError, match=f"'{key}'"):
            load_partition_table(_write(tmp_path, bad))
        assert load_partition_table(_write(tmp_path, text))[el]['form'] == 'exchange_KD'

    def test_terms_add_f_log_x_feo_and_subtract_log_c_s(self, tmp_path):
        """f 2, log10_C_S -1: log10 D rises by 2 log10 X_FeO + 1 over the same law without them."""
        base = load_partition_table(_write(tmp_path, _text(_as('S'))))['S']
        both = load_partition_table(
            _write(tmp_path, _text(_as('S', f='2.0', log10_C_S='-1.0')))
        )['S']
        args = (50.0, 3500.0, -2.0, {})
        gain = log10_D(both, *args, x_silicate={'FeO': 0.1}) - log10_D(base, *args)
        assert gain == pytest.approx(2 * math.log10(0.1) + 1.0, rel=1e-12)
        assert gain < 0.0  # X_FeO 0.1 lowers log10 D by 2, the C_S term adds 1


class TestRangeDistance:
    """range_distance: 0 inside, the distance to the nearer edge outside, NaN on an unknown range."""

    @pytest.mark.physics_invariant
    def test_each_axis_gives_its_distance(self):
        """H law (30-60 GPa, 3080-4560 K, dIW -1.33 to -0.88): the distance per axis in its unit."""
        h = load_partition_table()['H']
        assert range_distance(h, 45.0, 4000.0, -1.0) == {'P_GPa': 0.0, 'T_K': 0.0, 'dIW': 0.0}
        assert range_distance(h, 300.0, 2000.0, -2.33) == pytest.approx(
            {'P_GPa': 240.0, 'T_K': 1080.0, 'dIW': 1.0}, rel=1e-12
        )
        assert range_distance(h, 10.0, 5000.0, 0.12)['P_GPa'] == pytest.approx(20.0)
        assert range_distance(h, 10.0, 5000.0, 0.12)['dIW'] == pytest.approx(1.0)
        # the edge itself is inside, as for out_of_range
        assert range_distance(h, 60.0, 4560.0, -0.88) == {'P_GPa': 0.0, 'T_K': 0.0, 'dIW': 0.0}

    def test_unknown_range_is_nan(self):
        """The O law has no T and dIW range: those axes are NaN, the P axis a number."""
        dist = range_distance(load_partition_table()['O'], 50.0, 4000.0, -2.0)
        assert math.isnan(dist['T_K'])
        assert math.isnan(dist['dIW'])
        assert not math.isnan(dist['P_GPa'])  # 50 GPa lies inside 35-74 GPa
        assert dist['P_GPa'] == pytest.approx(0.0, abs=0.0)


def _const_law(p_gpa, t_k, d_iw, x_metal, x_silicate, nbo_t):
    return 1.0 + 0.0 * p_gpa


_DECL = {
    'basis': 'mass',
    'P_range_GPa': (0.0, 100.0),
    'T_range_K': (1000.0, 5000.0),
    'dIW_range': (-5.0, 0.0),
    'source': 'constant law of the tests',
    'doi': '10.0000/none',
}


class TestRegistry:
    """Named laws: the packaged ones, registered callables and registered TOML entries."""

    @pytest.fixture(autouse=True)
    def _own_registry(self, monkeypatch):
        monkeypatch.setattr(metal, '_LAWS', dict(metal._LAWS))

    def test_packaged_names_resolve_to_their_entries(self):
        """C fischer2020_eq1 is the placeholder C entry; S has the 2017 and the 2023 law."""
        table = load_partition_table()
        assert get_law('C', 'fischer2020_eq1') == table['C']
        assert get_law('S', 'suer2023_line') == table['S']
        assert get_law('S', 'suer2017_eq7') != table['S']
        assert set(law_names('S')) == {'suer2017_eq7', 'suer2023_line'}

    def test_callable_and_entry_with_the_same_law_give_the_same_d(self, tmp_path):
        """A callable returning 1.0 and a mass-basis entry with a = 1 give D = 10 at any point."""
        register_law('N', 'const', _const_law, **_DECL)
        entry = load_partition_table(
            _write(
                tmp_path, _text(_as('N', a='1.0', b='0.0', c='0.0', d='0.0', basis='"mass"'))
            )
        )['N']
        register_law('N', 'const_toml', entry)
        args = (50.0, 3000.0, -2.0, {'O': 0.01}, {'H': 1e-4})
        from_func = mass_D(get_law('N', 'const'), *args)
        assert from_func == pytest.approx(10.0, rel=1e-12)
        assert mass_D(get_law('N', 'const_toml'), *args) == pytest.approx(from_func, rel=1e-12)

    def test_duplicate_unknown_and_bad_declarations_are_refused(self):
        """A taken name, an unknown element or basis, a missing source or a reversed range raise."""
        register_law('N', 'const', _const_law, **_DECL)
        with pytest.raises(PartitionTableError, match='const'):
            register_law('N', 'const', _const_law, **_DECL)
        with pytest.raises(PartitionTableError, match='Fe'):
            register_law('Fe', 'x', _const_law, **_DECL)
        for bad in (
            {'basis': 'volume'},
            {'source': ''},
            {'T_range_K': (5000.0, 1000.0)},
            {'basis': 'mole'},
        ):
            with pytest.raises(PartitionTableError):
                register_law('N', 'y', _const_law, **{**_DECL, **bad})
        with pytest.raises(PartitionTableError, match='no law'):
            get_law('N', 'missing')
        with pytest.raises(PartitionTableError, match='exchange'):
            register_law('O', 'z', _const_law, **_DECL)

    def test_entry_registration_refuses_declarations_another_element_and_non_laws(self):
        """An entry with declarations or of another element, or a law that is neither, raises."""
        entry = load_partition_table()['N']
        with pytest.raises(PartitionTableError, match='own declarations'):
            register_law('N', 'n2', entry, basis='mass')
        with pytest.raises(PartitionTableError, match="entry of 'S'"):
            register_law('S', 'n_as_s', entry)
        with pytest.raises(PartitionTableError, match='entry or a callable'):
            register_law('N', 'n3', 2.0)
        assert ('N', 'n2') not in metal._LAWS and ('S', 'n_as_s') not in metal._LAWS

    def test_callable_that_returns_a_non_finite_value_names_the_law(self):
        """A NaN from a registered law raises ValueError with its name and the point."""
        register_law('N', 'nan_law', lambda *a: math.nan, **_DECL)
        with pytest.raises(ValueError, match='nan_law.*50 GPa'):
            log10_D(get_law('N', 'nan_law'), 50.0, 3000.0, -2.0)

    def test_callable_receives_conditions_compositions_and_nbo_t(self):
        """The callable gets P [GPa], T [K], dIW, x' of the metal, melt cation fractions, NBO/T."""
        seen = []

        def spy(*args):
            seen.append(args)
            return 1.0

        register_law('N', 'spy', spy, **_DECL)
        w_metal = {'O': 0.04, 'S': 0.02}
        mass_D(get_law('N', 'spy'), 52.0, 3700.0, -1.7, w_metal, {}, nbo_t=1.9)
        p, t, d_iw, x_metal, x_sil, nbo_t = seen[0]
        assert (p, t, d_iw, nbo_t) == (52.0, 3700.0, -1.7, 1.9)
        n = {'O': 0.04 / 15.999, 'S': 0.02 / 32.06, 'Fe': 0.94 / 55.845}
        assert x_metal['O'] == pytest.approx(n['O'] / sum(n.values()), rel=1e-3)
        assert sum(x_sil.values()) == pytest.approx(1.0, rel=1e-12)
        assert x_sil['FeO'] == pytest.approx(0.05724206711840065, rel=1e-12)

    @pytest.mark.parametrize(
        'ret',
        [True, math.inf, -math.inf, math.nan, '1.0', None, 10**400, 1j],
        ids=['bool', 'inf', '-inf', 'nan', 'str', 'none', 'huge-int', 'complex'],
    )
    def test_callable_return_must_be_a_finite_real(self, ret):
        """A bool, inf, NaN, string, None, an int past the float range or a complex raises by name."""
        register_law('N', 'bad_ret', lambda *a: ret, **_DECL)
        with pytest.raises(ValueError, match='bad_ret') as info:
            log10_D(get_law('N', 'bad_ret'), 50.0, 3000.0, -2.0)
        assert type(info.value) is ValueError

    def test_numpy_real_return_is_accepted(self):
        """A finite numpy float32 or int64 from a callable is a valid log10 D."""
        for k, ret in enumerate((np.float32(1.5), np.int64(2))):
            register_law('N', f'np{k}', lambda *a, r=ret: r, **_DECL)
            val = log10_D(get_law('N', f'np{k}'), 50.0, 3000.0, -2.0)
            assert val == pytest.approx(float(ret), rel=1e-7)
            assert type(val) is float

    def test_array_range_of_2_values_is_a_range_and_2d_is_refused(self):
        """A 1-D numpy array of 2 values is stored as a tuple; a 2-D array raises by name."""
        register_law('N', 'arr', _const_law, **{**_DECL, 'T_range_K': np.array([1.0, 2.0])})
        assert get_law('N', 'arr')['T_range_K'] == (1.0, 2.0)
        with pytest.raises(PartitionTableError, match=r"'T_range_K' must be \[low, high\]"):
            register_law('N', 'arr2', _const_law, **{**_DECL, 'T_range_K': np.ones((2, 2))})
        assert ('N', 'arr2') not in metal._LAWS

    def test_packaged_law_cannot_be_replaced_and_entries_are_stored_as_copies(self):
        """replace on a packaged name raises; changing a registered entry later leaves the registry."""
        with pytest.raises(PartitionTableError, match='packaged'):
            register_law('S', 'suer2017_eq7', _const_law, replace=True, **_DECL)
        entry = load_partition_table()['N']
        register_law('N', 'copied', entry)
        entry['a'] = 99.0
        assert get_law('N', 'copied')['a'] == pytest.approx(2.121419, rel=1e-12)

    def test_callable_is_shared_not_copied(self):
        """get_law returns the registered function object itself, so its state is kept."""

        class Law:
            def __call__(self, *args):
                return 1.0

        law = Law()
        register_law('N', 'obj', law, **_DECL)
        assert get_law('N', 'obj')['func'] is law
        assert log10_D(get_law('N', 'obj'), 50.0, 3000.0, -2.0) == pytest.approx(1.0, rel=1e-12)

    def test_get_law_returns_a_copy(self):
        """Changing a returned law changes neither the registry nor its eps table."""
        s = get_law('S', 'suer2017_eq7')
        s['a'], s['eps']['O'] = 0.0, 0.0
        again = get_law('S', 'suer2017_eq7')
        assert again['a'] == pytest.approx(-3.50, rel=1e-12)
        assert again['eps']['O'] == pytest.approx(14.0, rel=1e-12)

    def test_replace_registers_over_a_taken_name(self):
        """A taken name raises unless replace=True, which stores the new law."""
        register_law('N', 'twice', _const_law, **_DECL)
        with pytest.raises(PartitionTableError, match='twice'):
            register_law('N', 'twice', lambda *a: 2.0, **_DECL)
        register_law('N', 'twice', lambda *a: 2.0, replace=True, **_DECL)
        assert log10_D(get_law('N', 'twice'), 50.0, 3000.0, -2.0) == pytest.approx(
            2.0, rel=1e-12
        )

    def test_incomplete_entry_is_refused(self):
        """An entry dict without the coefficients of a law raises at registration."""
        with pytest.raises(PartitionTableError, match="'quantity' must be one of"):
            register_law('N', 'bare', {'element': 'N', 'form': 'log10_linear'})
        assert ('N', 'bare') not in metal._LAWS

    def test_mass_law_does_not_read_the_melt_oxides(self):
        """A mass-basis law without an FeO term gives its D for any oxide keys of the melt."""
        n = load_partition_table()['N']
        d = mass_D(n, 20.0, 3000.0, -2.0, {}, {}, oxides={'FeO': 8.0, 'MnO': 0.1})
        assert d == pytest.approx(10 ** log10_D(n, 20.0, 3000.0, -2.0), rel=1e-12)
        assert d > 1.0  # D_N of the line at dIW -2 is about 3.4


@pytest.mark.physics_invariant
def test_feo_of_a_law_with_f_comes_from_diw_and_inverts_the_from_feo_diw():
    """mass_D gives the S law X_FeO = x'_Fe 10^(dIW/2); at the dIW that the reservoir derives
    from the melt FeO (from_FeO mode) it evaluates the law at that same melt FeO."""
    from calliope.solve import _metal_diw

    s = get_law('S', 'suer2017_eq7')
    w = {'O': 0.03, 'Si': 0.02, 'S': 0.04, 'H': 0.001}
    n = {el: v / metal._mass(el) for el, v in w.items()}
    n_fe = (1 - sum(w.values())) / metal._mass('Fe')
    free = n_fe + n['O'] + n['Si'] + n['S']
    units = (n_fe + sum(n.values())) / metal.silicate_units_per_kg()
    for diw in (-2.5, -1.2):
        want = 10 ** _suer(s, 60.0, 4000.0, n_fe / free * 10 ** (diw / 2), n['O'] / free)
        assert mass_D(s, 60.0, 4000.0, diw, w, {}) == pytest.approx(want * units, rel=1e-12)
    diw_back = _metal_diw({'dIW_eq_mode': 'from_FeO'}, w, metal.KLB1)
    melt = metal.cation_fraction(metal.KLB1, 'FeO')
    want = 10 ** _suer(s, 60.0, 4000.0, melt, n['O'] / free) * units
    assert mass_D(s, 60.0, 4000.0, diw_back, w, {}) == pytest.approx(want, rel=1e-12)


class TestRangeAndFeoBounds:
    """Range shapes, and the FeO bounds of mass_D at a pure Fe metal (x'_Fe = 1)."""

    def test_point_range_is_accepted_and_three_values_refused(self):
        """A range [20, 20] (one point) loads; [1, 2, 3] raises PartitionTableError by name."""
        assert metal._range([20.0, 20.0], 'N', 'P_range_GPa') == (20.0, 20.0)
        with pytest.raises(PartitionTableError, match='P_range_GPa'):
            metal._range([1.0, 2.0, 3.0], 'N', 'P_range_GPa')

    def test_feo_of_one_is_allowed_and_beyond_raises(self):
        """Pure Fe at dIW 0 gives X_FeO = 1 exactly, a finite D; dIW 1e-9 above raises."""
        s = get_law('S', 'suer2017_eq7')
        d = mass_D(s, 60.0, 4000.0, 0.0, {}, {})
        assert math.isfinite(d) and d > 0.0
        assert 10 ** log10_D(s, 60.0, 4000.0, 0.0, {}, x_silicate={'FeO': 1.0}) > 0.0
        with pytest.raises(ValueError, match='ideal-mixing limit'):
            mass_D(s, 60.0, 4000.0, 1e-9, {}, {})

    def test_underflow_bound_is_at_x_feo_1e_minus_300(self):
        """Pure Fe at dIW -600 gives X_FeO = 1e-300, still finite; dIW -600.01 raises by name."""
        s = get_law('S', 'suer2017_eq7')
        assert mass_D(s, 60.0, 4000.0, -600.0, {}, {}) > 0.0
        with pytest.raises(ValueError, match='underflow'):
            mass_D(s, 60.0, 4000.0, -600.01, {}, {})


_BAD_VALUES = st.sampled_from([math.nan, math.inf, -math.inf, True, False, 'x', None, [1.0]])


class TestPartitionTable:
    """A table for the metal reservoir from a file with named or given laws in place."""

    @pytest.fixture(autouse=True)
    def _own_registry(self, monkeypatch):
        monkeypatch.setattr(metal, '_LAWS', dict(metal._LAWS))

    def test_named_law_replaces_one_element_and_keeps_the_rest(self):
        """A registered S law takes the S slot; H, C, N, O, Si stay the packaged entries."""
        register_law('S', 'const', _const_law, **_DECL)
        base = load_partition_table()
        table = metal.partition_table(laws={'S': 'const'})
        assert table['S']['func'] is _const_law and table['S']['name'] == 'const'
        assert all(table[el] == base[el] for el in ('H', 'C', 'N', 'O', 'Si'))
        assert 10 ** log10_D(table['S'], 50.0, 3500.0, -1.0) == pytest.approx(10.0, rel=1e-12)
        assert (
            base['meta']['placeholder'] is True
            and table['meta']['name'] == base['meta']['name']
        )

    def test_placeholder_flag_travels_with_the_law(self):
        """A packaged law keeps the flag of its file by name, as an entry and as a copy.

        A registered callable has no flag, so it is not a placeholder.
        """
        register_law('S', 'const', _const_law, **_DECL)
        register_law('S', 'copy', get_law('S', 'suer2023_line'))
        assert get_law('S', 'suer2023_line').get('placeholder') is True
        assert get_law('S', 'const')['placeholder'] is False
        for law in ('suer2017_eq7', get_law('S', 'suer2023_line'), 'copy'):
            assert metal.partition_table(laws={'S': law})['S']['placeholder'] is True
        mine = metal.partition_table(laws={'S': 'const'})
        assert [el for el in ELEMENTS if not mine[el]['placeholder']] == ['S']
        assert mine['meta']['placeholder'] is True  # the flag of the file stays

    def test_entry_law_and_user_file_are_checked(self, tmp_path):
        """An entry goes through check_law; a user file with one element loads with its laws."""
        path = _write(tmp_path, _text(_as('N', basis='"mass"')))
        table = metal.partition_table(laws={'S': get_law('S', 'suer2017_eq7')}, path=path)
        assert set(table) - {'schema_version', 'meta'} == {'N', 'S'}
        assert table['N'].get('placeholder') is True
        assert table['S'].get('placeholder') is True
        with pytest.raises(PartitionTableError, match="'S'"):
            metal.partition_table(laws={'S': get_law('N', 'suer2023_line')})

    @pytest.mark.parametrize('laws', [{'O': 'x'}, {'Si': 'x'}, {'Fe': 'x'}, {'S': 'nope'}])
    def test_exchange_unknown_element_and_unknown_name_are_refused(self, laws):
        """O, Si, unknown elements and a name that is not held raise PartitionTableError."""
        el = next(iter(laws))
        rule = 'laws takes H, C, N and S' if el in ('O', 'Si', 'Fe') else 'no law'
        with pytest.raises(PartitionTableError, match=f'{rule}.*{el}|{el}.*{rule}'):
            metal.partition_table(laws=laws)
        assert ('S', 'nope') not in metal._LAWS

    @settings(derandomize=True, max_examples=30)
    @given(
        spec=st.one_of(
            st.integers(), st.floats(), st.booleans(), st.none(), st.lists(st.text())
        )
    )
    def test_law_of_wrong_type_is_refused(self, spec):
        """A law that is not a name or an entry raises PartitionTableError (derandomized)."""
        with pytest.raises(PartitionTableError, match='S'):
            metal.partition_table(laws={'S': spec})
        with pytest.raises(PartitionTableError, match='laws'):
            metal.partition_table(laws=[('S', spec)])


class TestCheckPartitionTable:
    """The check of a table that the metal reservoir runs before its first pass."""

    @pytest.fixture(autouse=True)
    def _own_registry(self, monkeypatch):
        monkeypatch.setattr(metal, '_LAWS', dict(metal._LAWS))

    @pytest.mark.parametrize('value', ['no', 'false', None, 1])
    def test_placeholder_of_a_callable_law_must_be_a_bool(self, value):
        """A callable law whose placeholder is not true or false raises, as an entry does."""
        register_law('S', 'const', _const_law, **_DECL)
        law = dict(get_law('S', 'const'), placeholder=value)
        with pytest.raises(PartitionTableError, match='placeholder'):
            check_law(law, 'S')
        table = load_partition_table()
        table['S'] = law
        with pytest.raises(PartitionTableError, match='placeholder'):
            metal.check_partition_table(table, ('S',))

    def test_callable_law_keeps_an_explicit_placeholder_flag(self):
        """A callable law flagged true stays a placeholder through check_law and the table."""
        register_law('S', 'const', _const_law, **_DECL)
        law = dict(get_law('S', 'const'), placeholder=True)
        assert check_law(law, 'S')['placeholder'] is True
        assert metal.partition_table(laws={'S': law})['S']['placeholder'] is True

    def test_entry_registered_without_a_flag_is_not_a_placeholder(self):
        """A law entry given without placeholder is stored with placeholder False."""
        entry = {k: v for k, v in get_law('S', 'suer2023_line').items() if k != 'placeholder'}
        register_law('S', 'mine', entry)
        assert get_law('S', 'mine').get('placeholder') is False
        assert check_law(entry, 'S').get('placeholder') is False

    def test_none_pressure_range_is_refused_as_given(self):
        """A None pressure range has no unknown state and is refused with its own value."""
        table = load_partition_table()
        table['S'] = dict(table['S'], P_range_GPa=None)
        with pytest.raises(PartitionTableError, match="'P_range_GPa'.*got None"):
            metal.check_partition_table(table, ('S',))

    @pytest.mark.parametrize(
        ('field', 'value'),
        [
            ('a', np.float32(2.5)),
            ('b', np.int64(1000)),
            ('placeholder', np.bool_(True)),
            ('P_range_GPa', np.array([0.0, 100.0])),
        ],
        ids=['float32', 'int64', 'bool_', 'array_range'],
    )
    def test_numpy_values_pass_as_numbers(self, field, value):
        """numpy scalars and a 1-D numpy range of 2 values pass the check and check_law."""
        table = load_partition_table()
        table['S'] = dict(table['S'], **{field: value})
        assert metal.check_partition_table(table, ('S',)) is None
        law = check_law(table['S'], 'S')
        assert type(law[field]) in (float, bool, tuple)

    def test_huge_int_is_refused_with_a_short_message(self):
        """10**5000 raises PartitionTableError naming 'a', not an error of its repr."""
        table = load_partition_table()
        table['S'] = dict(table['S'], a=10**5000)
        with pytest.raises(PartitionTableError, match="'a'") as exc:
            metal.check_partition_table(table, ('S',))
        assert len(str(exc.value)) < 200

    def test_missing_range_key_is_reported_as_missing(self):
        """An entry without T_range_K reports the key as missing, not as None."""
        table = load_partition_table()
        table['S'] = {k: v for k, v in table['S'].items() if k != 'T_range_K'}
        with pytest.raises(PartitionTableError, match='lacks.*T_range_K'):
            metal.check_partition_table(table, ('S',))

    def test_callable_law_without_name_passes(self):
        """A hand-built function-law entry needs no name; only an error message reads it."""
        register_law('S', 'const', _const_law, **_DECL)
        table = load_partition_table()
        table['S'] = {k: v for k, v in get_law('S', 'const').items() if k != 'name'}
        assert metal.check_partition_table(table, ('S',)) is None
        assert 10 ** log10_D(table['S'], 50.0, 3500.0, -1.0) == pytest.approx(10.0, rel=1e-12)
        nan_law = dict(table['S'], func=lambda *a: math.nan)
        with pytest.raises(ValueError, match='function law of S returned nan'):
            log10_D(nan_law, 50.0, 3500.0, -1.0)

    def test_coefficient_beyond_the_float_range_is_refused_by_name(self):
        """An int coefficient of 10**400 raises PartitionTableError naming the field."""
        table = load_partition_table()
        table['S'] = dict(table['S'], a=10**400)
        with pytest.raises(PartitionTableError, match="'S'.*'a'"):
            metal.check_partition_table(table, ('S',))

    def test_checked_tables_pass_and_are_not_changed(self):
        """Packaged and built tables pass; the check returns None and keeps each entry."""
        table = load_partition_table()
        before = json.dumps(table, sort_keys=True, default=str)
        ids = {k: id(v) for k, v in table.items()}
        assert metal.check_partition_table(table, ('H', 'C', 'N', 'S', 'O', 'Si')) is None
        assert json.dumps(table, sort_keys=True, default=str) == before
        assert {k: id(v) for k, v in table.items()} == ids
        metal.check_partition_table(metal.partition_table(), ('H', 'C', 'N', 'S'))

    def test_law_in_the_slot_of_another_element_is_refused(self):
        """table['S'] = table['H'] would evaluate the H law as the S law."""
        table = load_partition_table()
        table['S'] = table['H']
        with pytest.raises(PartitionTableError, match="'S'"):
            metal.check_partition_table(table, ('H', 'C', 'N', 'S'))

    def test_missing_meta_missing_element_and_unread_covariance(self):
        """No meta or a non-boolean placeholder raise; a stale covariance is not read."""
        table = load_partition_table()
        for meta in (None, {'name': 'x'}, {'name': 'x', 'placeholder': 1}):
            with pytest.raises(PartitionTableError, match='meta'):
                metal.check_partition_table({**table, 'meta': meta}, ('H',))
        with pytest.raises(PartitionTableError, match="no law for \\['N'\\]"):
            metal.check_partition_table({k: v for k, v in table.items() if k != 'N'}, ('N',))
        table['C'] = dict(table['C'], eps={})  # the C covariance keeps its eps rows
        metal.check_partition_table(table, ('C',))

    @settings(derandomize=True, max_examples=40)
    @given(
        el=st.sampled_from(('H', 'C', 'N', 'S', 'O', 'Si')),
        field=st.sampled_from(('a', 'b', 'c', 'source', 'basis', 'P_range_GPa')),
        value=_BAD_VALUES,
    )
    def test_entry_with_a_bad_field_is_refused(self, el, field, value):
        """NaN, inf, a TOML boolean, a string or None in a field raises naming the element."""
        hypothesis.assume(not (field == 'source' and value == 'x'))  # a valid source text
        table = load_partition_table()
        table[el] = dict(table[el], **{field: value})
        with pytest.raises(PartitionTableError, match=repr(el)):
            metal.check_partition_table(table, (el,))

    def test_hand_built_entry_with_lists_and_ints_passes(self):
        """List ranges and int coefficients, which the evaluator reads, pass unchanged."""
        table = load_partition_table()
        table['S'] = dict(table['S'], a=1, P_range_GPa=[0, 100], T_range_K=[2000, 5000])
        entry = table['S']
        metal.check_partition_table(table, ('S',))
        assert table['S'] is entry
        assert entry['P_range_GPa'] == [0, 100]
        assert entry['a'] == 1

    @pytest.mark.parametrize(
        ('change', 'field'),
        [({'eps': None}, 'eps'), ({'T_range_K': []}, 'T_range_K'), ({'b': None}, 'b')],
        ids=['no_eps', 'empty_t_range', 'no_b'],
    )
    def test_entry_that_the_evaluator_cannot_read_is_refused(self, change, field):
        """An absent key that the evaluator reads, or an empty range, raises by field."""
        table = load_partition_table()
        entry = {k: v for k, v in table['S'].items() if change.get(k, 0) is not None}
        entry |= {k: v for k, v in change.items() if v is not None}
        table['S'] = entry
        phrase = {'eps': 'which the solve reads', 'T_range_K': 'None or 2', 'b': 'finite'}[
            field
        ]
        with pytest.raises(PartitionTableError, match=f"'S'.*{field}.*{phrase}"):
            metal.check_partition_table(table, ('S',))

    def test_callable_law_without_a_range_key_and_in_an_exchange_slot_is_refused(self):
        """A callable law needs every range key, and O and Si need an exchange_KD entry."""
        register_law('S', 'const', _const_law, **_DECL)
        table = load_partition_table()
        table['S'] = {k: v for k, v in get_law('S', 'const').items() if k != 'T_range_K'}
        with pytest.raises(PartitionTableError, match="'S'.*T_range_K"):
            metal.check_partition_table(table, ('S',))
        table = load_partition_table()
        table['O'] = dict(get_law('S', 'const'), element='O')
        with pytest.raises(PartitionTableError, match="'O'.*exchange_KD"):
            metal.check_partition_table(table, ('O',))

    @pytest.mark.parametrize(
        'field', ['doi', 'form', 'quantity', 'P_unit', 'T_range_K', 'dIW_range', 'eps', 'foo']
    )
    def test_further_fields_that_break_the_file_rules_are_refused(self, field):
        """A bad value of each other field, or an unknown key, raises naming the element."""
        table = load_partition_table()
        table['N'] = dict(table['N'], **{field: '' if field == 'doi' else 'x'})
        with pytest.raises(PartitionTableError, match="'N'"):
            metal.check_partition_table(table, ('N',))
