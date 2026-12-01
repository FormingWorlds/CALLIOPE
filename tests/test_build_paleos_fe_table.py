"""Tests for `tools/build_paleos_fe_table.py`, the builder of the packaged PALEOS Fe table.

The builder fills the missing cells at the ends of a pressure row by linear extrapolation of
log V in log T, and stops on a gap inside a row or on a row with fewer than 2 valid cells.
PALEOS itself is not needed: these tests call the filling step on small arrays.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

_PATH = Path(__file__).resolve().parents[1] / 'tools' / 'build_paleos_fe_table.py'
_spec = importlib.util.spec_from_file_location('build_paleos_fe_table', _PATH)
tool = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tool)


def test_extend_fills_the_ends_of_a_row_on_the_line_of_its_nearest_cells():
    """A row with missing cells at both ends gets them on the straight line in (log T, log V)
    through its 2 nearest valid cells; valid cells stay as they are."""
    lt = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    lv = np.array([np.nan, 1.0, 1.5, 2.5, np.nan])
    out = np.log10(tool._extend(10 ** lv[None, :], lt))[0]
    np.testing.assert_allclose(out, [0.5, 1.0, 1.5, 2.5, 3.5], rtol=0, atol=1e-12)
    assert out[1:4] == pytest.approx(lv[1:4], abs=1e-12)


@pytest.mark.parametrize(
    'row',
    [[1.0, np.nan, 2.0, 3.0], [np.nan, np.nan, 2.0, np.nan], [np.nan] * 4],
    ids=['gap-inside', 'one-cell', 'empty'],
)
def test_extend_stops_on_a_gap_inside_a_row_or_too_few_cells(row):
    """A missing cell between 2 valid cells, or a row with fewer than 2 valid cells, stops the
    build with the row number; a valid row next to it does not."""
    good = [1.0, 1.5, 2.0, 2.5]
    v = 10 ** np.array([good, row])
    with pytest.raises(SystemExit, match='pressure row 1'):
        tool._extend(v, np.arange(4.0))
    assert np.all(np.isfinite(tool._extend(10 ** np.array([good]), np.arange(4.0))))


class _Eos:
    """A PALEOS iron EOS stand-in: density [kg/m3] at p [Pa], t [K], or ValueError where the
    `fails(p, t)` test holds."""

    def __init__(self, v0, fails=lambda p, t: False):
        self.v0, self.fails = v0, fails

    def density(self, p, t):
        if self.fails(p, t):
            raise ValueError('no solution')
        v = self.v0 * (p / 1e9) ** -0.15 * (1.0 + 1e-5 * t)  # cm3/mol
        return 55.845 / v * 1e3


def _stub(hcp_fails=lambda p, t: False):
    """A PALEOS `iron_eos` stand-in with a melting curve of 3000 K + 1 K per GPa."""
    eos = {'solid-epsilon': _Eos(6.5, hcp_fails), 'liquid': _Eos(7.0)}
    return SimpleNamespace(get_iron_eos=eos.get, T_melt_Fe=lambda p: 3000.0 + p / 1e9)


def test_build_writes_the_table_to_the_given_path(monkeypatch, tmp_path):
    """`build` writes to `out` as given, also without the .npz suffix, with the PALEOS commit,
    the grid and the count of filled cells in the provenance."""
    monkeypatch.setattr(tool, 'paleos', lambda path: (_stub(), 'abc1234'))
    out = tmp_path / 'table'
    tool.build(None, 4, 3, out)
    assert out.is_file() and not (tmp_path / 'table.npz').exists()
    with np.load(out) as d:
        prov = str(d['provenance'])
        assert d['log10_V_hcp'].shape == d['log10_V_liq'].shape == (4, 3)
    assert 'commit abc1234' in prov and '--n-p 4 --n-t 3' in prov


def test_build_stops_where_paleos_has_no_volume_the_buffer_needs(monkeypatch, tmp_path):
    """An hcp volume missing below the melting curve stops the build before it writes; a missing
    hcp volume far above the curve is filled and counted."""
    hot = _stub(hcp_fails=lambda p, t: t > 2.0e4)
    monkeypatch.setattr(tool, 'paleos', lambda path: (hot, 'abc1234'))
    tool.build(None, 4, 3, tmp_path / 'ok')
    with np.load(tmp_path / 'ok') as d:
        assert '0 liquid and 4 hcp cells' in str(d['provenance'])
    cold = _stub(hcp_fails=lambda p, t: t < 1000.0)
    monkeypatch.setattr(tool, 'paleos', lambda path: (cold, 'abc1234'))
    with pytest.raises(SystemExit, match='no volume where the buffer needs one'):
        tool.build(None, 4, 3, tmp_path / 'bad')
    assert not (tmp_path / 'bad').exists()


def test_check_restores_the_table_volumes_after_an_error(monkeypatch):
    """`check` swaps `iw_pressure.fe_volume` for PALEOS itself and puts the table back even when
    the evaluation of `sastre27` fails."""
    import calliope.iw_pressure as iw

    table = iw.fe_volume
    monkeypatch.setattr(tool, 'paleos', lambda path: (_stub(), 'abc1234'))

    def broken(T, P):
        assert iw.fe_volume is not table  # the swap is in place during the evaluation
        raise RuntimeError('evaluation failed')

    monkeypatch.setattr(iw, 'sastre27', broken)
    with pytest.raises(RuntimeError, match='evaluation failed'):
        tool.check(None)
    assert iw.fe_volume is table
