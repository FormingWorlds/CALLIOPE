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


def _stub(hcp_fails=lambda p, t: False, k=1.0):
    """A PALEOS `iron_eos` stand-in with a melting curve of 3000 K + `k` K per GPa."""
    eos = {'solid-epsilon': _Eos(6.5, hcp_fails), 'liquid': _Eos(7.0)}
    return SimpleNamespace(get_iron_eos=eos.get, T_melt_Fe=lambda p: 3000.0 + k * p / 1e9)


def test_build_writes_the_table_to_the_given_path(monkeypatch, tmp_path):
    """`build` writes to `out` as given, also without the .npz suffix, with mode 0644,
    the PALEOS commit, the grid, the count of filled cells in the provenance, and the
    melting curve at each stored pressure (a curve not linear in P, so the grid rows alone
    cannot give it)."""
    stub = _stub()
    stub.T_melt_Fe = lambda p: 3000.0 + 100.0 * np.sqrt(p / 1e9)
    monkeypatch.setattr(tool, 'paleos', lambda path: (stub, 'abc1234'))
    out = tmp_path / 'table'
    tool.build(None, 4, 3, out)
    assert out.is_file() and not (tmp_path / 'table.npz').exists()
    assert out.stat().st_mode & 0o777 == 0o644  # readable by all
    with np.load(out) as d:
        prov = str(d['provenance'])
        assert d['log10_V_hcp'].shape == d['log10_V_liq'].shape == (4, 3)
        tmp, tmt = d['tmelt_P'], d['tmelt_T']
    np.testing.assert_allclose(tmt, 3000.0 + 100.0 * np.sqrt(tmp), rtol=1e-12)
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


def test_build_stores_paleos_values_and_fills_only_unweighted_cells(
    monkeypatch, tmp_path, capsys
):
    """The table holds log10 V of PALEOS as float32 on the (log P, log T) grid from 60 GPa to 10
    TPa and 300 to 30000 K, a missing hcp cell far above melting is the linear extrapolation in
    log T of its 2 nearest cells, the melting curve is stored on 200 log-spaced pressures, and
    the run prints the file size and the number of filled cells. The default output is the
    packaged table. The melting curve reaches 28000 K at 10 TPa, so the hcp check also tests the
    pressure unit of the curve: at 10 % more it would reach the 30000 K node."""
    import inspect

    stub = _stub(hcp_fails=lambda p, t: t > 2.9e4, k=2.5)
    monkeypatch.setattr(tool, 'paleos', lambda path: (stub, 'abc1234'))
    out = tmp_path / 'table'
    tool.build(None, 4, 4, out)  # 4 T nodes: a log-T spacing of 2/3, not 1
    with np.load(out) as d:
        lp, lt, vh, vl = d['log10_P'], d['log10_T'], d['log10_V_hcp'], d['log10_V_liq']
        tmp, tmt = d['tmelt_P'], d['tmelt_T']
    assert vh.dtype == vl.dtype == np.float32
    ends = np.concatenate([10 ** lp[[0, -1]], 10 ** lt[[0, -1]]])
    np.testing.assert_allclose(ends, [60.0, 1e4, 300.0, 3e4], rtol=1e-12)
    P, T = 10 ** lp[:, None], 10 ** lt[None, :]
    rho = np.vectorize(lambda e, p, t: stub.get_iron_eos(e).density(p * 1e9, t))
    want_l = np.log10(55.845 / rho('liquid', P, T) * 1e3)
    want_h = np.log10(55.845 / rho('solid-epsilon', P, T[:, :3]) * 1e3)
    np.testing.assert_allclose(vl, want_l, rtol=1e-6)
    np.testing.assert_allclose(vh[:, :3], want_h, rtol=1e-6)
    slope = (want_h[:, 2] - want_h[:, 1]) / (lt[2] - lt[1])
    np.testing.assert_allclose(vh[:, 3], want_h[:, 2] + slope * (lt[3] - lt[2]), rtol=1e-6)
    np.testing.assert_allclose(tmp, np.geomspace(60.0, 1e4, 200), rtol=1e-12)
    np.testing.assert_allclose(tmt, 3000.0 + 2.5 * tmp, rtol=1e-12)
    said = capsys.readouterr().out
    assert f'({out.stat().st_size} bytes)' in said and 'filled 4' in said
    assert inspect.signature(tool.build).parameters['out'].default == tool.OUT
    assert tool.OUT.parts[-3:] == ('calliope', 'data', 'paleos_fe_volumes.npz')


@pytest.mark.parametrize(
    'phase, gap, edge, stops',
    [
        (
            'solid-epsilon',
            'hot',
            200.0,
            True,
        ),  # T = T_m + DT_MELT: the buffer can still need hcp
        ('solid-epsilon', 'hot', 201.0, False),  # 1 K beyond: filled
        ('liquid', 'cold', 200.0, True),  # T = T_m - DT_MELT: the buffer can still need liquid
        ('liquid', 'cold', 201.0, False),
    ],
    ids=['hcp-at-edge', 'hcp-beyond', 'liquid-at-edge', 'liquid-beyond'],
)
def test_build_checks_one_full_dt_melt_beyond_each_band(
    monkeypatch, tmp_path, phase, gap, edge, stops
):
    """A missing volume stops the build up to exactly DT_MELT beyond where the buffer gives the
    phase weight (hcp above the melting curve, liquid below it), and is filled 1 K further out.
    The melting curve is set so that the grid node at 3000 K (hot) or 949 K (cold) lies at that
    distance."""
    lt = np.linspace(np.log10(300.0), np.log10(3.0e4), 5)
    T2 = 10 ** lt[None, :]  # the expression of the tool: a scalar power can differ by 1 ulp
    node = T2[0, 2] if gap == 'hot' else T2[0, 1]
    tm = node - edge if gap == 'hot' else node + edge
    assert (
        (tm + edge == node) if gap == 'hot' else (tm - edge == node)
    )  # exact in floating point
    near = 1e-12 * node  # only the guard needs the exact edge; this picks the node
    fails = (lambda p, t: t >= node - near) if gap == 'hot' else (lambda p, t: t <= node + near)
    eos = {'solid-epsilon': _Eos(6.5), 'liquid': _Eos(7.0)}
    eos[phase] = _Eos(eos[phase].v0, fails)
    stub = SimpleNamespace(get_iron_eos=eos.get, T_melt_Fe=lambda p: tm)
    monkeypatch.setattr(tool, 'paleos', lambda path: (stub, 'abc1234'))
    if stops:
        with pytest.raises(SystemExit, match='no volume where the buffer needs one'):
            tool.build(None, 3, 5, tmp_path / 'x')
    else:
        tool.build(None, 3, 5, tmp_path / 'x')
        with np.load(tmp_path / 'x') as d:  # the missing cells are filled
            assert np.all(np.isfinite(d['log10_V_hcp'])) and np.all(
                np.isfinite(d['log10_V_liq'])
            )


def test_build_reads_the_melting_curve_at_the_pressure_of_each_row(monkeypatch, tmp_path):
    """With a melting curve that rises in proportion to P and ends exactly DT_MELT below the
    3000 K node at 10 TPa, a missing hcp volume at that node stops the build: the curve is read
    at the pressure of each row, in Pa. A curve read too low would pass it."""
    lt = np.linspace(np.log10(300.0), np.log10(3.0e4), 5)
    lp = np.linspace(np.log10(60.0), np.log10(1.0e4), 3)
    node = (10 ** lt[None, :])[0, 2]  # the expressions of the tool, so the edge is exact
    p_top = (10**lp)[-1] * 1e9
    top = node - 200.0
    assert top + 200.0 == node  # the 10 TPa row sits exactly at the edge
    eos = {
        'solid-epsilon': _Eos(6.5, lambda p, t: t >= node * (1 - 1e-12)),
        'liquid': _Eos(7.0),
    }
    stub = SimpleNamespace(get_iron_eos=eos.get, T_melt_Fe=lambda p: top * p / p_top)
    monkeypatch.setattr(tool, 'paleos', lambda path: (stub, 'abc1234'))
    with pytest.raises(SystemExit, match='no volume where the buffer needs one'):
        tool.build(None, 3, 5, tmp_path / 'x')
    assert not (tmp_path / 'x').exists()


def test_a_failed_build_leaves_the_existing_table_unchanged(monkeypatch, tmp_path):
    """A build that fails after its start, here at the melting curve of the 200 pressures it
    stores, leaves the file at the output path byte for byte as it was. The failure comes
    before the write; `test_a_failed_write_removes_its_temporary_file` fails the write."""
    stub, calls = _stub(), []

    def melt(p):
        calls.append(p)
        if len(calls) > 4:  # the 4 grid rows pass, the stored curve fails
            raise RuntimeError('melting curve failed')
        return 3000.0 + p / 1e9

    stub.T_melt_Fe = melt
    monkeypatch.setattr(tool, 'paleos', lambda path: (stub, 'abc1234'))
    out = tmp_path / 'table.npz'
    out.write_bytes(b'the packaged table')
    with pytest.raises(RuntimeError, match='melting curve failed'):
        tool.build(None, 4, 3, out)
    assert out.read_bytes() == b'the packaged table'
    assert sorted(p.name for p in tmp_path.iterdir()) == ['table.npz']


@pytest.mark.parametrize('bad', [np.nan, np.inf])
@pytest.mark.parametrize('where', ['grid row', 'stored curve'])
def test_build_stops_on_a_melting_temperature_that_is_not_finite(
    monkeypatch, tmp_path, bad, where
):
    """A melting temperature that is not finite stops the build, at a grid pressure, where
    both band checks would pass, and among the stored points of the curve."""
    stub, calls = _stub(), []

    def melt(p):
        calls.append(p)
        hit = len(calls) == 4 if where == 'grid row' else len(calls) == 50
        return bad if hit else 3000.0 + p / 1e9

    stub.T_melt_Fe = melt
    monkeypatch.setattr(tool, 'paleos', lambda path: (stub, 'abc1234'))
    with pytest.raises(SystemExit, match='melting temperature'):
        tool.build(None, 4, 3, tmp_path / 'x')
    assert not (tmp_path / 'x').exists()


def test_a_failed_write_removes_its_temporary_file(monkeypatch, tmp_path):
    """A write that fails after the temporary file exists leaves the output unchanged and
    removes the temporary file."""
    monkeypatch.setattr(tool, 'paleos', lambda path: (_stub(), 'abc1234'))

    def broken(fh, **arrays):
        fh.write(b'part')
        raise OSError('disk full')

    monkeypatch.setattr(tool.np, 'savez_compressed', broken)
    out = tmp_path / 'table.npz'
    out.write_bytes(b'the packaged table')
    with pytest.raises(OSError, match='disk full'):
        tool.build(None, 4, 3, out)
    assert out.read_bytes() == b'the packaged table'
    assert sorted(p.name for p in tmp_path.iterdir()) == ['table.npz']


def test_a_build_replaces_an_existing_table_from_a_file_in_its_directory(monkeypatch, tmp_path):
    """A rebuild replaces the old file at `out` with the new table, through a temporary file in
    the same directory, so that the move never crosses a file system."""
    monkeypatch.setattr(tool, 'paleos', lambda path: (_stub(), 'abc1234'))
    dirs, mkstemp = [], tool.tempfile.mkstemp

    def spy(**kw):
        dirs.append(kw.get('dir'))
        return mkstemp(**kw)

    monkeypatch.setattr(tool.tempfile, 'mkstemp', spy)
    out = tmp_path / 'table.npz'
    out.write_bytes(b'the packaged table')
    tool.build(None, 4, 3, out)
    assert dirs == [tmp_path]
    assert out.read_bytes()[:2] == b'PK'  # a zip archive, not the old bytes
    with np.load(out) as d:
        assert d['log10_V_hcp'].shape == (4, 3)
