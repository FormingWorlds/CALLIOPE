"""Tests for `tools/build_h_he_table.py`, the builder of the packaged H2 and He densities.

The builder cuts 2 published tables to the range of the gas model, fills a single missing
density and stops on a grid that is not complete or a density that does not rise. The packaged file is checked for a
density that rises with the pressure and for its limit, the ideal gas.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from calliope.constants import R_gas, molar_mass

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

_PATH = Path(__file__).resolve().parents[1] / 'tools' / 'build_h_he_table.py'
_spec = importlib.util.spec_from_file_location('build_h_he_table', _PATH)
tool = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tool)

LOG_T = np.arange(2.7, 3.951, 0.05)
LOG_P = np.arange(-5.0, 2.01, 0.05)


def _write(path, missing=(), rows=slice(None), offset=0.0):
    """Write a table of an ideal gas, with ``missing`` (log T, log P) points.

    The gas has 1 g/mol; ``offset`` is added to its log density.
    """
    t, p = (a.ravel() for a in np.meshgrid(LOG_T, LOG_P, indexing='ij'))
    rho = p - t - 2.013 + offset  # -9, the mark of a missing density, is on no point
    for log_t, log_p in missing:
        rho[np.isclose(t, log_t) & np.isclose(p, log_p)] = -9.0  # mark of the published tables
    np.savetxt(path, np.array([t, p, rho]).T[rows], header='log T, log P, log rho', fmt='%.6f')


def test_file_holds_the_cut_of_both_tables(tmp_path):
    """The file has ln T [K], ln P [bar] and ln rho of the cut; a missing point is on its line."""
    offsets = {'H2': 0.0, 'He': 0.301}  # helium is denser, so a swap of the tables shows
    for gas, name in tool.TABLES.items():
        _write(tmp_path / name, missing=[(2.8, 1.35)], offset=offsets[gas])
    out = tmp_path / 'cut.npz'
    tool.main(['--tables', str(tmp_path), '--out', str(out)])
    with np.load(out) as data:
        t, p = np.exp(data['ln_T']), np.exp(data['ln_P'])
        assert t[[0, -1]] == pytest.approx([10**2.8, 10**3.8], rel=1e-6)
        assert p[[0, -1]] == pytest.approx([1.0, 10**5.65], rel=1e-6)  # bar, not GPa
        for gas in tool.TABLES:
            ideal = np.log(p * 1e-4) - np.log(t)[:, None]
            ideal += (offsets[gas] - 2.013) * np.log(10.0)
            np.testing.assert_allclose(data['ln_rho_' + gas], ideal, atol=1e-5)


@pytest.mark.parametrize(
    ('missing', 'rows', 'message'),
    [
        ([(2.8, 1.35), (2.8, 1.4)], slice(None), 'no 2 densities beside'),
        ([(2.8, -4.0)], slice(None), 'no 2 densities beside'),
        ([], slice(1, None), 'not a full'),
        ([], slice(None, None, -1), 'not a full'),
        ([], slice(0, len(LOG_P) * 5), 'T axis does not hold'),
    ],
    ids=['two-in-a-row', 'at-the-end', 'row-lost', 'rows-reversed', 'short-T-axis'],
)
def test_incomplete_tables_stop_the_build(tmp_path, missing, rows, message):
    """The build stops with the reason and writes no file."""
    for name in tool.TABLES.values():
        _write(tmp_path / name, missing=missing, rows=rows)
    out = tmp_path / 'cut.npz'
    with pytest.raises(SystemExit, match=message):
        tool.main(['--tables', str(tmp_path), '--out', str(out)])
    assert not out.exists()


def _value(rows, new):
    """Set log rho of the point (log T, log P) = (3, 0) to ``new``."""
    rows[np.isclose(rows[:, 0], 3.0) & np.isclose(rows[:, 1], 0.0), 2] = new
    return rows


def _shifted(rows):
    """Move the temperatures inside the cut by 0.001 dex."""
    rows[(rows[:, 0] > 2.81) & (rows[:, 0] < 3.79), 0] += 0.001
    return rows


@pytest.mark.parametrize(
    ('change', 'message'),
    [
        (_shifted, 'T axis has a gap'),
        (lambda rows: _value(rows, np.nan), 'finite densities that rise'),
        (lambda rows: _value(rows, np.inf), 'finite densities that rise'),
        (lambda rows: _value(rows, -4.0), 'finite densities that rise'),
        (lambda rows: rows[~np.isclose(rows[:, 1], 0.0)], 'P axis has a gap'),
        (lambda rows: rows[~np.isclose(rows[:, 0], 3.0)], 'T axis has a gap'),
    ],
    ids=['axis-shifted', 'nan', 'inf', 'density-falls', 'pressure-lost', 'temperature-lost'],
)
@pytest.mark.parametrize('gas', ['H2', 'He'])
def test_a_damaged_table_stops_the_build(tmp_path, gas, change, message):
    """A density that is not finite or falls with the pressure, or a lost row or column."""
    for name in tool.TABLES.values():
        _write(tmp_path / name)
    path = tmp_path / tool.TABLES[gas]
    np.savetxt(path, change(np.loadtxt(path)), fmt='%.6f')
    with pytest.raises(SystemExit, match=message):
        tool.main(['--tables', str(tmp_path), '--out', str(tmp_path / 'cut.npz')])
    assert not (tmp_path / 'cut.npz').exists()


@pytest.mark.physics_invariant
def test_packaged_densities_rise_with_pressure_and_start_ideal():
    """Each isotherm rises with the pressure; at 1 bar and 1000 K both gases are ideal to 0.1 %."""
    with np.load(tool.OUT) as data:
        ln_t, ln_p = data['ln_T'], data['ln_P']
        for gas in ('H2', 'He'):
            ln_rho = data['ln_rho_' + gas]
            assert np.isfinite(ln_rho).all() and np.all(np.diff(ln_rho, axis=1) > 0.0)
            i = int(np.argmin(abs(ln_t - np.log(1000.0))))
            ideal = 1e5 * molar_mass[gas] / (R_gas * np.exp(ln_t[i])) * 1e-3  # g/cm3
            assert np.exp(ln_rho[i, 0]) == pytest.approx(ideal, rel=1e-3)
        assert ln_p[0] == pytest.approx(0.0, abs=1e-12)


def test_a_density_is_filled_from_the_first_point_but_not_at_it():
    """The line between points 1 and 3 gives point 2; an end of the isotherm has 1 neighbour."""
    log_p = np.linspace(0.0, 0.2, 5)
    filled = tool.fill(log_p, np.array([-5.0, -9.0, -4.0, -3.5, -3.0]))
    assert filled == pytest.approx([-5.0, -4.5, -4.0, -3.5, -3.0], rel=1e-12)
    for end in ([-9.0, -4.5, -4.0, -3.5, -3.0], [-5.0, -4.5, -4.0, -3.5, -9.0]):
        with pytest.raises(SystemExit, match='no 2 densities beside the missing one'):
            tool.fill(log_p, np.array(end))
