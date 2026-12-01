"""Tests for `tools/build_paleos_fe_table.py`, the builder of the packaged PALEOS Fe table.

The builder fills the missing cells at the ends of a pressure row by linear extrapolation of
log V in log T, and stops on a gap inside a row or on a row with fewer than 2 valid cells.
PALEOS itself is not needed: these tests call the filling step on small arrays.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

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
