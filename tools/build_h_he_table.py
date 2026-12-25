"""Build `src/calliope/data/h_he_densities.npz`: densities of hydrogen and helium.

The file holds the part of the tables `TABLE_H_TP_v1` and `TABLE_HE_TP_v1` of Chabrier,
Mazevet & Soubiran (2019), https://doi.org/10.3847/1538-4357/aaf99f, that `calliope.real_gas`
reads: ln T [K], ln P [bar] and ln rho [g/cm3] of pure hydrogen and pure helium, from
1 bar to just above 400 kbar. Their columns 1 to 3 are log10 of T [K], P [GPa] and
rho [g/cm3]. A density of -9 marks a point without a value (1 in the cut, where hydrogen
freezes at 631 K); it is filled by linear interpolation in log P.

Usage:
    python tools/build_h_he_table.py --tables /path/to/tables
    python tools/build_h_he_table.py --tables /path/to/tables --out x.npz  # elsewhere

The tables are in `DirEOS2019.tar.gz` at https://perso.ens-lyon.fr/gilles.chabrier/DirEOS/,
version v1 of February 2019. SHA-256:
    TABLE_H_TP_v1   0215333ff5d727e9059dc474ef2b615e3dee62af5a16a2dab037ee181a2ff892
    TABLE_HE_TP_v1  fae4720798f6189f5d10020a996c264b72d72406be40b15175a0b9799efc932b
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / 'src' / 'calliope' / 'data' / 'h_he_densities.npz'
TABLES = {'H2': 'TABLE_H_TP_v1', 'He': 'TABLE_HE_TP_v1'}
LOG_T = 2.8, 3.8  # log10 T [K]: 631 to 6310 K
LOG_P = -4.0, 1.65  # log10 P [GPa]: 1 bar to 447 kbar
LOG_STEP = 0.05  # step of both axes of the tables
BAR_PER_GPA = 1.0e4
MISSING = -9.0  # log10 rho of a point without a value


def fill(log_p, log_rho):
    """Fill each missing density of 1 isotherm on the line between its 2 neighbours in log P.

    Raises
    ------
    SystemExit
        A missing value lies at an end of the isotherm or next to another one.
    """
    out = log_rho.copy()
    for i in np.flatnonzero(log_rho == MISSING):
        near = log_rho[max(i - 1, 0) : i + 2]
        if near.size < 3 or np.count_nonzero(near == MISSING) > 1:
            raise SystemExit(f'no 2 densities beside the missing one at log P {log_p[i]:.2f}')
        out[i] = np.interp(log_p[i], log_p[[i - 1, i + 1]], near[[0, 2]])
    return out


def cut(path):
    """The part of 1 table that the gas model reads.

    Parameters
    ----------
    path : Path
        Table with 1 row per temperature and pressure, the pressure changing fastest.

    Returns
    -------
    tuple of numpy.ndarray
        log10 T [K], log10 P [GPa], and log10 rho [g/cm3] with 1 row per temperature,
        its missing values filled.

    Raises
    ------
    SystemExit
        The rows are not a full grid, the grid misses a limit or a value of the cut, or a
        density is not finite or does not rise with the pressure.
    """
    t, p, rho = np.loadtxt(path, comments='#', usecols=(0, 1, 2)).T
    log_t, log_p = np.unique(t), np.unique(p)
    grid = np.meshgrid(log_t, log_p, indexing='ij')
    if t.size != grid[0].size or not np.array_equal([t, p], np.reshape(grid, (2, -1))):
        raise SystemExit(f'{path}: the rows are not a full (T, P) grid')
    keep = []
    for name, axis, (low, high) in (('T', log_t, LOG_T), ('P', log_p, LOG_P)):
        inside = (axis > low - 1e-6) & (axis < high + 1e-6)
        if not (inside.any() and np.allclose(axis[inside][[0, -1]], (low, high))):
            raise SystemExit(f'{path}: the {name} axis does not hold {low} and {high}')
        if not np.allclose(np.diff(axis[inside]), LOG_STEP):
            raise SystemExit(f'{path}: the {name} axis has a gap')
        keep.append(inside)
    log_t, log_p = log_t[keep[0]], log_p[keep[1]]
    rho = rho.reshape(grid[0].shape)[np.ix_(*keep)]
    print(f'{path.name}: {np.count_nonzero(rho == MISSING)} missing densities filled')
    rho = np.array([fill(log_p, row) for row in rho])
    if not (np.isfinite(rho).all() and np.all(np.diff(rho, axis=1) > 0.0)):
        raise SystemExit(f'{path}: no finite densities that rise with the pressure')
    return log_t, log_p, rho


def main(argv=None):
    """Cut both tables and write the file."""
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--tables', type=Path, required=True, help='folder of the 2 tables')
    parser.add_argument('--out', type=Path, default=OUT, help='output file')
    args = parser.parse_args(argv)
    cuts = {gas: cut(args.tables / name) for gas, name in TABLES.items()}
    log_t, log_p, _ = cuts['H2']  # those of He are equal: cut() checks the ends and the step
    ln10 = np.log(10.0)
    np.savez_compressed(
        args.out,
        ln_T=log_t * ln10,
        ln_P=(log_p + np.log10(BAR_PER_GPA)) * ln10,
        **{
            f'ln_rho_{gas}': (rho * ln10).astype(np.float32)
            for gas, (_, _, rho) in cuts.items()
        },
    )
    print(f'{args.out}: {log_t.size} x {log_p.size} points, {args.out.stat().st_size} bytes')


if __name__ == '__main__':
    main()
