"""Build `src/calliope/data/paleos_fe_volumes.npz`: PALEOS Fe volumes for the `sastre27` buffer.

The table holds log10 of the molar volume [cm3/mol] of hcp Fe (`HcpIronEos`: Miozzi et al. 2020
and Hakim et al. 2018) and of liquid Fe (`Luo24`: Luo et al. 2024) on a (log10 P [GPa],
log10 T [K]) grid, both phases at every point (metastable where the other is stable), and the
PALEOS melting curve `T_melt_Fe` on a pressure grid, which a test compares with the re-typed
Anzellini et al. (2013) curve of `calliope.iw_pressure`. A volume that PALEOS cannot give
(hcp far above melting, liquid at low T) is filled by linear extrapolation of log V in log T
where the buffer gives that phase zero weight; the build stops if one is missing within DT_MELT
of where the buffer uses it, inside a row, or in a row with fewer than 2 valid cells.

Usage (PALEOS checked out at the commit recorded in the file):
    python tools/build_paleos_fe_table.py --paleos /path/to/PALEOS --n-p 41 --n-t 31
    python tools/build_paleos_fe_table.py --paleos /path/to/PALEOS --check  # interpolation
    python tools/build_paleos_fe_table.py --paleos /path/to/PALEOS --out x.npz  # elsewhere
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parents[1] / 'src'
OUT = SRC / 'calliope' / 'data' / 'paleos_fe_volumes.npz'
M_FE = 55.845  # g/mol, as PALEOS
P_LO, P_HI = 60.0, 1.0e4  # GPa: below the lowest anchor (66.509 GPa) to the top of the buffer
T_LO, T_HI = 300.0, 30000.0  # K


def paleos(path):
    """Import `paleos.iron_eos` from a PALEOS checkout and this CALLIOPE tree.

    Parameters
    ----------
    path : Path
        PALEOS checkout.

    Returns
    -------
    module, str
        `paleos.iron_eos` and the commit of the checkout.
    """
    sys.path.insert(0, str(SRC))
    sys.path.insert(0, str(path))
    from paleos import iron_eos

    sha = subprocess.run(
        ['git', '-C', str(path), 'rev-parse', 'HEAD'],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    return iron_eos, sha


def _v(eos, p, t):
    """PALEOS molar volume [cm3/mol] of `eos` at p [GPa] and t [K], or NaN where it has none."""
    try:
        with np.errstate(all='ignore'):
            return M_FE / eos.density(p * 1e9, t) * 1e3
    except (RuntimeError, ValueError):
        return np.nan


def _extend(v, lt):
    """Fill the missing cells at the ends of each pressure row of `v` by linear extrapolation
    of log V in log T (`lt`) from the 2 nearest valid cells, so the cubic spline stays smooth.

    Raises
    ------
    SystemExit
        A row has fewer than 2 valid cells, or a missing cell between 2 valid ones.
    """
    lv = np.log10(v)
    for i, row in enumerate(lv):
        ok = np.flatnonzero(np.isfinite(row))
        if ok.size < 2 or ok[-1] - ok[0] + 1 != ok.size:
            raise SystemExit(f'pressure row {i}: fewer than 2 PALEOS volumes, or a gap inside')
        for k in np.flatnonzero(~np.isfinite(row)):
            a, b = ok[:2] if k < ok[0] else ok[-2:]
            row[k] = row[a] + (row[b] - row[a]) * (lt[k] - lt[a]) / (lt[b] - lt[a])
    return 10**lv


def volumes(fe, P, T):
    """hcp and liquid Fe volumes [cm3/mol] of `fe` on the grid P [GPa] x T [K], NaN where PALEOS
    has none."""
    hcp, liq = fe.get_iron_eos('solid-epsilon'), fe.get_iron_eos('liquid')
    return (np.array([[_v(e, p, t) for t in T] for p in P]) for e in (hcp, liq))


def build(path, n_p, n_t, out=OUT):
    """Write the table of PALEOS at `path` on an `n_p` x `n_t` (log P, log T) grid to `out`.

    Raises
    ------
    SystemExit
        PALEOS gives no finite melting temperature at a grid or stored pressure, or no
        volume where the buffer needs one (the 2 checked bands cover every T, so each grid
        point has at least one phase). The file at `out` changes only when the build succeeds.
    """
    fe, sha = paleos(path)
    from calliope.iw_pressure import DT_MELT

    lp = np.linspace(np.log10(P_LO), np.log10(P_HI), n_p)
    lt = np.linspace(np.log10(T_LO), np.log10(T_HI), n_t)
    vh, vl = volumes(fe, 10**lp, 10**lt)
    tm = np.array([fe.T_melt_Fe(p * 1e9) for p in 10**lp])
    p_tm = np.geomspace(P_LO, P_HI, 200)
    tm_store = np.array([fe.T_melt_Fe(p * 1e9) for p in p_tm])
    if not np.isfinite(
        np.r_[tm, tm_store]
    ).all():  # NaN or inf in tm would pass the band checks
        raise SystemExit('PALEOS gives no finite melting temperature at some pressure')
    # The buffer weights hcp below T_m + DT_MELT/2 and liquid above T_m - DT_MELT/2; check one
    # full DT_MELT beyond each, and fill a missing cell outside it by extrapolation in log T.
    T2 = 10 ** lt[None, :]
    bad_h, bad_l = ~np.isfinite(vh), ~np.isfinite(vl)
    if np.any(bad_h & (T2 <= tm[:, None] + DT_MELT)) or np.any(
        bad_l & (T2 >= tm[:, None] - DT_MELT)
    ):
        raise SystemExit('PALEOS gives no volume where the buffer needs one')
    vh, vl = _extend(vh, lt), _extend(vl, lt)
    bad = bad_h | bad_l
    arrays = {
        'log10_P': lp,
        'log10_T': lt,
        'log10_V_hcp': np.log10(vh).astype(np.float32),
        'log10_V_liq': np.log10(vl).astype(np.float32),
        'tmelt_P': p_tm,
        'tmelt_T': tm_store,
        'provenance': np.array(
            f'PALEOS https://github.com/maraattia/PALEOS commit {sha}; '
            f'tools/build_paleos_fe_table.py --n-p {n_p} --n-t {n_t}; '
            f'{int(bad_l.sum())} liquid and {int(bad_h.sum())} hcp cells without a PALEOS '
            'solution, filled by extrapolation in log T where the buffer gives them '
            'zero weight'
        ),
    }
    # Write a temporary file next to `out` and move it there: a failure leaves `out` as it was.
    fd, tmp = tempfile.mkstemp(dir=Path(out).parent, suffix='.tmp')
    try:
        with os.fdopen(fd, 'wb') as fh:
            np.savez_compressed(fh, **arrays)
        os.chmod(tmp, 0o644)  # mkstemp gives 0600, which a wheel would keep
        os.replace(tmp, out)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    size = Path(out).stat().st_size
    print(f'wrote {out} ({size} bytes), grid {n_p} x {n_t}, filled {int(bad.sum())}')


def check(path):
    """Print the interpolation error of the table: volumes and `sastre27` against PALEOS
    evaluated directly at random points."""
    fe, _ = paleos(path)
    import calliope.iw_pressure as iw

    print('calliope from', iw.__file__)
    rng = np.random.default_rng(0)
    P = 10 ** rng.uniform(np.log10(66.6), np.log10(P_HI), 400)
    T = 10 ** rng.uniform(np.log10(1000.0), np.log10(T_HI), 400)
    vh, vl = (
        np.array([_v(e, p, t) for p, t in zip(P, T)])
        for e in (fe.get_iron_eos('solid-epsilon'), fe.get_iron_eos('liquid'))
    )
    used = {
        'solid': T < iw.t_melt_fe(P) + iw.DT_MELT / 2,
        'liquid': T > iw.t_melt_fe(P) - iw.DT_MELT / 2,
    }
    for ph, ref_v in (('solid', vh), ('liquid', vl)):
        err = abs(iw.fe_volume(P, T, ph) / ref_v - 1)
        print(
            'max rel V error %s %.2e where the buffer uses it, %.2e at all solved points'
            % (ph, np.nanmax(np.where(used[ph], err, np.nan)), np.nanmax(err))
        )
    pts = [
        (4000.0, 136.0),
        (5000.0, 136.0),
        (6000.0, 330.0),
        (6500.0, 500.0),
        (8428.0, 1230.0),
        (10000.0, 1230.0),
        (3500.0, 3000.0),
        (20000.0, 9000.0),
    ]
    pts += [
        (float(t), float(p))
        for t, p in zip(
            10 ** rng.uniform(3.0, np.log10(T_HI), 30),
            10 ** rng.uniform(np.log10(66.6), np.log10(P_HI), 30),
        )
    ]
    table_fe = iw.fe_volume
    direct = {'solid': fe.get_iron_eos('solid-epsilon'), 'liquid': fe.get_iron_eos('liquid')}
    iw.fe_volume = lambda p, t, ph: np.nan_to_num(
        np.vectorize(lambda a, b: _v(direct[ph], a, b))(p, t), nan=1.0
    )  # NaN only at zero weight
    try:
        ref = [float(iw.sastre27(t, p)) for t, p in pts]
    finally:
        iw.fe_volume = table_fe
    err = [abs(float(iw.sastre27(t, p)) - r) for (t, p), r in zip(pts, ref)]
    print(
        'max |sastre27 table - direct| = %.2e log units at %s'
        % (max(err), pts[int(np.argmax(err))])
    )


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--paleos', required=True, type=Path)
    ap.add_argument('--n-p', type=int, default=41)
    ap.add_argument('--n-t', type=int, default=31)
    ap.add_argument('--check', action='store_true')
    ap.add_argument('--out', type=Path, default=OUT)
    a = ap.parse_args()
    check(a.paleos) if a.check else build(a.paleos, a.n_p, a.n_t, a.out)
