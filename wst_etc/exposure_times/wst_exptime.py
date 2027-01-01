"""
WST exposure time for a given magnitude, from the tables of wst_exptime_tables_new_version.py.

Needs only numpy and wst_exptime_tables_new_version.pkl (in the same folder as this file).

    from wst_exptime import exposure_time

    exposure_time(25.0, survey=303)                        # 2032 s (LBGr, dark time)
    exposure_time(catalog['mag_z'], survey=303)            # array: one time per object
    exposure_time(mag, survey='BG', moon='Bright', unit='min')

Surveys (magnitude to give, AB):
    301 LBGu (r)   302 LBGg (i)   303 LBGr (z)   305 BG (r)   306 LRG (z)   307 ELG (g), LSST filters
"""
import os
import pickle
import warnings
from functools import lru_cache

import numpy as np

TABLE_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wst_exptime_tables_new_version.pkl')
UNITS = {'s': 60., 'min': 1., 'h': 1 / 60.}      # the tables are in minutes


class _Unpickler(pickle.Unpickler):
    """Lets numpy 1.x read tables written with numpy 2 (numpy.core was renamed numpy._core)."""
    def find_class(self, module, name):
        if module.startswith('numpy._core') and int(np.__version__.split('.')[0]) < 2:
            module = module.replace('numpy._core', 'numpy.core', 1)
        return super().find_class(module, name)


@lru_cache(maxsize=None)
def load_tables(filename=TABLE_FILE):
    """Load the tables (read from disk only once): tables[moon][survey]."""
    with open(filename, 'rb') as fh:
        return _Unpickler(fh).load()


def get_table(survey, moon='Dark', filename=TABLE_FILE):
    """Table of one survey (number or tracer name) and one moon condition."""
    tables = load_tables(filename)
    conds = {c.lower(): c for c in tables}
    if str(moon).lower() not in conds:
        raise ValueError(f'unknown moon condition {moon!r}, choose from {list(tables)}')
    table = tables[conds[str(moon).lower()]]
    for number, d in table.items():
        if str(survey).lower() in (str(number), d['tracer'].lower()):
            return d
    raise ValueError(f'unknown survey {survey!r}, choose from ' + ', '.join(f'{n} ({d["tracer"]})' for n, d in table.items()))


def exposure_time(mag, survey, moon='Dark', unit='s', outside='nan', filename=TABLE_FILE):
    """
    WST exposure time needed to reach the target SNR of a survey, as a function of magnitude.

    Parameters
    ----------
    mag : float or array
        AB magnitude in the detection band of the survey (see the top of this file).
    survey : int or str
        Subsurvey number (303) or tracer name ('LBGr').
    moon : str
        'Dark' (FLI = 0), 'Grey' (FLI = 0.5) or 'Bright' (FLI = 0.8).
    unit : str
        's', 'min' or 'h'.
    outside : str
        For magnitudes outside the table (from 3 mag brighter to 1 mag fainter than the survey limit):
        'nan'         return NaN, with a warning (default)
        'extrapolate' continue log(time) linearly in magnitude
        'raise'       stop with an error
    filename : str
        Table file.

    Returns
    -------
    float, or array with the shape of mag. Missing magnitudes (NaN or masked) give NaN.
    """
    if unit not in UNITS:
        raise ValueError(f'unknown unit {unit!r}, choose from {list(UNITS)}')
    if outside not in ('nan', 'extrapolate', 'raise'):
        raise ValueError(f"unknown option outside={outside!r}, choose from 'nan', 'extrapolate', 'raise'")
    d = get_table(survey, moon, filename)
    m, logt = np.asarray(d['mag'], float), np.log10(d['tmin'])
    x = np.ma.filled(np.ma.asarray(mag, dtype=float), np.nan)

    out = np.asarray(np.interp(x, m, logt))      # log(time) is smooth in magnitude
    bright, faint = x < m[0] - 1e-9, x > m[-1] + 1e-9
    n = int(np.sum(bright | faint))
    if n:
        text = (f'{n} of {x.size} magnitudes outside the table of {d["tracer"]} '
                f'({m[0]:.2f} < {d["band"]} < {m[-1]:.2f})')
        if outside == 'raise':
            raise ValueError(text)
        if outside == 'nan':
            warnings.warn(text + ': time set to NaN', stacklevel=2)
            out = np.where(bright | faint, np.nan, out)
        else:
            out = np.where(bright, logt[0] + (x - m[0]) * (logt[1] - logt[0]) / (m[1] - m[0]), out)
            out = np.where(faint, logt[-1] + (x - m[-1]) * (logt[-1] - logt[-2]) / (m[-1] - m[-2]), out)
    time = 10**out * UNITS[unit]
    return float(time) if np.ndim(time) == 0 else time


if __name__ == '__main__':                       # small demonstration
    print('Exposure time [s] at the limiting magnitude of each survey')
    for number, d in load_tables()['Dark'].items():
        times = [exposure_time(d['max_mag_wst'], number, moon) for moon in load_tables()]
        print(f'{number} {d["tracer"]:5s} {d["band"]} = {d["max_mag_wst"]:.1f}  '
              + '  '.join(f'{moon} {t:6.0f}' for moon, t in zip(load_tables(), times)))
