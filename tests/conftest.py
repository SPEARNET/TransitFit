'''
Shared fixtures for the TransitFit regression tests.

The data are small synthetic light curves generated with batman, written to
a temporary folder: 3 epochs observed in each of 2 filters by 1 telescope.
'''
import os
import sys
import contextlib
import io as _io

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import matplotlib
matplotlib.use('Agg')

import batman

P_TRUE = 3.0
T0_TRUE = 2459000.0
RP_TRUE = [0.10, 0.11]
N_EPOCHS = 3


def make_lightcurve(times, t0=T0_TRUE, P=P_TRUE, rp=0.1, noise=1e-3, seed=1):
    rng = np.random.default_rng(seed)
    p = batman.TransitParams()
    p.t0 = t0
    p.per = P
    p.rp = rp
    p.a = 10
    p.inc = 89
    p.ecc = 0
    p.w = 90
    p.limb_dark = 'quadratic'
    p.u = [0.4, 0.2]
    flux = batman.TransitModel(p, times).light_curve(p)
    return flux + rng.normal(0, noise, times.size)


PRIORS = '''Parameter,Distribution,Input_A,Input_B,Filter
P,gaussian,3.0,0.001,
t0,gaussian,2459000.0,0.01,
a,uniform,0.04,0.06,
inc,uniform,85,90,
rp,uniform,0.05,0.2,0
rp,uniform,0.05,0.2,1
ecc,fixed,0,,
w,fixed,90,,
'''


@pytest.fixture
def datadir(tmp_path):
    '''Writes the synthetic data set and a priors file, returns the folder'''
    rows = []
    seed = 0
    for e in range(N_EPOCHS):
        for fi, rp in enumerate(RP_TRUE):
            seed += 1
            t = np.linspace(T0_TRUE + e*P_TRUE - 0.15, T0_TRUE + e*P_TRUE + 0.15, 300)
            f = make_lightcurve(t, rp=rp, seed=seed)
            fn = str(tmp_path / f'lc_f{fi}_e{e}.csv')
            pd.DataFrame({'t': t, 'f': f, 'e': np.full(t.size, 1e-3)}).to_csv(fn, index=False)
            rows.append([fn, 0, fi, e, 0])
    pd.DataFrame(rows, columns=['path', 'telescope', 'filter', 'epoch', 'detrending']).to_csv(tmp_path / 'data.csv', index=False)
    (tmp_path / 'priors.csv').write_text(PRIORS)
    return tmp_path


@pytest.fixture
def quiet():
    '''Silences TransitFit's printing'''
    return lambda: contextlib.redirect_stdout(_io.StringIO())
