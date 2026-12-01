'''
Tests for the dynesty worker pool, which gets the Retriever once per worker.
'''
import pickle

import numpy as np

from transitfit import Retriever
from transitfit import retriever as retriever_module


def test_worker_functions_pickle_small(datadir, quiet):
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
    # What dynesty sends with each task is now a reference to a module-level
    # function, not the whole Retriever
    assert len(pickle.dumps(retriever_module._worker_lnlike)) < 200
    assert len(pickle.dumps(r._lnlike_func)) > 10000


def test_parallel_dynesty_run_matches_serial_likelihood(datadir, quiet):
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
        priors, lcs = r._get_priors_and_curves(r.all_lightcurves, 'independent')
        r.dynesty_procs = 2
        results, _ = r._run_dynesty(lcs, priors, maxiter=30, nlive=20, sample='rwalk')
    # The likelihood of the best sample, recomputed here, matches what the
    # workers returned
    best = np.argmax(results.logl)
    assert np.isclose(r._lnlike_func(results.samples[best]), results.logl[best])
