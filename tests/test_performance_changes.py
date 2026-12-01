'''
Tests that the likelihood speed-ups leave the results unchanged.
'''
import numpy as np

from transitfit import Retriever
from transitfit._likelihood import LikelihoodCalculator


def _setup(datadir, quiet):
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
        priors, lcs = r._get_priors_and_curves(r.all_lightcurves, 'independent')
        calc = LikelihoodCalculator(lcs, priors)
    return priors, lcs, calc


def test_interpret_param_array_copies_unfitted_params(datadir, quiet):
    priors, _, _ = _setup(datadir, quiet)
    x = priors._convert_unit_cube(np.full(len(priors.fitting_params), 0.5))
    params = priors._interpret_param_array(x)
    fitted = {row[0] for row in priors.fitting_params}
    unfitted = [n for n in priors.priors if n not in fitted]
    assert unfitted
    for name in unfitted:
        assert params[name].array is not priors.priors[name].array
        for i in np.ndindex(priors.priors[name].shape):
            assert params[name][i] == priors.priors[name][i]
    # Editing the result must not change the priors
    name = unfitted[0]
    before = priors.priors[name].array.copy()
    params[name].array[...] = -1
    assert all(a == b for a, b in zip(priors.priors[name].array.flat, before.flat))


def test_detrend_flux_leaves_light_curve_unchanged(datadir, quiet):
    _, lcs, _ = _setup(datadir, quiet)
    lc = lcs[0, 0, 0]
    flux, errors = lc.flux.copy(), lc.errors.copy()
    f, e = lc.detrend_flux([1e-3, 2459000.0, 3.0], norm=1.1)
    assert np.allclose(e, errors * 1.1)
    f[:] = 0
    e[:] = 0
    assert np.array_equal(lc.flux, flux)
    assert np.array_equal(lc.errors, errors)


def test_flat_model_is_penalised(datadir, quiet):
    priors, lcs, calc = _setup(datadir, quiet)
    x = priors._convert_unit_cube(np.full(len(priors.fitting_params), 0.5))
    params = priors._interpret_param_array(x)
    lnl = calc.find_likelihood(params)
    # A planet too small to give any transit deeper than 1e-7
    for i in np.ndindex(params['rp'].shape):
        params['rp'].array[i] = 1e-5
    assert calc.find_likelihood(params) <= -0.5 * 1e7 * calc.num_light_curves
    assert lnl > -0.5 * 1e7
