'''
Folded mode must combine P and t0 together (transitfit._utils.combine_ephemeris).

The exact cases use "sigma points": four equally weighted samples whose mean
and covariance are exactly those of a chosen 2D Gaussian, so the right answer
is known without sampling noise.
'''
import types

import numpy as np
import pandas as pd
import pytest

from transitfit import Retriever
from transitfit._params import _GaussianParam, _UniformParam
from transitfit._utils import combine_ephemeris, weighted_avg_and_std

# P in days, t0 in BJD: the size of the numbers matters for precision
PRIOR_MEAN = np.array([4.2345016, 2459623.8445])
PRIOR_SD = np.array([1.1e-5, 2.4e-3])
TRUE = np.array([4.2344998, 2459623.8436])


def timing(epoch, sigma, true=TRUE):
    '''One transit time at `epoch` orbits from t0: (design vector, value, error)'''
    return np.array([float(epoch), 1.0]), epoch*(true[0] - PRIOR_MEAN[0]) + (true[1] - PRIOR_MEAN[1]), sigma


def gaussian(measurements, prior_sd=PRIOR_SD):
    '''Exact posterior (offset from PRIOR_MEAN) of the prior and some transit times'''
    precision = np.diag(np.where(np.isfinite(prior_sd), 1/prior_sd**2, 0))
    b = np.zeros(2)
    for g, value, sigma in measurements:
        precision = precision + np.outer(g, g)/sigma**2
        b = b + g*value/sigma**2
    covariance = np.linalg.inv(precision)
    return covariance @ b, covariance


def sigma_points(mean, covariance):
    # scaled before the Cholesky decomposition, which is otherwise ill-conditioned
    scale = np.sqrt(np.diag(covariance))
    root = np.linalg.cholesky(covariance/np.outer(scale, scale))*scale[:, None]
    steps = np.sqrt(2)*np.vstack([root.T, -root.T])
    return PRIOR_MEAN + mean + steps, np.full(4, 0.25)


# A single visit 119 orbits out timed to 4 s, one 505 orbits back timed to
# 45 s, and a weak one near t0
VISITS = [timing(119, 5e-5), timing(-505, 5e-4), timing(0, 2e-3)]


def per_filter_fits(prior_sd=PRIOR_SD):
    return [sigma_points(*gaussian([v], prior_sd)) for v in VISITS]


def at_epoch(values, epoch):
    '''Offset in seconds of the ephemeris (P, t0) from the true transit at `epoch`'''
    return (epoch*(values[0] - TRUE[0]) + (values[1] - TRUE[1]))*86400


def test_matches_one_fit_of_all_the_data():
    mean, covariance = combine_ephemeris(per_filter_fits(), PRIOR_MEAN, PRIOR_SD)
    exact_mean, exact_covariance = gaussian(VISITS)

    np.testing.assert_allclose(mean[0] - PRIOR_MEAN[0], exact_mean[0], rtol=1e-4)
    np.testing.assert_allclose((mean[1] - PRIOR_MEAN[1])*86400, exact_mean[1]*86400, atol=0.05)
    np.testing.assert_allclose(covariance, exact_covariance, rtol=1e-4)


def test_flat_priors():
    flat = np.array([np.inf, np.inf])
    # each fit needs two times of its own to be bounded without a prior
    groups = [[timing(119, 5e-5), timing(100, 5e-3)], [timing(-505, 5e-4), timing(0, 2e-3)]]
    fits = [sigma_points(*gaussian(g, flat)) for g in groups]

    mean, covariance = combine_ephemeris(fits, [0, 0], flat)
    exact_mean, exact_covariance = gaussian(groups[0] + groups[1], flat)

    np.testing.assert_allclose(mean[0] - PRIOR_MEAN[0], exact_mean[0], rtol=1e-3)
    np.testing.assert_allclose(covariance, exact_covariance, rtol=1e-3)


def test_places_a_well_timed_visit_where_separate_means_do_not():
    fits = per_filter_fits()
    mean, _ = combine_ephemeris(fits, PRIOR_MEAN, PRIOR_SD)

    separate = []
    for column in (0, 1):
        values = [w @ x[:, column] for x, w in fits]
        errors = [np.sqrt(w @ (x[:, column] - w @ x[:, column])**2) for x, w in fits]
        separate.append(weighted_avg_and_std(values, errors, single_val=True)[0])

    assert abs(at_epoch(mean, 119)) < 5          # timed to 4 s
    assert abs(at_epoch(separate, 119)) > 20


def test_a_fit_that_learned_nothing_changes_nothing():
    prior_only = sigma_points(*gaussian([]))
    with_it = combine_ephemeris(per_filter_fits() + [prior_only], PRIOR_MEAN, PRIOR_SD)
    without = combine_ephemeris(per_filter_fits(), PRIOR_MEAN, PRIOR_SD)

    np.testing.assert_allclose(with_it[0], without[0], rtol=0, atol=1e-9)
    np.testing.assert_allclose(with_it[1], without[1], rtol=1e-6)


def test_a_fit_broader_than_the_prior_takes_nothing_away():
    # an unconstrained fit can come out a little broader than the prior
    # through sampling noise, which must not count as negative information
    _, prior_covariance = gaussian([])
    broad = sigma_points(np.zeros(2), 1.3*prior_covariance)
    with_it = combine_ephemeris(per_filter_fits() + [broad]*3, PRIOR_MEAN, PRIOR_SD)
    without = combine_ephemeris(per_filter_fits(), PRIOR_MEAN, PRIOR_SD)

    np.testing.assert_allclose(with_it[0], without[0], rtol=0, atol=1e-9)
    np.testing.assert_allclose(with_it[1], without[1], rtol=1e-6)


def fake_retriever(allow_ttv=False, names=('P', 't0'), kind=_GaussianParam, broken=False):
    '''Just enough of a Retriever for _combine_filter_ephemerides'''
    if kind is _GaussianParam:
        P = _GaussianParam(PRIOR_MEAN[0], PRIOR_SD[0])
        t0 = _GaussianParam(PRIOR_MEAN[1], PRIOR_SD[1])
    else:
        P = t0 = kind
    prior = types.SimpleNamespace(
        fitting_params=[(n, None, None, None) for n in names],
        priors={'P': {(None, None, None): P}, 't0': {(None, None, None): t0}})
    results, priors = [], []
    for x, w in per_filter_fits():
        results.append([types.SimpleNamespace(samples=x[:, :len(names)], weights=w)])
        priors.append([prior])
    retriever = types.SimpleNamespace(allow_ttv=allow_ttv, fit_ttv_taylor=False)
    retriever._joint_P_t0 = types.MethodType(Retriever._joint_P_t0, retriever)
    if broken:
        del results[0][0].weights
    return Retriever._combine_filter_ephemerides(retriever, results, priors)


def test_used_when_both_are_fitted():
    P, P_err, t0, t0_err = fake_retriever()
    exact_mean, exact_covariance = gaussian(VISITS)
    np.testing.assert_allclose(P - PRIOR_MEAN[0], exact_mean[0], rtol=1e-4)
    np.testing.assert_allclose([P_err, t0_err], np.sqrt(np.diag(exact_covariance)), rtol=1e-4)


def test_a_result_that_cannot_be_read_does_not_stop_the_run(capsys):
    with pytest.warns(UserWarning, match='Could not combine'):
        assert fake_retriever(broken=True) is None
    assert 'averaged separately' in capsys.readouterr().out


@pytest.mark.parametrize('change', [dict(allow_ttv=True), dict(names=('t0',)), dict(names=('P',)),
                                    dict(kind=object())])
def test_not_used_otherwise(change):
    assert fake_retriever(**change) is None


def test_folded_retrieval_reports_the_ephemeris_it_folded_with(datadir, quiet, monkeypatch):
    monkeypatch.chdir(datadir)
    retriever = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
    folded_with = []
    fold = retriever._fold_lightcurves

    def spy(*args):
        out = fold(*args)
        folded_with.append(out[1:])
        return out
    monkeypatch.setattr(retriever, '_fold_lightcurves', spy)

    np.random.seed(1)
    with quiet():
        retriever.run_retrieval(ld_fit_method='independent', fitting_mode='folded',
                                sample='rslice', slices=3, nlive=60, dlogz=1,
                                plot=False, n_procs=1)

    assert retriever._joint_ephemeris is not None, 'the run fell back to separate means'
    P, P_err, t0, t0_err = retriever._joint_ephemeris
    assert folded_with == [(P, t0)]
    table = pd.read_csv(datadir / 'output_parameters' / 'Complete_results.csv').set_index('Parameter')
    np.testing.assert_allclose(float(table.loc['P', 'Best']), P, rtol=0, atol=1e-12)
    np.testing.assert_allclose(float(table.loc['P', 'Error']), P_err, rtol=1e-6)
    np.testing.assert_allclose(float(table.loc['t0', 'Best']), t0, rtol=0, atol=1e-8)
    # a quick run: this checks the plumbing, not the accuracy
    assert P_err > 0 and t0_err > 0
