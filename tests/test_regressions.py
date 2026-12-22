'''
Regression tests for bugs found in the November 2026 code review.

Each test is labelled with the ID used in the review (H = high severity,
M = medium, L = low).
'''
import pickle
import types

import numpy as np
import pandas as pd
import pytest

from transitfit import Retriever
from transitfit._likelihood import LikelihoodCalculator
from transitfit.io import parse_filter_list, process_ldc_priors, _read_data_txt
from transitfit.lightcurve import LightCurve
from transitfit._utils import weighted_avg_and_std, weighted_quantiles, host_radii_to_AU
from transitfit._paramarray import ParamArray
from transitfit.output_handler import OutputHandler, Results
from transitfit.detrending_funcs import NthOrderDetrendingFunction
from transitfit.ttv_fitting import get_time_duration, taylor_series
from transitfit import priorinfo as priorinfo_module


def _default_cube(priors):
    '''Physical parameter vector at the centre of every prior'''
    return priors._convert_unit_cube(np.full(len(priors.fitting_params), 0.5))


# ---------------------------------------------------------------- H1
def test_H1_log_likelihood_is_minus_half_chi2(datadir, quiet):
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
        priors, lcs = r._get_priors_and_curves(r.all_lightcurves, 'independent')
        calc = LikelihoodCalculator(lcs, priors)

    params = priors._interpret_param_array(_default_cube(priors))
    lnl = calc.find_likelihood(params)

    chi2 = 0
    for i in np.ndindex(lcs.shape):
        model = calc.batman_models[i].light_curve(calc.batman_params[i])
        d = [params[c][i] for c in priors.detrending_coeffs[0]]
        flux, err = lcs[i].detrend_flux([*d, params['t0'][i], params['P'][i]], params['norm'][i])
        chi2 += np.sum((flux - model)**2 / err**2)

    assert lnl == pytest.approx(-0.5 * chi2)


# ---------------------------------------------------------------- H2, H3
def _ttv_retriever(datadir, quiet, p_prime_row):
    pl = pd.read_csv(datadir / 'priors.csv')
    pl = pd.concat([pl, pd.DataFrame([p_prime_row], columns=pl.columns)])
    pl.to_csv(datadir / 'priors_ttv.csv', index=False)
    with quiet():
        r = Retriever(pd.read_csv(datadir / 'data.csv'), str(datadir / 'priors_ttv.csv'),
                      1, 2, 3, fit_ttv_taylor=True)
        priors, lcs = r._get_priors_and_curves(r.all_lightcurves, 'independent')
        calc = LikelihoodCalculator(lcs, priors, fit_ttv_taylor=True)
    return priors, lcs, calc


def _expected_ephemeris(p_prime, n_epochs=3, P=3.0, t0=2459000.0):
    out = []
    t_start = 0
    for e in range(n_epochs):
        out.append((t0 + t_start, P))
        tau = get_time_duration(p_prime, 0, P, t_start)
        P = taylor_series(P, p_prime, 0, tau, t_start)
        t_start += tau
    return out


def test_H2_ttv_taylor_gives_each_lightcurve_its_own_ephemeris(datadir, quiet):
    priors, lcs, calc = _ttv_retriever(datadir, quiet, ['p_prime', 'uniform', -1e-2, 1e-2, np.nan])
    cube = _default_cube(priors)
    j = [k for k, x in enumerate(priors.fitting_params) if x[0] == 'p_prime'][0]
    cube[j] = 1e-3
    params = priors._interpret_param_array(cube)
    calc.find_period_integration(params)

    expected = _expected_ephemeris(1e-3)
    for i in np.ndindex(lcs.shape):
        e = i[2]
        assert calc._lc_t0[i] == pytest.approx(expected[e][0], abs=1e-9)
        assert calc._lc_P[i] == pytest.approx(expected[e][1], rel=1e-12)
        assert params['tau'][i] > 0

    # Light curves at different epochs must not share t0
    assert calc._lc_t0[(0, 0, 0)] != calc._lc_t0[(0, 0, 2)]
    # And the likelihood is finite
    assert np.isfinite(calc.find_likelihood(priors._interpret_param_array(cube)))


def test_H3_fixed_p_prime_is_used(datadir, quiet):
    priors, lcs, calc = _ttv_retriever(datadir, quiet, ['p_prime', 'fixed', 1e-3, np.nan, np.nan])
    params = priors._interpret_param_array(_default_cube(priors))
    assert params['p_prime'][0, 0, 0] == pytest.approx(1e-3)


# ---------------------------------------------------------------- H4
def test_H4_allow_ttv_has_one_t0_per_epoch(datadir, quiet):
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3, allow_ttv=True)
        priors, _ = r._get_priors_and_curves(r.all_lightcurves, 'independent')
    t0_rows = [tuple(x) for x in priors.fitting_params if x[0] == 't0']
    slots = [priors.priors['t0']._generate_idx(*x[1:]) for x in t0_rows]
    assert len(t0_rows) == 3
    assert len(set(slots)) == len(slots)


# ---------------------------------------------------------------- H5
def test_H5_custom_ld_has_no_duplicate_q(datadir, quiet):
    pl = pd.read_csv(datadir / 'priors.csv')
    extra = pd.DataFrame([['u0', 'gaussian', 0.4, 0.05, 0], ['u1', 'gaussian', 0.2, 0.05, 0],
                          ['u0', 'gaussian', 0.4, 0.05, 1], ['u1', 'gaussian', 0.2, 0.05, 1]],
                         columns=pl.columns)
    pd.concat([pl, extra]).to_csv(datadir / 'priors_custom.csv', index=False)
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors_custom.csv'), 1, 2, 3,
                      ld_fit_method='custom')
        priors, _ = r._get_priors_and_curves(r.all_lightcurves, 'custom')
    q_rows = [tuple(x) for x in priors.fitting_params if x[0][0] == 'q']
    assert len(q_rows) == 4
    assert len(set(q_rows)) == 4


def test_M5_custom_ld_uniform_u_priors(datadir, quiet):
    pl = pd.read_csv(datadir / 'priors.csv')
    extra = pd.DataFrame([['u0', 'uniform', 0.3, 0.5, 0], ['u1', 'uniform', 0.1, 0.3, 0],
                          ['u0', 'uniform', 0.3, 0.5, 1], ['u1', 'uniform', 0.1, 0.3, 1]],
                         columns=pl.columns)
    pd.concat([pl, extra]).to_csv(datadir / 'priors_custom.csv', index=False)
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors_custom.csv'), 1, 2, 3,
                      ld_fit_method='custom')
        priors, _ = r._get_priors_and_curves(r.all_lightcurves, 'custom')
    # u = (0.4, 0.2) -> q0 = (u0+u1)^2 = 0.36, q1 = u0/(2(u0+u1)) = 1/3
    for fi in range(2):
        q0 = priors.priors['q0'].array[0, fi, 0]
        q1 = priors.priors['q1'].array[0, fi, 0]
        assert q0.mean == pytest.approx(0.36)
        assert q1.mean == pytest.approx(1/3)


# ---------------------------------------------------------------- H6
def test_H6_list_priors_convert_a_only_once(datadir, quiet):
    plist = pd.read_csv(datadir / 'priors.csv').values.tolist()
    original = [list(r) for r in plist]
    with quiet():
        r = Retriever(str(datadir / 'data.csv'), plist, 1, 2, 3, host_r=(1.0, 0.01))
        for _ in range(3):
            priors, _ = r._get_priors_and_curves(r.all_lightcurves, 'independent')
            a = priors.priors['a'].array[0, 0, 0]
            # 0.04-0.06 AU around a Sun-sized star
            assert a.low_lim == pytest.approx(8.601, rel=1e-3)
            assert a.high_lim == pytest.approx(12.90, rel=1e-3)
    # The caller's list is left alone
    assert [x for x in plist if x[0] == 'a'] == [x for x in original if x[0] == 'a']


# ---------------------------------------------------------------- H7
def test_H7_asymmetric_errors_use_matching_weights(tmp_path):
    from transitfit.new_error_analysis import get_asymmetric_errors_updated

    folder = tmp_path / 'out'
    (folder / 'quicksaves').mkdir(parents=True)
    (folder / 'filter_0_parameters' / 'quicksaves').mkdir(parents=True)
    pd.DataFrame({'Parameter': ['rp/r*'], 'Telescope': ['-'], 'Filter': [0], 'Epoch': ['-'],
                  'Best': [0.1], 'Error': [0.01]}).to_csv(folder / 'Complete_results.csv', index=False)

    rng = np.random.default_rng(0)

    def save(path, n, param):
        res = types.SimpleNamespace(samples=rng.normal(0.1, 0.01, (n, 1)), logl=np.zeros(n),
                                    logwt=np.zeros(n), fitting_params=np.array([[param, None, 0, None]], object))
        with open(path, 'wb') as f:
            pickle.dump(res, f)

    # Two files with different numbers of samples. The last file opened
    # holds a different parameter.
    save(folder / 'quicksaves' / 'batch_0_results.pkl', 500, 'rp')
    save(folder / 'filter_0_parameters' / 'quicksaves' / 'batch_0_results.pkl', 300, 'q0')

    get_asymmetric_errors_updated(str(folder))
    out = pd.read_csv(folder / 'results_with_asymmetric_errors.csv')
    assert out['Lower_error'].iloc[0] < 0 < out['Upper_error'].iloc[0]
    assert abs(out['Upper_error'].iloc[0]) == pytest.approx(0.01, rel=0.3)


# ---------------------------------------------------------------- M1-M3
def test_M1_filter_unit_does_not_leak(tmp_path):
    wl = np.linspace(500, 600, 50)
    pd.DataFrame({'wl': wl, 'T': np.ones_like(wl)}).to_csv(tmp_path / 'f.csv', index=False)
    info = parse_filter_list([[0, 'V', None], [1, str(tmp_path / 'f.csv'), None]])
    assert info[1][0].min() == pytest.approx(500)
    assert info[1][0].max() == pytest.approx(600)


def test_M2_metres_to_nm(tmp_path):
    wl = np.linspace(500e-9, 600e-9, 50)
    pd.DataFrame({'wl': wl, 'T': np.ones_like(wl)}).to_csv(tmp_path / 'f.csv', index=False)
    info = parse_filter_list([[0, str(tmp_path / 'f.csv'), None]], unit='m')
    assert info[0][0].min() == pytest.approx(500)


def test_M3_filter_rows_in_any_order():
    info = parse_filter_list([[1, 600, 700], [0, 400, 500]])
    assert tuple(info[0]) == (400, 500)
    assert tuple(info[1]) == (600, 700)


# ---------------------------------------------------------------- M4
def test_M4_uniform_u_prior_converted_to_centre_and_halfwidth():
    rows = np.array([['u0', 'uniform', 0.3, 0.5, 0], ['u1', 'uniform', 0.1, 0.3, 0]], object)
    out = process_ldc_priors(rows, 'quadratic')
    q = {r[0]: r for r in out}
    assert q['q0'][2] == pytest.approx(0.36)
    assert q['q1'][2] == pytest.approx(1/3)


def test_M4_u_row_order_does_not_matter():
    a = process_ldc_priors(np.array([['u0', 'gaussian', 0.4, 0.05, 0], ['u1', 'gaussian', 0.2, 0.05, 0]], object), 'quadratic')
    b = process_ldc_priors(np.array([['u1', 'gaussian', 0.2, 0.05, 0], ['u0', 'gaussian', 0.4, 0.05, 0]], object), 'quadratic')
    qa = {r[0]: r[2] for r in a}
    qb = {r[0]: r[2] for r in b}
    assert qa == pytest.approx(qb)


# ---------------------------------------------------------------- M7
def test_M7_detrending_reference_is_continuous_in_t0():
    t = np.linspace(2459000.0 - 0.15, 2459000.0 + 0.05, 100)  # data end before ... egress
    lc = LightCurve(t, np.ones_like(t), np.full_like(t, 1e-3))
    f = NthOrderDetrendingFunction(1)
    # t0 just before and just after the last data point
    a = f(lc, 0.01, t.max() - 1e-4, 3.0)
    b = f(lc, 0.01, t.max() + 1e-4, 3.0)
    assert np.max(np.abs(a - b)) < 1e-5


# ---------------------------------------------------------------- M8
def test_M8_weighted_average_ignores_nan_uncertainty():
    avg, err = weighted_avg_and_std([1.0, 3.0, 100.0], [1.0, 1.0, np.nan], single_val=True)
    assert avg == pytest.approx(2.0)
    assert err == pytest.approx(1/np.sqrt(2))


# ---------------------------------------------------------------- M9
def test_M9_txt_without_header_keeps_first_point(tmp_path):
    data = np.array([[1.0, 1.0, 0.1], [2.0, 0.9, 0.1], [3.0, 1.0, 0.1]])
    np.savetxt(tmp_path / 'a.txt', data)
    t, f, e = _read_data_txt(str(tmp_path / 'a.txt'))
    assert len(t) == 3 and t[0] == 1.0

    with open(tmp_path / 'b.txt', 'w') as fh:
        fh.write('time flux err\n')
        np.savetxt(fh, data)
    t, f, e = _read_data_txt(str(tmp_path / 'b.txt'))
    assert len(t) == 3 and t[0] == 1.0


# ---------------------------------------------------------------- M10
def test_M10_fold_puts_all_epochs_on_one_transit():
    t = np.concatenate([np.linspace(e*3.0 - 0.1, e*3.0 + 0.1, 20) for e in range(4)]) + 100
    lc = LightCurve(t, np.ones_like(t), np.ones_like(t))
    folded = lc.fold(100.0, 3.0)
    assert folded.times.min() >= 100 - 1.5
    assert folded.times.max() < 100 + 1.5


# ---------------------------------------------------------------- L4
def test_L4_ttv_taylor_does_not_grow_module_list(datadir, quiet):
    before = list(priorinfo_module._global_params)
    for _ in range(2):
        _ttv_retriever(datadir, quiet, ['p_prime', 'uniform', -1e-2, 1e-2, np.nan])
    assert priorinfo_module._global_params == before


# ------------------------------------- weights of the posterior quantiles
def _nested_like_samples(n=100000):
    '''
    Samples drawn evenly over a wide prior, with the weights of a Gaussian
    posterior (4.3 +/- 0.5 and 80 +/- 2), as dynesty returns them
    '''
    rng = np.random.default_rng(3)
    samples = np.column_stack([rng.uniform(2, 10, n), rng.uniform(70, 90, n)])
    logwt = -0.5 * (((samples[:, 0] - 4.3)/0.5)**2 + ((samples[:, 1] - 80)/2)**2)
    return samples, logwt


def test_median_and_percentiles_use_the_sample_weights():
    samples, logwt = _nested_like_samples()
    sampler = types.SimpleNamespace(results=types.SimpleNamespace(
        samples=samples, logwt=logwt, logl=logwt))
    r = Results(sampler)

    # 16th and 84th percentiles of a Gaussian are 0.994 sigma from the middle
    sigma = np.array([0.5, 2])
    assert r.median/sigma == pytest.approx(np.array([4.3, 80])/sigma, abs=0.05)
    assert r.lower_err/sigma == pytest.approx([0.994, 0.994], abs=0.05)
    assert r.upper_err/sigma == pytest.approx([0.994, 0.994], abs=0.05)
    assert r.per_16 == pytest.approx(r.median - r.lower_err)
    assert r.per_84 == pytest.approx(r.median + r.upper_err)


def test_weighted_quantiles_with_equal_weights_are_the_usual_ones():
    x = np.random.default_rng(1).exponential(size=(50001, 1))
    q = weighted_quantiles(x, np.ones(len(x)), [0.16, 0.5, 0.84])
    assert q[:, 0] == pytest.approx(np.percentile(x, [16, 50, 84]), abs=1e-3)


@pytest.mark.parametrize('batched', [True, False])
def test_error_on_a_in_AU_comes_from_the_error_on_a(batched):
    # best, median, lower error, upper error, uncertainty
    entry = [14.67, 14.44, 0.3, 0.2, 0.234]
    a = ParamArray('a', (1, 1, 1), False, False, False)
    a[0, 0, 0] = np.array([entry])

    handler = OutputHandler.__new__(OutputHandler)
    handler.host_r = (0.547, 0.027)
    df = handler._results_dict_to_dataframe({'a': a}, batched).set_index('Parameter')

    expected = host_radii_to_AU(14.67, 0.547, 0.234, 0.027, True)
    assert df.loc['a/r*', 'Error'] == pytest.approx(0.234)
    assert df.loc['a/AU', 'Best'] == pytest.approx(expected[0])
    assert df.loc['a/AU', 'Error'] == pytest.approx(expected[1])
