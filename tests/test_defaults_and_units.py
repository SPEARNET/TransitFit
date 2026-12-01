'''
Regression tests for issues found while building the transitfit-synth
testing suite (December 2026):

D: the default detrending prior is (-0.1, 0.1), but the docs said ±10.
A: passing host_r made TransitFit read the 'a' prior as AU, so an a/R*
   prior became a/R* ~ 2500 without any warning.
F: under pandas >= 3, reading a filter profile with an auto-detected
   delimiter crashed, because sep=None needs engine='python'.
'''
import glob
import os
import warnings

import numpy as np
import pandas as pd
import pytest

import transitfit
from transitfit import Retriever, run_retrieval
from transitfit import retriever as retriever_module
from transitfit.io import parse_filter_list, resolve_a_unit
from transitfit.lightcurve import LightCurve
from transitfit._utils import AU_to_host_radii


def _a_prior(r):
    priors, _ = r._get_priors_and_curves(r.all_lightcurves, 'independent')
    return priors.priors['a'].array[0, 0, 0]


def _priors_with_a(datadir, row):
    pl = pd.read_csv(datadir / 'priors.csv')
    pl = pl[pl['Parameter'] != 'a']
    pl = pd.concat([pl, pd.DataFrame([row], columns=pl.columns)])
    path = datadir / 'priors_a.csv'
    pl.to_csv(path, index=False)
    return str(path)


def _unit_warnings(record):
    return [w for w in record if "'a' prior" in str(w.message)]


def _detrending_warnings(record):
    return [w for w in record if 'detrending' in str(w.message)]


# ---------------------------------------------------------------- D
def test_D_default_detrending_limits_value():
    assert tuple(retriever_module._default_detrending_limits) == (-0.1, 0.1)


@pytest.mark.parametrize('func', [Retriever, run_retrieval])
def test_D_docstrings_match_default(func):
    doc = func.__doc__
    assert '±10' not in doc
    assert '(-0.1, 0.1)' in doc


def test_D_docs_match_default():
    rst = os.path.join(os.path.dirname(__file__), '..', 'docs', 'source', 'detrending.rst')
    with open(rst) as f:
        text = f.read()
    assert r'By default, all detrending coefficients are fitted using a uniform prior of :math:`\pm0.1`' in text


def test_D_retriever_uses_default(datadir, quiet):
    with quiet(), warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
    assert np.array_equal(r.detrending_limits, [[-0.1, 0.1]])
    # Normalised flux and an nth order model: nothing to warn about
    assert _detrending_warnings(record) == []


def _scale_flux(datadir, factor):
    data = pd.read_csv(datadir / 'data.csv')
    for path in data['path']:
        lc = pd.read_csv(path)
        lc['f'] *= factor
        lc['e'] *= factor
        lc.to_csv(path, index=False)


def test_D_warns_for_unnormalised_flux(datadir, quiet):
    _scale_flux(datadir, 1e4)
    with quiet(), warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3)
    msgs = _detrending_warnings(record)
    assert len(msgs) == 1
    assert 'median flux' in str(msgs[0].message)


@pytest.mark.parametrize('kwargs', [
    {'median_normalisation': True},
    {'detrending_limits': [[-1e3, 1e3]]},
    {'detrending_list': [['off']]},
])
def test_D_no_warning_when_handled(datadir, quiet, kwargs):
    _scale_flux(datadir, 1e4)
    with quiet(), warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3, **kwargs)
    assert _detrending_warnings(record) == []


def test_D_warns_for_custom_function_with_default_limits():
    t = np.linspace(0, 1, 10)
    lcs = np.array([LightCurve(t, np.ones_like(t), np.ones_like(t) * 1e-3)],
                   dtype=object).reshape(1, 1, 1)
    idx = np.zeros((1, 1, 1), dtype=int)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter('always')
        msgs = retriever_module._check_default_detrending_limits(
            lcs, idx, [['custom', lambda times, a, t0, P: times * a, [], [], []]])
    assert len(msgs) == 1 and 'custom' in msgs[0]

    with warnings.catch_warnings(record=True):
        warnings.simplefilter('always')
        msgs = retriever_module._check_default_detrending_limits(lcs, idx, [['nth order', 2]])
    assert msgs == []


# ---------------------------------------------------------------- A
def test_A_a_over_rstar_with_host_r_is_not_converted(datadir, quiet):
    # The transitfit-synth case: an a/R* prior plus host_r for the AU output
    priors = _priors_with_a(datadir, ['a', 'gaussian', 11.4, 0.5, None])
    with quiet(), pytest.warns(UserWarning, match="taken to be a/R"):
        r = Retriever(str(datadir / 'data.csv'), priors, 1, 2, 3, host_r=(0.9, 0.02))
    a = _a_prior(r)
    assert a.mean == pytest.approx(11.4)
    assert a.stdev == pytest.approx(0.5)
    assert r.a_unit == 'host_radii'


def test_A_au_prior_with_host_r_is_converted(datadir, quiet):
    # priors.csv has a uniform 0.04-0.06 AU prior
    with quiet(), pytest.warns(UserWarning, match='taken to be in AU'):
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3,
                      host_r=(1.0, 0.01))
    a = _a_prior(r)
    assert a.low_lim == pytest.approx(AU_to_host_radii(0.04, 1.0))
    assert a.high_lim == pytest.approx(AU_to_host_radii(0.06, 1.0))
    assert r.a_unit == 'AU'


@pytest.mark.parametrize('a_unit, row, expected', [
    ('host_radii', ['a', 'gaussian', 11.4, 0.5, None], 11.4),
    ('host radii', ['a', 'gaussian', 11.4, 0.5, None], 11.4),
    ('AU', ['a', 'gaussian', 0.05, 0.001, None], AU_to_host_radii(0.05, 0.9)),
    ('au', ['a', 'gaussian', 0.05, 0.001, None], AU_to_host_radii(0.05, 0.9)),
    # Explicit AU is honoured even where 'auto' would have guessed host radii
    ('AU', ['a', 'gaussian', 1.5, 0.1, None], AU_to_host_radii(1.5, 0.9)),
])
def test_A_explicit_unit_is_used_without_warning(datadir, quiet, a_unit, row, expected):
    priors = _priors_with_a(datadir, row)
    with quiet(), warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        r = Retriever(str(datadir / 'data.csv'), priors, 1, 2, 3,
                      host_r=(0.9, 0.02), a_unit=a_unit)
        a = _a_prior(r)
    assert a.mean == pytest.approx(expected)
    assert _unit_warnings(record) == []


def test_A_no_host_r_means_host_radii(datadir, quiet):
    priors = _priors_with_a(datadir, ['a', 'gaussian', 11.4, 0.5, None])
    with quiet(), warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        r = Retriever(str(datadir / 'data.csv'), priors, 1, 2, 3)
        a = _a_prior(r)
    assert a.mean == pytest.approx(11.4)
    assert _unit_warnings(record) == []


def test_A_unit_is_inferred_and_warned_about_once(datadir, quiet):
    with quiet(), warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        r = Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3,
                      host_r=(1.0, 0.01))
        for _ in range(3):
            _a_prior(r)
    assert len(_unit_warnings(record)) == 1


def test_A_bad_units_raise(datadir, quiet):
    with quiet(), pytest.raises(ValueError, match='needs host_r'):
        Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3, a_unit='AU')
    with quiet(), pytest.raises(ValueError, match='a_unit must be'):
        Retriever(str(datadir / 'data.csv'), str(datadir / 'priors.csv'), 1, 2, 3,
                  host_r=(1.0, 0.01), a_unit='parsec')


@pytest.mark.parametrize('row, expected', [
    (['a', 'uniform', 0.04, 0.06], 'AU'),
    (['a', 'gaussian', 0.05, 0.01], 'AU'),
    (['a', 'fixed', 0.05, None], 'AU'),
    (['a', 'uniform', 5, 20], 'host_radii'),
    (['a', 'gaussian', 7.64, 0.5], 'host_radii'),
    (['semimajor_axis', 'fixed', 15, None], 'host_radii'),
])
def test_A_auto_inference(row, expected):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        assert resolve_a_unit([row], 1.0, 'auto') == expected
    # Without host_r there is nothing to convert with
    assert resolve_a_unit([row], None, 'auto') == 'host_radii'


def test_A_run_retrieval_accepts_a_unit():
    import inspect
    assert inspect.signature(run_retrieval).parameters['a_unit'].default == 'auto'


# ---------------------------------------------------------------- F
def test_F_builtin_filter_profiles_load():
    folder = os.path.join(os.path.dirname(transitfit.__file__), '..', 'filters')
    paths = sorted(glob.glob(os.path.join(folder, '*.csv')))
    assert paths
    with warnings.catch_warnings():
        warnings.simplefilter('error', pd.errors.ParserWarning)
        info = parse_filter_list([[i, p, None] for i, p in enumerate(paths)])
    for wl, tr in info:
        assert len(wl) == len(tr) > 1


@pytest.mark.parametrize('sep', [',', '\t', ' '])
def test_F_filter_delimiter_is_detected(tmp_path, sep):
    wl = np.linspace(500, 600, 20)
    path = tmp_path / 'f.txt'
    pd.DataFrame({'wl': wl, 'T': np.linspace(0, 1, 20)}).to_csv(path, sep=sep, index=False)
    info = parse_filter_list([[0, str(path), None]])
    assert info[0][0] == pytest.approx(wl)


def test_F_explicit_delimiter_still_works(tmp_path):
    wl = np.linspace(500, 600, 20)
    path = tmp_path / 'f.csv'
    pd.DataFrame({'wl': wl, 'T': np.ones(20)}).to_csv(path, sep=';', index=False)
    info = parse_filter_list([[0, str(path), None]], delimiter=';')
    assert info[0][0] == pytest.approx(wl)
