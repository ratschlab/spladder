import types
import warnings

import numpy as np
import pytest

from spladder import spladder_test as st
from spladder.count import get_size_factors

N_PER_GROUP = 5


def _options(**kwargs):
    opts = dict(min_count=10, max_0_frac=0.5, parallel=1, verbose=False,
                diagnose_plots=False, correction='BH')
    opts.update(kwargs)
    return types.SimpleNamespace(**opts)


def _dmatrix1():
    n = 2 * N_PER_GROUP
    tidx = np.arange(N_PER_GROUP)
    dmatrix1 = np.zeros((2 * n, 4), dtype='int')
    dmatrix1[:, 0] = 1
    dmatrix1[tidx, 1] = 1
    dmatrix1[tidx, 2] = 1
    dmatrix1[tidx + n, 2] = 1
    dmatrix1[n:, 3] = 1
    return dmatrix1


def test_size_factor_of_sample_without_counts_is_nan():
    counts = np.array([[10, 0, 30], [20, 0, 50], [5, 0, 8]], dtype='float')
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        sf = np.array(get_size_factors(counts, _options()))
    assert np.isnan(sf[1])
    assert np.all(np.isfinite(sf[[0, 2]]))


def test_samples_without_size_factor_are_named():
    samples = np.array(['s1', 's2', 's3', 's4'])
    sf = np.array([1.0, np.nan, 0.8, 1.2])
    assert st._samples_without_size_factor(sf, samples) == ['s2']
    assert st._samples_without_size_factor(np.ones(4), samples) == []


@pytest.mark.parametrize('n_conv', [1, 2, 3])
def test_fit_dispersion_with_too_few_events(n_conv):
    ### only a handful of events has a raw dispersion estimate: the trend
    ### cannot be fitted, so all events get a constant fitted dispersion
    counts = np.vstack([np.full(4 * N_PER_GROUP, 10.0 * (i + 1)) for i in range(4)])
    disp_raw = np.full((4, 1), np.nan)
    disp_raw[:n_conv, 0] = [0.1, 0.2, 0.4][:n_conv]
    disp_conv = ~np.isnan(disp_raw)

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        disp_fitted, _, idx = st.fit_dispersion(counts, disp_raw, disp_conv, np.ones(counts.shape[1]), _options(), _dmatrix1(), 'mutex_exons')

    assert np.allclose(disp_fitted[:n_conv], np.median(disp_raw[:n_conv]))
    assert np.all(np.isnan(disp_fitted[n_conv:]))
    assert idx.shape[0] > 0
    assert any('constant' in str(x.message) for x in w)

    ### the prior variance needs a non-empty set of events
    var_prior = st.calculate_varPrior(disp_raw, disp_fitted, idx, 1.0)
    assert np.isfinite(var_prior)


def test_estimate_dispersion_without_any_estimate_skips_event_type():
    counts = np.zeros((4, 4 * N_PER_GROUP))
    with pytest.raises(st.TestingSkipped):
        st.estimate_dispersion(counts, _dmatrix1(), np.ones(counts.shape[1]), _options(), 'mutex_exons', np.ones(4, dtype='bool'))
