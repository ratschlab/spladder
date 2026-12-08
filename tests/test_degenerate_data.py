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
