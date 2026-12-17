import types

import numpy as np
import pytest
from matplotlib.axes import Axes

from spladder.viz import diagnose


def _design_matrix(n_a, n_b):
    """design matrix as built in spladder_test.py: rows are the event columns
    of groups A and B, then the gene expression columns of groups A and B"""
    n = n_a + n_b
    m = np.zeros((2 * n, 4), dtype='int')
    m[:, 0] = 1
    m[:n_a, 1] = 1
    m[:n_a, 2] = 1
    m[n:n + n_a, 2] = 1
    m[n:, 3] = 1
    return m


def _counts(n_a, n_b, n_rows=4):
    """every column carries the number of its group: event A 1, event B 2,
    gene A 3, gene B 4"""
    row = np.r_[np.full(n_a, 1.), np.full(n_b, 2.), np.full(n_a, 3.), np.full(n_b, 4.)]
    return np.tile(row, (n_rows, 1))


@pytest.fixture
def options(tmp_path):
    return types.SimpleNamespace(plot_format='png', verbose=False)


def test_count_histogram_panels_show_the_columns_of_their_group(options, tmp_path, monkeypatch):
    n_a, n_b = 2, 3
    calls = []
    orig_hist = Axes.hist
    monkeypatch.setattr(Axes, 'hist', lambda self, x, *a, **k: (calls.append(np.asarray(x)), orig_hist(self, x, *a, **k))[1])

    diagnose.count_histogram(_counts(n_a, n_b), _design_matrix(n_a, n_b), 'counts',
                             str(tmp_path / 'counts.png'), options)

    # first figure: event A, event B, gene A, gene B
    assert len(calls) == 8
    for data, value in zip(calls[:4], [1, 2, 3, 4]):
        assert np.all(data == value)
        assert data.size == 4 * (n_a if value in (1, 3) else n_b)


def test_mean_variance_plot_panels_show_the_columns_of_their_group(options, tmp_path, monkeypatch):
    n_a, n_b = 2, 3
    calls = []
    orig_plot = Axes.plot
    monkeypatch.setattr(Axes, 'plot', lambda self, x, *a, **k: (calls.append(np.asarray(x)), orig_plot(self, x, *a, **k))[1])

    counts = _counts(n_a, n_b)
    disp = np.full(counts.shape[0], 0.1)
    diagnose.mean_variance_plot(counts, disp, _design_matrix(n_a, n_b), 'dispersion',
                                str(tmp_path / 'disp.png'), options)

    assert len(calls) == 4
    for x, value in zip(calls, [1, 2, 3, 4]):
        assert np.allclose(x, np.log10(value + 0.5))
