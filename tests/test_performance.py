"""Speed and memory changes must not change results."""
import glob
import os
import types

import numpy as np
import pytest

from spladder import reads
from spladder.utils import replace_sub_matrix, unique_rows

ALIGN = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data', 'align')


def test_replace_sub_matrix():
    mat = np.arange(25).reshape(5, 5)
    idx = np.array([0, 2, 3])
    put = -np.arange(9).reshape(3, 3)
    expected = mat.copy()
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            expected[i, j] = put[a, b]
    assert np.array_equal(replace_sub_matrix(mat, idx, put), expected)


def test_unique_rows_keeps_first_row_of_each_run_in_sorted_order():
    rows = np.array([[3, 4], [1, 2], [3, 4], [1, 2], [0, 9], [1, 2]])
    uniq, idx = unique_rows(rows, index=True)
    assert uniq.tolist() == [[0, 9], [1, 2], [3, 4]]
    assert np.array_equal(rows[idx], uniq)
    assert unique_rows(rows).tolist() == [[0, 9], [1, 2], [3, 4]]


@pytest.mark.parametrize('unstranded', [True, False])
def test_summarize_chr_window_size_does_not_change_result(monkeypatch, unstranded):
    """coverage and introns are collected per window; reads crossing window borders must be counted once"""
    opts = types.SimpleNamespace(ref_genome=None, verbose=False, primary_only=False, var_aware=False,
                                 ignore_mismatches=False, mm_tag='NM', tmpdir=None)
    for bam in sorted(glob.glob(os.path.join(ALIGN, '*.bam')))[:3]:
        results = []
        for window in [10000000, 97]:
            monkeypatch.setattr(reads, 'SUMMARY_WINDOW', window)
            results.append(reads.summarize_chr(bam, '1', opts, unstranded=unstranded))
        (_, m1, *introns1), (_, m2, *introns2) = results
        assert m1.shape == m2.shape and m1.nnz > 0
        assert np.array_equal(m1.row, m2.row) and np.array_equal(m1.col, m2.col) and np.array_equal(m1.data, m2.data)
        assert m1.data.dtype == m2.data.dtype == np.uint32
        assert introns1[0].shape[0] + introns1[1].shape[0] > 0
        for a, b in zip(introns1, introns2):
            assert np.array_equal(a, b)
