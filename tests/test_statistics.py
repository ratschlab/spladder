import types
import warnings

import numpy as np
import numpy.random as npr

from spladder import spladder_test as st
from spladder.alt_splice import verify
from spladder.classes.event import Event
from spladder.classes.gene import Gene
from spladder.classes.segmentgraph import Segmentgraph

N_PER_GROUP = 5


def _options(**kwargs):
    opts = dict(min_count=10, max_0_frac=0.5, parallel=1, verbose=False,
                diagnose_plots=False, correction='BH')
    opts.update(kwargs)
    return types.SimpleNamespace(**opts)


def _design():
    """Design matrices as built in spladder_test.spladder_test"""
    n = 2 * N_PER_GROUP
    tidx = np.arange(N_PER_GROUP)
    dmatrix1 = np.zeros((2 * n, 4), dtype='int')
    dmatrix1[:, 0] = 1
    dmatrix1[tidx, 1] = 1
    dmatrix1[tidx, 2] = 1
    dmatrix1[tidx + n, 2] = 1
    dmatrix1[n:, 3] = 1
    return dmatrix1[:, [0, 2, 3]], dmatrix1


def _counts(n_events, seed=1):
    """NB counts: per row event isoform counts (2 groups) followed by gene expression"""
    rs = npr.RandomState(seed)
    n = 2 * N_PER_GROUP
    rows = []
    for _ in range(n_events):
        mu_ev = rs.uniform(20, 200)
        mu_ge = mu_ev * rs.uniform(2, 5)
        ev = rs.negative_binomial(10, 10 / (10 + mu_ev), size=n)
        ge = rs.negative_binomial(10, 10 / (10 + mu_ge), size=n)
        rows.append(np.r_[ev, ge])
    return np.array(rows, dtype='float')


def test_fit_dispersion_keeps_filtered_events_unestimated():
    counts = _counts(40)
    disp_raw = npr.RandomState(2).uniform(0.05, 0.2, size=(40, 1))
    disp_raw[:5] = np.nan
    disp_conv = ~np.isnan(disp_raw)
    disp_raw_before = disp_raw.copy()

    _, dmatrix1 = _design()
    disp_fitted, _, _ = st.fit_dispersion(counts, disp_raw, disp_conv, np.ones(counts.shape[1]), _options(), dmatrix1, 'exon_skip')

    ### the caller's raw estimates are left alone
    assert np.array_equal(disp_raw, disp_raw_before, equal_nan=True)
    ### events without a raw estimate (filtered) get no fitted dispersion
    assert np.all(np.isnan(disp_fitted[:5]))
    assert not np.any(np.isnan(disp_fitted[5:]))


def test_fit_dispersion_trend_stays_positive():
    ### raw dispersion increasing with the mean drives the identity-link trend below 0 for small means
    mean_count = np.r_[np.linspace(1, 5, 10), np.linspace(500, 1000, 30)]
    counts = np.repeat(mean_count[:, np.newaxis], 4 * N_PER_GROUP, axis=1)
    disp_raw = (0.001 * mean_count)[:, np.newaxis]
    disp_conv = np.ones_like(disp_raw, dtype='bool')

    _, dmatrix1 = _design()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        disp_fitted, _, _ = st.fit_dispersion(counts, disp_raw, disp_conv, np.ones(counts.shape[1]), _options(), dmatrix1, 'exon_skip')

    assert np.all(disp_fitted > 0)
    assert any('dispersion' in str(x.message) for x in w)


def test_strong_differential_event_has_nonzero_pvalue():
    dmatrix0, dmatrix1 = _design()
    n = 2 * N_PER_GROUP
    ### event isoform switched on in group A only, same gene expression everywhere
    ### (deviance difference ~150, where 1 - chi2.cdf underflows to 0)
    response = np.r_[[190, 200, 210, 195, 205], [45, 50, 55, 48, 52], [5000] * n].astype('float')[np.newaxis, :]
    pval, _ = st.test_count_chunk(response, np.array([[0.01]]), np.ones(2 * n), dmatrix0, dmatrix1,
                                  _options(), np.array([True]), np.arange(1))

    assert 0 < pval[0, 0] < 1e-20


def test_untested_events_get_no_pvalue():
    n_events = 30
    cov = _counts(2 * n_events)
    dmatrix0, dmatrix1 = _design()
    test_idx = np.ones(2 * n_events, dtype='bool')
    ### event 0: both isoforms excluded from testing (e.g. low coverage or dPSI filter)
    test_idx[[0, n_events]] = False

    pvals, _, _, _ = st.run_testing(cov, dmatrix0, dmatrix1, np.ones(cov.shape[1]), _options(), 'exon_skip', test_idx)

    assert np.isnan(pvals[0])
    assert not np.any(np.isnan(pvals[1:]))

    ### not-tested events do not count as tests in the multiple-testing correction
    pvals_adj = st.adj_pval(pvals, _options())
    assert np.isnan(pvals_adj[0])
    assert np.allclose(pvals_adj[1:], st.adj_pval(pvals[1:], _options()))


def test_adj_pval_without_any_tested_event():
    """if no event of a type was tested, the correction must not fail (and keep all nan)"""
    for correction in ['BH', 'Bonferroni', 'Holm', 'Hochberg', 'Hommel', 'BY', 'TSBH']:
        out = st.adj_pval(np.array([np.nan, np.nan]), types.SimpleNamespace(correction=correction))
        assert np.all(np.isnan(out))
    out = st.adj_pval(np.array([np.nan, 0.01, 0.04]), types.SimpleNamespace(correction='BH'))
    assert np.isnan(out[0]) and np.allclose(out[1:], [0.02, 0.04])


def _mult_exon_skip_gene():
    ### exon_pre, two inner exons, exon_aft
    gene = Gene(name='g', start=0, stop=700, chr='chr1', strand='+')
    gene.splicegraph.vertices = np.array([[0, 200, 400, 600], [100, 300, 500, 700]])
    edges = np.zeros((4, 4), dtype='int')
    for a, b in [(0, 1), (1, 2), (2, 3), (0, 3)]:
        edges[a, b] = edges[b, a] = 1
    gene.splicegraph.edges = edges
    gene.segmentgraph = Segmentgraph(gene)

    event = Event('mult_exon_skip', chr='chr1', strand='+')
    event.exons1 = np.array([[0, 100], [600, 700]])
    event.exons2 = gene.splicegraph.vertices.T.copy()
    return gene, event


def test_mult_exon_skip_inner_count_averages_over_inner_introns():
    gene, event = _mult_exon_skip_gene()
    seg_shape = gene.segmentgraph.seg_edges.shape
    ### 10 reads on every intron, incl. the single intron between the two inner exons
    counts_edges = np.array([[np.ravel_multi_index(x, seg_shape), 10] for x in [(0, 1), (1, 2), (2, 3), (0, 3)]])
    counts_segments = np.array([10, 10, 10, 10], dtype='float')

    options = types.SimpleNamespace(use_anno_support=False,
                                    mult_exon_skip=dict(min_non_skip_count=10, min_skip_count=3, min_skip_rel_cov=0.05))
    verified, info = verify.verify_mult_exon_skip(event, gene, counts_segments, counts_edges, options)

    assert info[7] == 10 and info[8] == 2
    ### average over the one inner intron is 10 and meets the threshold
    assert verified[3] == 1


def _on_off_response(n_a, n_b):
    """isoform expressed in group A only, same gene expression everywhere"""
    rs = npr.RandomState(3)
    ev = np.r_[rs.poisson(100, size=n_a), np.zeros(n_b)]
    ge = np.full(n_a + n_b, 5000)
    return np.r_[ev, ge].astype('float')[np.newaxis, :]


def _design_unbalanced(n_a, n_b):
    n = n_a + n_b
    dmatrix1 = np.zeros((2 * n, 4), dtype='int')
    dmatrix1[:, 0] = 1
    dmatrix1[:n_a, 1] = 1
    dmatrix1[:n_a, 2] = 1
    dmatrix1[n:n + n_a, 2] = 1
    dmatrix1[n:, 3] = 1
    return dmatrix1[:, [0, 2, 3]], dmatrix1


def test_on_off_event_passes_coverage_filter():
    ### no reads at all in the larger group B, covered in group A
    response = _on_off_response(5, 20)
    junction = response[:, :25]
    assert st.coverage_filter(junction, np.ones(25), 5, _options())[0]


def test_on_off_event_with_unequal_groups_is_tested():
    dmatrix0, dmatrix1 = _design_unbalanced(5, 20)
    response = _on_off_response(5, 20)
    pval, _ = st.test_count_chunk(response, np.array([[0.1]]), np.ones(response.shape[1]), dmatrix0, dmatrix1,
                                  _options(), np.array([True]), np.arange(1))

    assert not np.isnan(pval[0, 0])
    assert pval[0, 0] < 1e-10


def test_coverage_filter_min_count_uses_junction_counts_only():
    ### 2-3 reads per sample in group A pass the zero filter, but 12 reads in total
    ### over 10 samples stay below min_count=20; gene expression does not count
    junction = np.array([[2, 3, 2, 3, 2, 0, 0, 0, 0, 0]], dtype='float')
    assert not st.coverage_filter(junction, np.ones(10), N_PER_GROUP, _options(min_count=20))[0]
    assert st.coverage_filter(junction, np.ones(10), N_PER_GROUP, _options(min_count=10))[0]


def test_coverage_filter_min_count_uses_size_factor_normalized_counts():
    junction = np.array([[2, 3, 2, 3, 2, 0, 0, 0, 0, 0]], dtype='float')
    sf = np.full(10, 0.5)
    assert st.coverage_filter(junction, sf, N_PER_GROUP, _options(min_count=20))[0]


def test_coverage_filter_zero_fraction_per_group():
    ### counts <= 1 count as zero; 3 of 5 samples in both groups is above max_0_frac=0.5
    junction = np.array([[0, 1, 1, 50, 50, 1, 0, 0, 50, 50],
                         [0, 1, 50, 50, 50, 1, 0, 0, 50, 50]], dtype='float')
    keep = st.coverage_filter(junction, np.ones(10), N_PER_GROUP, _options(min_count=0))
    assert list(keep) == [False, True]


def test_dispersion_only_estimated_for_selected_isoforms():
    cov = _counts(30)
    _, dmatrix1 = _design()
    est_idx = np.ones(30, dtype='bool')
    est_idx[:4] = False
    disp_raw, _ = st.estimate_dispersion(cov, dmatrix1, np.ones(cov.shape[1]), _options(), 'exon_skip', est_idx)

    assert np.all(np.isnan(disp_raw[:4]))
    assert not np.any(np.isnan(disp_raw[4:]))
