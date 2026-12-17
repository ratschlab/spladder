"""Tests for spladder viz: gene / event lookup, tracks, coverage normalization and plot layout."""
import os
import re
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest

from spladder import spladder as spladder_main
from spladder import spladder_viz
from spladder.classes.datatrack import DataTrack
from spladder.helpers_viz import find_gene_idx
from spladder.viz import coverage as vcov
from spladder.viz.genelets import multiple

DATA = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data')
ALIGN = os.path.join(DATA, 'align')


def _bam(i):
    return os.path.join(ALIGN, 'testcase_events_1_sample%i.bam' % i)


@pytest.fixture(scope='module')
def run_dir(tmp_path_factory):
    """build + test on 4 samples; gene IDs as written by StringTie (MSTRG.N) and with versions (geneN.3)"""
    d = tmp_path_factory.mktemp('viz')
    anno = os.path.join(str(d), 'anno.gtf')
    with open(os.path.join(DATA, 'testcase_events.gtf')) as fh_in, open(anno, 'w') as fh_out:
        for line in fh_in:
            line = re.sub(r'gene_id "gene([1-9])";', r'gene_id "MSTRG.\1";', line)
            line = re.sub(r'gene_id "gene(1[0-2])";', r'gene_id "gene\1.3";', line)
            fh_out.write(line)
    out = os.path.join(str(d), 'out')
    spladder_main.main(['spladder', 'build', '-o', out, '-a', anno, '-b', ','.join([_bam(i) for i in range(1, 5)])])
    spladder_main.main(['spladder', 'test', '-o', out, '-a', ','.join([_bam(1), _bam(2)]), '-b', ','.join([_bam(3), _bam(4)]),
                        '--event-types', 'exon_skip'])
    return out


def _viz(out, name, args):
    spladder_main.main(['spladder', 'viz', '-o', out, '-O', name, '-f', 'png'] + args)
    return os.path.join(out, 'plots', name + '.png')


### gene lookup

def test_find_gene_idx():
    names = np.array(['MSTRG.1', 'MSTRG.2', 'ENSG01.13', 'ENSG02.5_PAR_Y', 'ENSG02.5'])
    assert find_gene_idx('MSTRG.2', names) == 1
    assert find_gene_idx('ENSG01', names) == 2
    assert find_gene_idx('ENSG01.12', names) == 2
    assert find_gene_idx('ENSG02.5', names) == 4
    assert find_gene_idx('ENSG02.5_PAR_Y', names) == 3
    with pytest.raises(SystemExit):
        find_gene_idx('MSTRG', names)
    with pytest.raises(SystemExit):
        find_gene_idx('MSTRG.1', np.array(['MSTRG.1', 'MSTRG.1']))


def _record_segment_genes(monkeypatch):
    """record the gene each segments track call is made for"""
    called = []
    orig = spladder_viz.cov_from_segments
    def _wrapped(gene, *args, **kwargs):
        called.append((gene.name, kwargs.get('sample_idx'), kwargs.get('labels')))
        return orig(gene, *args, **kwargs)
    monkeypatch.setattr(spladder_viz, 'cov_from_segments', _wrapped)
    return called


def test_gene_ids_with_dots(run_dir, monkeypatch):
    called = _record_segment_genes(monkeypatch)
    fn = _viz(run_dir, 'dots', ['--range', 'gene', 'MSTRG.1', '--track', 'splicegraph', '--track', 'segments'])
    assert os.path.exists(fn)
    assert [c[0] for c in called] == ['MSTRG.1']


def test_gene_id_without_version(run_dir, monkeypatch):
    called = _record_segment_genes(monkeypatch)
    _viz(run_dir, 'version', ['--range', 'gene', 'gene10', '--track', 'segments'])
    assert [c[0] for c in called] == ['gene10.3']


def test_genes_loaded_once_and_in_order(run_dir, monkeypatch):
    called = _record_segment_genes(monkeypatch)
    _viz(run_dir, 'order', ['--range', 'gene', 'MSTRG.2', '--range', 'gene', 'MSTRG.2', 'MSTRG.1', '--track', 'segments'])
    assert [c[0] for c in called] == ['MSTRG.2', 'MSTRG.1']


def test_segments_track_groups(run_dir, monkeypatch):
    called = _record_segment_genes(monkeypatch)
    _viz(run_dir, 'groups', ['--range', 'gene', 'MSTRG.1', '--track', 'segments', 'A:%s,%s' % (_bam(1), _bam(2)), '%s,%s' % (_bam(3), _bam(4))])
    _, sample_idx, labels = called[0]
    assert [list(x) for x in sample_idx] == [[0, 1], [2, 3]]
    assert labels == ['A', 'group 2']


def test_segments_track_for_event_range(run_dir, monkeypatch):
    called = _record_segment_genes(monkeypatch)
    _viz(run_dir, 'ev_seg', ['--range', 'event', 'exon_skip.1', '--track', 'segments', '--track', 'event'])
    assert len(called) == 1


def test_track_gene_overrides_range_gene(run_dir, monkeypatch):
    plotted = []
    monkeypatch.setattr(spladder_viz, 'plot_graph', lambda *args, **kwargs: plotted.append(kwargs['label']))
    _viz(run_dir, 'trackgene', ['--range', 'gene', 'MSTRG.2', '--track', 'splicegraph', 'MSTRG.1'])
    assert plotted == ['MSTRG.1']


### errors and empty results

def test_event_track_without_events(run_dir, capsys):
    ### MSTRG.2 has no confirmed events
    fn = _viz(run_dir, 'noev', ['--range', 'gene', 'MSTRG.2', '--track', 'event', 'any'])
    assert os.path.exists(fn)
    assert 'no confirmed events' in capsys.readouterr().err


def test_event_type_without_gene(run_dir, capsys):
    with pytest.raises(SystemExit):
        _viz(run_dir, 'x', ['--track', 'event', 'intron_retention'])
    assert 'without an event number' in capsys.readouterr().err


def test_no_plotting_range(run_dir, capsys):
    with pytest.raises(SystemExit):
        _viz(run_dir, 'x', ['--track', 'coverage', _bam(1)])
    assert 'no plotting range' in capsys.readouterr().err


def test_merge_strategy_is_used(run_dir, capsys):
    with pytest.raises(SystemExit):
        _viz(run_dir, 'x', ['-M', 'merge_all', '--range', 'gene', 'MSTRG.1', '--track', 'splicegraph'])
    assert 'merge_all' in capsys.readouterr().err


### test results

@pytest.mark.parametrize('layout', ['parent', 'itself'])
def test_plot_test_results_from_testdir(run_dir, tmp_path, layout):
    """--testdir is the directory containing the test case directory, or the test result directory itself"""
    testdir = os.path.join(str(tmp_path), 'mytests')
    shutil.copytree(os.path.join(run_dir, 'testing'), os.path.join(testdir, 'testing_moved') if layout == 'parent' else testdir)
    spladder_main.main(['spladder', 'viz', '-o', run_dir, '-O', 'tr', '-f', 'png', '--test', 'testing_moved', 'exon_skip', '1', '--testdir', testdir])
    plots = os.listdir(os.path.join(testdir, 'plots'))
    assert len(plots) == 1 and plots[0].startswith('tr.difftest_exon_skip.')


### coverage

def test_coverage_cram_equals_bam():
    cram = os.path.join(ALIGN, 'testcase_events_1_sample1.cram')
    bam_counts = vcov._get_counts('1', 0, 800, [_bam(1)], False, intron_cnt=True)
    cram_counts = vcov._get_counts('1', 0, 800, [cram], False, intron_cnt=True, cram_ref=os.path.join(DATA, 'genome.fa'))
    assert bam_counts[0].sum() > 0
    assert np.array_equal(bam_counts[0], cram_counts[0])
    assert bam_counts[2] == cram_counts[2]


def test_coverage_unknown_format():
    with pytest.raises(SystemExit):
        vcov._get_counts('1', 0, 800, ['reads.sam'], False)


def test_coverage_sample_without_size_factor(tmp_path, capsys):
    other = os.path.join(str(tmp_path), 'other.bam')
    shutil.copy(_bam(1), other)
    shutil.copy(_bam(1) + '.bai', other + '.bai')
    counts = vcov._get_counts('1', 0, 800, [other], False, size_factors=np.array([2.0]), sf_samples=np.array(['testcase_events_1_sample1']))[0]
    assert 'no size factors for other' in capsys.readouterr().err
    assert np.array_equal(counts, vcov._get_counts('1', 0, 800, [_bam(1)], False)[0])


def test_coverage_size_factor_for_cram_sample():
    cram = os.path.join(ALIGN, 'testcase_events_1_sample1.cram')
    raw = vcov._get_counts('1', 0, 800, [cram], False, cram_ref=os.path.join(DATA, 'genome.fa'))[0]
    norm = vcov._get_counts('1', 0, 800, [cram], False, size_factors=np.array([2.0]), sf_samples=np.array(['testcase_events_1_sample1']), cram_ref=os.path.join(DATA, 'genome.fa'))[0]
    assert np.allclose(norm * 2, raw)


def test_subsample_without_replacement():
    files = ['f%i.bam' % i for i in range(20)]
    sub = vcov._subsample(files, 5)
    assert len(sub) == 5 and len(set(sub)) == 5
    assert list(vcov._subsample(files[:3], 5)) == files[:3]


def test_datatrack_sample_names():
    track = DataTrack('segments', ['A:x/s1.bam,x/s2.cram,x/s3.hdf5', 'x/s4.npz'])
    assert [list(x) for x in track.samples] == [['s1', 's2', 's3'], ['s4']]
    assert track.group_labels == ['A', '']
    assert DataTrack('splicegraph', ['g1', 'g2']).gene_info == ['g1', 'g2']


### drawing

def test_transcripts_one_row_each():
    fig, ax = plt.subplots()
    ### two transcripts with 3 and 2 exons (0-based, half open)
    transcripts = [[np.array([[50, 200], [300, 400], [600, 750]])], [np.array([[50, 200], [600, 750]])]]
    multiple(transcripts, ax=ax, labels=['t1', 't2'])
    rows = sorted(set(p.get_y() for p in ax.patches))
    assert len(rows) == 2
    assert sorted(p.get_width() for p in ax.patches) == [100, 150, 150, 150, 150]
    plt.close(fig)


def test_segments_drawn_once_per_group_and_ylim():
    from spladder.classes.gene import Gene
    import types
    gene = Gene(name='g', start=0, stop=30, chr='1', strand='+')
    gene.segmentgraph = types.SimpleNamespace(segments=np.array([[0, 20], [10, 30]]), seg_edges=np.zeros((2, 2)))
    seg_counts = np.array([[100., 120., 10., 12.], [50., 60., 5., 6.]])
    edge_idx = np.array([np.ravel_multi_index([0, 1], (2, 2))])
    edge_counts = np.array([[30., 30., 3., 3.]])
    sf = np.ones(4)
    for log, max_y in [(False, 200), (True, 3)]:
        fig, ax = plt.subplots()
        vcov.cov_from_segments(gene, seg_counts, edge_counts, edge_idx, sf, ax, log=log, sample_idx=[np.array([0, 1]), np.array([2, 3])], labels=['A', 'B'])
        ### one uncertainty band per segment and group
        assert len(ax.collections) == 2 * 2
        assert 0 < ax.get_ylim()[1] < max_y
        assert [t.get_text() for t in ax.get_legend().get_texts()] == ['A', 'B']
        plt.close(fig)


def test_label_outside_range_does_not_enlarge_figure(tmp_path):
    fig, ax = plt.subplots(figsize=(4, 2))
    multiple([[np.array([[1000000, 1000100]])]], ax=ax, x_range=[0, 100], labels=['far_away'])
    fn = os.path.join(str(tmp_path), 'x.png')
    plt.savefig(fn, dpi=50, bbox_inches='tight')
    plt.close(fig)
    from PIL import Image
    w, h = Image.open(fn).size
    assert w < 1000 and h < 1000


### figure size, colours and subsampling (#52, #133)

def _record_figsize(monkeypatch):
    sizes = []
    orig = plt.savefig
    def _wrapped(*args, **kwargs):
        sizes.append(tuple(plt.gcf().get_size_inches()))
        return orig(*args, **kwargs)
    monkeypatch.setattr(plt, 'savefig', _wrapped)
    return sizes


def _record_coverage(monkeypatch):
    called = []
    orig = spladder_viz.cov_from_bam
    def _wrapped(*args, **kwargs):
        called.append(kwargs)
        return orig(*args, **kwargs)
    monkeypatch.setattr(spladder_viz, 'cov_from_bam', _wrapped)
    return called


def _two_groups():
    return ['A:%s,%s' % (_bam(1), _bam(2)), '%s,%s' % (_bam(3), _bam(4))]


def test_figure_size_default(run_dir, monkeypatch):
    sizes = _record_figsize(monkeypatch)
    _viz(run_dir, 'size_default', ['--range', 'gene', 'MSTRG.1', '--track', 'splicegraph', '--track', 'segments'])
    assert sizes == [(15, 6)]


def test_figure_size_options(run_dir, monkeypatch):
    sizes = _record_figsize(monkeypatch)
    _viz(run_dir, 'size', ['--range', 'gene', 'MSTRG.1', '--track', 'splicegraph', '--track', 'segments',
                           '--width', '8', '--track-height', '2.5'])
    assert sizes == [(8, 5)]


@pytest.mark.parametrize('args', [['--width', '0'], ['--track-height', '-1']])
def test_figure_size_must_be_positive(run_dir, args, capsys):
    with pytest.raises(SystemExit):
        _viz(run_dir, 'x', ['--range', 'gene', 'MSTRG.1', '--track', 'splicegraph'] + args)
    assert 'must be positive' in capsys.readouterr().err


def test_coverage_default_colours_are_distinct(run_dir, monkeypatch):
    called = _record_coverage(monkeypatch)
    _viz(run_dir, 'cov_default', ['--range', 'gene', 'MSTRG.1', '--track', 'coverage'] + _two_groups())
    tab10 = plt.get_cmap('tab10')
    assert [matplotlib.colors.to_rgba(k['color_cov']) for k in called] == [tab10(0), tab10(1)]
    assert [k['subsample'] for k in called] == [5, 5]


def test_coverage_colours_and_subsample_options(run_dir, monkeypatch):
    called = _record_coverage(monkeypatch)
    _viz(run_dir, 'cov_opts', ['--range', 'gene', 'MSTRG.1', '--track', 'coverage'] + _two_groups() +
         ['--colors', 'red', '#00aa00', '--subsample', '0'])
    to_rgba = matplotlib.colors.to_rgba
    assert [to_rgba(k['color_cov']) for k in called] == [to_rgba('red'), to_rgba('#00aa00')]
    assert [to_rgba(k['color_intron_edge']) for k in called] == [to_rgba('red'), to_rgba('#00aa00')]
    assert [k['subsample'] for k in called] == [0, 0]


def test_colours_are_reused_if_fewer_than_groups(run_dir, monkeypatch):
    called = _record_coverage(monkeypatch)
    _viz(run_dir, 'cov_cycle', ['--range', 'gene', 'MSTRG.1', '--track', 'coverage'] + _two_groups() + ['--colors', 'red'])
    assert [matplotlib.colors.to_rgba(k['color_cov']) for k in called] == [matplotlib.colors.to_rgba('red')] * 2


def test_invalid_colour(run_dir, capsys):
    with pytest.raises(SystemExit):
        _viz(run_dir, 'x', ['--range', 'gene', 'MSTRG.1', '--track', 'splicegraph', '--colors', 'notacolour'])
    assert "'notacolour' is not a valid colour" in capsys.readouterr().err


def test_segments_track_uses_colour_option(run_dir, monkeypatch):
    called = []
    orig = spladder_viz.cov_from_segments
    def _wrapped(*args, **kwargs):
        called.append(kwargs.get('colors'))
        return orig(*args, **kwargs)
    monkeypatch.setattr(spladder_viz, 'cov_from_segments', _wrapped)
    _viz(run_dir, 'seg_col', ['--range', 'gene', 'MSTRG.1', '--track', 'segments'] + _two_groups() + ['--colors', 'red', 'blue'])
    assert [matplotlib.colors.to_rgba(c) for c in called[0]] == [matplotlib.colors.to_rgba('red'), matplotlib.colors.to_rgba('blue')]


def test_d3_output(run_dir):
    pytest.importorskip('mpld3')
    spladder_main.main(['spladder', 'viz', '-o', run_dir, '-O', 'd3plot', '-f', 'd3',
                        '--range', 'gene', 'MSTRG.1', '--track', 'splicegraph', '--track', 'coverage', _bam(1)])
    fn = os.path.join(run_dir, 'plots', 'd3plot.html')
    assert os.path.exists(fn) and 'mpld3' in open(fn).read()
