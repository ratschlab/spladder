"""Regression tests for broken code paths and CLI options (prep without annotation,
graphs without edges, large genes, removed/invalid options, ...)."""
import os
import pickle
import shutil
import types

import h5py
import numpy as np
import pysam
import pytest

from spladder import spladder as spladder_main
from spladder.alt_splice.events import post_process_event_struct
from spladder.alt_splice.verify import verify_wrapper
from spladder.classes.event import Event
from spladder.classes.gene import Gene
from spladder.count import compute_gene_expression
from spladder.hdf5 import appendToHDF5
from spladder.reads import add_reads_from_bam, get_reads

DATA = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data')
ALIGN = os.path.join(DATA, 'align')


def _copy_alignments(tmp_path, samples=(1,), ext='bam'):
    out = []
    for i in samples:
        base = 'testcase_events_1_sample%i.%s' % (i, ext)
        for suffix in ['', '.bai' if ext == 'bam' else '.crai']:
            shutil.copy(os.path.join(ALIGN, base + suffix), tmp_path)
        out.append(os.path.join(str(tmp_path), base))
    return out


def test_re_infer_sg_gives_clear_error(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        spladder_main.main(['spladder', 'build', '-o', str(tmp_path), '-a', 'x.gtf', '-b', 'x.bam', '--re-infer-sg'])
    assert e.value.code == 1
    assert '--re-infer-sg is no longer supported' in capsys.readouterr().err


def test_invalid_correction_is_rejected():
    with pytest.raises(SystemExit) as e:
        spladder_main.parse_options(['spladder', 'test', '-o', 'x', '-a', 'a.bam', '-b', 'b.bam', '-C', 'bh'])
    assert e.value.code == 2
    _, options = spladder_main.parse_options(['spladder', 'test', '-o', 'x', '-a', 'a.bam', '-b', 'b.bam', '-C', 'Hommel'])
    assert options.correction == 'Hommel'


@pytest.mark.parametrize('ext,parallel', [('bam', 1), ('cram', 1), ('bam', 2)])
def test_prep_sparse_without_annotation(tmp_path, monkeypatch, ext, parallel):
    monkeypatch.chdir(tmp_path)
    [fn] = _copy_alignments(tmp_path, ext=ext)
    spladder_main.main(['spladder', 'prep', '-b', fn, '--sparse-bam', '--reference', os.path.join(DATA, 'genome.fa'),
                        '--parallel', str(parallel)])
    stem = fn.rsplit('.', 1)[0]
    for out in [stem + '.hdf5', stem + '.conf_3.filt.hdf5']:
        with h5py.File(out, 'r') as IN:
            assert IN['1_reads_dat'].shape[0] > 0
            assert IN['1_introns_p'].shape[0] > 0


def test_prep_needs_some_input(tmp_path, capsys):
    with pytest.raises(SystemExit):
        spladder_main.main(['spladder', 'prep', '-v'])
    assert 'Nothing to prepare' in capsys.readouterr().err


def test_get_reads_uncollapsed_reads_past_window():
    fn = os.path.join(ALIGN, 'testcase_events_1_sample1.bam')
    read = next(pysam.AlignmentFile(fn).fetch())
    start, stop = read.reference_start + 5, read.reference_start + 20
    collapsed = get_reads(fn, '1', start, stop, collapse=True)[0]
    uncollapsed = get_reads(fn, '1', start, stop, collapse=False)[0]
    assert uncollapsed.shape[1] == stop - start
    assert np.array_equal(np.asarray(uncollapsed.sum(axis=0)), collapsed)


def test_get_reads_unknown_format():
    with pytest.raises(SystemExit):
        get_reads('reads.sam', '1', 0, 100)


def test_add_reads_from_bam_unknown_type():
    block = Gene(name='g', start=0, stop=100, chr='1', strand='+')
    with pytest.raises(ValueError):
        add_reads_from_bam(np.array([block]), [os.path.join(ALIGN, 'testcase_events_1_sample1.bam')], ['polya_signal_track'])


def test_build_graph_without_edges(tmp_path):
    """only a single exon gene and no insertions -> graph without any edges"""
    anno = os.path.join(str(tmp_path), 'anno.gtf')
    with open(anno, 'w') as fh:
        fh.write('1\tsim\tgene\t51\t750\t.\t+\t.\tgene_id "g1"; gene_name "g1";\n')
        fh.write('1\tsim\ttranscript\t51\t750\t.\t+\t.\tgene_id "g1"; transcript_id "g1.t1";\n')
        fh.write('1\tsim\texon\t51\t750\t.\t+\t.\tgene_id "g1"; transcript_id "g1.t1";\n')
    bams = _copy_alignments(tmp_path, samples=(1, 2))
    out = os.path.join(str(tmp_path), 'out')
    common = ['-o', out, '-a', anno, '--no-insert-ir', '--no-insert-es', '--no-insert-ni']

    ### quantify each sample on its own, then collect
    for b in bams:
        spladder_main.main(['spladder', 'build', '-b', b, '--no-extract-ase', '--quantify-graph', '--qmode', 'single'] + common)
    spladder_main.main(['spladder', 'build', '-b', ','.join(bams), '--no-extract-ase', '--quantify-graph', '--qmode', 'collect'] + common)
    with h5py.File(os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.count.hdf5'), 'r') as IN:
        assert IN['edges'].shape == (0, 2)
        assert IN['segments'].shape == (1, 2)

    ### and everything in one go, including event extraction
    out = os.path.join(str(tmp_path), 'out_all')
    common[1] = out
    spladder_main.main(['spladder', 'build', '-b', ','.join(bams)] + common)
    with h5py.File(os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.count.hdf5'), 'r') as IN:
        assert IN['edges'].shape == (0, 2)
        assert IN['edge_idx'].shape == (0,)
    assert os.path.exists(os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.gene_exp.hdf5'))


def _gene_with_segments(name, nsegs):
    g = Gene(name=name, start=0, stop=nsegs, chr='1', strand='+')
    g.segmentgraph = types.SimpleNamespace(seg_edges=np.zeros((nsegs, nsegs), dtype='bool'))
    return g


def test_gene_expression_gene_larger_than_buffer(tmp_path):
    """compute_gene_expression buffers ~10000 segment rows; a gene with more segments must still work"""
    nsegs = [3, 25000, 2]
    genes = np.array([_gene_with_segments('g%i' % i, n) for i, n in enumerate(nsegs)], dtype='object')
    fn_genes = os.path.join(str(tmp_path), 'genes.pickle')
    with open(fn_genes, 'wb') as fh:
        pickle.dump((genes, None), fh)

    total = sum(nsegs)
    rng = np.random.default_rng(0)
    segments = rng.integers(0, 10, size=(total, 2)).astype('float')
    seg_len = np.ones(total)
    gene_ids = np.repeat(np.arange(len(nsegs)), nsegs)[:, np.newaxis]
    fn_count = os.path.join(str(tmp_path), 'count.hdf5')
    with h5py.File(fn_count, 'w') as OUT:
        OUT.create_dataset('segments', data=segments)
        OUT.create_dataset('seg_len', data=seg_len)
        OUT.create_dataset('gene_ids_segs', data=gene_ids)
        OUT.create_dataset('gene_names', data=np.array([g.name for g in genes], dtype='S'))
        OUT.create_dataset('samples', data=np.array(['s1', 's2'], dtype='S'))

    options = types.SimpleNamespace(verbose=False, readlen=1)
    fn_out = os.path.join(str(tmp_path), 'gene_exp.hdf5')
    compute_gene_expression(options, fn_genes, fn_count, fn_out=fn_out)
    with h5py.File(fn_out, 'r') as IN:
        counts = IN['raw_count'][:]
    expected = np.array([segments[gene_ids[:, 0] == i].sum(axis=0) for i in range(len(nsegs))])
    assert np.allclose(counts, expected)


def test_append_hdf5_lower_dimensional_data(tmp_path):
    with h5py.File(os.path.join(str(tmp_path), 'a.hdf5'), 'w') as fh:
        fh.create_dataset('x', data=np.zeros((3, 2)), maxshape=(3, None))
        appendToHDF5(fh, np.array([1., 2., 3.]), 'x', faxis=1, daxis=0)
        assert fh['x'].shape == (3, 3)
        assert np.array_equal(fh['x'][:, 2], [1, 2, 3])


def test_post_process_all_events_filtered():
    ev = Event('exon_skip', chr='1', strand='+')
    ev.exons1 = np.array([[0, 10], [20, 30], [40, 50]])
    ev.exons2 = np.array([[0, 10], [40, 50]])
    out = post_process_event_struct(np.array([ev], dtype='object'), None)
    assert out.shape[0] == 0


def test_verify_event_in_gene_without_edges(tmp_path):
    """an event in a gene without edges gets empty counts for each sample"""
    fn_count = os.path.join(str(tmp_path), 'count.hdf5')
    h5py.File(fn_count, 'w').close()
    gene = _gene_with_segments('g0', 3)
    gene.segmentgraph.segments = np.array([[0, 10, 20], [10, 20, 30]])
    ev = Event('exon_skip', chr='1', strand='+')
    ev.gene_idx = 0
    counts, verified, _ = verify_wrapper(np.array([ev, ev], dtype='object'), np.array([gene], dtype='object'), 0,
                                         np.zeros((0,), dtype='int'), np.zeros((3,), dtype='int'), np.zeros((0,), dtype='int'),
                                         [0, 1, 2], 'exon_skip', fn_count, None, 0)
    assert counts.shape == (3, 7, 2)
    assert verified.shape == (3, 4, 2)
