"""Cached and intermediate files must not be reused silently when they are out of date."""
import glob
import os
import pickle
import shutil

import h5py
import numpy as np

from spladder import settings
from spladder import spladder as spladder_main
from spladder.spladder import parse_options
from spladder.spladder_prep import prep_annotation, prep_sparse_bam_filtered

DATA = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data')
ALIGN = os.path.join(DATA, 'align')


def _bam(i):
    return os.path.join(ALIGN, 'testcase_events_1_sample%i.bam' % i)


def _gtf_gene(gene_id, start, strand):
    attr = 'gene_id "%s"; transcript_id "%s.1";' % (gene_id, gene_id)
    return ['1\tx\tgene\t%i\t%i\t.\t%s\t.\tgene_id "%s";' % (start + 1, start + 300, strand, gene_id),
            '1\tx\texon\t%i\t%i\t.\t%s\t.\t%s' % (start + 1, start + 100, strand, attr),
            '1\tx\texon\t%i\t%i\t.\t%s\t.\t%s' % (start + 201, start + 300, strand, attr)]


def _write_gtf(fname, genes):
    with open(fname, 'w') as fh:
        for g in genes:
            fh.write('\n'.join(_gtf_gene(*g)) + '\n')


def _options(outdir, anno, bams=None, extra=()):
    bams = bams or [_bam(1)]
    _, options = parse_options(['spladder', 'build', '-o', outdir, '-a', anno, '-b', ','.join(bams)] + list(extra))
    return settings.parse_args(options)


def _prep_gene_names(outdir, anno, extra=()):
    options = prep_annotation(_options(outdir, anno, extra=extra))
    with open(options.annotation, 'rb') as fh:
        return sorted(g.name for g in pickle.load(fh))


def _set_mtime(fname, delta):
    st = os.stat(fname)
    os.utime(fname, (st.st_atime + delta, st.st_mtime + delta))


### annotation pickle

def test_annotation_pickle_renewed_when_annotation_changes(tmp_path):
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+'), ('g2', 1000, '+')])
    assert _prep_gene_names(str(tmp_path), anno) == ['g1', 'g2']
    _write_gtf(anno, [('g1', 0, '+')])
    _set_mtime(anno, 10)
    assert _prep_gene_names(str(tmp_path), anno) == ['g1']


def test_annotation_pickle_renewed_when_annotation_changes_with_older_mtime(tmp_path):
    ### e.g., the annotation was copied with its original time stamp after the pickle was created
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+'), ('g2', 1000, '+')])
    _prep_gene_names(str(tmp_path), anno)
    _write_gtf(anno, [('g1', 0, '+'), ('g3', 1000, '+')])
    _set_mtime(anno, -100)
    assert _prep_gene_names(str(tmp_path), anno) == ['g1', 'g3']


def test_annotation_pickle_reused_when_annotation_only_touched(tmp_path):
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+')])
    _prep_gene_names(str(tmp_path), anno)
    mtime = os.stat(anno + '.pickle').st_mtime_ns
    _set_mtime(anno, 100)
    _prep_gene_names(str(tmp_path), anno)
    assert os.stat(anno + '.pickle').st_mtime_ns == mtime


def test_annotation_pickle_of_earlier_version_is_reused(tmp_path, capsys):
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+')])
    _prep_gene_names(str(tmp_path), anno)
    os.remove(anno + '.pickle.settings')
    mtime = os.stat(anno + '.pickle').st_mtime_ns
    _prep_gene_names(str(tmp_path), anno, ['--filter-overlap-genes'])
    assert os.stat(anno + '.pickle').st_mtime_ns == mtime
    assert 'does not record its annotation filter settings' in capsys.readouterr().err


def test_annotation_pickle_renewed_when_filter_settings_change(tmp_path):
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+'), ('g2', 100, '-'), ('g3', 1000, '+')])
    assert _prep_gene_names(str(tmp_path), anno) == ['g1', 'g2', 'g3']
    assert _prep_gene_names(str(tmp_path), anno, ['--filter-overlap-genes', '--introns-unstranded']) == ['g3']
    assert _prep_gene_names(str(tmp_path), anno) == ['g1', 'g2', 'g3']


def test_annotation_pickle_reused_when_up_to_date(tmp_path):
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+')])
    _prep_gene_names(str(tmp_path), anno)
    _set_mtime(anno + '.pickle', 10)
    mtime = os.stat(anno + '.pickle').st_mtime_ns
    _prep_gene_names(str(tmp_path), anno)
    assert os.stat(anno + '.pickle').st_mtime_ns == mtime


### filtered sparse BAM

def test_filtered_sparse_bam_renewed_when_read_filter_changes(tmp_path):
    bam = str(tmp_path / 's1.bam')
    shutil.copy(_bam(1), bam)
    shutil.copy(_bam(1) + '.bai', bam + '.bai')
    anno = str(tmp_path / 'anno.gtf')
    _write_gtf(anno, [('g1', 0, '+')])
    filt = str(tmp_path / 's1.conf_3.filt.hdf5')

    def _prep(readlen):
        options = settings.set_confidence_level(_options(str(tmp_path), anno, [bam], ['--sparse-bam', '-n', str(readlen)]))
        prep_sparse_bam_filtered(options)

    _prep(50)
    _set_mtime(filt, -100)
    mtime = os.stat(filt).st_mtime_ns
    _prep(50)
    assert os.stat(filt).st_mtime_ns == mtime
    _prep(150)
    assert os.stat(filt).st_mtime_ns != mtime


### build outputs

def _build(out, extra=()):
    anno = os.path.join(out, 'testcase_events.gtf')
    if not os.path.exists(anno):
        shutil.copy(os.path.join(DATA, 'testcase_events.gtf'), anno)
    spladder_main.main(['spladder', 'build', '-o', out, '-a', anno,
                        '-b', ','.join([_bam(i) for i in range(1, 5)]), '--event-types', 'exon_skip'] + list(extra))


def _event_counts(out):
    with h5py.File(os.path.join(out, 'merge_graphs_exon_skip_C3.counts.hdf5'), 'r') as IN:
        return IN['event_counts'][:]


def test_count_index_of_earlier_version_renewed(tmp_path):
    out = str(tmp_path)
    _build(out)
    counts = _event_counts(out)

    ### index files as written by earlier versions (plain arrays), here of another count file
    fn_count = os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.count.hdf5')
    for key, suffix in [('gene_ids_segs', 'ids_segs'), ('gene_ids_edges', 'ids_edges'), ('edge_idx', 'edge_idx')]:
        with h5py.File(fn_count, 'r') as IN:
            data = IN[key][:]
        fn = fn_count + '.quick_' + suffix
        with open(fn, 'wb') as fh:
            pickle.dump(data[::-1], fh, -1)
        _set_mtime(fn, 100)
    for fn in glob.glob(os.path.join(out, 'merge_graphs_exon_skip_C3.*')):
        if not fn.endswith('_C3.pickle'):
            os.remove(fn)

    _build(out)
    assert np.array_equal(_event_counts(out), counts)


def test_count_index_of_other_count_file_not_used(tmp_path):
    ### index files that belong to another count file, but are newer (e.g., copied)
    out = str(tmp_path)
    _build(out)
    counts = _event_counts(out)

    fn_count = os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.count.hdf5')
    for key, suffix in [('gene_ids_segs', 'ids_segs'), ('gene_ids_edges', 'ids_edges'), ('edge_idx', 'edge_idx')]:
        with h5py.File(fn_count, 'r') as IN:
            data = IN[key][:]
        fn = fn_count + '.quick_' + suffix
        with open(fn, 'wb') as fh:
            pickle.dump({'count_id': 'another_count_file', 'data': data[::-1]}, fh, -1)
        _set_mtime(fn, 100)
    for fn in glob.glob(os.path.join(out, 'merge_graphs_exon_skip_C3.*')):
        if not fn.endswith('_C3.pickle'):
            os.remove(fn)

    _build(out)
    assert np.array_equal(_event_counts(out), counts)


def test_warning_when_reusing_outdated_output(tmp_path, capsys):
    out = str(tmp_path)
    _build(out)
    _set_mtime(os.path.join(out, 'spladder', 'genes_graph_conf3.testcase_events_1_sample1.pickle'), 100)
    capsys.readouterr()
    _build(out)
    err = capsys.readouterr().err
    assert 'genes_graph_conf3.merge_graphs.pickle is older than' in err


def test_count_index_falls_back_to_mtime_for_count_file_without_id(tmp_path):
    from spladder.alt_splice.verify import _load_count_index
    fn_count = str(tmp_path / 'x.count.hdf5')
    with h5py.File(fn_count, 'w') as OUT:
        OUT.create_dataset(name='edge_idx', data=np.arange(5))
    fn_quick = fn_count + '.quick_edge_idx'
    with open(fn_quick, 'wb') as fh:
        pickle.dump(np.arange(5)[::-1], fh, -1)
    ### newer than the count file: reused
    _set_mtime(fn_quick, 100)
    assert list(_load_count_index(fn_count, 'edge_idx', 'quick_edge_idx')) == [4, 3, 2, 1, 0]
    ### older: renewed
    with open(fn_quick, 'wb') as fh:
        pickle.dump(np.arange(5)[::-1], fh, -1)
    _set_mtime(fn_quick, -100)
    assert list(_load_count_index(fn_count, 'edge_idx', 'quick_edge_idx')) == [0, 1, 2, 3, 4]
