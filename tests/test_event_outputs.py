import gzip
import types

import h5py
import numpy as np

from spladder.alt_splice import collect, write
from spladder.classes.event import Event
from spladder.classes.gene import Gene
from spladder.helpers import compute_psi

SAMPLES = ['s1', 's2']
N_FIELDS = {'exon_skip': 7, 'intron_retention': 6, 'alt_3prime': 6, 'alt_5prime': 6,
            'mult_exon_skip': 10, 'mutex_exons': 9}


def _event(event_type, exons1, exons2, strand='+'):
    ev = Event(event_type, chr='chr1', strand=strand)
    ev.exons1 = np.array(exons1)
    ev.exons2 = np.array(exons2)
    ev.gene_name = np.array(['g1'])
    ev.id = 1
    ev.annotated = 0
    return ev


def _write_counts(fname, counts, psi=None):
    """counts: samples x fields x events"""
    counts = np.asarray(counts, dtype='float')
    if psi is None:
        psi = np.full((counts.shape[0], counts.shape[2]), 0.5)
    with h5py.File(fname, 'w') as OUT:
        OUT.create_dataset('samples', data=np.array([x.encode() for x in SAMPLES]))
        OUT.create_dataset('event_counts', data=counts, chunks=True)
        OUT.create_dataset('psi', data=psi, chunks=True)


def _gz_lines(fname):
    with gzip.open(fname, 'rt') as fh:
        return [x.rstrip('\n').split('\t') for x in fh]


### mutex exons

def _mutex_gene():
    ### upstream alternative exon (1000-1300) is longer than the downstream one (1500-1600)
    gene = Gene(name='g1', start=0, stop=3000, chr='chr1', strand='+')
    gene.splicegraph.vertices = np.array([[0, 1000, 1500, 2000], [500, 1300, 1600, 2500]])
    gene.introns_anno = {(500, 1000), (1300, 2000)}
    return gene


def test_mutex_isoforms_follow_genomic_order():
    gene = _mutex_gene()
    ev = collect.make_mutex_event(gene, [0, 1, 2, 3], 0)

    ### isoform 1 uses the upstream alternative exon, isoform 2 the downstream one
    assert ev.exons1.tolist() == [[0, 500], [1000, 1300], [2000, 2500]]
    assert ev.exons2.tolist() == [[0, 500], [1500, 1600], [2000, 2500]]
    ### the annotation flag refers to the final isoform order (only isoform 1 annotated)
    assert ev.annotated == 1


def _mutex_event_longer_upstream():
    return _event('mutex_exons',
                  [[0, 500], [1000, 1300], [2000, 2500]],
                  [[0, 500], [1500, 1600], [2000, 2500]])


def test_gff3_accepts_mutex_with_longer_first_isoform(tmpdir):
    fn_out = str(tmpdir.join('out.gff3'))
    write.write_events_gff3(fn_out, np.array([_mutex_event_longer_upstream()]))

    exons = [x.split('\t') for x in open(fn_out) if '\texon\t' in x]
    assert [(x[3], x[4], x[8].strip()) for x in exons][1] == ('1001', '1300', 'Parent=mutex_exons.1_iso1')


### TCGA output

def _tcga_psi(tmpdir, event_type, ev, counts):
    fn_counts = str(tmpdir.join('counts.hdf5'))
    _write_counts(fn_counts, counts)
    fn_out = str(tmpdir.join('out.tcga.txt.gz'))
    write.write_events_tcga(fn_out, SAMPLES, np.array([ev]), fn_counts)
    return np.array(_gz_lines(fn_out)[1][3:], dtype='float')


def _expected_psi(event_type, counts):
    psi, _, _ = compute_psi(counts[:, :, 0], event_type, types.SimpleNamespace(psi_min_reads=0))
    return np.around(psi, decimals=1)


def test_tcga_psi_mutex_matches_compute_psi(tmpdir):
    counts = np.zeros((2, 9, 1))
    counts[:, 0] = 1
    ### e1e2, e1e3, e2e4, e3e4
    counts[0, 5:9, 0] = [30, 10, 30, 10]
    counts[1, 5:9, 0] = [5, 40, 5, 40]
    psi = _tcga_psi(tmpdir, 'mutex_exons', _mutex_event_longer_upstream(), counts)
    assert np.allclose(psi, _expected_psi('mutex_exons', counts))


def test_tcga_psi_mult_exon_skip_matches_compute_psi(tmpdir):
    ev = _event('mult_exon_skip', [[0, 100], [600, 700]], [[0, 100], [200, 300], [400, 500], [600, 700]])
    counts = np.zeros((2, 10, 1))
    counts[:, 0] = 1
    ### e1e2, e2e3, e1e3, sum_e2, num_e2
    counts[:, 4, 0] = 10
    counts[:, 5, 0] = 10
    counts[:, 6, 0] = [10, 20]
    counts[:, 7, 0] = 10
    counts[:, 8, 0] = 2
    psi = _tcga_psi(tmpdir, 'mult_exon_skip', ev, counts)
    assert np.allclose(psi, _expected_psi('mult_exon_skip', counts))


def test_tcga_psi_intron_retention_is_a_ratio(tmpdir):
    ev = _event('intron_retention', [[0, 100], [200, 300]], [[0, 300]])
    counts = np.zeros((2, 6, 1))
    counts[:, 0] = 1
    ### intron coverage and intron confirmation
    counts[:, 2, 0] = [30, 5]
    counts[:, 4, 0] = [10, 45]
    psi = _tcga_psi(tmpdir, 'intron_retention', ev, counts)
    assert np.allclose(psi, _expected_psi('intron_retention', counts))


### BED output

def _bed_blocks(tmpdir, ev):
    fn_out = str(tmpdir.join('out.bed'))
    write.write_events_bed(fn_out, np.array([ev]))
    line = open(fn_out).readline().rstrip('\n').split('\t')
    start, stop = int(line[1]), int(line[2])
    lens = [int(x) for x in line[10].split(',')]
    starts = [int(x) for x in line[11].split(',')]
    return start, stop, list(zip(starts, lens))


def _assert_valid_blocks(start, stop, blocks):
    assert blocks[0][0] == 0
    for (s1, l1), (s2, _) in zip(blocks[:-1], blocks[1:]):
        assert s1 + l1 <= s2, blocks
    assert blocks[-1][0] + blocks[-1][1] == stop - start


def test_bed_alt_5prime_blocks_do_not_overlap(tmpdir):
    ### minus strand: alternative donors on the downstream exon (isoform 1 is the shorter one)
    start, stop, blocks = _bed_blocks(tmpdir, _event('alt_5prime', [[0, 100], [300, 500]], [[0, 100], [250, 500]], strand='-'))
    _assert_valid_blocks(start, stop, blocks)
    assert blocks == [(0, 100), (250, 50), (300, 200)]

    ### plus strand: alternative donors on the upstream exon
    start, stop, blocks = _bed_blocks(tmpdir, _event('alt_5prime', [[0, 100], [300, 500]], [[0, 150], [300, 500]]))
    _assert_valid_blocks(start, stop, blocks)
    assert blocks == [(0, 100), (100, 50), (300, 200)]


### structured output

def _struc(tmpdir, ev, n_fields):
    fn_counts = str(tmpdir.join('counts.hdf5'))
    _write_counts(fn_counts, np.ones((2, n_fields, 1)), psi=np.array([[0.25], [0.75]]))
    fn_out = str(tmpdir.join('out.struc.txt.gz'))
    write.write_events_structured(fn_out, np.array([ev]), fn_counts)
    with gzip.open(fn_out, 'rt') as fh:
        line = fh.readline()
    cols = line.split('\t')
    attrs = dict(x.strip().split(' ', 1) for x in cols[8].split(';') if x.strip())
    return cols, {k: v.strip('"') for k, v in attrs.items()}


def test_struc_alt_3prime_plus_splice_chain(tmpdir):
    ### alternative acceptors at 1-based positions 251 and 301
    for ex_a, ex_b in [([[0, 100], [300, 500]], [[0, 100], [250, 500]]),
                       ([[0, 100], [250, 500]], [[0, 100], [300, 500]])]:
        _, attrs = _struc(tmpdir, _event('alt_3prime', ex_a, ex_b), 6)
        assert attrs['splice_chain'] == '251-,301-'


def test_struc_intron_retention_plus_flanks(tmpdir):
    ev = _event('intron_retention', [[0, 100], [200, 300]], [[0, 300]])
    cols, attrs = _struc(tmpdir, ev, 6)
    ### acceptor at the first base, donor at the last base of the retained region (1-based)
    assert attrs['flanks'] == '1-,300^'
    ### GTF-style coordinates are 1-based
    assert (cols[3], cols[4]) == ('1', '300')


def test_struc_sample_names_are_text(tmpdir):
    ev = _event('intron_retention', [[0, 100], [200, 300]], [[0, 300]])
    _, attrs = _struc(tmpdir, ev, 6)
    assert attrs['psi_s1'] == '0.250000'
    assert attrs['psi_s2'] == '0.750000'


### txt output

def test_txt_invalid_events_keep_column_count(tmpdir):
    events = {'exon_skip': _event('exon_skip', [[0, 100], [400, 500]], [[0, 100], [200, 300], [400, 500]]),
              'intron_retention': _event('intron_retention', [[0, 100], [200, 300]], [[0, 300]]),
              'alt_3prime': _event('alt_3prime', [[0, 100], [300, 500]], [[0, 100], [250, 500]]),
              'alt_5prime': _event('alt_5prime', [[0, 100], [300, 500]], [[0, 100], [250, 500]], strand='-'),
              'mult_exon_skip': _event('mult_exon_skip', [[0, 100], [600, 700]], [[0, 100], [200, 300], [400, 500], [600, 700]]),
              'mutex_exons': _mutex_event_longer_upstream()}
    for event_type, ev in events.items():
        counts = np.ones((2, N_FIELDS[event_type], 1)) * 20
        counts[1, 0, 0] = 0  ### event invalid in sample 2
        fn_counts = str(tmpdir.join('counts_%s.hdf5' % event_type))
        _write_counts(fn_counts, counts)
        fn_out = str(tmpdir.join('%s.txt.gz' % event_type))
        write.write_events_txt(fn_out, SAMPLES, np.array([ev]), fn_counts)

        header, row = _gz_lines(fn_out)
        assert len(row) == len(header), event_type
        assert row[-1] == '-1', event_type
