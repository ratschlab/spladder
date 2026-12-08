"""The sparse BAM representation (--sparse-bam) must give the same results as reading the alignments directly."""
import os
import shutil

import numpy as np
import pysam
import pytest

from spladder import settings
from spladder.classes.gene import Gene
from spladder.count import count_graph_coverage
from spladder.reads import get_intron_list, summarize_chr
from spladder.spladder import parse_options
from spladder.spladder_prep import prep_sparse_bam_filtered, prep_sparse_bam_full


def _write_bam(fname, reads, contig='chr1', contig_len=10000):
    """reads: list of (start, cigar, tags)"""
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': contig, 'LN': contig_len}]}
    unsorted = fname + '.unsorted.bam'
    with pysam.AlignmentFile(unsorted, 'wb', header=header) as out:
        for i, (start, cigar, tags) in enumerate(reads):
            a = pysam.AlignedSegment(out.header)
            a.query_name = 'r%i' % i
            a.reference_name = contig
            a.reference_start = start
            a.cigarstring = cigar
            a.query_sequence = 'A' * a.query_alignment_length
            a.query_qualities = pysam.qualitystring_to_array('I' * a.query_alignment_length)
            a.mapping_quality = 60
            for k, v in tags.items():
                a.set_tag(k, v)
            out.write(a)
    pysam.sort('-o', fname, unsorted)
    pysam.index(fname)
    os.remove(unsorted)


def _options(tmpdir, bams, extra=()):
    d = str(tmpdir)
    anno = os.path.join(d, 'anno.gtf')
    open(anno, 'w').close()
    _, options = parse_options(['spladder', 'build', '-o', d, '-a', anno, '-b', ','.join(bams), '-n', '50'] + list(extra))
    options = settings.parse_args(options)
    options = settings.set_confidence_level(options)
    options.chrm_lookup = {'chr1': 0}
    return options


def _two_exon_gene(strand):
    gene = Gene(name='G1', start=1000, stop=1260, chr='chr1', strand=strand)
    gene.splicegraph.vertices = np.array([[1000, 1230], [1030, 1260]])
    gene.splicegraph.edges = np.array([[0, 1], [1, 0]])
    gene.splicegraph.terminals = np.array([[1, 0], [0, 1]])
    return gene


def _edge_count(counts):
    return [int(x) for x in counts[0, 0].edges[:, 1]]


def test_sparse_edge_counts_match_bam_for_minus_strand_reads_without_xs(tmpdir):
    # spliced reads without XS tag (e.g. STAR default output) on a minus strand gene
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, [(1000, '30M200N30M', {'NM': 0})] * 5)
    options = _options(tmpdir, [bam])

    options.sparse_bam = False
    counts_bam = count_graph_coverage(np.array([_two_exon_gene('-')], dtype='object'), bam, options)
    prep_sparse_bam_full(options)
    options.sparse_bam = True
    counts_sparse = count_graph_coverage(np.array([_two_exon_gene('-')], dtype='object'), bam, options)

    assert _edge_count(counts_bam) == [5]
    assert _edge_count(counts_sparse) == _edge_count(counts_bam)
    assert list(counts_sparse[0, 0].segments) == list(counts_bam[0, 0].segments)


def _summed(introns):
    """intron coordinates -> read count (the BAM path keeps one row per file)"""
    res = dict()
    for x in introns:
        res[(int(x[0]), int(x[1]))] = res.get((int(x[0]), int(x[1])), 0) + int(x[2])
    return res


def test_sparse_intron_list_combines_all_alignment_files(tmpdir):
    d = str(tmpdir)
    bam1 = os.path.join(d, 's1.bam')
    bam2 = os.path.join(d, 's2.bam')
    # two genes (further apart than the 5kb intron search window);
    # intron A only in s1, intron B in both files
    _write_bam(bam1, [(1000, '30M200N30M', {'NM': 0, 'XS': '+'})] * 3 + [(20000, '30M300N30M', {'NM': 0, 'XS': '+'})] * 2, contig_len=30000)
    _write_bam(bam2, [(20000, '30M300N30M', {'NM': 0, 'XS': '+'})] * 4, contig_len=30000)
    options = _options(tmpdir, [bam1, bam2], extra=['--sparse-bam'])
    genes = np.array([Gene(name='G1', start=900, stop=1400, chr='chr1', strand='+'),
                      Gene(name='G2', start=19900, stop=20500, chr='chr1', strand='+')], dtype='object')

    options.sparse_bam = False
    introns_bam = get_intron_list(genes, [bam1, bam2], options)
    prep_sparse_bam_filtered(options)
    options.sparse_bam = True
    introns_sparse = get_intron_list(genes, [bam1, bam2], options)

    assert _summed(introns_bam[0, 0]) == {(1030, 1230): 3}
    assert _summed(introns_bam[1, 0]) == {(20030, 20330): 6}
    for g in range(2):
        assert _summed(introns_sparse[g, 0]) == _summed(introns_bam[g, 0])


def test_sparse_prep_respects_ignore_mismatches(tmpdir):
    # alignments without NM tag are fine when --ignore-mismatches is given
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, [(1000, '30M200N30M', {'XS': '+'})] * 3)
    options = _options(tmpdir, [bam], extra=['--ignore-mismatches'])

    _, _, introns_m, introns_p, _ = summarize_chr(bam, 'chr1', options, filter=options.read_filter)

    assert [list(x) for x in introns_p] == [[1030, 1230, 3]]


def test_sparse_prep_reads_cram(tmpdir):
    data_dir = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data')
    cram = os.path.join(str(tmpdir), 'sample.cram')
    shutil.copy(os.path.join(data_dir, 'align', 'testcase_events_1_sample1.cram'), cram)
    shutil.copy(os.path.join(data_dir, 'align', 'testcase_events_1_sample1.cram.crai'), cram + '.crai')
    bam = os.path.join(data_dir, 'align', 'testcase_events_1_sample1.bam')
    options = _options(tmpdir, [cram], extra=['--reference', os.path.join(data_dir, 'genome.fa')])
    chrm = pysam.AlignmentFile(bam, 'rb').references[0]

    res_cram = summarize_chr(cram, chrm, options)
    res_bam = summarize_chr(bam, chrm, options)

    assert np.array_equal(res_cram[1].toarray(), res_bam[1].toarray())
    assert np.array_equal(res_cram[3], res_bam[3])


def test_merge_bams_graph_identical_with_sparse_bam(tmpdir):
    """--merge-strat merge_bams builds one graph from all files; with --sparse-bam
    every file must contribute (intron lists and coverage used for graph augmentation)."""
    import pickle
    from spladder import spladder

    data_dir = os.path.join(os.path.dirname(__file__), 'testcase_basic', 'data')
    graphs = dict()
    for mode in ['bam', 'sparse']:
        d = os.path.join(str(tmpdir), mode)
        os.makedirs(d)
        ### copy alignments, as --sparse-bam writes its representation next to them
        bams = []
        for i in range(5):
            for suffix in ['', '.bai']:
                shutil.copy(os.path.join(data_dir, 'align', 'pos_%i.bam%s' % (i + 1, suffix)), d)
            bams.append(os.path.join(d, 'pos_%i.bam' % (i + 1)))
        anno = os.path.join(d, 'annotation_pos.gtf')
        shutil.copy(os.path.join(data_dir, 'annotation_pos.gtf'), anno)
        args = ['spladder', 'build', '-a', anno, '-o', os.path.join(d, 'out'), '-b', ','.join(bams),
                '--merge-strat', 'merge_bams', '-n', '15', '--no-extract-ase']
        if mode == 'sparse':
            args.append('--sparse-bam')
        spladder.main(args)
        genes, _ = pickle.load(open(os.path.join(d, 'out', 'spladder', 'genes_graph_conf3.merge_bams.pickle'), 'rb'))
        graphs[mode] = genes

    assert len(graphs['bam']) == len(graphs['sparse'])
    for g_bam, g_sparse in zip(graphs['bam'], graphs['sparse']):
        assert np.array_equal(g_bam.splicegraph.vertices, g_sparse.splicegraph.vertices)
        assert np.array_equal(g_bam.splicegraph.edges, g_sparse.splicegraph.edges)


def test_sparse_coverage_combines_all_alignment_files(tmpdir):
    """Graph augmentation (here: intron retention) must use the coverage of all files."""
    from spladder.editgraph import insert_intron_retentions

    d = str(tmpdir)
    bam1 = os.path.join(d, 's1.bam')
    bam2 = os.path.join(d, 's2.bam')
    exon_reads = [(p, '50M', {'NM': 0}) for p in [1000, 1050, 1300, 1350]] * 20
    intron_reads = [(p, '50M', {'NM': 0}) for p in [1100, 1150, 1200, 1250]] * 16
    _write_bam(bam1, exon_reads)                   # no intron coverage
    _write_bam(bam2, exon_reads + intron_reads)    # intron coverage only here
    options = _options(tmpdir, [bam1, bam2], extra=['--sparse-bam'])

    def _retentions(sparse):
        options.sparse_bam = sparse
        gene = Gene(name='G1', start=1000, stop=1400, chr='chr1', strand='+')
        gene.splicegraph.vertices = np.array([[1000, 1300], [1100, 1400]])
        gene.splicegraph.edges = np.array([[0, 1], [1, 0]])
        gene.splicegraph.terminals = np.array([[1, 0], [0, 1]])
        _, inserted = insert_intron_retentions(np.array([gene], dtype='object'), [bam1, bam2], options)
        return inserted

    assert _retentions(sparse=False) == 1
    prep_sparse_bam_filtered(options)
    assert _retentions(sparse=True) == 1


def _count_bam_and_sparse(tmpdir, gene_strand, reads):
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, reads)
    options = _options(tmpdir, [bam])
    options.sparse_bam = False
    counts_bam = count_graph_coverage(np.array([_two_exon_gene(gene_strand)], dtype='object'), bam, options)
    prep_sparse_bam_full(options)
    options.sparse_bam = True
    counts_sparse = count_graph_coverage(np.array([_two_exon_gene(gene_strand)], dtype='object'), bam, options)
    return counts_bam, counts_sparse, bam




@pytest.mark.parametrize('gene_strand,xs', [('-', '+'), ('+', '-'), ('-', '-'), ('+', '+'), ('-', None), ('+', None)])
def test_sparse_counts_match_bam_for_any_xs_tag(tmpdir, gene_strand, xs):
    # spliced reads, plus an unspliced read on the first exon
    tags = {'NM': 0} if xs is None else {'NM': 0, 'XS': xs}
    reads = [(1000, '30M200N30M', tags)] * 5 + [(1000, '30M', {'NM': 0})]
    counts_bam, counts_sparse, _ = _count_bam_and_sparse(tmpdir, gene_strand, reads)

    assert _edge_count(counts_sparse) == _edge_count(counts_bam)
    assert list(counts_sparse[0, 0].segments) == list(counts_bam[0, 0].segments)


def test_sparse_counts_from_old_files_fall_back_to_unstranded(tmpdir, capsys):
    # sparse files of earlier versions: collapsed coverage, no list of introns without XS
    reads = [(1000, '30M200N30M', {'NM': 0, 'XS': '+'})] * 5
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, reads)
    options = _options(tmpdir, [bam])
    prep_sparse_bam_full(options)
    import h5py
    import scipy.sparse
    fn_sparse = os.path.join(str(tmpdir), 'sample.hdf5')
    with h5py.File(fn_sparse, 'a') as fh:
        shp = fh['chr1_reads_shp'][:]
        m = scipy.sparse.coo_matrix((fh['chr1_reads_dat'][:], (fh['chr1_reads_row'][:], fh['chr1_reads_col'][:])), shape=shp)
        m = scipy.sparse.coo_matrix(np.asarray(m.sum(axis=0)), dtype='uint32')
        for k, v in [('row', m.row.astype('uint8')), ('col', m.col), ('dat', m.data), ('shp', m.shape)]:
            del fh['chr1_reads_' + k]
            fh.create_dataset('chr1_reads_' + k, data=v)
        del fh['chr1_introns_u']
    options.sparse_bam = True
    counts = count_graph_coverage(np.array([_two_exon_gene('-')], dtype='object'), bam, options)

    assert _edge_count(counts) == [5]
    assert 'sample.hdf5' in capsys.readouterr().err
