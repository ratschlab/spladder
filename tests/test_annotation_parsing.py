import os
import types
import warnings

import numpy as np
import pysam
import pytest

from spladder import init
from spladder.classes.gene import Gene
from spladder.helpers import filter_introns_consensus, rev_comp


def _options(annotation, **kwargs):
    opts = dict(annotation=str(annotation), verbose=False, filter_overlap_genes=False,
                filter_overlap_exons=False, filter_overlap_transcripts=False)
    opts.update(kwargs)
    return types.SimpleNamespace(**opts)


def _write(path, lines):
    with open(path, 'w') as fh:
        fh.write('\n'.join(['\t'.join(x) for x in lines]) + '\n')
    return path


def _exons(gene):
    return sorted([tuple(e) for tx in gene.exons for e in tx.tolist()])


### Gene

def test_gene_with_unknown_strand_warns_and_uses_plus():
    with pytest.warns(UserWarning, match='strand'):
        g = Gene(name='g1', start=0, stop=10, chr='1', strand='.', source='x')
    assert g.strand == '+'


### GTF attributes

def test_gtf_tags_keep_values_with_spaces():
    tags = init.get_tags_gtf('gene_id "g1"; gene_name "my gene"; transcript_id "t1";')
    assert tags == {'gene_id': 'g1', 'gene_name': 'my gene', 'transcript_id': 't1'}


def test_gtf_tags_ignore_empty_attributes():
    tags = init.get_tags_gtf('gene_id "g1";; transcript_id "t1"; ')
    assert tags == {'gene_id': 'g1', 'transcript_id': 't1'}


def test_gff3_tags_keep_values_with_equal_sign_and_skip_empty():
    tags = init.get_tags_gff3('ID=e1;;Parent=t1;Note=a=b;')
    assert tags == {'ID': 'e1', 'Parent': 't1', 'Note': 'a=b'}


### GFF3 hierarchy

def test_gff3_exon_with_several_parents(tmp_path):
    fn = _write(tmp_path / 'a.gff3', [
        ['1', 'x', 'gene', '101', '500', '.', '+', '.', 'ID=g1'],
        ['1', 'x', 'mRNA', '101', '500', '.', '+', '.', 'ID=t1;Parent=g1'],
        ['1', 'x', 'mRNA', '101', '500', '.', '+', '.', 'ID=t2;Parent=g1'],
        ['1', 'x', 'exon', '101', '200', '.', '+', '.', 'ID=e1;Parent=t1,t2'],
        ['1', 'x', 'exon', '301', '400', '.', '+', '.', 'Parent=t1'],
        ['1', 'x', 'exon', '451', '500', '.', '+', '.', 'Parent=t2'],
    ])
    genes, _ = init.init_genes_gff3(_options(fn))
    assert genes.shape[0] == 1
    g = genes[0]
    assert g.transcripts == ['t1', 't2']
    assert g.exons[0].tolist() == [[100, 200], [300, 400]]
    assert g.exons[1].tolist() == [[100, 200], [450, 500]]


def test_gff3_exon_directly_under_gene(tmp_path):
    fn = _write(tmp_path / 'a.gff3', [
        ['1', 'x', 'gene', '101', '400', '.', '-', '.', 'ID=g1'],
        ['1', 'x', 'exon', '101', '200', '.', '-', '.', 'Parent=g1'],
        ['1', 'x', 'exon', '301', '400', '.', '-', '.', 'Parent=g1'],
    ])
    genes, _ = init.init_genes_gff3(_options(fn))
    assert genes.shape[0] == 1
    assert genes[0].transcripts == ['g1']
    assert genes[0].exons[0].tolist() == [[100, 200], [300, 400]]


def test_gff3_exon_with_unknown_parent_is_skipped_with_warning(tmp_path):
    fn = _write(tmp_path / 'a.gff3', [
        ['1', 'x', 'gene', '101', '400', '.', '+', '.', 'ID=g1'],
        ['1', 'x', 'mRNA', '101', '400', '.', '+', '.', 'ID=t1;Parent=g1'],
        ['1', 'x', 'exon', '101', '200', '.', '+', '.', 'Parent=t1'],
        ['1', 'x', 'exon', '301', '400', '.', '+', '.', 'Parent=t9'],
    ])
    with pytest.warns(UserWarning, match='t9'):
        genes, _ = init.init_genes_gff3(_options(fn))
    assert _exons(genes[0]) == [(100, 200)]


### annotation filters

def _gtf_two_exon_gene(gene_id, start, strand, order):
    e1 = [str(start + 1), str(start + 100)]
    e2 = [str(start + 201), str(start + 300)]
    exons = [e1, e2] if order == 'asc' else [e2, e1]
    attr = 'gene_id "%s"; transcript_id "%s.1";' % (gene_id, gene_id)
    return [['1', 'x', 'gene', str(start + 1), str(start + 300), '.', strand, '.', 'gene_id "%s";' % gene_id]] + \
           [['1', 'x', 'exon', e[0], e[1], '.', strand, '.', attr] for e in exons]


@pytest.mark.parametrize('order', ['asc', 'desc'])
def test_filter_overlap_transcripts_independent_of_exon_order(tmp_path, order):
    ### GENCODE lists the exons of minus-strand transcripts in descending order
    fn = _write(tmp_path / 'a.gtf', _gtf_two_exon_gene('g1', 0, '-', order))
    genes, _ = init.init_genes_gtf(_options(fn, filter_overlap_transcripts=True))
    assert [g.name for g in genes] == ['g1']


def test_filter_overlap_transcripts_removes_overlapping_exons(tmp_path):
    lines = _gtf_two_exon_gene('g1', 0, '+', 'asc') + _gtf_two_exon_gene('g2', 1000, '+', 'desc')
    lines.append(['1', 'x', 'exon', '1051', '1150', '.', '+', '.', 'gene_id "g2"; transcript_id "g2.1";'])
    fn = _write(tmp_path / 'a.gtf', lines)
    genes, _ = init.init_genes_gtf(_options(fn, filter_overlap_transcripts=True))
    assert [g.name for g in genes] == ['g1']


def test_filter_overlap_genes_keeps_adjacent_genes(tmp_path):
    ### g1 ends at 300 (1-based, inclusive), g2 starts at 301: adjacent, not overlapping
    lines = _gtf_two_exon_gene('g1', 0, '+', 'asc') + _gtf_two_exon_gene('g2', 300, '+', 'asc') + \
            _gtf_two_exon_gene('g3', 599, '+', 'asc')
    fn = _write(tmp_path / 'a.gtf', lines)
    genes, _ = init.init_genes_gtf(_options(fn, filter_overlap_genes=True))
    ### g3 starts at 600 = last base of g2
    assert [g.name for g in genes] == ['g1']


@pytest.mark.parametrize('unstranded,expected', [(False, ['g1', 'g2', 'g3']), (True, ['g3'])])
def test_filter_overlap_genes_respects_strand(tmp_path, unstranded, expected):
    ### g1 (+) and g2 (-) overlap: only a conflict for unstranded data; g3 is separate
    lines = _gtf_two_exon_gene('g1', 0, '+', 'asc') + _gtf_two_exon_gene('g2', 100, '-', 'asc') + \
            _gtf_two_exon_gene('g3', 1000, '+', 'asc')
    fn = _write(tmp_path / 'a.gtf', lines)
    genes, _ = init.init_genes_gtf(_options(fn, filter_overlap_genes=True, introns_unstranded=unstranded))
    assert sorted(g.name for g in genes) == expected


### splice site consensus

def test_rev_comp_handles_ambiguous_bases():
    assert rev_comp('GTRY') == 'NNAC'


def test_filter_consensus_on_soft_masked_genome(tmp_path):
    ### intron 10-110 on a soft-masked (lower case) reference: gt...ag on +, ct...ac on -
    seq = 'A' * 10 + 'gt' + 'A' * 96 + 'ag' + 'A' * 10
    fa = tmp_path / 'g.fa'
    fa.write_text('>1\n%s\n' % seq)
    pysam.faidx(str(fa))
    genes = np.array([types.SimpleNamespace(chr='1')], dtype='object')
    introns = np.empty((1, 2), dtype='object')
    introns[0, 0] = np.array([[10, 110]])
    introns[0, 1] = np.array([[10, 110]])
    opts = types.SimpleNamespace(ref_genome=str(fa), filter_consensus='strict')
    out = filter_introns_consensus(introns, genes, opts)
    assert out[0, 0].tolist() == [[10, 110]]
    assert out[0, 1].tolist() == []


@pytest.mark.parametrize('unstranded,expected', [(False, ['g1', 'g2']), (True, [])])
def test_filter_overlap_exons_respects_strand(tmp_path, unstranded, expected):
    ### g1 (+) and g2 (-) share exon 1-100 exactly: only a conflict for unstranded data
    lines = _gtf_two_exon_gene('g1', 0, '+', 'asc') + _gtf_two_exon_gene('g2', 0, '-', 'asc')
    lines.append(['1', 'x', 'exon', '1001', '1100', '.', '+', '.', 'gene_id "g3"; transcript_id "g3.1";'])
    fn = _write(tmp_path / 'a.gtf', lines)
    genes, _ = init.init_genes_gtf(_options(fn, filter_overlap_exons=True, introns_unstranded=unstranded))
    assert sorted(g.name for g in genes) == expected + ['g3']


def test_filter_overlap_exons_same_strand(tmp_path):
    lines = _gtf_two_exon_gene('g1', 0, '+', 'asc') + _gtf_two_exon_gene('g2', 0, '+', 'desc')
    lines.append(['1', 'x', 'exon', '1001', '1100', '.', '+', '.', 'gene_id "g3"; transcript_id "g3.1";'])
    fn = _write(tmp_path / 'a.gtf', lines)
    genes, _ = init.init_genes_gtf(_options(fn, filter_overlap_exons=True))
    assert [g.name for g in genes] == ['g3']
