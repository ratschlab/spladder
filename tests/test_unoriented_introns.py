"""Spliced alignments without XS tag (unknown orientation) and graph augmentation.

Default (stranded): junctions without XS are only used for + strand genes (legacy behavior).
--use-unoriented-introns: junctions without XS are used for genes on either strand,
                          junctions with XS only for genes on that strand.
--introns-unstranded:     every junction is used for genes on either strand.
"""
import os

import h5py
import numpy as np
import pytest

from spladder.classes.gene import Gene
from spladder.reads import get_intron_list
from spladder.spladder_prep import prep_sparse_bam_filtered

from .test_sparse_bam import _options, _summed, _write_bam

INTRON_A = (1030, 1230)
INTRON_B = (20030, 20330)


def _genes():
    ### minus strand gene around intron A, plus strand gene around intron B
    ### (further apart than the 5kb intron search window)
    return np.array([Gene(name='GM', start=900, stop=1400, chr='chr1', strand='-'),
                     Gene(name='GP', start=19900, stop=20500, chr='chr1', strand='+')], dtype='object')


def _introns(tmpdir, reads, sparse, extra=()):
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, reads, contig_len=30000)
    options = _options(tmpdir, [bam], extra=list(extra))
    if sparse:
        prep_sparse_bam_filtered(options)
    options.sparse_bam = sparse
    introns = get_intron_list(_genes(), [bam], options)
    ### strand index 0 is +, 1 is -
    return _summed(introns[0, 1]), _summed(introns[1, 0])


def _read(intron, tags):
    return (intron[0] - 30, '30M%iN30M' % (intron[1] - intron[0]), dict(NM=0, **tags))


@pytest.mark.parametrize('sparse', [False, True])
def test_default_uses_unoriented_junctions_for_plus_strand_genes_only(tmpdir, sparse):
    reads = [_read(INTRON_A, {})] * 5 + [_read(INTRON_B, {})] * 5
    minus_gene, plus_gene = _introns(tmpdir, reads, sparse)
    assert minus_gene == {}
    assert plus_gene == {INTRON_B: 5}


@pytest.mark.parametrize('sparse', [False, True])
def test_use_unoriented_introns_adds_them_to_genes_on_either_strand(tmpdir, sparse):
    reads = [_read(INTRON_A, {})] * 5 + [_read(INTRON_B, {})] * 5
    minus_gene, plus_gene = _introns(tmpdir, reads, sparse, extra=['--use-unoriented-introns'])
    assert minus_gene == {INTRON_A: 5}
    assert plus_gene == {INTRON_B: 5}


@pytest.mark.parametrize('sparse', [False, True])
def test_use_unoriented_introns_keeps_oriented_junctions_on_their_strand(tmpdir, sparse):
    ### junctions on the opposite strand of the gene are never used
    reads = [_read(INTRON_A, {'XS': '+'})] * 5 + [_read(INTRON_B, {'XS': '-'})] * 5
    minus_gene, plus_gene = _introns(tmpdir, reads, sparse, extra=['--use-unoriented-introns'])
    assert minus_gene == {}
    assert plus_gene == {}


@pytest.mark.parametrize('sparse', [False, True])
def test_use_unoriented_introns_sums_oriented_and_unoriented_reads(tmpdir, sparse):
    ### one read with XS and one without: together they reach the min count of 2 (confidence 3)
    reads = [_read(INTRON_A, {'XS': '-'}), _read(INTRON_A, {})]
    minus_gene, _ = _introns(tmpdir, reads, sparse, extra=['--use-unoriented-introns'])
    assert minus_gene == {INTRON_A: 2}


@pytest.mark.parametrize('sparse', [False, True])
def test_introns_unstranded_uses_all_junctions_for_either_strand(tmpdir, sparse):
    reads = [_read(INTRON_A, {'XS': '+'})] * 5 + [_read(INTRON_B, {'XS': '-'})] * 5
    minus_gene, plus_gene = _introns(tmpdir, reads, sparse, extra=['--introns-unstranded'])
    assert minus_gene == {INTRON_A: 5}
    assert plus_gene == {INTRON_B: 5}


def test_options_are_mutually_exclusive(tmpdir):
    with pytest.raises(SystemExit):
        _options(tmpdir, ['sample.bam'], extra=['--introns-unstranded', '--use-unoriented-introns'])


def test_sparse_file_without_unoriented_introns_is_rejected(tmpdir, capsys):
    ### sparse files written by earlier versions have no unoriented intron lists
    reads = [_read(INTRON_A, {})] * 5
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, reads, contig_len=30000)
    options = _options(tmpdir, [bam], extra=['--use-unoriented-introns'])
    prep_sparse_bam_filtered(options)
    fn_sparse = os.path.join(str(tmpdir), 'sample.conf_3.filt.hdf5')
    with h5py.File(fn_sparse, 'a') as fh:
        del fh['chr1_introns_u']
    options.sparse_bam = True

    with pytest.raises(SystemExit):
        get_intron_list(_genes(), [bam], options)
    assert 'sample.conf_3.filt.hdf5' in capsys.readouterr().err
