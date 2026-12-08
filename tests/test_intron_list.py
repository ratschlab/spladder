import os

import numpy as np
import pysam
import pytest

from spladder import settings
from spladder.classes.gene import Gene
from spladder.reads import get_intron_list
from spladder.spladder import parse_options


def _write_bam(fname, contigs, reads):
    """reads: list of (contig, start, cigar, strand)"""
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': c, 'LN': l} for c, l in contigs]}
    unsorted = fname + '.unsorted.bam'
    with pysam.AlignmentFile(unsorted, 'wb', header=header) as out:
        for i, (contig, start, cigar, strand) in enumerate(reads):
            a = pysam.AlignedSegment(out.header)
            a.query_name = 'r%i' % i
            a.reference_name = contig
            a.reference_start = start
            a.cigarstring = cigar
            a.query_sequence = 'A' * a.query_alignment_length
            a.query_qualities = pysam.qualitystring_to_array('I' * a.query_alignment_length)
            a.mapping_quality = 60
            a.set_tag('NM', 0)
            a.set_tag('XS', strand)
            out.write(a)
    pysam.sort('-o', fname, unsorted)
    pysam.index(fname)
    os.remove(unsorted)


def _options(tmpdir, bam):
    d = str(tmpdir)
    anno = os.path.join(d, 'anno.gtf')
    open(anno, 'w').close()
    _, options = parse_options(['spladder', 'build', '-o', d, '-a', anno, '-b', bam])
    options = settings.parse_args(options)
    options = settings.set_confidence_level(options)
    return options


def test_introns_stay_with_their_gene_when_annotation_contig_missing_from_bam(tmpdir):
    # chr1 is annotated but not part of the alignment header (e.g. a scaffold or
    # MT missing from the reference used for alignment)
    bam = os.path.join(str(tmpdir), 'sample.bam')
    _write_bam(bam, [('chr2', 10000)], [('chr2', 1000, '30M200N30M', '+')] * 5)
    options = _options(tmpdir, bam)
    options.chrm_lookup = {'chr1': 0, 'chr2': 1}

    genes = np.array([Gene(name='G_chr1', start=900, stop=1400, chr='chr1', strand='+'),
                      Gene(name='G_chr2', start=900, stop=1400, chr='chr2', strand='+')], dtype='object')

    introns = get_intron_list(genes, [bam], options)

    assert introns.shape == (2, 2)
    assert introns[0, 0].shape[0] == 0, 'gene on chr1 has no reads but got introns'
    assert introns[1, 0].shape[0] == 1, 'gene on chr2 lost its intron'
    assert list(introns[1, 0][0, :2]) == [1030, 1230]
