import os
import re

import numpy as np
import pysam

from spladder import settings
from spladder.classes.gene import Gene
from spladder.helpers import make_introns_feasible
from spladder.reads import get_intron_list
from spladder.spladder import parse_options


def _write_bam(fname, contig, contig_len, reads):
    """reads: list of (start, cigar)"""
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': contig, 'LN': contig_len}]}
    unsorted = fname + '.unsorted.bam'
    with pysam.AlignmentFile(unsorted, 'wb', header=header) as out:
        for i, (start, cigar) in enumerate(reads):
            a = pysam.AlignedSegment(out.header)
            a.query_name = 'r%i' % i
            a.reference_name = contig
            a.reference_start = start
            a.cigarstring = cigar
            a.query_sequence = 'A' * a.query_alignment_length
            a.query_qualities = pysam.qualitystring_to_array('I' * a.query_alignment_length)
            a.mapping_quality = 60
            a.set_tag('NM', 0)
            a.set_tag('XS', '+')
            out.write(a)
    pysam.sort('-o', fname, unsorted)
    pysam.index(fname)
    os.remove(unsorted)


def _setup(tmpdir):
    """One gene with 250 distinct introns (> 200, i.e. infeasible): 150 introns with
    10 reads each, 100 introns with 2 reads each (passing the conf-3 filter of 2,
    failing the doubled filter of 4). Anchors are 45bp, readlen 150 -> exon_len 38."""
    d = str(tmpdir)
    bam = os.path.join(d, 'sample.bam')
    reads = []
    for k in range(250):
        cnt = 10 if k < 150 else 2
        reads.extend([(1000 + k * 20, '45M%iN45M' % (500 + k))] * cnt)
    _write_bam(bam, 'chr1', 100000, reads)

    anno = os.path.join(d, 'anno.gtf')
    open(anno, 'w').close()
    _, options = parse_options(['spladder', 'build', '-o', d, '-a', anno, '-b', bam, '-n', '150'])
    options = settings.parse_args(options)
    options = settings.set_confidence_level(options)
    options.chrm_lookup = {'chr1': 0}

    genes = np.array([Gene(name='G1', start=900, stop=7000, chr='chr1', strand='+')], dtype='object')
    return genes, [bam], options


def test_feasibility_filter_does_not_change_options(tmpdir):
    # the stricter filter must only apply to the infeasible genes, not to later
    # processing steps or to subsequent samples that reuse the same options
    genes, bams, options = _setup(tmpdir)
    filter_before = dict(options.read_filter)
    introns = get_intron_list(genes, bams, options)
    assert introns[0, 0].shape[0] == 250

    introns = make_introns_feasible(introns, genes, bams, options)

    assert introns[0, 0].shape[0] == 150
    assert options.read_filter == filter_before
    assert options.intron_retention['read_filter'] == filter_before


def test_feasibility_never_relaxes_anchor_length(tmpdir, capsys):
    genes, bams, options = _setup(tmpdir)
    assert options.read_filter['exon_len'] == 38
    introns = get_intron_list(genes, bams, options)

    make_introns_feasible(introns, genes, bams, options)

    min_ex = [int(x) for x in re.findall(r'set criteria for gene G1 to: min_ex (\d+)', capsys.readouterr().out)]
    assert len(min_ex) == 1
    assert min_ex[0] >= 38
