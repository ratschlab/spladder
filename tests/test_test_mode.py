"""Tests for spladder test run on builds with a merge strategy other than merge_graphs."""
import os

from spladder import spladder as spladder_main

ALIGN = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data', 'align')
ANNO = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data', 'testcase_events.gtf')


def _bam(i):
    return os.path.join(ALIGN, 'testcase_events_1_sample%i.bam' % i)


def test_test_mode_uses_merge_strategy(tmpdir):
    out = str(tmpdir)
    spladder_main.main(['spladder', 'build', '-o', out, '-a', ANNO, '-b', ','.join([_bam(i) for i in range(1, 5)]),
                        '-M', 'merge_all', '--event-types', 'exon_skip'])
    assert not os.path.exists(os.path.join(out, 'merge_graphs_exon_skip_C3.counts.hdf5'))
    spladder_main.main(['spladder', 'test', '-o', out, '-M', 'merge_all', '--event-types', 'exon_skip',
                        '-a', ','.join([_bam(1), _bam(2)]), '-b', ','.join([_bam(3), _bam(4)])])
    with open(os.path.join(out, 'testing', 'test_results_C3_exon_skip.tsv')) as fh:
        lines = fh.readlines()
    assert len(lines) > 1
