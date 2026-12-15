import os

import h5py

from spladder import spladder
from .test_end_to_end import _check_files_spladder

DATA_DIR = os.path.join(os.path.dirname(__file__), 'testcase_basic', 'data')


def _build_single(out_dir, samples):
    spladder.main(['spladder', 'build',
                   '-a', os.path.join(DATA_DIR, 'annotation_pos.gtf'),
                   '-o', out_dir,
                   '-b', ','.join([os.path.join(DATA_DIR, 'align', '%s.bam' % s) for s in samples]),
                   '--merge-strat', 'single',
                   '-n', '15',
                   '--output-conf-icgc'])


def _samples(fname):
    with h5py.File(fname, 'r') as IN:
        return [x.decode() for x in IN['samples'][:]]


def test_single_mode_with_multiple_samples(tmpdir):
    out_both = os.path.join(str(tmpdir), 'both')
    _build_single(out_both, ['pos_1', 'pos_2'])

    for sample in ['pos_1', 'pos_2']:
        ### every sample gets its own results, labeled with its own name
        assert _samples(os.path.join(out_both, 'spladder', 'genes_graph_conf3.%s.count.hdf5' % sample)) == [sample]
        assert _samples(os.path.join(out_both, 'spladder', 'genes_graph_conf3.%s.gene_exp.hdf5' % sample)) == [sample]
        assert _samples(os.path.join(out_both, '%s_exon_skip_C3.counts.hdf5' % sample)) == [sample]

        ### results are identical to processing the sample on its own
        out_alone = os.path.join(str(tmpdir), sample)
        _build_single(out_alone, [sample])
        _check_files_spladder(out_alone, out_both, prefix=sample)
