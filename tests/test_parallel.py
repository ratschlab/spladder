import multiprocessing as mp
import os
import pickle
from types import SimpleNamespace

import numpy as np
import pytest

from spladder.alt_splice.detect import detect_events


GRAPH = os.path.join(os.path.dirname(__file__), 'testcase_basic', 'results_merged_pos',
                     'spladder', 'genes_graph_conf3.merge_graphs.pickle')


@pytest.fixture
def spawn_start_method():
    """Use the 'spawn' start method (macOS default), which requires picklable pool initializers."""
    old = mp.get_start_method(allow_none=True)
    mp.set_start_method('spawn', force=True)
    yield
    mp.set_start_method(old, force=True)


def test_detect_events_parallel_matches_serial_with_spawn(spawn_start_method):
    genes, _ = pickle.load(open(GRAPH, 'rb'))
    idx = np.arange(genes.shape[0])
    serial = detect_events(genes, 'intron_retention', idx, SimpleNamespace(parallel=1, detect_edge_limit=500, verbose=False))
    parallel = detect_events(genes, 'intron_retention', idx, SimpleNamespace(parallel=2, detect_edge_limit=500, verbose=False))

    assert len(serial[0]) > 0
    assert list(parallel[0]) == list(serial[0])
    assert [list(x) for x in parallel[1]] == [list(x) for x in serial[1]]


def test_end_to_end_build_and_test_parallel_with_spawn(spawn_start_method, tmpdir):
    """Event verification (build) and differential testing use worker pools as well."""
    from spladder import spladder
    from .test_end_to_end import _check_files_spladder, _check_files_testing

    case_dir = os.path.join(os.path.dirname(__file__), 'testcase_events')
    data_dir = os.path.join(case_dir, 'data')
    result_dir = os.path.join(case_dir, 'results_merged')
    out_dir = str(tmpdir)
    bams = [os.path.join(data_dir, 'align', 'testcase_events_1_sample%i.bam' % (i + 1)) for i in range(20)]

    spladder.main(['spladder', 'build',
                   '-a', os.path.join(data_dir, 'testcase_events_spladder.gtf'),
                   '-o', out_dir,
                   '-b', ','.join(bams),
                   '--event-types', 'exon_skip,intron_retention,alt_3prime,alt_5prime,mutex_exons,mult_exon_skip',
                   '--merge-strat', 'merge_graphs',
                   '--readlen', '50',
                   '--parallel', '2'])
    _check_files_spladder(result_dir, out_dir, prefix='merge_graphs')

    bams_a = os.path.join(out_dir, 'bamlistA.txt')
    bams_b = os.path.join(out_dir, 'bamlistB.txt')
    with open(bams_a, 'w') as fh:
        fh.write('\n'.join(bams[:10]) + '\n')
    with open(bams_b, 'w') as fh:
        fh.write('\n'.join(bams[10:]) + '\n')

    spladder.main(['spladder', 'test',
                   '-o', out_dir,
                   '--readlen', '50',
                   '--merge-strat', 'merge_graphs',
                   '--event-types', 'exon_skip',
                   '--dpsi', '0.0',
                   '--parallel', '2',
                   '-a', bams_a,
                   '-b', bams_b])
    _check_files_testing(os.path.join(result_dir, 'testing'), os.path.join(out_dir, 'testing'), suffixes=['*.tsv'])
