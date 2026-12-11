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


def test_build_runs_sample_graphs_and_counting_in_parallel(spawn_start_method, tmpdir, monkeypatch):
    """--parallel builds the graphs of the samples and counts the samples in worker processes, with the same results"""
    import h5py
    import inspect
    from spladder import spladder

    data_dir = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data')
    bams = ','.join([os.path.join(data_dir, 'align', 'testcase_events_1_sample%i.bam' % (i + 1)) for i in range(4)])
    anno = os.path.join(str(tmpdir), 'anno.gtf')
    with open(os.path.join(data_dir, 'testcase_events.gtf')) as fh_in, open(anno, 'w') as fh_out:
        fh_out.write(fh_in.read())

    pools = []
    orig_pool = mp.Pool
    def _pool(*args, **kwargs):
        pools.append((inspect.stack()[1].function, kwargs.get('processes', args[0] if args else None)))
        return orig_pool(*args, **kwargs)
    monkeypatch.setattr(mp, 'Pool', _pool)

    outs = {}
    for par in ['1', '2']:
        outs[par] = os.path.join(str(tmpdir), 'out%s' % par)
        spladder.main(['spladder', 'build', '-a', anno, '-o', outs[par], '-b', bams, '--event-types', 'exon_skip', '--parallel', par])

    callers = [x[0] for x in pools]
    assert 'spladder' in callers and 'count_graph_coverage_wrapper' in callers
    assert all(x[1] == 2 for x in pools)

    for i in range(4):
        fn = os.path.join('spladder', 'genes_graph_conf3.testcase_events_1_sample%i.pickle' % (i + 1))
        with open(os.path.join(outs['1'], fn), 'rb') as f1, open(os.path.join(outs['2'], fn), 'rb') as f2:
            assert f1.read() == f2.read()
    fn = os.path.join('spladder', 'genes_graph_conf3.merge_graphs.count.hdf5')
    with h5py.File(os.path.join(outs['1'], fn), 'r') as c1, h5py.File(os.path.join(outs['2'], fn), 'r') as c2:
        assert set(c1.keys()) == set(c2.keys())
        for k in c1.keys():
            assert np.array_equal(c1[k][:], c2[k][:])
