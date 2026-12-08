import glob
import os
import pickle
import types

import numpy as np
import pytest

from spladder import merge
from spladder import spladder as spladder_main
from spladder.classes.gene import Gene
from spladder.classes.splicegraph import Splicegraph


def _gene(name, start, transcripts):
    """gene with one splice graph built from transcripts (lists of [start, end] exons)"""
    stop = max(e[1] for t in transcripts for e in t)
    g = Gene(name=name, start=start, stop=stop, chr='1', strand='+', source='x')
    for t_idx, t in enumerate(transcripts):
        g.transcripts.append('%s.%i' % (name, t_idx))
        for e in t:
            g.add_exon(np.array(e), idx=t_idx)
    g.splicegraph = Splicegraph(g)
    return g


def _store(outdir, tag, genes):
    os.makedirs(os.path.join(outdir, 'spladder'), exist_ok=True)
    genes = np.array(genes, dtype='object')
    for g in genes:
        g.to_sparse()
    fn = os.path.join(outdir, 'spladder', 'genes_graph_conf3.%s.pickle' % tag)
    with open(fn, 'wb') as fh:
        pickle.dump((genes, {}), fh, -1)
    return fn


def _load(fn):
    with open(fn, 'rb') as fh:
        genes, _ = pickle.load(fh)
    for g in genes:
        g.from_sparse()
    return {g.name: g for g in genes}


def _exons(g):
    return sorted(map(tuple, g.splicegraph.vertices.T.tolist()))


def _options(outdir, **kwargs):
    opts = dict(outdir=str(outdir), confidence=3, merge='merge_graphs', validate_sg=False,
                chunked_merge=[], chunksize=10, verbose=False, do_merge_all=False)
    opts.update(kwargs)
    return types.SimpleNamespace(**opts)


A = [[100, 200], [300, 400]]
B = [[100, 200], [500, 600]]
C = [[100, 200], [700, 800]]


def test_merge_all_includes_merge_bams_graph(tmp_path):
    _store(tmp_path, 's1', [_gene('g1', 100, [A])])
    _store(tmp_path, 's2', [_gene('g1', 100, [B])])
    ### pooled evidence of all alignments found an exon that no single sample had
    _store(tmp_path, 'merge_bams', [_gene('g1', 100, [C])])

    merge.run_merge(['s1', 's2'], _options(tmp_path, merge='merge_all'))
    genes = _load(os.path.join(tmp_path, 'spladder', 'genes_graph_conf3.merge_all.pickle'))
    assert _exons(genes['g1']) == [(100, 200), (300, 400), (500, 600), (700, 800)]

    ### merge_graphs does not use it
    merge.run_merge(['s1', 's2'], _options(tmp_path))
    genes = _load(os.path.join(tmp_path, 'spladder', 'genes_graph_conf3.merge_graphs.pickle'))
    assert _exons(genes['g1']) == [(100, 200), (300, 400), (500, 600)]


def test_merge_genes_missing_from_first_graph(tmp_path):
    ### g2 sorts after all genes of the first graph, g0 before
    _store(tmp_path, 's1', [_gene('g1', 100, [A])])
    _store(tmp_path, 's2', [_gene('g0', 5000, [[[5000, 5100], [5200, 5300]]]),
                            _gene('g1', 100, [B]),
                            _gene('g2', 9000, [[[9000, 9100], [9200, 9300]]])])

    merge.run_merge(['s1', 's2'], _options(tmp_path))
    genes = _load(os.path.join(tmp_path, 'spladder', 'genes_graph_conf3.merge_graphs.pickle'))
    assert sorted(genes) == ['g0', 'g1', 'g2']
    assert _exons(genes['g1']) == [(100, 200), (300, 400), (500, 600)]
    assert _exons(genes['g2']) == [(9000, 9100), (9200, 9300)]


@pytest.mark.parametrize('merge_strat', ['merge_graphs', 'merge_all'])
def test_chunked_merge_tree(tmp_path, merge_strat):
    ### 5 samples, chunksize 2: level 1 merges [0,2) [2,4) [4,5), level 2 merges the 3 chunks
    ### in [0,2) [2,3), level 3 merges the remaining 2
    samples = ['s%i' % i for i in range(5)]
    exons = [[[100, 200], [300 + 100 * i, 350 + 100 * i]] for i in range(5)]
    for s, e in zip(samples, exons):
        _store(tmp_path, s, [_gene('g1', 100, [e])])
    if merge_strat == 'merge_all':
        _store(tmp_path, 'merge_bams', [_gene('g1', 100, [C])])

    calls = [(1, 3, 0, 2), (1, 3, 2, 4), (1, 3, 4, 6), (2, 3, 0, 2), (2, 3, 2, 4), (3, 3, 0, 2)]
    for c in calls:
        merge.run_merge(samples, _options(tmp_path, merge=merge_strat, chunksize=2, chunked_merge=[[str(x) for x in c]]))

    genes = _load(os.path.join(tmp_path, 'spladder', 'genes_graph_conf3.%s.pickle' % merge_strat))
    expected = sorted(set([(100, 200)] + [tuple(e[1]) for e in exons] + ([(700, 800)] if merge_strat == 'merge_all' else [])))
    assert _exons(genes['g1']) == expected


@pytest.mark.parametrize('chunk,chunksize', [((0, 1, 0, 10), 10), ((2, 1, 0, 10), 10), ((1, 2, 5, 5), 10),
                                             ((1, 2, 20, 30), 10), ((1, 2, 0), 10),
                                             ((1, 1, 1, 2), 10), ((1, 1, 0, 2), 1)])
def test_chunked_merge_invalid_arguments(tmp_path, chunk, chunksize):
    ### invalid numbers; last level not covering all graphs; last level larger than chunksize
    _store(tmp_path, 's1', [_gene('g1', 100, [A])])
    _store(tmp_path, 's2', [_gene('g1', 100, [B])])
    with pytest.raises(SystemExit):
        merge.run_merge(['s1', 's2'], _options(tmp_path, chunksize=chunksize, chunked_merge=[[str(x) for x in chunk]]))
    assert not os.path.exists(os.path.join(tmp_path, 'spladder', 'genes_graph_conf3.merge_graphs.pickle'))


def test_chunked_merge_end_to_end(tmp_path):
    """chunked merge over two levels gives the same graph as a direct merge; intermediate
    levels stop after merging, also with --validate-sg and event extraction"""
    data_dir = os.path.join(os.path.dirname(__file__), 'testcase_events', 'data')
    anno = os.path.join(str(tmp_path), 'anno.gtf')
    with open(os.path.join(data_dir, 'testcase_events_spladder.gtf')) as fh_in, open(anno, 'w') as fh_out:
        fh_out.write(fh_in.read())
    bams = [os.path.join(data_dir, 'align', 'testcase_events_1_sample%i.bam' % i) for i in range(1, 5)]
    common = ['-a', anno, '--readlen', '50', '--event-types', 'exon_skip']

    out = os.path.join(str(tmp_path), 'out')
    for b in bams:
        spladder_main.main(['spladder', 'build', '-o', out, '-b', b, '--merge-strat', 'single', '--no-extract-ase', '--no-quantify-graph'] + common)
    for start in (0, 2):
        spladder_main.main(['spladder', 'build', '-o', out, '-b', ','.join(bams), '--chunksize', '2', '--validate-sg',
                            '--chunked-merge', '1', '2', str(start), str(start + 2)] + common)
    assert not os.path.exists(os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.pickle'))
    assert len(glob.glob(os.path.join(out, 'merge_graphs_*'))) == 0
    spladder_main.main(['spladder', 'build', '-o', out, '-b', ','.join(bams), '--chunksize', '2', '--no-extract-ase', '--no-quantify-graph',
                        '--chunked-merge', '2', '2', '0', '2'] + common)

    out_direct = os.path.join(str(tmp_path), 'direct')
    spladder_main.main(['spladder', 'build', '-o', out_direct, '-b', ','.join(bams), '--no-extract-ase', '--no-quantify-graph'] + common)

    chunked = _load(os.path.join(out, 'spladder', 'genes_graph_conf3.merge_graphs.pickle'))
    direct = _load(os.path.join(out_direct, 'spladder', 'genes_graph_conf3.merge_graphs.pickle'))
    assert sorted(chunked) == sorted(direct)
    for name in direct:
        assert _exons(chunked[name]) == _exons(direct[name])
        sg1, sg2 = chunked[name].splicegraph, direct[name].splicegraph
        assert np.array_equal(sg1.edges, sg2.edges)
        assert np.array_equal(chunked[name].edge_count, direct[name].edge_count)
