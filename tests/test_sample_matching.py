import os

import h5py
import numpy as np
import pytest

from spladder import settings
from spladder.spladder import parse_options
from spladder.spladder_test import _get_gene_expression


STORED_SAMPLES = ['a1', 'a2', 'b1', 'b2']


@pytest.fixture
def gene_exp_file(tmpdir):
    fname = os.path.join(str(tmpdir), 'genes.gene_exp.hdf5')
    with h5py.File(fname, 'w') as OUT:
        # gene x sample count matrix; column j holds value j to make the mapping visible
        OUT.create_dataset(name='raw_count', data=np.tile(np.arange(len(STORED_SAMPLES)), (3, 1)))
        OUT.create_dataset(name='samples', data=np.array(STORED_SAMPLES, dtype='|S10'))
        OUT.create_dataset(name='gene_ids', data=np.array(['g1', 'g2', 'g3'], dtype='|S10'))
        OUT.create_dataset(name='gene_symbols', data=np.array(['s1', 's2', 's3'], dtype='|S10'))
    return fname


def _opts():
    class O:
        non_alt_norm = False
    return O()


def test_gene_expression_subset_follows_condition_order(gene_exp_file):
    counts, samples, idx, _, _ = _get_gene_expression(_opts(), gene_exp_file, sample_subset=np.array(['b2', 'a1', 'b1']))

    assert list(samples) == ['b2', 'a1', 'b1']
    assert list(idx) == [3, 0, 2]
    assert list(counts[0, :]) == [3, 0, 2]


def test_gene_expression_unknown_condition_sample_is_an_error(gene_exp_file, capsys):
    # previously the unknown name was dropped silently, shifting b1 into condition A
    with pytest.raises(SystemExit):
        _get_gene_expression(_opts(), gene_exp_file, sample_subset=np.array(['a1', 'a2', 'a3_typo', 'b1', 'b2']))
    assert 'a3_typo' in capsys.readouterr().err


def test_gene_expression_sample_listed_twice_is_an_error(gene_exp_file, capsys):
    with pytest.raises(SystemExit):
        _get_gene_expression(_opts(), gene_exp_file, sample_subset=np.array(['a1', 'a2', 'a2', 'b1']))
    assert 'a2' in capsys.readouterr().err


def _parse_test_args(tmpdir, cond_a, cond_b):
    _, options = parse_options(['spladder', 'test', '-o', str(tmpdir), '-a', cond_a, '-b', cond_b])
    return settings.parse_args(options, identity='test')


def test_condition_list_file_with_single_sample(tmpdir):
    fa = os.path.join(str(tmpdir), 'condA.txt')
    fb = os.path.join(str(tmpdir), 'condB.txt')
    with open(fa, 'w') as fh:
        fh.write('/data/sampleA1.bam\n')
    with open(fb, 'w') as fh:
        fh.write('/data/sampleB1.bam\n/data/sampleB2.bam\n')

    options = _parse_test_args(tmpdir, fa, fb)

    assert options.conditionA == ['sampleA1']
    assert options.conditionB == ['sampleB1', 'sampleB2']


def test_condition_sample_names_match_build_sample_names(tmpdir):
    # build derives sample names from alignment file names; test mode must derive the same names
    d = str(tmpdir)
    fnames = [os.path.join(d, x) for x in ['s1.bam', 's2.BAM', 's3.cram', 's4.hdf5', 's5.npz']]
    for f in fnames + [os.path.join(d, 's1.bam.bai'), os.path.join(d, 's2.BAM.bai'), os.path.join(d, 's3.cram.crai'), os.path.join(d, 'anno.gtf')]:
        open(f, 'w').close()
    _, build_opts = parse_options(['spladder', 'build', '-o', d, '-a', os.path.join(d, 'anno.gtf'), '-b', ','.join(fnames)])
    build_opts = settings.parse_args(build_opts)

    options = _parse_test_args(tmpdir, ','.join(fnames[:2]), ','.join(fnames[2:]))

    assert options.conditionA + options.conditionB == list(build_opts.samples)
