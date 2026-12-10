""" This module contains helper functions to load the data needed for visualization"""

import copy
import pickle
import os
import h5py
import numpy as np
import re
import sys

from . import helpers as hp


def _get_gene_fname(outdir, confidence, merge, validate_sg):

    val_tag = ''
    if validate_sg:
        val_tag = '.validated'
    return os.path.join(outdir, 'spladder', 'genes_graph_conf%s.%s%s.pickle' % (confidence, merge, val_tag))


def get_gene_fname(options):

    return _get_gene_fname(options.outdir, options.confidence, options.merge, options.validate_sg)


def _get_event_fname(outdir, event_type, confidence, merge, suffix='pickle'):

    return os.path.join(outdir, '%s_%s_C%s.%s' % (merge, event_type, confidence, suffix))


def get_gene_names(outdir, confidence, merge, validate_sg, verbose):
    """Return the list of gene names used in this run"""

    gene_file = _get_gene_fname(outdir, confidence, merge, validate_sg)
    if not os.path.exists(gene_file):
        sys.stderr.write('ERROR: no splicing graphs found for merge strategy %s, confidence level %s%s (%s does not exist). Please check -M, -c and -V.\n' % (merge, confidence, ' and validated graphs' if validate_sg else '', gene_file))
        sys.exit(1)
    ### earlier versions cached names cut at the first '.' in <gene_file>.names.pickle
    gene_name_file = re.sub(r'.pickle$', '', gene_file) + '.gene_names.pickle'
    if not os.path.exists(gene_name_file) or os.path.getmtime(gene_name_file) < os.path.getmtime(gene_file):
        if verbose:
            print('Generating list of gene names for easy access')
        tmp_genes = load_genes(outdir, confidence, merge, validate_sg, verbose)
        gene_names = np.array([x.name for x in tmp_genes], dtype='str')
        pickle.dump(gene_names, open(gene_name_file, 'wb'), -1)
    else:
        gene_names = pickle.load(open(gene_name_file, 'rb'), encoding='latin1')

    return gene_names


def _strip_version(name):
    """remove a trailing version number, e.g., ENSG00000101412.13 -> ENSG00000101412"""

    return re.sub(r'\.[0-9]+$', '', name)


def find_gene_idx(gene_name, all_gene_names):
    """Return the index of gene_name in all_gene_names. Names are compared as given;
    if there is no exact match, they are compared without a trailing version number."""

    idx = np.where(all_gene_names == gene_name)[0]
    if idx.shape[0] == 0:
        idx = np.where(np.array([_strip_version(x) for x in all_gene_names]) == _strip_version(gene_name))[0]
    if idx.shape[0] == 0:
        sys.stderr.write('ERROR: provided gene ID "%s" could not be found, please check for correctness\n' % gene_name)
        sys.exit(1)
    if idx.shape[0] > 1:
        sys.stderr.write('ERROR: provided gene ID "%s" matches several genes (%s), please provide the full gene ID\n' % (gene_name, ', '.join(all_gene_names[idx])))
        sys.exit(1)

    return idx[0]


def load_genes(outdir, confidence, merge, validate_sg, verbose, idx=None):
    """This is a helper function to load the gene data from file"""

    gene_file = _get_gene_fname(outdir, confidence, merge, validate_sg)
    if verbose:
        print('loading annotation information from %s' % gene_file)
    (genes, _) = pickle.load(open(gene_file, 'rb'), encoding='latin1')
    if idx is not None:
        genes = genes[idx]

    return genes


### load a single event from file
def load_events(event_info, outdir, confidence, merge, verbose):
    """event_info: list of [event_type, event_idx] (0-based index into the event file)"""

    event_info = np.array(event_info, dtype='object').reshape((-1, 2))
    event_list = []
    for event_type in np.unique(event_info[:, 0]):
        event_file = _get_event_fname(outdir, event_type, confidence, merge)
        event_db_file = re.sub(r'.pickle$', '', event_file) + '.db.pickle'
        event_idx_file = re.sub(r'.pickle$', '', event_file) + '.idx.pickle'
        s_idx = np.where(event_info[:, 0] == event_type)[0]
        if not os.path.exists(event_file):
            sys.stderr.write('ERROR: no events of type %s found (%s does not exist)\n' % (event_type, event_file))
            sys.exit(1)
        if not os.path.exists(event_db_file) or os.path.getmtime(event_db_file) < os.path.getmtime(event_file):
            if verbose:
                print('Indexing event files for faster future access')
            events = pickle.load(open(event_file, 'rb'), encoding='latin1')
            out_db = open(event_db_file, 'wb')
            out_idx = open(event_idx_file, 'wb')
            offsets = []
            for o, obj in enumerate(events):
                if verbose and o > 0 and o % 1000 == 0:
                    sys.stdout.write('.')
                    if o % 10000 == 0:
                        sys.stdout.write('%i\n' % o)
                    sys.stdout.flush()
                offsets.append(out_db.tell())
                pickle.dump(obj, out_db, -1)
            pickle.dump(offsets, out_idx, -1)
            out_db.close()
            out_idx.close()
        offsets = pickle.load(open(event_idx_file, 'rb'))
        with open(event_db_file, 'rb') as events_handle:
            for e in s_idx:
                eidx = int(event_info[e, 1])
                if eidx < 0 or eidx >= len(offsets):
                    sys.stderr.write('ERROR: event %s.%i does not exist (there are %i events of this type)\n' % (event_type, eidx + 1, len(offsets)))
                    sys.exit(1)
                events_handle.seek(offsets[eidx], 0)
                event_list.append(pickle.load(events_handle))

    return event_list


def get_event_ids_from_gene(gene_id, event_type, outdir, confidence, merge):
    """Return the indices of all confirmed events of the given type in gene gene_id"""

    eids = []
    fname = _get_event_fname(outdir, event_type, confidence, merge, suffix='counts.hdf5')
    if not os.path.exists(fname):
        return eids
    IN = h5py.File(fname, 'r')
    if 'conf_idx' in IN and IN['conf_idx'].shape[0] > 0:
        cidx = IN['conf_idx'][:]
        gidx = np.where(IN['gene_idx'][:] == gene_id)[0]
        eids.extend(np.intersect1d(cidx, gidx))
    IN.close()

    return eids


def get_seg_counts(gid, outdir, confidence, merge, validate_sg):

    fname = re.sub(r'.pickle$', '.count.hdf5', _get_gene_fname(outdir, confidence, merge, validate_sg))
    IN = h5py.File(fname, 'r')
    ### read only the rows of this gene (indices are sorted)
    idx = np.where(IN['gene_ids_edges'][:].ravel() == gid)[0]
    if idx.shape[0] > 0:
        edges = IN['edges'][idx, :]
        edge_idx = IN['edge_idx'][idx].astype('int')
    else:
        edges = np.zeros((0, IN['edges'].shape[1]))
        edge_idx = np.zeros((0,), dtype='int')
    idx = np.where(IN['gene_ids_segs'][:].ravel() == gid)[0]
    segments = IN['segments'][idx, :]
    samples = hp.decodeUTF8(IN['samples'][:])
    IN.close()

    return (segments, edges, edge_idx, samples)
