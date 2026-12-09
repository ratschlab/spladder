import numpy as np
import pickle
import h5py
import sys
import os

if __package__ is None:
    __package__ = 'modules.alt_splice'

from ..utils import *
from ..helpers import *

def quantify_mult_exon_skip(event, gene, counts_segments, counts_edges):

    cov = np.zeros((2, ), dtype='float')

    sg = gene.splicegraph
    segs = gene.segmentgraph

    seg_lens = segs.segments[1, :] - segs.segments[0, :]
    seg_shape = segs.seg_edges.shape[0]
    order = 'C'
    offset = 0

    ### find exons corresponding to event
    idx_exon_pre  = np.where((sg.vertices[0, :] == event.exons2[0, 0]) & (sg.vertices[1, :] == event.exons2[0, 1]))[0]
    idx_exon_aft  = np.where((sg.vertices[0, :] == event.exons2[-1, 0]) & (sg.vertices[1, :] == event.exons2[-1, 1]))[0]
    seg_exons = []
    for i in range(1, event.exons2.shape[0] - 1):
        tmp = np.where((sg.vertices[0, :] == event.exons2[i, 0]) & (sg.vertices[1, :] == event.exons2[i, 1]))[0]
        seg_exons.append(np.where(segs.seg_match[tmp, :])[1])
    
    ### find segments corresponding to exons
    seg_exon_pre = np.sort(np.where(segs.seg_match[idx_exon_pre, :])[1])
    seg_exon_aft = np.sort(np.where(segs.seg_match[idx_exon_aft, :])[1])

    seg_exons_u = np.sort(np.unique([x for sublist in seg_exons for x in sublist]))

    ### inner exons_cov
    cov[0] = np.sum(counts_segments[seg_exons_u] * seg_lens[seg_exons_u]) / np.sum(seg_lens[seg_exons_u])

    ### check intron confirmation as sum of valid intron scores
    ### intron score is the number of reads confirming this intron
    # exon_pre_exon_conf
    idx1 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon_pre[-1], seg_exons[0][0]], seg_shape, order=order) + offset)[0]
    if len(idx1.shape) > 0 and idx1.shape[0] > 0:
        cov[0] += counts_edges[idx1[0], 1]
    # exon_exon_aft_conf
    idx2 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exons[-1][-1], seg_exon_aft[0]], seg_shape, order=order) + offset)[0]
    if len(idx2.shape) > 0 and idx2.shape[0] > 0:
        cov[0] += counts_edges[idx2[0], 1]
    # exon_pre_exon_aft_conf
    idx3 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon_pre[-1], seg_exon_aft[0]], seg_shape, order=order) + offset)[0]
    if len(idx3.shape) > 0 and idx3.shape[0] > 0:
        cov[1] = counts_edges[idx3[0], 1]
    for i in range(len(seg_exons) - 1):
        # sum_inner_exon_conf
        idx4 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exons[i][-1], seg_exons[i+1][0]], seg_shape, order=order) + offset)[0]
        if len(idx4.shape) > 0 and idx4.shape[0] > 0:
            cov[0] += counts_edges[idx4[0], 1]

    return cov


def quantify_intron_retention(event, gene, counts_segments, counts_edges, counts_seg_pos):

    cov = np.zeros((2, ), dtype='float')
    sg = gene.splicegraph
    segs = gene.segmentgraph

    seg_lens = segs.segments[1, :] - segs.segments[0, :]
    seg_shape = segs.seg_edges.shape
    order = 'C'
    offset = 0

    ### find exons corresponding to event
    idx_exon1  = np.where((sg.vertices[0, :] == event.exons1[0, 0]) & (sg.vertices[1, :] == event.exons1[0, 1]))[0]
    idx_exon2  = np.where((sg.vertices[0, :] == event.exons1[1, 0]) & (sg.vertices[1, :] == event.exons1[1, 1]))[0]

    ### find segments corresponding to exons
    seg_exon1 = np.sort(np.where(segs.seg_match[idx_exon1, :])[1])
    seg_exon2 = np.sort(np.where(segs.seg_match[idx_exon2, :])[1])
    seg_all = np.arange(seg_exon1[0], seg_exon2[-1])

    seg_intron = np.setdiff1d(seg_all, seg_exon1)
    seg_intron = np.setdiff1d(seg_intron, seg_exon2)
    assert(seg_intron.shape[0] > 0)

    ### compute exon coverages as mean of position wise coverage
    # intron_cov
    cov[0] = np.sum(counts_segments[seg_intron] * seg_lens[seg_intron]) / np.sum(seg_lens[seg_intron])

    ### check intron confirmation as sum of valid intron scores
    ### intron score is the number of reads confirming this intron
    # intron conf
    idx = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon1[-1], seg_exon2[0]], seg_shape, order=order) + offset)[0]
    cov[1] = counts_edges[idx, 1]

    return cov


def quantify_exon_skip(event, gene, counts_segments, counts_edges):

    cov = np.zeros((2, ), dtype='float')
    sg = gene.splicegraph
    segs = gene.segmentgraph

    seg_lens = segs.segments[1, :] - segs.segments[0, :]
    seg_shape = segs.seg_edges.shape
    order = 'C'
    offset = 0

    ### find exons corresponding to event
    idx_exon_pre = np.where((sg.vertices[0, :] == event.exons2[0, 0]) & (sg.vertices[1, :] == event.exons2[0, 1]))[0]
    idx_exon = np.where((sg.vertices[0, :] == event.exons2[1, 0]) & (sg.vertices[1, :] == event.exons2[1, 1]))[0]
    idx_exon_aft = np.where((sg.vertices[0, :] == event.exons2[2, 0]) & (sg.vertices[1, :] == event.exons2[2, 1]))[0]

    ### find segments corresponding to exons
    seg_exon_pre = np.sort(np.where(segs.seg_match[idx_exon_pre, :])[1])
    seg_exon_aft = np.sort(np.where(segs.seg_match[idx_exon_aft, :])[1])
    seg_exon = np.sort(np.where(segs.seg_match[idx_exon, :])[1])

    # get inner exon cov
    cov[0] = np.sum(counts_segments[seg_exon] * seg_lens[seg_exon]) /np.sum(seg_lens[seg_exon])

    ### check intron confirmation as sum of valid intron scores
    ### intron score is the number of reads confirming this intron
    # exon_pre_exon_conf
    idx1 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon_pre[-1], seg_exon[0]], seg_shape, order=order) + offset)[0]
    cov[0] += counts_edges[idx1, 1]
    # exon_exon_aft_conf
    idx2 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon[-1], seg_exon_aft[0]], seg_shape, order=order) + offset)[0]
    cov[0] += counts_edges[idx2, 1]
    # exon_pre_exon_aft_conf
    idx3 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon_pre[-1], seg_exon_aft[0]], seg_shape, order=order) + offset)[0]
    cov[1] = counts_edges[idx3, 1]

    return cov


def quantify_alt_prime(event, gene, counts_segments, counts_edges):

    cov = np.zeros((2, ), dtype='float')

    sg = gene.splicegraph
    segs = gene.segmentgraph

    seg_lens = segs.segments[1, :] - segs.segments[0, :]
    seg_shape = segs.seg_edges.shape[0]

    ### find exons corresponding to event
    idx_exon11 = np.where((sg.vertices[0, :] == event.exons1[0, 0]) & (sg.vertices[1, :] == event.exons1[0, 1]))[0]
    if idx_exon11.shape[0] == 0:
        segs_exon11 = np.where((segs.segments[0, :] >= event.exons1[0, 0]) & (segs.segments[1, :] <= event.exons1[0, 1]))[0]
    else:
        segs_exon11 = np.where(segs.seg_match[idx_exon11, :])[1]
    idx_exon12 = np.where((sg.vertices[0, :] == event.exons1[1, 0]) & (sg.vertices[1, :] == event.exons1[1, 1]))[0]
    if idx_exon12.shape[0] == 0:
        segs_exon12 = np.where((segs.segments[0, :] >= event.exons1[1, 0]) & (segs.segments[1, :] <= event.exons1[1, 1]))[0]
    else:
        segs_exon12 = np.where(segs.seg_match[idx_exon12, :])[1]
    idx_exon21 = np.where((sg.vertices[0, :] == event.exons2[0, 0]) & (sg.vertices[1, :] == event.exons2[0, 1]))[0]
    if idx_exon21.shape[0] == 0:
        segs_exon21 = np.where((segs.segments[0, :] >= event.exons2[0, 0]) & (segs.segments[1, :] <= event.exons2[0, 1]))[0]
    else:
        segs_exon21 = np.where(segs.seg_match[idx_exon21, :])[1]
    idx_exon22 = np.where((sg.vertices[0, :] == event.exons2[1, 0]) & (sg.vertices[1, :] == event.exons2[1, 1]))[0]
    if idx_exon22.shape[0] == 0:
        segs_exon22 = np.where((segs.segments[0, :] >= event.exons2[1, 0]) & (segs.segments[1, :] <= event.exons2[1, 1]))[0]
    else:
        segs_exon22 = np.where(segs.seg_match[idx_exon22, :] > 0)[1]

    assert(segs_exon11.shape[0] > 0)
    assert(segs_exon12.shape[0] > 0)
    assert(segs_exon21.shape[0] > 0)
    assert(segs_exon22.shape[0] > 0)

    if np.all(segs_exon11 == segs_exon21):
        seg_diff = np.setdiff1d(segs_exon12, segs_exon22)
        if seg_diff.shape[0] == 0:
            seg_diff = np.setdiff1d(segs_exon22, segs_exon12)
    elif np.all(segs_exon12 == segs_exon22):
        seg_diff = np.setdiff1d(segs_exon11, segs_exon21)
        if seg_diff.shape[0] == 0:
            seg_diff = np.setdiff1d(segs_exon21, segs_exon11)
    else:
        print("ERROR: both exons differ in alt prime event in verify_alt_prime", file=sys.stderr)
        sys.exit(1)

    # exon_diff_cov
    if seg_diff in segs_exon11 or seg_diff in segs_exon12:
        cov[0] += np.sum(counts_segments[seg_diff] * seg_lens[seg_diff]) / np.sum(seg_lens[seg_diff])
    elif seg_diff in segs_exon21 or seg_diff in segs_exon22:
        cov[1] += np.sum(counts_segments[seg_diff] * seg_lens[seg_diff]) / np.sum(seg_lens[seg_diff])
    else:
        raise Exception('differential segment not part of any other segment')
    
    ### check intron confirmations as sum of valid intron scores
    ### intron score is the number of reads confirming this intron
    # intron1_conf 
    idx = np.where(counts_edges[:, 0] == np.ravel_multi_index([segs_exon11[-1], segs_exon12[0]], seg_shape))[0]
    assert(idx.shape[0] > 0)
    cov[0] += counts_edges[idx, 1]
    # intron2_conf 
    idx = np.where(counts_edges[:, 0] == np.ravel_multi_index([segs_exon21[-1], segs_exon22[0]], seg_shape))[0]
    assert(idx.shape[0] > 0)
    cov[1] += counts_edges[idx, 1]

    return cov


def quantify_mutex_exons(event, gene, counts_segments, counts_edges):

    sg = gene.splicegraph
    segs = gene.segmentgraph

    seg_lens = segs.segments[1, :] - segs.segments[0, :]
    seg_shape = segs.seg_edges.shape[0]
    order = 'C'
    offset = 0

    ### find exons corresponding to event
    idx_exon_pre  = np.where((sg.vertices[0, :] == event.exons1[0, 0]) & (sg.vertices[1, :] == event.exons1[0, 1]))[0]
    idx_exon_aft  = np.where((sg.vertices[0, :] == event.exons1[-1, 0]) & (sg.vertices[1, :] == event.exons1[-1, 1]))[0]
    idx_exon1  = np.where((sg.vertices[0, :] == event.exons1[1, 0]) & (sg.vertices[1, :] == event.exons1[1, 1]))[0]
    idx_exon2  = np.where((sg.vertices[0, :] == event.exons2[1, 0]) & (sg.vertices[1, :] == event.exons2[1, 1]))[0]
    
    ### find segments corresponding to exons
    seg_exon_pre = np.sort(np.where(segs.seg_match[idx_exon_pre, :])[1])
    seg_exon_aft = np.sort(np.where(segs.seg_match[idx_exon_aft, :])[1])
    seg_exon1 = np.sort(np.where(segs.seg_match[idx_exon1, :])[1])
    seg_exon2 = np.sort(np.where(segs.seg_match[idx_exon2, :])[1])

    # exon1 cov
    cov[0] = np.sum(counts_segments[seg_exon1] * seg_lens[seg_exon1]) / np.sum(seg_lens[seg_exon1])
    # exon2 cov
    cov[1] = np.sum(counts_segments[seg_exon2] * seg_lens[seg_exon2]) / np.sum(seg_lens[seg_exon2])

    ### check intron confirmation as sum of valid intron scores
    ### intron score is the number of reads confirming this intron
    # exon_pre_exon1_conf
    idx1 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon_pre[-1], seg_exon1[0]], seg_shape, order=order) + offset)[0]
    if len(idx1.shape) > 0 and idx1.shape[0] > 0:
        cov[0] += counts_edges[idx1[0], 1]
    # exon_pre_exon2_conf
    idx2 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon_pre[-1], seg_exon2[0]], seg_shape, order=order) + offset)[0]
    if len(idx2.shape) > 0 and idx2.shape[0] > 0:
        cov[1] += counts_edges[idx2[0], 1]
    # exon1_exon_aft_conf
    idx3 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon1[-1], seg_exon_aft[0]], seg_shape, order=order) + offset)[0]
    if len(idx3.shape) > 0 and idx3.shape[0] > 0:
        cov[0] += counts_edges[idx3[0], 1]
    # exon2_exon_aft_conf
    idx4 = np.where(counts_edges[:, 0] == np.ravel_multi_index([seg_exon2[-1], seg_exon_aft[0]], seg_shape, order=order) + offset)[0]
    if len(idx4.shape) > 0 and idx4.shape[0] > 0:
        cov[1] += counts_edges[idx4[0], 1]

    return cov


def quantify_from_counted_events(event_fn, sample_idx1=None, sample_idx2=None, event_type=None, options=None, out_fn=None, gen_event_ids=False, high_mem=False):

    ### read count_data from event HDF5
    if high_mem:
        IN = h5py.File(event_fn, 'r', driver='core', backing_store=False)
    else:
        IN = h5py.File(event_fn, 'r')
    
    ### get indices of confident events
    conf_idx = IN['conf_idx'][:].astype('int')
    if 'filter_idx' in IN:
        event_idx = IN['filter_idx'][:].astype('int')
    else:
        event_idx = conf_idx.copy()
    event_features = decodeUTF8(IN['event_features'][:])

    ### get event features we need to include for counting
    if event_type == 'exon_skip':
        fidx0i = [np.where(event_features == 'e1e3_conf')[0]]
        fidx1i = [np.where(event_features == 'e1e2_conf')[0], np.where(event_features == 'e2e3_conf')[0]] 
    elif event_type == 'intron_retention':
        fidx0i = [np.where(event_features == 'e1e3_conf')[0]]
        fidx1i = []
    elif event_type in ['alt_3prime', 'alt_5prime']:
        fidx0i = [np.where(event_features == 'e1e3_conf')[0]]
        fidx1i = [np.where(event_features == 'e2_conf')[0]]
    elif event_type == 'mult_exon_skip':
        fidx0i = [np.where(event_features == 'e1e3_conf')[0]]
        fidx1i = [np.where(event_features == 'e1e2_conf')[0], np.where(event_features == 'e2e3_conf')[0], np.where(event_features == 'sum_e2_conf')[0]] 
    elif event_type == 'mutex_exons':
        fidx0i = [np.where(event_features == 'e1e2_conf')[0], np.where(event_features == 'e2e4_conf')[0]]
        fidx1i = [np.where(event_features == 'e1e3_conf')[0], np.where(event_features == 'e3e4_conf')[0]] 
    else:
        raise ValueError('Event type %s either not known or not implemented for testing yet' % event_type)

    ### init coverage matrix
    cov = [np.zeros((conf_idx.shape[0], sample_idx1.shape[0] + sample_idx2.shape[0]), dtype='float'), np.zeros((conf_idx.shape[0], sample_idx1.shape[0] + sample_idx2.shape[0]), dtype='float')]

    ### tackle unsorted input
    sidx1 = np.argsort(sample_idx1)
    sidx2 = np.argsort(sample_idx2)
    ridx1 = np.argsort(sidx1)
    ridx2 = np.argsort(sidx2)
    sample_idx1 = sample_idx1[sidx1]
    sample_idx2 = sample_idx2[sidx2]
    idx1_len = sample_idx1.shape[0]

    ### get counts for introns
    if options.verbose:
        print('Collecting intron confirmation values')
    cnt1 = []
    cnt2 = []
    for f in fidx0i:
        cnt1.append(IN['event_counts'][sample_idx1, f[0], :][:, conf_idx].T)
        cnt2.append(IN['event_counts'][sample_idx2, f[0], :][:, conf_idx].T)
        #cov[0][:, :idx1_len] += IN['event_counts'][sample_idx1, f[0], :][:, conf_idx].T
        #cov[0][:, idx1_len:] += IN['event_counts'][sample_idx2, f[0], :][:, conf_idx].T
    if len(fidx0i) > 0:
        cov[0][:, :idx1_len] += np.array(cnt1).min(axis=0)
        cov[0][:, idx1_len:] += np.array(cnt2).min(axis=0)
    cnt1 = []
    cnt2 = []
    for f in fidx1i:
        #cov[1][:, :idx1_len] += IN['event_counts'][sample_idx1, f[0], :][:, conf_idx].T
        #cov[1][:, idx1_len:] += IN['event_counts'][sample_idx2, f[0], :][:, conf_idx].T
        cnt1.append(IN['event_counts'][sample_idx1, f[0], :][:, conf_idx].T)
        cnt2.append(IN['event_counts'][sample_idx2, f[0], :][:, conf_idx].T)
    if len(fidx1i) > 0:
        cov[1][:, :idx1_len] += np.array(cnt1).min(axis=0)
        cov[1][:, idx1_len:] += np.array(cnt2).min(axis=0)
    del cnt1, cnt2

    ### get psi values
    psi = np.c_[IN['psi'][:, conf_idx][sample_idx1, :].T, IN['psi'][:, conf_idx][sample_idx2, :].T]

    ### get sample list
    samples1 = decodeUTF8(IN['samples'][:][sample_idx1])
    cov[0][:, :idx1_len] = cov[0][:, :idx1_len]
    cov[1][:, :idx1_len] = cov[1][:, :idx1_len]
    samples2 = decodeUTF8(IN['samples'][:][sample_idx2])
    cov[0][:, idx1_len:] = cov[0][:, idx1_len:]
    cov[1][:, idx1_len:] = cov[1][:, idx1_len:]
    
    ## re-establish the original sorting
    samples = np.r_[samples1[ridx1], samples2[ridx2]]
    cov[0][:, :idx1_len] = cov[0][:, :idx1_len][:, ridx1]
    cov[0][:, idx1_len:] = cov[0][:, idx1_len:][:, ridx2]
    cov[1][:, :idx1_len] = cov[1][:, :idx1_len][:, ridx1]
    cov[1][:, idx1_len:] = cov[1][:, idx1_len:][:, ridx2]

    if samples[0].endswith('npz'):
        samples = np.array([re.sub(r'.[nN][pP][zZ]$', '', x) for x in samples])

    ### get list of event IDs - we will use these to make event forms unique
    event_ids = None
    if gen_event_ids:
        event_ids = get_event_ids(IN, event_type, conf_idx, options)

    ### get gene index
    gene_idx = IN['gene_idx'][:].astype('int')
    ### only keep confident events
    gene_idx = gene_idx[conf_idx]

    IN.close()

    ### round to the closest int
    cov[0] = np.floor(cov[0])
    cov[1] = np.floor(cov[1])

    return (cov, psi, gene_idx, event_idx, event_ids, samples)


def get_event_ids(IN, event_type, event_idx, options):

    if options.verbose:
        print('Constructing event IDs')
    
    gene_idx = IN['gene_idx'][:].astype('int')
    gene_chr = IN['gene_chr'][:][gene_idx][event_idx]
    event_pos = IN['event_pos'][:][event_idx, :].astype('str')
    if event_type in ['exon_skip', 'mult_exon_skip']:
        tmp1 = np.c_[gene_chr, event_pos[:, [0, 1, 3, 4]]]
        tmp2 = np.c_[gene_chr, event_pos]
    elif event_type == 'intron_retention':
        tmp1 = np.c_[gene_chr, event_pos[:, [1, 2]]]
        tmp2 = np.c_[gene_chr, event_pos]
    elif event_type in ['alt_3prime', 'alt_5prime']:
        tmp1 = np.c_[gene_chr, event_pos[:, [0, 1, 6, 7]]]
        tmp2 = np.c_[gene_chr, event_pos[:, [2, 3, 4, 5]]]
    elif event_type == 'mutex_exons':
        tmp1 = np.c_[gene_chr, event_pos[:, [0, 1, 3]]]
        tmp2 = np.c_[gene_chr, event_pos[:, [0, 2, 3]]]
    else:
        raise ValueError('Event type %s either not known or not implemented for testing yet' % event_type)

    event_ids0 = np.array([':'.join(tmp1[i, :]) for i in range(tmp1.shape[0])], dtype='str')
    event_ids1 = np.array([':'.join(tmp2[i, :]) for i in range(tmp2.shape[0])], dtype='str')
    del tmp1, tmp2
            
    return [event_ids0, event_ids1]

