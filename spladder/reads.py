import pysam
import re
import numpy as np
import scipy.sparse
import copy
import time
import h5py
import uuid

from collections import defaultdict

if __package__ is None:
    __package__ = 'modules'

from .utils import *
from .init import *

def get_reads(fname, chr_name, start, stop, strand=None, filter=None, mapped=True, spliced=True, var_aware=None, collapse=False, primary_only=False, no_mm=False, mm_tag='NM', cram_ref=None, unoriented_both=False):
    """Spliced alignments with XS tag count towards the intron list of that strand
    (introns_p / introns_m). Alignments without XS tag count towards introns_p and,
    if unoriented_both is set, also towards introns_m."""
    
    if not re.search(r'\.[bB][aA][mM]$', fname) is None:
        infile = pysam.AlignmentFile(fname, 'rb')
    elif not re.search(r'\.[cC][rR][aA][mM]$', fname) is None:
        infile = pysam.AlignmentFile(fname, 'rc', reference_filename=cram_ref, ignore_truncation=True)
    else:
        sys.stderr.write('Error: Unknown input alignment format for: %s\n' % fname)

    ### vectors to build sparse matrix
    i = []
    j = []

    read_cnt = 0
    introns_p = defaultdict(int)
    introns_m = defaultdict(int)

    if collapse:
        read_matrix = np.zeros((1, stop - start), dtype='int')
    else:
        read_matrix = scipy.sparse.coo_matrix((np.ones(0), ([], [])), shape = (0, stop - start), dtype='bool')

    length = stop - start

    #print >> sys.stderr, 'querying %s:%i-%i' % (chr_name, start, stop)
    ### TODO THIS IS A HACK
    if chr_name == 'MT':
        return (read_matrix, np.zeros(shape=(0, 3), dtype='uint32'), np.zeros(shape=(0, 3), dtype='uint32'))

    if infile.gettid(chr_name) > -1:
        ### pysam query is zero based in position (results are as well), all intervals are pythonic half open
        for read in infile.fetch(chr_name, start, stop, until_eof=True):
            
            ### check if we skip this read
            if filter_read(read, filter, spliced, mapped, strand, primary_only, var_aware, no_mm, mm_tag=mm_tag):
                continue

            tags = dict(read.tags)
            curr_read_stranded = ('XS' in tags)
            is_minus = False
            if curr_read_stranded:
                is_minus = (tags['XS'] == '-')
 
            ### get introns and covergae
            # cigar operations: 
            #   0 / M - alignment match
            #   1 / I - insertion
            #   2 / D - deletion
            #   3 / N - reference skip (intron)
            #   4 / S - soft clip
            #   5 / H - hard clip
            #   6 / P - padding
            #   7 / = - sequence match
            #   8 / X - sequence mismatch
            p = int(read.pos)
            for o in read.cigar:
                if o[0] == 3:
                    if is_minus:
                        introns_m[(p, p + o[1])] += 1
                    else:
                        introns_p[(p, p + o[1])] += 1
                        if unoriented_both and not curr_read_stranded:
                            introns_m[(p, p + o[1])] += 1
                if o[0] in [0, 2, 7, 8]:
                    if p + o[1] <= start:
                        p += o[1]
                        continue
                    if p < start:
                        _start = 0
                        _len = int(o[1]) - int(start) + p
                    else:
                        _start = p - int(start)
                        _len = int(o[1])
                    _stop = min(_start + _len, int(stop))
                    if _stop < 0 or _start > length:
                        p += o[1]
                        continue
                    if collapse:
                        read_matrix[0, _start:_stop] += 1
                    else:
                        r = np.arange(_start, _stop)
                        i.extend([read_cnt] * len(r))
                        j.extend(r)
                        #for pp in range(p, p + o[1]):
                        #    if pp - start >= 0 and pp < stop:
                        #        i.append(read_cnt)
                        #        j.append(pp - start)
                if o[0] in [0, 2, 3, 7, 8]:
                    p += o[1]

            ### the follwoing is new behavior and gonne come in the next version --> deletions are not counted towards coverage
            #### get coverage
            #for p in read.positions:
            #    if p - start >= 0:
            #        if p >= stop:
            #            break
            #        else:
            #            i.append(read_cnt)
            #            j.append(p - start)

            read_cnt += 1

        ### construct sparse matrix
        if not collapse:
            try:
                i = np.array(i, dtype='int')
                j = np.array(j, dtype='int')
                read_matrix = scipy.sparse.coo_matrix((np.ones(i.shape[0]), (i, j)), shape = (read_cnt, stop - start), dtype='bool')
            except ValueError:
                step = 1000000
                _k = step
                assert len(i) > _k
                read_matrix = scipy.sparse.coo_matrix((np.ones(_k), (i[:_k], j[:_k])), shape = (read_cnt, stop - start), dtype='bool')
                while _k < len(i):
                    _l = min(len(i), _k + step)
                    read_matrix += scipy.sparse.coo_matrix((np.ones(_l - _k), (i[_k:_l], j[_k:_l])), shape = (read_cnt, stop - start), dtype='bool')                
                    _k = _l

    ### convert introns into scipy array
    if len(introns_p) >= 1:
        introns_p = np.array([[k[0], k[1], v] for k, v in introns_p.items()], dtype='uint32')
        introns_p = sort_rows(introns_p)
    else:
        introns_p = np.zeros(shape=(0, 3), dtype='uint32')
    if len(introns_m) >= 1:
        introns_m = np.array([[k[0], k[1], v] for k, v in introns_m.items()], dtype='uint32')
        introns_m = sort_rows(introns_m)
    else:
        introns_m = np.zeros(shape=(0, 3), dtype='uint32')

    return (read_matrix, introns_p, introns_m) 


def add_reads_from_bam(blocks, filenames, types, filter=None, var_aware=False, primary_only=False, no_mm=False, unstranded=True, mm_tag='NM', cram_ref=None, unoriented_both=False, ignore_xs=False):
    # unoriented_both: spliced alignments without XS tag are also used for the minus strand intron list
    # ignore_xs: do not drop alignments whose XS tag disagrees with the block strand
    # blocks coordinates are assumed to be in closed intervals

    #if filter is None:
    #    filter = dict()
    #    filter['intron'] = 20000
    #    filter['exon_len'] = 8
    #    filter['mismatch']= 1

    if not types: 
        print('add_reads_from_bam: nothing to do')
        return

    verbose = False
    pair = False

    pair = ('pair_coverage' in types)
    clipped = False

    if type(blocks).__module__ != 'numpy':
        blocks = np.array([blocks])

    for b in range(blocks.shape[0]):

        introns_p = None
        introns_m = None

        if verbose and  b % 10 == 0:
            print('\radd_exon_track_from_bam: %i(%i)' % (b, blocks.shape[0]))
        block_len = int(blocks[b].stop - blocks[b].start)

        ## get data from bam
        if 'exon_track' in types:
            (introns_p, introns_m, coverage) = get_all_data(blocks[b], filenames, filter=filter, var_aware=var_aware, primary_only=primary_only, no_mm=no_mm, mm_tag=mm_tag, cram_ref=cram_ref) 
        if 'mapped_exon_track' in types:
            (introns_p, introns_m, mapped_coverage) = get_all_data(blocks[b], filenames, spliced=False, filter=filter, var_aware=var_aware, primary_only=primary_only, no_mm=no_mm, mm_tag=mm_tag, cram_ref=cram_ref) 
        if 'spliced_exon_track' in types:
            (introns_p, introns_m, spliced_coverage) = get_all_data(blocks[b], filenames, mapped=False, filter=filter, var_aware=var_aware, primary_only=primary_only, no_mm=no_mm, mm_tag=mm_tag, cram_ref=cram_ref, unoriented_both=unoriented_both, ignore_xs=ignore_xs) 
        if 'polya_signal_track' in types:
            (introns_p, introns_m, polya_signals) = get_all_data_uncollapsed(blocks[b], filenames, filter=filter, clipped=True, var_aware=var_aware, primary_only=primary_only, no_mm=no_mm, mm_tag=mm_tag, cram_ref=cram_ref)
        if 'end_signal_track' in types:
            (introns_p, introns_m, read_end_signals) = get_all_data_uncollapsed(blocks[b], filenames, filter=filter, var_aware=var_aware, primary_only=primary_only, no_mm=no_mm, mm_tag=mm_tag, cram_ref=cram_ref)

        if 'intron_list' in types or 'intron_track' in types:
            if introns_p is None:
                (introns_p, introns_m, spliced_coverage) = get_all_data(blocks[b], filenames, mapped=False, filter=filter, var_aware=var_aware, primary_only=primary_only, no_mm=no_mm, mm_tag=mm_tag, cram_ref=cram_ref, unoriented_both=unoriented_both, ignore_xs=ignore_xs)
        if not introns_p is None:
            introns_p = sort_rows(introns_p)
        if not introns_m is None:
            introns_m = sort_rows(introns_m)

        # add requested data to block
        tracks = np.zeros((0, block_len))
        intron_list = []
        for ttype in types:
            ## add exon track to block
            ##############################################################################
            if ttype == 'exon_track':
                tracks = np.r_[tracks, coverage] 
            ## add mapped exon track to block
            ##############################################################################
            elif ttype == 'mapped_exon_track':
                tracks = np.r_[tracks, mapped_coverage] 
            ## add spliced exon track to block
            ##############################################################################
            elif ttype == 'spliced_exon_track':
                tracks = np.r_[tracks, spliced_coverage] 
            ## add intron coverage track to block
            ##############################################################################
            elif ttype == 'intron_track':
                intron_coverage = np.zeros((1, block_len))
                if introns_p.shape[0] > 0:
                    for k in range(introns_p.shape[0]):
                        from_pos = max(0, introns_p[k, 0])
                        to_pos = min(block_len, introns_p[k, 1])
                        intron_coverage[from_pos:to_pos] += introns_p[k, 2]
                if introns_m.shape[0] > 0:
                    for k in range(introns_m.shape[0]):
                        from_pos = max(0, introns_m[k, 0])
                        to_pos = min(block_len, introns_m[k, 1])
                        intron_coverage[from_pos:to_pos] += introns_m[k, 2]
                tracks = np.r_[tracks, intron_coverage] 
            ## compute intron list
            ##############################################################################
            elif ttype == 'intron_list':
                if introns_p.shape[0] > 0 or introns_m.shape[0] > 0:

                    ### filter introns for location relative to block
                    ### this is legacy behavior for matlab versions!
                    ### TODO - Think about keeping this? Make it a parameter?
                    k_idx = np.where((introns_p[:, 0] > blocks[0].start) & (introns_p[:, 1] < blocks[0].stop))[0]
                    introns_p = introns_p[k_idx, :]
                    k_idx = np.where((introns_m[:, 0] > blocks[0].start) & (introns_m[:, 1] < blocks[0].stop))[0]
                    introns_m = introns_m[k_idx, :]

                    if unstranded:
                        introns = sort_rows(np.r_[introns_p, introns_m])
                    else:
                        if blocks[0].strand == '-':
                            introns = introns_m
                        else:
                            introns = introns_p
                    
                    if filter is not None and 'mincount' in filter:
                        take_idx = np.where(introns[:, 2] >= filter['mincount'])[0]
                        if take_idx.shape[0] > 0:
                            intron_list.append(introns[take_idx, :])
                        else:
                            intron_list.append(np.zeros((0, 3), dtype='uint32'))
                    else:
                        intron_list.append(introns)
                else:
                    intron_list.append(np.zeros((0, 3), dtype='uint32'))
            ## add polya signal track
            ##############################################################################
            elif ttype == 'polya_signal_track':
                ### get only end positions of reads
                shp = polya_signals
                end_idx = shp[0] - 1 - polya_signals[:, ::-1].argmax(axis = 1)
                polya_signals = scipy.sparse.coo_matrix((np.ones((shp[1],)), (np.arange(shp[1]), end_idx)), shape = shp)
                tracks = np.r_[tracks, polya_signals.sum(axis = 0)]
            ## add end signal track
            ##############################################################################
            elif ttype == 'end_signal_track':
                ### get only end positions of reads
                shp = end_signals
                end_idx = shp[0] - 1 - end_signals[:, ::-1].argmax(axis = 1)
                end_signals = scipy.sparse.coo_matrix((np.ones((shp[1],)), (np.arange(shp[1]), end_idx)), shape = shp)
                tracks = np.r_[tracks, end_signals.sum(axis = 0)]
            else: 
                print('ERROR: unknown type of data requested: %s' % ttype, file=sys.stderr)
    
    if len(types) == 1 and types[0] == 'intron_list':
        return intron_list
    elif 'intron_list' in types:
        return (tracks, intron_list)
    else:
        return tracks

def _sum_introns(introns_a, introns_b):
    """Combine two intron lists (start, stop, count), adding up the counts of identical introns"""

    introns = np.r_[introns_a, introns_b]
    if introns.shape[0] == 0:
        return introns
    coords, inv = np.unique(introns[:, :2], axis=0, return_inverse=True)
    counts = np.zeros(coords.shape[0], dtype=introns.dtype)
    np.add.at(counts, inv.ravel(), introns[:, 2])

    return np.c_[coords, counts].astype(introns.dtype)


_WARNED_OLD_SPARSE = set()

def add_reads_from_sparse_bam(gg, fname, contig, conf, types=None, filter=None, cache=None, unstranded=False, use_unoriented=False, like_bam=False):
    """use_unoriented: in stranded mode, also use spliced alignments without XS tag
    for minus strand genes (they are always part of the plus strand intron list)

    like_bam: use the same alignments as add_reads_from_bam for a gene, i.e., skip
    alignments whose XS tag is opposite to the gene strand (coverage: no XS + same strand;
    introns: same strand + no XS). Sparse files of earlier versions lack the information
    needed for this; for them all alignments are used (with a warning)."""

    if cache is None or len(cache) == 0: 
        ### load counts from summary file
        if fname.endswith('hdf5'):
            fn_sparse = fname
        else:
            if not filter is None:
                fn_sparse = re.sub(r'\.[bB][aA][mM]|\.[cC][rR][aA][mM]$', '', fname) + '.conf_%i.' % conf + 'filt.' + 'hdf5'
            else:
                fn_sparse = re.sub(r'\.[bB][aA][mM]|\.[cC][rR][aA][mM]$', '', fname) + '.hdf5'
        IN = h5py.File(fn_sparse, 'r')

        ### re-build sparse matrix
        cache['reads'] = scipy.sparse.coo_matrix((IN[contig + '_reads_dat'][:], (IN[contig + '_reads_row'][:], IN[contig + '_reads_col'][:])), shape=IN[contig + '_reads_shp'][:], dtype='uint32').tocsc()
        cache['introns_m'] = IN[contig + '_introns_m'][:]
        cache['introns_p'] = IN[contig + '_introns_p'][:]
        ### introns without XS tag (part of introns_p); missing in files of earlier versions
        if (contig + '_introns_u') in IN:
            cache['introns_u'] = IN[contig + '_introns_u'][:]
        else:
            cache['introns_u'] = None
        cache['fname'] = fn_sparse

        IN.close()

    if like_bam and (cache['reads'].shape[0] == 1 or cache['introns_u'] is None):
        if cache['fname'] not in _WARNED_OLD_SPARSE:
            _WARNED_OLD_SPARSE.add(cache['fname'])
            print('WARNING: The sparse alignment file %s was created by an earlier version of SplAdder. Counts will include alignments whose XS tag is opposite to the gene strand, which differs from counting on the alignment file directly. Delete the file to have it re-created.' % cache['fname'], file=sys.stderr)
        unstranded = True
        like_bam = False
    elif like_bam:
        unstranded = False
        use_unoriented = True

    ret = []
    if 'exon_track' in types:
        if cache['reads'].shape[0] == 0:
            tracks = np.zeros((1, gg.stop - gg.start), dtype='int')
        elif not unstranded and cache['reads'].shape[0] > 1:
            tracks = cache['reads'][[0, 1 + int(gg.strand == '-')], gg.start:gg.stop].todense() 
        else:
            tracks = cache['reads'][:, gg.start:gg.stop].todense() 
        ret.append(tracks)

    if 'intron_list' in types:
        if unstranded:
            intron_list = sort_rows(np.r_[get_intron_range(cache['introns_p'], gg.start, gg.stop), get_intron_range(cache['introns_m'], gg.start, gg.stop)])
        else:
            if gg.strand == '-':
                intron_list = get_intron_range(cache['introns_m'], gg.start, gg.stop)
                if use_unoriented:
                    if cache['introns_u'] is None:
                        print('ERROR: The sparse alignment file %s does not contain introns without XS tag (it was created by an earlier version of SplAdder).\nPlease delete it so that it is re-created, or run without --use-unoriented-introns.' % cache['fname'], file=sys.stderr)
                        sys.exit(1)
                    intron_list = _sum_introns(intron_list, get_intron_range(cache['introns_u'], gg.start, gg.stop))
            else:
                intron_list = get_intron_range(cache['introns_p'], gg.start, gg.stop)
        if not filter is None and intron_list.shape[0] > 0:
            k_idx = np.where(intron_list[:, 2] >= filter['mincount'])[0]
            intron_list = intron_list[k_idx, :]
        ret.append(intron_list)

    return ret


#function [introns, coverage, pair_cov] = get_all_data(block, mapped, spliced, filenames, filter, clipped, var_aware) 
def get_all_data(block, filenames, mapped=True, spliced=True, filter=None, clipped=False, var_aware=False, primary_only=False, no_mm=False, mm_tag='NM', cram_ref=None, unoriented_both=False, ignore_xs=False):

    block_len = block.stop - block.start
    # get all data from bam file
    coverage = np.zeros((1, block_len))
    introns_p = None
    introns_m = None

    if isinstance(filenames, str):
        filenames = [filenames]

    for j in range(len(filenames)):
        fname = filenames[j]
        if not os.path.exists(fname):
            print('add_reads_from_bam: did not find file %s' % fname, file=sys.stderr)
            continue

        ### TODO: implement subsampling, if needed
        contig_name = block.chr
        strand = None if ignore_xs else block.strand
        ### check for filter maps -> requires uncollapsed reads
        if not filter is None and 'maps'in filter:
            collapse = False
        else:
            collapse = True
        ### get reads from bam file
        (coverage_tmp, introns_p_tmp, introns_m_tmp) = get_reads(fname, contig_name, block.start, block.stop, strand, filter, mapped, spliced, var_aware, collapse, primary_only, no_mm, mm_tag, cram_ref=cram_ref, unoriented_both=unoriented_both)

        ### compute total coverages
        if not filter is None and 'maps' in filter:
            ### TODO re-implement these filters !!!
            ### apply filters
            if 'repeat_map' in filter['maps']:
                curr_idx = filter['maps']['repeat_map'][block.chr_num][block.start:block.stop]
                keep_idx = np.where(np.sum(coverage_tmp[:, ~curr_idx], axis = 1) > 0)[0]
                coverage_tmp = coverage_tmp[keep_idx, :]
            if 'indel_map' in filter['maps']:
                curr_idx = filter['maps']['indel_map'][block.chr_num][block.start:block.stop]
                #rm_idx = curr_idx(max(coverage_tmp, [], 2)' == 0)' == 1;
                keep_idx = ~curr_idx[coverage_tmp.max(axis = 1) == 0]
                coverage_tmp = coverage_tmp[keep_idx, :]
            if 'gene_overlap_map' in filter['maps']:
                curr_idx = filter['maps']['gene_overlap_map'][block.chr_num][block.start:block.stop]
                #rm_idx = sum(coverage_tmp(:, curr_idx)) > 0;
                keep_idx = coverage_tmp[:, curr_idx].sum(axis = 0) == 0
                coverage_tmp = coverage_tmp[keep_idx, :]
            coverage += coverage_tmp.sum(axis = 0)
        else:
            coverage += coverage_tmp

        if introns_p is None:
            introns_p = introns_p_tmp
        else:
            introns_p = np.r_[introns_p, introns_p_tmp]
        if introns_m is None:
            introns_m = introns_m_tmp
        else:
            introns_m = np.r_[introns_m, introns_m_tmp]

    return (introns_p, introns_m, coverage)

#function [introns, coverage, pair_cov] = get_all_data_uncollapsed(block, mapped, spliced, filenames, filter, var_aware) 
def get_all_data_uncollapsed(block,filenames, mapped=True, spliced=True, filter=None, var_aware=False, primary_only=False, no_mm=False, mm_tag='NM', cram_ref=None):

    block_len = block.stop - block.start
    # get all data from bam file
    coverage = np.zeros((1, block_len))

    for j in range(lenfilenames):
        fname = filenames[j]
        if not ot.path.exists(fname):
            print('add_reads_from_bam: did not find file %s' % fname, file=sys.stderr)
            continue

        ### TODO: implement subsampling, if needed
        contig_name = block.chr
        strand = block.strand
        collapse = False
        (coverage_tmp, _, _) = get_reads(fname, contig_name, block.start, block.stop, strand, filter, mapped, spliced, var_aware, collapse, primary_only, no_mm, mm_tag, cram_ref=cram_ref)
        coverage = np.r_[coverage, coverage_tmp]

    return (None, coverage)

def get_intron_list(genes, bam_fnames, options):

    introns = np.zeros((genes.shape[0], 2), dtype = 'object')
    introns[:] = None

    ### collect all possible combinations of contigs and strands
    (regions, options) = init_regions(bam_fnames, options.confidence, options, sparse_bam=options.sparse_bam)

    ### form chunks for quick sorting
    strands = ['+', '-']

    ### skip contigs not present in bam files (genes on them keep empty intron
    ### lists, so that introns stays aligned with the given genes)
    is_covered = np.isin(np.array([options.chrm_lookup[x.chr] for x in genes]), np.array([x.chr_num for x in regions]))

    c = 0
    num_introns_filtered = 0
    t0 = time.time()

    contigs = np.array([x.chr for x in genes], dtype='str')
    gene_strands = np.array([x.strand for x in genes])
    for contig in np.unique(contigs[is_covered]):
        bam_cache = dict()
        for si, s in enumerate(strands):
            cidx = np.where((contigs == contig) & (gene_strands == s))[0]

            for i in cidx:

                if options.verbose and (c+1) % 100 == 0:
                    t1 = time.time()
                    print('%i (%i) genes done (%i introns taken) ... took %i secs' % (c+1, np.sum(is_covered), num_introns_filtered, t1 - t0), file=sys.stdout)
                    t0 = t1

                gg = np.array([copy.copy(genes[i])], dtype='object')
                assert(gg[0].strand == s)
                # TODO intron window is hard coded --> make configurable
                gg[0].start = max(gg[0].start - 5000, 1)
                gg[0].stop = gg[0].stop + 5000
                assert(gg[0].chr == contig)

                if options.sparse_bam:
                    if isinstance(bam_fnames, str):
                        [intron_list_tmp] = add_reads_from_sparse_bam(gg[0], bam_fnames, contig, options.confidence, types=['intron_list'], filter=options.read_filter, cache=bam_cache.setdefault(bam_fnames, dict()), unstranded=options.introns_unstranded, use_unoriented=options.use_unoriented_introns)
                    else:
                        intron_list_tmp = None
                        ### use one cache per alignment file (holding the current contig)
                        for fname in bam_fnames:
                            [tmp_] = add_reads_from_sparse_bam(gg[0], fname, contig, options.confidence, types=['intron_list'], filter=options.read_filter, cache=bam_cache.setdefault(fname, dict()), unstranded=options.introns_unstranded, use_unoriented=options.use_unoriented_introns)
                            if intron_list_tmp is None:
                                intron_list_tmp = tmp_
                            else:
                                intron_list_tmp = np.r_[intron_list_tmp, tmp_]

                        ### some merging in case of multiple bam files
                        if len(bam_fnames) > 1:
                            intron_list_tmp = sort_rows(intron_list_tmp)
                            rm_idx = []
                            for k in range(1, intron_list_tmp.shape[0]):
                                if np.all(intron_list_tmp[k, :2] == intron_list_tmp[k-1, :2]):
                                    intron_list_tmp[k, 2] += intron_list_tmp[k-1, 2]
                                    rm_idx.append(k-1)
                            if len(rm_idx) > 0:
                                k_idx = np.setdiff1d(np.arange(intron_list_tmp.shape[0]), rm_idx)
                                intron_list_tmp = intron_list_tmp[k_idx, :]
                else:
                    [intron_list_tmp] = add_reads_from_bam(gg, bam_fnames, ['intron_list'], options.read_filter, options.var_aware, options.primary_only, options.ignore_mismatches, unstranded=options.introns_unstranded, mm_tag=options.mm_tag, cram_ref=options.ref_genome, unoriented_both=(options.use_unoriented_introns and not options.introns_unstranded), ignore_xs=options.introns_unstranded)
                num_introns_filtered += intron_list_tmp.shape[0]
                introns[i, si] = sort_rows(intron_list_tmp)

                c += 1
        
    for j in range(introns.shape[0]):
        if introns[j, 0] is None:
            introns[j, 0] = np.zeros((0, 3), dtype='int')
        if introns[j, 1] is None:
            introns[j, 1] = np.zeros((0, 3), dtype='int')

    return introns



def filter_read(read, filter, spliced, mapped, strand, primary_only, var_aware, no_mm=False, mm_tag='NM'):


    if read.is_unmapped:
        return True
    if primary_only and read.is_secondary:
        return True

    is_spliced = ('N' in read.cigarstring)
    if is_spliced:
        if not spliced:
            return True
    elif not mapped:
        return True

    tags = dict(read.tags)

    if filter is not None:
        ### handle mismatches
        if var_aware:
            if filter['mismatch'] < (tags['XM'] + tags['XG']):
                return True
        elif not no_mm:
            try:
                if filter['mismatch'] < tags[mm_tag]:
                    return True
            except KeyError:
                print('SplAdder expects the NM tag (or the one set with --set-mm-tag) to be present in all input alignment files. If you are unable to provide this information in the input files, please restart SplAdder with the option --ignore-mismatches.', file=sys.stderr)
                sys.exit(1)

        if is_spliced:
            ### handle min segment length
            ### remove all elements from CIGAR sting that do not 
            ### contribute to the segments (hard- and softclips and insertions)
            cig = re.sub(r'[0-9]*[HSI]', '', read.cigarstring)
            ### split the string at the introns and sum the remaining segment elements, compare to filter
            if min([sum([int(y) for y in re.split('[MD=X]', x)[:-1]]) for x in re.split('[0-9]*N', cig)]) <= filter['exon_len']:
                return True
    
    ### check strand information
    if strand is not None:
        try:
            if tags['XS'] != strand:
                return True
        except KeyError:
            pass

    return False


def summarize_chr(fname, chr_name, options, usetmp=False, filter=None, strand=None, mapped=True, spliced=True, unstranded=True):

    def _store_hdf5(fname, read_matrix, introns_m, introns_p, introns_u):

        OUT = h5py.File(fname, 'w')
        OUT.create_dataset(name=(chr_name + '_reads_row'), data=read_matrix.row.astype('uint8'), compression='gzip')
        OUT.create_dataset(name=(chr_name + '_reads_col'), data=read_matrix.col, compression='gzip')
        OUT.create_dataset(name=(chr_name + '_reads_dat'), data=read_matrix.data, compression='gzip')
        OUT.create_dataset(name=(chr_name + '_reads_shp'), data=read_matrix.shape)
        OUT.create_dataset(name=(chr_name + '_introns_m'), data=introns_m, compression='gzip')
        OUT.create_dataset(name=(chr_name + '_introns_p'), data=introns_p, compression='gzip')
        OUT.create_dataset(name=(chr_name + '_introns_u'), data=introns_u, compression='gzip')
        OUT.close()

    if not re.search(r'\.[bB][aA][mM]$', fname) is None:
        infile = pysam.AlignmentFile(fname, 'rb')
    elif not re.search(r'\.[cC][rR][aA][mM]$', fname) is None:
        infile = pysam.AlignmentFile(fname, 'rc', reference_filename=options.ref_genome, ignore_truncation=True)
    else:
        sys.stderr.write('Error: Unknown input alignment format for: %s\n' % fname)
        sys.exit(1)

    ### introns_p contains all introns not on the minus strand (XS + or no XS),
    ### introns_u the ones without XS tag only
    introns_p = dict()
    introns_m = dict()
    introns_u = dict()

    if options.verbose:
        print('Summarizing contig %s of file %s' % (chr_name, fname), file=sys.stdout)

    chr_len = [int(x['LN']) for x in parse_header(infile.text)['SQ'] if x['SN'] == chr_name]
    if len(chr_len) == 0:
        print('No information found for contig %s' % (chr_name), file=sys.stdout)
        read_matrix = scipy.sparse.coo_matrix(np.zeros((0, 1)))
        introns_m = np.zeros((0, 3), dtype='uint32')
        introns_p = np.zeros((0, 3), dtype='uint32')
        introns_u = np.zeros((0, 3), dtype='uint32')
        if usetmp:
            tmp_fname = os.path.join(options.tmpdir, chr_name + str(uuid.uuid4()) + '.hdf5') 
            _store_hdf5(tmp_fname, read_matrix, introns_m, introns_p, introns_u)
            return (chr_name, tmp_fname)
        else:
            return (chr_name, read_matrix, introns_m, introns_p, introns_u)
    chr_len = chr_len[0]

    ### read matrix has three rows: 0 - no strand info, 1 - plus strand info, 2 - minus strand info
    read_matrix = np.zeros((3, chr_len), dtype='uint32') 

    if infile.gettid(chr_name) > -1:
        ### pysam query is zero based in position (results are as well), all intervals are pythonic half open
        for read in infile.fetch(chr_name, until_eof=True):

            ### check if we skip this reads
            if filter_read(read, filter, spliced, mapped, strand, options.primary_only, options.var_aware, no_mm=options.ignore_mismatches, mm_tag=options.mm_tag):
                continue
            
            tags = dict(read.tags)
            curr_read_stranded = ('XS' in tags)
            is_minus = False
            if curr_read_stranded:
                is_minus = (tags['XS'] == '-')
                    
            ### get introns and covergae
            p = read.pos 
            for o in read.cigar:
                if o[0] == 3:
                    if is_minus:
                        try:
                            introns_m[(p, p + o[1])] += 1
                        except KeyError:
                            introns_m[(p, p + o[1])] = 1
                    else:
                        try:
                            introns_p[(p, p + o[1])] += 1
                        except KeyError:
                            introns_p[(p, p + o[1])] = 1
                        if not curr_read_stranded:
                            try:
                                introns_u[(p, p + o[1])] += 1
                            except KeyError:
                                introns_u[(p, p + o[1])] = 1
                if o[0] in [0, 2, 3, 7, 8]:
                    if o[0] != 3:
                        read_matrix[0 + int(curr_read_stranded) + int(is_minus), p:(p + o[1])] += 1  
                    p += o[1]

    ### convert introns into scipy array
    if len(introns_p) >= 1:
        introns_p = np.array([[k[0], k[1], v] for k, v in introns_p.items()], dtype='uint32')
        introns_p = sort_rows(introns_p)
    else:
        introns_p = np.zeros(shape=(0, 3), dtype='uint32')
    if len(introns_m) >= 1:
        introns_m = np.array([[k[0], k[1], v] for k, v in introns_m.items()], dtype='uint32')
        introns_m = sort_rows(introns_m)
    else:
        introns_m = np.zeros(shape=(0, 3), dtype='uint32')
    if len(introns_u) >= 1:
        introns_u = np.array([[k[0], k[1], v] for k, v in introns_u.items()], dtype='uint32')
        introns_u = sort_rows(introns_u)
    else:
        introns_u = np.zeros(shape=(0, 3), dtype='uint32')

    ### make read matrix sparse
    if unstranded:
        read_matrix = scipy.sparse.coo_matrix(np.sum(read_matrix, axis=0)[np.newaxis, :], dtype='uint32')
    else:
        read_matrix = scipy.sparse.coo_matrix(read_matrix, dtype='uint32')

    if usetmp:
        tmp_fname = os.path.join(options.tmpdir, chr_name + str(uuid.uuid4()) + '.hdf5') 
        _store_hdf5(tmp_fname, read_matrix, introns_m, introns_p, introns_u)
        return (chr_name, tmp_fname)
    else:
        return (chr_name, read_matrix, introns_m, introns_p, introns_u)


def get_intron_range(introns, start, stop):
    """Given a sorted list of introns, return the subset of introns that
       overlaps that start stop interval"""

    if introns.shape[0] == 0:
        return introns

    idx = np.where((introns[:, 0] > start) & (introns[:, 1] < stop))[0]

    # TODO: Decide whether we would like to allow introns that span over the full gene
    #idx = np.where(((introns[:, 0] < stop) & (introns[:, 1] > start)) |
    #               ((introns[:, 0] < start) & (introns[:, 1] > stop)))[0]

    return introns[idx, :]

