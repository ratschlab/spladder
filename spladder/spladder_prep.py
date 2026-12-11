import sys
import os
import hashlib
import numpy as np
import pickle
import h5py
import re
import pysam

from . import settings
from . import init
from .reads import summarize_chr

def _annotation_settings(options):
    """the settings the stored annotation depends on"""
    return {'filter_overlap_genes': bool(getattr(options, 'filter_overlap_genes', False)),
            'filter_overlap_exons': bool(getattr(options, 'filter_overlap_exons', False)),
            'filter_overlap_transcripts': bool(getattr(options, 'filter_overlap_transcripts', False)),
            'introns_unstranded': bool(getattr(options, 'introns_unstranded', False))}

def _annotation_fingerprint(fname):
    """size and sha1 of the annotation file"""
    sha1 = hashlib.sha1()
    with open(fname, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            sha1.update(block)
    return {'size': os.path.getsize(fname), 'sha1': sha1.hexdigest()}

def _annotation_pickle_outdated(options):
    """check whether the stored annotation can be used: it must be made from the same annotation
    content with the same settings (both recorded in the .settings file next to it)"""
    fn_pickle = options.annotation + '.pickle'
    if not os.path.exists(fn_pickle):
        return False
    if not os.path.exists(fn_pickle + '.settings'):
        print('NOTE: %s does not record its annotation filter settings (created by an earlier SplAdder version). It is reused as it is. '
              'If --filter-overlap-* or --introns-unstranded changed since, delete it.' % fn_pickle, file=sys.stderr)
        return False
    with open(fn_pickle + '.settings', 'rb') as fh:
        settings_stored = pickle.load(fh)
    if settings_stored.get('annotation') != _annotation_fingerprint(options.annotation):
        print('Annotation %s changed since %s was created. Renewing it.' % (options.annotation, fn_pickle), file=sys.stderr)
        return True
    if settings_stored.get('filters') != _annotation_settings(options):
        print('%s was created with other annotation filter settings. Renewing it.' % fn_pickle, file=sys.stderr)
        return True
    return False

def prep_annotation(options):

    ### load confidence level settings
    if not options.no_reset_conf:
        options = settings.set_confidence_level(options)

    ### pre-process annotation, if necessary
    if options.annotation.split('.')[-1] != 'pickle':
        if not os.path.exists(options.annotation + '.pickle') or _annotation_pickle_outdated(options):
            if options.annotation.split('.')[-1].lower() in ['gff', 'gff3']:
                (genes, options) = init.init_genes_gff3(options)
            elif options.annotation.split('.')[-1].lower() in ['gtf']:
                (genes, options) = init.init_genes_gtf(options)
            else:
                print('ERROR: Unknown annotation format. File needs to end in gtf or gff/gff3\nCurrent file: %s' % (options.annotation), file=sys.stderr)
                sys.exit(1)
            with open(options.annotation + '.pickle.settings', 'wb') as fh:
                pickle.dump({'annotation': _annotation_fingerprint(options.annotation), 'filters': _annotation_settings(options)}, fh, -1)
        options.annotation += '.pickle'

    ### add anotation contigs into lookup table
    if not hasattr(options, 'genes'):
        genes = pickle.load(open(options.annotation, 'rb'), encoding='latin1')
    else:
        genes = options.genes
    options = init.append_chrms(np.unique(np.array([x.chr for x in genes], dtype='str')), options)
    del genes

    return options

def _append_chrms_from_header(bfn, options):
    """add the contigs listed in the header of alignment file bfn to the contig lookup"""

    if bfn.lower().endswith('cram'):
        IN = pysam.AlignmentFile(bfn, 'rc', reference_filename=options.ref_genome)
    else:
        IN = pysam.AlignmentFile(bfn, 'rb')
    options = init.append_chrms([x['SN'] for x in init.parse_header(IN.text)['SQ']], options)
    IN.close()

    return options

def _read_filter_str(read_filter):
    return ';'.join(['%s=%s' % (k, read_filter[k]) for k in sorted(read_filter)])

def _filt_outdated(fn_filt, read_filter):
    """check whether the filtered sparse BAM file was created with another read filter"""
    with h5py.File(fn_filt, 'r') as IN:
        stored = IN.attrs.get('read_filter')
    if stored is None:
        print('WARNING: %s does not record its read filter (created by an earlier SplAdder version). It is reused as it is. '
              'If --readlen or the read filter changed since, delete it.' % fn_filt, file=sys.stderr)
        return False
    if isinstance(stored, bytes):
        stored = stored.decode()
    if stored != read_filter:
        print('%s was created with another read filter (%s, now %s). Renewing it.' % (fn_filt, stored, read_filter), file=sys.stderr)
        return True
    return False

def prep_sparse_bam_filtered(options):

    read_filter = _read_filter_str(options.read_filter)
    for bfn in options.bam_fnames:
        fn_filt = re.sub(r'\.[bB][aA][mM]|\.[cC][rR][aA][mM]$', '', bfn) + '.conf_%i' % options.confidence + '.filt.hdf5'
        if bfn.lower().split('.')[-1] in ['bam', 'cram'] and (not os.path.exists(fn_filt) or _filt_outdated(fn_filt, read_filter)):

            if not hasattr(options, 'chrm_lookup'):
                options = _append_chrms_from_header(bfn, options)

            OUT = h5py.File(fn_filt, 'w')
            OUT.attrs['read_filter'] = read_filter
            if options.parallel > 1:
                import multiprocessing as mp
                pool = mp.Pool(processes=options.parallel)
                result = [pool.apply_async(summarize_chr, args=(bfn, str(chrm), options,), kwds={'filter':options.read_filter, 'usetmp':True}) for chrm in sorted(options.chrm_lookup)]
                while result:
                    tmp = result.pop(0).get()
                    P_IN = h5py.File(tmp[1], 'r')
                    for k in P_IN.keys():
                        OUT.create_dataset(name=k, data=P_IN[k][:], compression='gzip')
                    P_IN.close()
                    os.remove(tmp[1])
                    del tmp
                pool.close()
            else:
                for chrm in options.chrm_lookup:
                    tmp = summarize_chr(bfn, str(chrm), options, filter=options.read_filter)
                    OUT.create_dataset(name=(chrm + '_reads_row'), data=tmp[1].row.astype('uint8'), compression='gzip')
                    OUT.create_dataset(name=(chrm + '_reads_col'), data=tmp[1].col, compression='gzip')
                    OUT.create_dataset(name=(chrm + '_reads_dat'), data=tmp[1].data, compression='gzip')
                    OUT.create_dataset(name=(chrm + '_reads_shp'), data=tmp[1].shape)
                    OUT.create_dataset(name=(chrm + '_introns_m'), data=tmp[2], compression='gzip')
                    OUT.create_dataset(name=(chrm + '_introns_p'), data=tmp[3], compression='gzip')
                    OUT.create_dataset(name=(chrm + '_introns_u'), data=tmp[4], compression='gzip')
            OUT.close()
        elif options.verbose:
            print('Filtered sparse BAM representation for %s already exists.' % bfn, file=sys.stdout)

def prep_sparse_bam_full(options):

    for bfn in options.bam_fnames:
        if bfn.lower().split('.')[-1] in ['bam', 'cram'] and not os.path.exists(re.sub(r'\.[bB][aA][mM]|\.[cC][rR][aA][mM]$', '', bfn) + '.hdf5'):
            #cnts = dict()

            if not hasattr(options, 'chrm_lookup'):
                options = _append_chrms_from_header(bfn, options)

            OUT = h5py.File(re.sub(r'\.[bB][aA][mM]|\.[cC][rR][aA][mM]$', '', bfn) + '.hdf5', 'w') 
            if options.parallel > 1:
                import multiprocessing as mp
                pool = mp.Pool(processes=options.parallel)
                result = [pool.apply_async(summarize_chr, args=(bfn, str(chrm), options,), kwds={'usetmp':True, 'unstranded':False}) for chrm in sorted(options.chrm_lookup)]
                while result:
                    tmp = result.pop(0).get()
                    P_IN = h5py.File(tmp[1], 'r')
                    for k in P_IN.keys():
                        OUT.create_dataset(name=k, data=P_IN[k][:], compression='gzip')
                    P_IN.close()
                    os.remove(tmp[1])
                    del tmp
                pool.close()
            else:
                for chrm in options.chrm_lookup:
                    ### keep coverage separate for alignments without / with + / with - XS tag
                    tmp = summarize_chr(bfn, str(chrm), options, unstranded=False)
                    OUT.create_dataset(name=(chrm + '_reads_row'), data=tmp[1].row.astype('uint8'), compression='gzip')
                    OUT.create_dataset(name=(chrm + '_reads_col'), data=tmp[1].col, compression='gzip')
                    OUT.create_dataset(name=(chrm + '_reads_dat'), data=tmp[1].data, compression='gzip')
                    OUT.create_dataset(name=(chrm + '_reads_shp'), data=tmp[1].shape)
                    OUT.create_dataset(name=(chrm + '_introns_m'), data=tmp[2], compression='gzip')
                    OUT.create_dataset(name=(chrm + '_introns_p'), data=tmp[3], compression='gzip')
                    OUT.create_dataset(name=(chrm + '_introns_u'), data=tmp[4], compression='gzip')
            OUT.close()
        elif options.verbose:
            print('Sparse BAM representation for %s already exists.' % bfn, file=sys.stdout)

def spladder_prep(options):

    ### parse parameters from options object
    options = settings.parse_args(options, identity='prep')

    ### handle annotation prepping
    if options.annotation != '-':
        options = prep_annotation(options)

    ### convert input BAMs to sparse arrays - filtered case
    if options.sparse_bam and options.bams != '-':
        ### the read filter is set by the confidence level settings
        if not hasattr(options, 'read_filter'):
            options = settings.set_confidence_level(options)
        if options.parallel > 1 and not os.path.exists(options.tmpdir):
            os.makedirs(options.tmpdir)
        prep_sparse_bam_filtered(options)
        prep_sparse_bam_full(options)


