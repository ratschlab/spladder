import sys
import pickle
import os
import pysam
import numpy as np
import h5py
import re
import warnings

if __package__ is None:
    __package__ = 'modules'

from .classes.region import Region

def get_tags_gff3(tagline):
    """Extract tags from given tagline"""

    tags = dict()
    for t in tagline.strip().strip(';').split(';'):
        if t.strip() == '':
            continue
        tt = t.split('=', 1)
        tags[tt[0].strip()] = tt[1].strip() if len(tt) > 1 else ''
    return tags


def get_tags_gtf(tagline):
    """Extract tags from given tagline"""

    tags = dict()
    for t in tagline.strip().strip(';').split(';'):
        tt = t.strip(' ').split(' ', 1)
        if tt[0] == '':
            continue
        tags[tt[0]] = tt[1].strip().strip('"') if len(tt) > 1 else ''
    return tags


def init_genes_gtf(options):

    """This function reads the gtf input file and returns the information in an
       internal data structure"""

    from .classes.gene import Gene
    from .classes.splicegraph import Splicegraph

    if options.verbose:
        print("Parsing annotation from %s ..." % options.annotation, file=sys.stderr)
    
    ### initial run to get the transcript to gene mapping
    if options.verbose:
        print("... init structure", file=sys.stderr)

    genes = dict()
    chrms = []

    for line in open(options.annotation, 'r'):
        if line[0] == '#':
            continue
        sl = line.strip().split('\t')
        tags = get_tags_gtf(sl[8])
        if sl[2].lower() in ['gene', 'pseudogene', 'unprocessed_pseudogene', 'transposable_element_gene']:
            try:
                start = int(sl[3]) - 1
            except ValueError:
                start =  -1
            try:
                stop = int(sl[4])
            except ValueError:
                stop = -1
            if 'gene_type' in tags:
                gene_type = tags['gene_type']
            elif 'gene_biotype' in tags:
                gene_type = tags['gene_biotype']
            else:
                gene_type = None
            gene_symbol = tags['gene_name'] if 'gene_name' in tags else None
            genes[tags['gene_id']] = Gene(name=tags['gene_id'], start=start, stop=stop, chr=sl[0], strand=sl[6], source=sl[1], gene_type=gene_type, gene_symbol=gene_symbol)
            chrms.append(sl[0])

    options = append_chrms(np.sort(np.unique(chrms)), options)

    counter = 1
    warn_infer_count = 0
    inferred_genes = False
    for line in open(options.annotation, 'r'):
        if options.verbose and counter % 10000 == 0:
            sys.stdout.write('.')
            if counter % 100000 == 0:
                sys.stdout.write(' %i lines processed\n' % counter)
            sys.stdout.flush()
        counter += 1        

        if line[0] == '#':
            continue
        sl = line.strip().split('\t')
        
        ### get start and end
        try:
            start = int(sl[3]) - 1
        except ValueError:
            start =  -1
        try:
            stop = int(sl[4])
        except ValueError:
            stop = -1

        ### get tags
        tags = get_tags_gtf(sl[8])

        ### only use exon lines
        if sl[2].lower() != 'exon':
            continue

        try:
            trans_id = tags['transcript_id']
        except KeyError:
            sys.stderr.write('ERROR: all "exon" elements in the given gtf files are expected to carry a "transcript_id" tag\noffending line:\n %s' % line)
            sys.exit(1)
        try:
            gene_id = tags['gene_id']
        except KeyError:
            sys.stderr.write('ERROR: all "exon" elements in the given gtf files are expected to carry a "gene_id" tag\noffending line:\n %s' % line)
            sys.exit(1)
            
        ### infer transcript ID
        try:
            t_idx = genes[gene_id].transcripts.index(trans_id)
        except ValueError:
            t_idx = len(genes[gene_id].transcripts)
            genes[gene_id].transcripts.append(trans_id)
        except KeyError:
            if 'gene_type' in tags:
                gene_type = tags['gene_type']
            elif 'gene_biotype' in tags:
                gene_type = tags['gene_biotype']
            else:
                gene_type = None

            warn_infer_count += 1
            if warn_infer_count < 5:
                print('WARNING: %s does not have gene level information for transcript %s - information has been inferred from tags'  % (options.annotation, trans_id), file=sys.stderr)
            elif warn_infer_count == 5:
                print('WARNING: too many warnings for inferred tags', file=sys.stderr)
                
            genes[gene_id] = Gene(name=gene_id, start=start, stop=stop, chr=sl[0], strand=sl[6], source=sl[1], gene_type=gene_type)
            t_idx = len(genes[gene_id].transcripts)
            genes[gene_id].transcripts.append(trans_id)
            inferred_genes = True

        genes[gene_id].add_exon(np.array([start, stop], dtype='int'), idx=t_idx)

    ### post-process in case we have inferred genes
    if warn_infer_count >= 5:
        print('\nWARNING: a total of %i cases had no gene level information annotated - information has been inferred from tags' % warn_infer_count, file=sys.stderr)
    if inferred_genes:
        for gene in genes:
            if len(genes[gene].exons) == 0:
                continue
            genes[gene].start = min([x.min() for x in genes[gene].exons])
            genes[gene].stop = max([x.max() for x in genes[gene].exons])

    ### add splicegraphs
    for gene in genes:
        genes[gene].splicegraph = Splicegraph(genes[gene])

    ### convert to scipy array
    genes = np.array([genes[gene] for gene in genes], dtype='object')

    ### check for consistency and validity of genes
    genes = check_annotation(options, genes)

    ### mark which introns have been annotated
    for gene in genes:
        gene.populate_annotated_introns()

    if options.verbose:
        print("... done", file=sys.stderr)

    if options.verbose:
        print("Storing gene structure in %s.pickle ..." % options.annotation, file=sys.stderr)

    with open(options.annotation + '.pickle', 'wb') as fh_out:
        pickle.dump(genes, fh_out, -1)

    if options.verbose:
        print("... done", file=sys.stderr)

    return (genes, options)


def append_chrms(chrms, options):
    """Checks if chrm is in lookup table adds it if not"""

    if not hasattr(options, 'chrm_lookup'):
        options.chrm_lookup = dict()

    for chrm in chrms:
        if not chrm in options.chrm_lookup:
            options.chrm_lookup[chrm] = len(options.chrm_lookup)

    return options


def init_genes_gff3(options):

    """This function reads the gff3 input file and returns the information in an
       internal data structure"""

    from .classes.gene import Gene
    from .classes.splicegraph import Splicegraph

    ### initial run to get the transcript to gene mapping
    if options.verbose:
        print("Parsing annotation from %s ..." % options.annotation, file=sys.stderr)
        print("... init structure", file=sys.stderr)

    trans2gene = dict() ### dict with: keys = transcript IDs, values = gene IDs
    genes = dict()
    chrms = []

    for line in open(options.annotation, 'r'):
        if line.lower().startswith('##fasta'):
            sys.stderr.write('WARNING: the given annotation file contains a FASTA section. Ignoring any further input!\n')
            break
        if line[0] == '#':
            continue
        sl = line.strip().split('\t')
        tags = get_tags_gff3(sl[8])
        if sl[2].lower() in ['chromosome', 'contig', 'supercontig']:
            continue
        ### middle layer
        if 'ID' in tags and 'Parent' in tags:
            trans2gene[tags['ID']] = tags['Parent']
        ### root layer
        elif 'ID' in tags and not 'Parent' in tags:
            try:
                start = int(sl[3]) - 1
            except ValueError:
                start =  -1
            try:
                stop = int(sl[4])
            except ValueError:
                stop = -1
            gene_symbol = tags['gene_name'] if 'gene_name' in tags else None
            genes[tags['ID']] = Gene(name=tags['ID'], start=start, stop=stop, chr=sl[0], strand=sl[6], source=sl[1], gene_type=sl[2], gene_symbol=gene_symbol)
            chrms.append(sl[0])

    options = append_chrms(np.sort(np.unique(chrms)), options)

    counter = 1
    unknown_parents = set()
    for line in open(options.annotation, 'r'):
        if line.lower().startswith('##fasta'):
            break
        if options.verbose and counter % 10000 == 0:
            sys.stdout.write('.')
            if counter % 100000 == 0:
                sys.stdout.write(' %i lines processed\n' % counter)
            sys.stdout.flush()
        counter += 1        

        if line[0] == '#':
            continue
        sl = line.strip().split('\t')
        
        ### get start and end
        try:
            start = int(sl[3]) - 1
        except ValueError:
            start =  -1
        try:
            stop = int(sl[4])
        except ValueError:
            stop = -1

        ### get tags
        tags = get_tags_gff3(sl[8])

        ### add exons
        if sl[2] in ['exon', 'pseudogenic_exon']:
            ### an exon can be part of several transcripts (Parent=t1,t2); an
            ### exon whose parent is a gene forms a transcript named like the gene
            for trans_id in tags.get('Parent', '').split(','):
                if trans_id in trans2gene and trans2gene[trans_id] in genes:
                    gene_id = trans2gene[trans_id]
                elif trans_id in genes:
                    gene_id = trans_id
                else:
                    unknown_parents.add(trans_id)
                    continue
                try:
                    t_idx = genes[gene_id].transcripts.index(trans_id)
                except ValueError:
                    t_idx = len(genes[gene_id].transcripts)
                    genes[gene_id].transcripts.append(trans_id)
                genes[gene_id].add_exon(np.array([int(sl[3]) - 1, int(sl[4])], dtype='int'), idx=t_idx)

    if len(unknown_parents) > 0:
        warnings.warn('%i exon parent(s) in %s are neither a transcript of a gene nor a gene; their exons were skipped: %s' % (len(unknown_parents), options.annotation, ', '.join(sorted(unknown_parents)[:10]) + (' ...' if len(unknown_parents) > 10 else '')))

    ### add splicegraphs
    for gene in genes:
        genes[gene].splicegraph = Splicegraph(genes[gene])

    ### convert to scipy array
    genes = np.array([genes[gene] for gene in genes], dtype='object')

    ### check for consistency and validity of genes
    genes = check_annotation(options, genes)

    ### mark which introns have been annotated
    for gene in genes:
        gene.populate_annotated_introns()

    if options.verbose:
        print("... done", file=sys.stderr)

    if options.verbose:
        print("Storing gene structure in %s.pickle ..." % options.annotation, file=sys.stderr)

    with open(options.annotation + '.pickle', 'wb') as fh_out:
        pickle.dump(genes, fh_out, -1)

    if options.verbose:
        print("... done", file=sys.stderr)

    return (genes, options)


def parse_header(header_string):

    hd = dict()

    for line in header_string.strip('\n').split('\n'):
        sl = line.strip().split('\t')
        ### ignore comment lines
        if sl[0] == '@CO':
            continue
        td = dict([x.split(':', 1) for x in sl[1:] if ':' in x])    
        try:
            hd[sl[0].strip('@')].append(td)
        except KeyError:
            hd[sl[0].strip('@')] = [td]
    return hd

def init_regions(fn_bams, conf, options=None, sparse_bam=False):

    regions = []
    processed = []
    cnt = 0

    if not isinstance(fn_bams, list):
        fn_bams = [fn_bams]

    for i in range(len(fn_bams)):
        if not os.path.exists(fn_bams[i]):
            continue
        else:
            if sparse_bam:
                ### load bamfile
                if fn_bams[i].lower().endswith('.bam'):
                    IN = h5py.File(re.sub(r'.[bB][aA][mM]$', '', fn_bams[i]) + '.conf_%i' % conf + '.filt.hdf5', 'r')
                elif fn_bams[i].lower().endswith('.cram'):
                    IN = h5py.File(re.sub(r'.[cC][rR][aA][mM]$', '', fn_bams[i]) + '.conf_%i' % conf + '.filt.hdf5', 'r')
                else:
                    sys.stderr.write('Error: Unknown input alignment format for: %s\n' % fn_bams[i])
                    sys.exit(1)
                
                strands = ['+', '-']
                for k in IN:
                    if not k.endswith('_reads_shp'):
                        continue
                    chrm = re.sub(r'_reads_shp$', '', k)
                    lens = IN[k][:][1]
                    if not (chrm, lens) in processed:
                        for s in strands:
                            region = Region()
                            region.chr = chrm
                            options = append_chrms([chrm], options)
                            region.chr_num = options.chrm_lookup[region.chr]
                            region.strand = s
                            region.start = 1
                            region.stop = lens
                            region.id = cnt
                            regions.append(region)
                            cnt += 1
                        processed.append((chrm, lens))
                IN.close()
            else:
                ### load bamfile
                if not re.search(r'\.[bB][aA][mM]$', fn_bams[i]) is None:
                    IN = pysam.AlignmentFile(fn_bams[i], 'rb')
                ### load cramfile
                elif not re.search(r'\.[cC][rR][aA][mM]$', fn_bams[i]) is None:
                    IN = pysam.AlignmentFile(fn_bams[i], 'rc')
                else:
                    sys.stderr.write('Error: Unknown input alignment format for: %s\n' % fn_bams[i])
                    sys.exit(1)
                #header_info = IN.header['SQ']
                header_info = parse_header(IN.text)['SQ']
                
                options = append_chrms([x['SN'] for x in header_info], options)

                strands = ['+', '-']
                for c in range(len(header_info)):
                    if not (header_info[c]['SN'], header_info[c]['LN']) in processed:
                        for s in strands:
                            region = Region()
                            region.chr = header_info[c]['SN']
                            region.chr_num = options.chrm_lookup[region.chr]
                            region.strand = s
                            region.start = 1
                            region.stop = header_info[c]['LN']
                            region.id = cnt
                            regions.append(region)
                            cnt += 1
                        processed.append((header_info[c]['SN'], header_info[c]['LN']))
                IN.close()
        break

    return (np.array(regions, dtype = 'object'), options)


def check_annotation(options, genes):
    
    if options.verbose:
        print('\n... checking annotation')

    ### check whether genes have no exons annotated
    rm_ids = []
    for gene in genes:
        if len(gene.exons) == 0:
            rm_ids.append(gene.name)
    if len(rm_ids) > 0:
        print('WARNING: removing %i genes from given annotation that had no exons annotated:' % len(rm_ids), file=sys.stderr)
        print('list of excluded genes written to: %s' % (options.annotation + '.genes_excluded_no_exons'), file=sys.stderr)
        np.savetxt(options.annotation + '.genes_excluded_no_exons', rm_ids, fmt='%s', delimiter='\t')
        gene_names = np.array([x.name for x in genes], dtype='str')
        k_idx = np.where(~np.isin(gene_names, rm_ids))[0]
        genes = genes[k_idx]

    ### check whether genes overlap each other; genes on opposite strands
    ### only conflict if the data is unstranded (--introns-unstranded)
    if options.filter_overlap_genes:
        unstranded = getattr(options, 'introns_unstranded', False)
        rm_ids = []
        chrms = np.array([x.chr for x in genes])
        strands = np.array(['.' if unstranded else x.strand for x in genes])
        starts = np.array([x.start for x in genes], dtype='int')
        stops = np.array([x.stop for x in genes], dtype='int')
        for c in np.unique(chrms):
            for s in np.unique(strands):
                c_idx = np.where((chrms == c) & (strands == s))[0]
                for i in c_idx:
                    ### start is 0-based, stop is exclusive: genes that only touch do not overlap
                    if np.sum((starts[i] < stops[c_idx]) & (stops[i] > starts[c_idx])) > 1:
                        rm_ids.append(genes[i].name)
        if len(rm_ids) > 0:
            rm_ids = np.unique(rm_ids)
            print('WARNING: removing %i genes from given annotation that overlap to each other:' % rm_ids.shape[0], file=sys.stderr)
            print('list of excluded genes written to: %s' % (options.annotation + '.genes_excluded_gene_overlap'), file=sys.stderr)
            np.savetxt(options.annotation + '.genes_excluded_gene_overlap', rm_ids, fmt='%s', delimiter='\t')
            gene_names = np.array([x.name for x in genes], dtype='str')
            k_idx = np.where(~np.isin(gene_names, rm_ids))[0]
            genes = genes[k_idx]

    ### check whether exons are part of multiple genes; genes on opposite strands
    ### only conflict if the data is unstranded (--introns-unstranded)
    if options.filter_overlap_exons:
        unstranded = getattr(options, 'introns_unstranded', False)
        exon_map = dict()
        for i, g in enumerate(genes):
            for t in range(len(g.exons)):
                for e in range(g.exons[t].shape[0]):
                    k = ':'.join([g.chr, str(g.exons[t][e, 0]), str(g.exons[t][e, 1])] + ([] if unstranded else [g.strand]))
                    if k in exon_map:
                        exon_map[k].append(g.name)
                    else:
                        exon_map[k] = [g.name]
        rm_ids = []
        for exon in exon_map:
            if np.unique(exon_map[exon]).shape[0] > 1:
                rm_ids.extend(exon_map[exon])
        if len(rm_ids) > 0:
            rm_ids = np.unique(rm_ids)
            print('WARNING: removing %i genes from given annotation that share exact exon coordinates:' % rm_ids.shape[0], file=sys.stderr)
            print('list of excluded exons written to: %s' % (options.annotation + '.genes_excluded_exon_shared'), file=sys.stderr)
            np.savetxt(options.annotation + '.genes_excluded_exon_shared', rm_ids, fmt='%s', delimiter='\t')
            gene_names = np.array([x.name for x in genes], dtype='str')
            k_idx = np.where(~np.isin(gene_names, rm_ids))[0]
            genes = genes[k_idx]

    ### check whether exons within the same transcript overlap
    if options.filter_overlap_transcripts:
        rm_ids = []
        for i, g in enumerate(genes):
            for t in range(len(g.exons)):
                ### exons can be listed in any order (GENCODE: descending on the minus strand)
                exons = g.exons[t][np.argsort(g.exons[t][:, 0], kind='stable'), :]
                if np.any(exons[1:, 0] < exons[:-1, 1]):
                    rm_ids.append(g.name)
        if len(rm_ids) > 0:
            rm_ids = np.unique(rm_ids)
            print('WARNING: removing %i genes from given annotation that have at least one transcript with overlapping exons.' % rm_ids.shape[0], file=sys.stderr)
            print('list of excluded genes written to: %s' % (options.annotation + '.genes_excluded_exon_overlap'), file=sys.stderr)
            np.savetxt(options.annotation + '.genes_excluded_exon_overlap', rm_ids, fmt='%s', delimiter='\t')
            gene_names = np.array([x.name for x in genes], dtype='str')
            k_idx = np.where(~np.isin(gene_names, rm_ids))[0]
            genes = genes[k_idx]

    ### do we have any genes left?
    if genes.shape[0] == 0:
        print('\nERROR: there are no valid genes left in the input. Please verify correctnes of input annotation.\n', file=sys.stderr)
        sys.exit(1)

    return genes


