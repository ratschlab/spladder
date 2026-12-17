#! /usr/bin/env python
import sys
import os
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors
plt.style.use('seaborn-v0_8-whitegrid')
import matplotlib.gridspec as gridspec
import numpy as np
import pickle
import h5py
import copy
from collections import namedtuple

from . import settings
from .count import compute_gene_expression
from .viz.graph import *
from .viz.coverage import *
from .viz.genelets import *
from .viz import axes as vax
from .helpers import decodeUTF8
from .helpers_viz import *

### intermediate fix to load pickle files stored under previous version
from .classes import gene as cgene
from .classes import splicegraph as csplicegraph
from .classes import segmentgraph as csegmentgraph
from .classes import datatrack as dt
sys.modules['modules.classes.gene'] = cgene
sys.modules['modules.classes.splicegraph'] = csplicegraph
sys.modules['modules.classes.segmentgraph'] = csegmentgraph

EVENT_TYPES = ['exon_skip', 'intron_retention', 'alt_3prime', 'alt_5prime', 'mult_exon_skip', 'mutex_exons']

def _unique(values):
    """remove duplicates, keep the order"""
    out = []
    for v in values:
        if not v in out:
            out.append(v)
    return out

def _add_ax(axes, fig, gs):
    axes.append(fig.add_subplot(gs[len(axes), 0]))
    return axes[-1]

def _parse_event_info(event_specs, gids, options):
    """Return the list of [event_type, event_idx] described by event_specs. An event is given by its ID
    (e.g., exon_skip.3 or exon_skip_3). A bare event type (or 'any') stands for all confirmed events of
    that type in the genes gids."""

    id_array = []
    for e in event_specs:
        ### if there is no number in the event name, we assume all events of that type
        if len([_ for _ in re.split(r'[._]', e) if _.isdigit()]) == 0:
            if e == 'any':
                curr_event_types = EVENT_TYPES
            elif not e in EVENT_TYPES:
                sys.stderr.write('ERROR: Given event type (%s) is not in the list of allowed event types (%s)\n' % (e, ','.join(EVENT_TYPES)))
                sys.exit(1)
            else:
                curr_event_types = [e]
            if len(gids) == 0:
                sys.stderr.write('ERROR: the event type "%s" was given without an event number. This selects all events of that type in the genes given with --range gene ..., but no gene was given.\n' % e)
                sys.exit(1)
            found = []
            for gene_id in gids:
                for t in curr_event_types:
                    found.extend([[t, _] for _ in get_event_ids_from_gene(gene_id, t, options.outdir, options.confidence, options.merge)])
            if len(found) == 0:
                sys.stderr.write('WARNING: no confirmed events of type %s found in the given gene(s)\n' % e)
            id_array.extend(found)
        else:
            ### normally parse event ID
            eid = e.rsplit('.', 1)
            if len(eid) == 1:
                eid = e.rsplit('_', 1)
            if len(eid) == 1 or not eid[-1].isdigit() or not eid[0] in EVENT_TYPES:
                sys.stderr.write('ERROR: provided event ID "%s" could not be parsed, please check for correctness\n' % e)
                sys.exit(1)
            id_array.append([eid[0], int(eid[-1]) - 1])

    return _unique(id_array)

def _parse_gene_info(gene_specs, all_gene_names):
    """Return the indices of the given genes"""

    return _unique([find_gene_idx(g, all_gene_names) for g in gene_specs])

def _load_genes(gids, options):
    if len(gids) == 0:
        return []
    return list(load_genes(options.outdir, options.confidence, options.merge, options.validate_sg, options.verbose, np.array(gids)))

def _load_events(eids, options):
    if len(eids) == 0:
        return []
    return load_events(eids, options.outdir, options.confidence, options.merge, options.verbose)

def _parse_test_info(test_info, options, data_tracks, test_tag):

    ### get correct testing directory: test results are in <outdir>/<TESTCASE> or, if --testdir
    ### is given, in <testdir>/<TESTCASE> or <testdir> itself
    testcase = 'testing' if len(test_info) == 0 or test_info[0] == 'default' else test_info[0]
    if options.testdir == '-':
        testdir = os.path.join(options.outdir, testcase)
    elif os.path.exists(os.path.join(options.testdir, testcase)):
        testdir = os.path.join(options.testdir, testcase)
    else:
        testdir = options.testdir
    if not os.path.exists(testdir):
        sys.stderr.write('ERROR: directory containing test results (%s) could not be found.\n' % testdir)
        sys.exit(1)

    ### get event types to be plotted
    if len(test_info) < 2 or test_info[1] == 'any':
        event_types = EVENT_TYPES
        warn_missing = False
    else:
        event_types = test_info[1].split(',')
        warn_missing = True
        for event_type in event_types:
            if not event_type in EVENT_TYPES:
                sys.stderr.write('ERROR: Given event type (%s) is not in the list of allowed event types (%s)\n' % (event_type, ','.join(EVENT_TYPES)))
                sys.exit(1)

    ### get number of top events to be plotted
    if len(test_info) < 3:
        topk = 1
    else:
        topk = int(test_info[2])

    for event_type in event_types:

        fname_pickle = os.path.join(testdir, 'test_setup_C%i_%s.pickle' % (options.confidence, event_type))
        fname_result = os.path.join(testdir, 'test_results_C%i_%s.tsv' % (options.confidence, event_type))
        if not os.path.exists(fname_pickle) or not os.path.exists(fname_result):
            if warn_missing:
                sys.stderr.write('WARNING: no test information found for event type %s in %s.\nPlease make sure that test results for this event type are available. If this is the case, try to re-run the test using the latest version of SplAdder.\n' % (event_type, testdir))
            continue

        ### load test setup
        test_setup = pickle.load(open(fname_pickle, 'rb'), encoding='latin1')
        halfsize = test_setup['dmatrix1'].shape[0] // 2
        idxA = np.where(test_setup['dmatrix1'][:halfsize, 2] == 1)[0]
        idxB = np.where(test_setup['dmatrix1'][:halfsize, 2] == 0)[0]
        ### iterate over top k test results
        for k, line in enumerate(open(fname_result, 'r')):
            if k == 0:
                continue
            if k > topk:
                break
            sl = line.strip().split('\t')
            data_tracks.append([])
            data_tracks[-1].append(['segments', test_setup['labels'][0] + ':' + ','.join(test_setup['event_samples'][idxA]), test_setup['labels'][1] + ':' + ','.join(test_setup['event_samples'][idxB])])
            data_tracks[-1].append(['event', sl[0]])
            data_tracks[-1].append(['gene', sl[4]])
            test_tag.append('.difftest_%s' % sl[0])


def _set_plotting_range(genes, events, coords):
    plotrange = None
    for g in genes:
        if not plotrange:
            plotrange = [g.start, g.stop]
        else:
            plotrange[0] = min(g.start, plotrange[0])
            plotrange[1] = max(g.stop, plotrange[1])
    for e in events:
        if not plotrange:
            plotrange = [e.exons2.min(), e.exons2.max()]
        else:
            plotrange[0] = min(e.exons2.min(), plotrange[0])
            plotrange[1] = max(e.exons2.max(), plotrange[1])
    for c in coords:
        if not plotrange:
            plotrange = [c.start, c.stop]
        else:
            plotrange[0] = min(c.start, plotrange[0])
            plotrange[1] = max(c.stop, plotrange[1])

    if plotrange is None:
        sys.stderr.write('ERROR: no plotting range could be determined. Please provide a range with --range or a gene or event in a splicegraph, transcript or event track.\n')
        sys.exit(1)

    if plotrange[1] - plotrange[0] > 1000000:
        sys.stderr.write('ERROR: plotting range has a width of more than 1 000 000 positions (%i) - aborting\n' % (plotrange[1] - plotrange[0]))
        sys.exit(1)

    ### slightly increase plotrange to get margins to left and right
    plotrange_orig = copy.copy(plotrange)
    delta = max(10, int((plotrange[1] - plotrange[0]) * 0.05))
    plotrange[0] -= delta
    plotrange[1] += delta
    plotrange[0] = max(plotrange[0], 0)

    return plotrange, plotrange_orig

def _load_size_factors(options):

    fname_gene_exp = re.sub(r'.pickle$', '.gene_exp.hdf5', get_gene_fname(options))

    if not os.path.exists(fname_gene_exp):
        ### the read length only scales all counts, it does not change the size factors
        if not hasattr(options, 'readlen'):
            options.readlen = 50
        fname_count = re.sub(r'.gene_exp.hdf5$', '.count.hdf5', fname_gene_exp)
        fname_genes = re.sub(r'.gene_exp.hdf5$', '.pickle', fname_gene_exp)
        compute_gene_expression(options, fname_genes, fname_count, fname_gene_exp)

    IN = h5py.File(fname_gene_exp, 'r')
    sf = IN['size_factors'][:]
    samples = decodeUTF8(IN['samples'][:])
    IN.close()

    return sf, samples

def _check_plot_options(options):
    """stop with an error message for invalid figure size, colour or subsample options"""

    for name, value in [('--width', options.fig_width), ('--track-height', options.track_height)]:
        if value <= 0:
            sys.stderr.write('ERROR: %s must be positive (given: %s)\n' % (name, value))
            sys.exit(1)
    for color in (options.colors or []):
        if not matplotlib.colors.is_color_like(color):
            sys.stderr.write("ERROR: --colors: '%s' is not a valid colour (use a matplotlib colour name or a hex code such as '#1f77b4')\n" % color)
            sys.exit(1)
    if options.subsample < 0:
        sys.stderr.write('ERROR: --subsample must be 0 (all files) or positive (given: %i)\n' % options.subsample)
        sys.exit(1)


def _group_colors(colors=None):
    """colours of the sample groups: the given ones, or the colours of the tab10 colour map in order"""

    if colors:
        return list(colors)
    return [plt.get_cmap('tab10')(i) for i in range(10)]


def spladder_viz(options):

    """Main visualization code"""

    ### parse parameters from options object
    options = settings.parse_args(options, identity='viz')
    _check_plot_options(options)

    ### create plot directory if it does not exist yet
    dirname = options.outdir if options.testdir == '-' else options.testdir
    if not os.path.exists(os.path.join(dirname, 'plots')):
        os.makedirs(os.path.join(dirname, 'plots'))

    if options.format == 'd3':
        try:
            import mpld3
            from mpld3 import plugins
        except ImportError:
            sys.stderr.write("ERROR: missing package for output format d3. Package mpld3 required\n")
            sys.exit(1)

    ### load gene information
    all_gene_names = get_gene_names(options.outdir, options.confidence, options.merge, options.validate_sg, options.verbose)

    ### colours of the sample groups in coverage and segments tracks
    group_colors = _group_colors(options.colors)

    ### Data Range
    RangeData = namedtuple('RangeData', ['chr', 'start', 'stop'])

    plots = []
    test_tag = []
    ### if the --test option was given, populate the options object with additional track fields
    ### otherwise just create a single plot
    if options.test is None:
        plots.append(options.data_tracks)
        test_tag.append('')
    else:
        for test_info in options.test:
            _parse_test_info(test_info, options, plots, test_tag)
        for plot_data in plots:
            if len(options.data_tracks) > 0:
                plot_data.extend(options.data_tracks)

    ### generate all plots to be completed
    for p, plot_data in enumerate(plots):

        ### get range information: genes first, as bare event types refer to them
        gids, eids, coords = [], [], []
        if len(options.range) > 0:
            range_genes = [_ for _ in options.range if _[0] == 'gene']
            range_events = [_ for _ in options.range if _[0] == 'event']
            range_coords = [_ for _ in options.range if _[0] == 'coordinate']
        ### check data tracks for range information if no --range was given
        ### (gene is only used internally for --test mode)
        else:
            range_genes = [_ for _ in plot_data if _[0] in ['splicegraph', 'transcript', 'gene']]
            range_events = [_ for _ in plot_data if _[0] == 'event']
            range_coords = []
        for range_info in range_genes:
            gids.extend(_parse_gene_info(range_info[1:], all_gene_names))
        gids = _unique(gids)
        for range_info in range_events:
            eids.extend(_parse_event_info(range_info[1:], gids, options))
        eids = _unique(eids)
        for range_info in range_coords:
            if len(range_info) != 4:
                sys.stderr.write('ERROR: a coordinate range is given as: --range coordinate CHROMOSOME START STOP\n')
                sys.exit(1)
            coords.append(RangeData._make([range_info[1], int(range_info[2]), int(range_info[3])]))
        genes = _load_genes(gids, options)
        events = _load_events(eids, options)

        ### check that everything is on the same chromosome
        plotchrm = np.unique([_.chr for _ in events + genes + coords])
        if plotchrm.shape[0] > 1:
            sys.stderr.write('ERROR: the provided gene/event/coordinate ranges are on different chromosomes and canot be plotted jointly\n')
            sys.exit(1)

        ### identify the plotting range
        plotrange, plotrange_orig = _set_plotting_range(genes, events, coords)

        ### parse all elements to be plotted as data tracks (gene only defines the range)
        data_tracks = []
        for data_element in plot_data:
            track_types = data_element[0].split(',')
            for track_type in track_types:
                track = dt.DataTrack(track_type, data_element[1:])
                if track.type != 'gene':
                    data_tracks.append(track)
        if len(data_tracks) == 0:
            sys.stderr.write('ERROR: no data track given to plot (use --track)\n')
            sys.exit(1)

        ### set up figure and layout
        gs = gridspec.GridSpec(len(data_tracks), 1, hspace=0.05)
        fig = plt.figure(figsize=(options.fig_width, options.track_height * len(data_tracks)), dpi=200)

        axes = []
        size_factors = None
        for i,data_track in enumerate(data_tracks):

            ### plot splicing graph
            if data_track.type == 'splicegraph':
                ax = _add_ax(axes, fig, gs)
                _genes = genes if len(data_track.gene_info) == 0 else _load_genes(_parse_gene_info(data_track.gene_info, all_gene_names), options)
                for gene in _genes:
                    gene.from_sparse()
                    plot_graph(gene.splicegraph.vertices, gene.splicegraph.edges, ax, xlim=plotrange, label=gene.name)
                    gene.to_sparse()
                ax.set_ylabel('splicing graph')
                ax.get_yaxis().set_label_coords(1.02,0.5)
            ### plot annotated transcripts
            if data_track.type == 'transcript':
                ax = _add_ax(axes, fig, gs)
                _genes = genes if len(data_track.gene_info) == 0 else _load_genes(_parse_gene_info(data_track.gene_info, all_gene_names), options)
                ### one row per transcript
                transcripts = [[exons] for gene in _genes for exons in gene.exons]
                labels = [t for gene in _genes for t in gene.transcripts]
                if len(transcripts) > 0:
                    multiple(transcripts, ax=ax, x_range=plotrange, labels=labels, grid=True)
                ax.set_ylabel('transcripts')
                ax.get_yaxis().set_label_coords(1.02,0.5)
            ### plot events
            if data_track.type == 'event':
                ax = _add_ax(axes, fig, gs)
                ### no event ids given - plot the one from range
                if len(data_track.event_info) == 0:
                    _events = events
                ### events are given in the track - plot those instead
                else:
                    _events = _load_events(_parse_event_info(data_track.event_info, gids, options), options)
                event_list = [[event.exons1, event.exons2] for event in _events]
                labels = ['_'.join([_.event_type, str(_.id)]) for _ in _events]
                if len(event_list) > 0:
                    multiple(event_list, ax=ax, x_range=plotrange, color='green', padding=None, grid=True, labels=labels)
                else:
                    ax.set_xlim(plotrange)
                vax.clean_axis(ax, allx=True)
                ax.set_ylabel('events')
                ax.get_yaxis().set_label_coords(1.02,0.5)
            ### plot coverage tracks
            if data_track.type == 'coverage':
                if size_factors is None:
                    size_factors, sf_samples = _load_size_factors(options)
                ax = _add_ax(axes, fig, gs)
                caxes = []
                labels = []
                for g, bam_group in enumerate(data_track.bam_fnames):
                    label = 'group %i' % (g + 1) if len(data_track.group_labels[g]) == 0 else data_track.group_labels[g]
                    caxes.append(cov_from_bam(plotchrm[0],
                                              plotrange[0],
                                              plotrange[1],
                                              bam_group,
                                              subsample=options.subsample,
                                              ax=ax,
                                              intron_cnt=True,
                                              log=options.log,
                                              xlim=plotrange,
                                              color_cov=group_colors[g % len(group_colors)],
                                              color_intron_edge=group_colors[g % len(group_colors)],
                                              grid=True,
                                              min_intron_cnt=options.mincount,
                                              return_legend_handle=True,
                                              label=label,
                                              size_factors=size_factors,
                                              sf_samples=sf_samples,
                                              cram_ref=options.ref_genome))
                    labels.append(label)
                ax.get_yaxis().set_label_coords(1.02,0.5)
                if len(caxes) > 0:
                    ax.legend(caxes, labels)
            ### plot segment counts
            if data_track.type == 'segments':
                if size_factors is None:
                    size_factors, sf_samples = _load_size_factors(options)
                ax = _add_ax(axes, fig, gs)
                ### genes of the range, or else the genes of the events in the range
                _genes = genes
                _gids = gids
                if len(_genes) == 0 and len(events) > 0:
                    _gids = _unique([int(_.gene_idx) for _ in events])
                    _genes = _load_genes(_gids, options)
                for g, gid in enumerate(_gids):
                    (segments, edges, edge_idx, samples) = get_seg_counts(gid, options.outdir, options.confidence, options.merge, options.validate_sg)
                    assert np.all(samples == sf_samples)
                    ### one group per given sample list, or all samples as a single group
                    seg_sample_idx = None
                    seg_labels = None
                    if len(data_track.samples) > 0:
                        seg_sample_idx = []
                        seg_labels = []
                        for t, track_samples in enumerate(data_track.samples):
                            idx = np.where(np.isin(samples, track_samples))[0]
                            if idx.shape[0] < track_samples.shape[0]:
                                sys.stderr.write('WARNING: %i of the samples given for the segments track are not part of this SplAdder run and are ignored\n' % (track_samples.shape[0] - idx.shape[0]))
                            seg_sample_idx.append(idx)
                            seg_labels.append('group %i' % (t + 1) if len(data_track.group_labels[t]) == 0 else data_track.group_labels[t])
                    _genes[g].from_sparse()
                    cov_from_segments(_genes[g], segments, edges, edge_idx, size_factors, ax, xlim=plotrange, log=options.log, grid=True, order='C', sample_idx=seg_sample_idx, labels=(seg_labels if g == 0 else None), colors=group_colors)
                    _genes[g].to_sparse()
                ax.get_yaxis().set_label_coords(1.02,0.5)
                ax.set_ylabel('segment counts')

        ### set x axis ticks
        for i, ax in enumerate(axes):
            if i == len(axes) - 1:
                ax.set_xticks(np.around(np.linspace(plotrange_orig[0], plotrange_orig[1], 10)))
                if plotchrm.shape[0] > 0:
                    ax.set_xlabel('chromosome ' + plotchrm[0])
            else:
                ax.set_xticks([])

        ### save plot into file
        if options.format == 'd3':
            out_fname = os.path.join(dirname, 'plots', '%s%s.html' % (options.outbase, test_tag[p]))
            plugins.clear(fig)
            plugins.connect(fig, plugins.Zoom(enabled=True))
            mpld3.save_html(fig, open(out_fname, 'w'))
        else:
            out_fname = os.path.join(dirname, 'plots', '%s%s.%s' % (options.outbase, test_tag[p], options.format))
            plt.savefig(out_fname, format=options.format, bbox_inches='tight')
        plt.close(fig)
