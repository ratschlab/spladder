import numpy as np
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import h5py
import sys
import os
import pickle
import warnings
import time
import datetime
from scipy.optimize import minimize_scalar
from scipy.special import polygamma
from scipy.stats import chi2,nbinom,scoreatpercentile
import numpy.random as npr
import glob

from .alt_splice import quantify
from .count import get_size_factors
from .testing import likelihood
from . import settings
from .viz import diagnose as plot

import multiprocessing as mp

from .helpers import log_progress, decodeUTF8, init_worker


class TestingSkipped(Exception):
    """The current event type cannot be tested; the message says why."""
    __test__ = False


def _samples_without_size_factor(sf, samples):
    """Names of the samples whose size factor could not be estimated (no counts)."""
    return [samples[i] for i in np.where(~np.isfinite(sf) | (sf <= 0))[0]]

TIME0 = time.time()

def _match_samples(query, samples, fname):
    """Return the index of each query sample in samples, keeping the query order.

    Exits with an error if a query sample is unknown, listed more than once, or
    ambiguous, since silently dropping one would shift samples between the
    tested conditions."""

    query = np.asarray(query)
    errors = []
    uniq, cnt = np.unique(query, return_counts=True)
    if np.any(cnt > 1):
        errors.append('samples given more than once (check for duplicate file names within or across conditions): %s' % ', '.join(uniq[cnt > 1]))
    missing = [x for x in query if np.sum(samples == x) == 0]
    if len(missing) > 0:
        errors.append('samples not found in %s: %s' % (fname, ', '.join(missing)))
    ambiguous = [x for x in uniq if np.sum(samples == x) > 1]
    if len(ambiguous) > 0:
        errors.append('sample names occurring more than once in %s: %s' % (fname, ', '.join(ambiguous)))
    if len(errors) > 0:
        print('\nERROR: the samples given for conditions A and B do not match the samples of the SplAdder run:', file=sys.stderr)
        for e in errors:
            print('  - %s' % e, file=sys.stderr)
        print('Available samples: %s\n' % ', '.join(samples), file=sys.stderr)
        sys.exit(1)

    return np.array([np.where(samples == x)[0][0] for x in query], dtype='int')


def _get_gene_expression(options, fname_exp_hdf5, sample_subset=None):

    IN = h5py.File(fname_exp_hdf5, 'r')

    if hasattr(options, 'non_alt_norm') and options.non_alt_norm:
        gene_counts = IN['raw_count_non_alt'][:]
    else:
        gene_counts = IN['raw_count'][:]
    samples = decodeUTF8(IN['samples'][:])
    gene_ids = decodeUTF8(IN['gene_ids'][:])
    gene_symbols = decodeUTF8(IN['gene_symbols'][:])
    IN.close()

    if sample_subset is None:
        sample_idx = np.arange(samples.shape[0])
    else:
        sample_idx = _match_samples(sample_subset, samples, fname_exp_hdf5)

    return (gene_counts[:, sample_idx], samples[sample_idx], sample_idx, gene_ids, gene_symbols)


def coverage_filter(counts, sf, n_a, options):
    """Select the event isoforms with enough junction coverage for testing.

    counts holds the junction counts of one isoform per row, the first n_a
    columns are group A, the remaining ones group B; sf are the matching size
    factors. An isoform passes if, in at least one of the two groups, the
    fraction of samples with a count of at most 1 is not larger than
    options.max_0_frac, and if the sum of its size factor normalized counts
    over all samples is at least options.min_count."""

    near_zero = counts <= 1
    keep = ((np.mean(near_zero[:, :n_a], axis=1) <= options.max_0_frac) |
            (np.mean(near_zero[:, n_a:], axis=1) <= options.max_0_frac))
    keep &= (np.sum(counts / sf, axis=1) >= options.min_count)

    return keep


def estimate_dispersion_chunk(gene_counts, matrix, sf, options, idx, est_idx, log=False):

    disp_raw = np.empty((idx.shape[0], 1), dtype='float')
    disp_raw.fill(np.nan)
    disp_raw_conv = np.zeros((idx.shape[0], 1), dtype='bool')

    npr.seed(23)
    for i in range(idx.shape[0]):

        if log:
            log_progress(i, idx.shape[0])

        ### only isoforms that pass the coverage filter are estimated; an
        ### isoform without any junction count cannot be fitted
        if not est_idx[i]:
            continue
        disp = 0.1
        resp = gene_counts[i, :].astype('int')
        if np.all(resp[:int(resp.shape[0] / 2)] == 0):
            continue

        for j in range(10):
            modNB  = sm.GLM(resp, matrix, family=sm.families.NegativeBinomial(alpha=disp), offset=np.log(sf))
            result = modNB.fit()

            np.set_printoptions(12)

            last_disp = disp
            yhat = result.mu
            sign = -1.0
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                res = minimize_scalar(likelihood.adj_loglikelihood_scalar, args=(matrix, resp, yhat, sign), method='Bounded', bounds=(0, 10.0), tol=1e-5)
            disp = res.x

            if abs(np.log(disp) - np.log(last_disp)) < 1e-4:
                disp_raw[i] = disp
                disp_raw_conv[i] = True
                break
        else:
            disp_raw[i] = disp
            disp_raw_conv[i] = False
    if log:
        log_progress(idx.shape[0], idx.shape[0])

    return (disp_raw, disp_raw_conv, idx)


def estimate_dispersion(gene_counts, matrix, sf, options, event_type, est_idx):

    if options.verbose:
        print('Estimating raw dispersions')

    if options.parallel > 1:
        disp_raw = np.empty((gene_counts.shape[0], 1), dtype='float')
        disp_raw.fill(np.nan)
        disp_raw_conv = np.zeros((gene_counts.shape[0], 1), dtype='bool')

        pool = mp.Pool(processes=options.parallel, initializer=init_worker)
        binsize = 30
        idx_chunks = [np.arange(x, min(x + binsize, gene_counts.shape[0])) for x in range(0, gene_counts.shape[0], binsize)]

        try:
            result = [pool.apply_async(estimate_dispersion_chunk, args=(gene_counts[idx, :], matrix, sf, options, idx, est_idx[idx])) for idx in idx_chunks]
            res_cnt = 0
            while result:
                tmp = result.pop(0).get()
                for i, j in enumerate(tmp[2]):
                    if options.verbose:
                        log_progress(res_cnt, gene_counts.shape[0])
                        res_cnt += 1
                    disp_raw[j] = tmp[0][i]
                    disp_raw_conv[j] = tmp[1][i]
            if options.verbose:
                log_progress(gene_counts.shape[0], gene_counts.shape[0])
                print('')
            pool.terminate()
            pool.join()
        except KeyboardInterrupt:
            print('Keyboard Interrupt - exiting', file=sys.stderr)
            pool.terminate()
            pool.join()
            sys.exit(1)
    else:
        (disp_raw, disp_raw_conv, _) = estimate_dispersion_chunk(gene_counts, matrix, sf, options, np.arange(gene_counts.shape[0]), est_idx, log=options.verbose)

    if np.sum(disp_raw_conv) == 0:
        raise TestingSkipped('none of the %i %s event isoforms has a converged dispersion estimate (events with too few counts are not estimated)' % (gene_counts.shape[0], event_type))

    if options.diagnose_plots:
        plot.mean_variance_plot(counts=gene_counts,
                                disp=disp_raw,
                                matrix=matrix,
                                figtitle='Raw Dispersion Estimate',
                                filename=os.path.join(options.plot_dir, 'dispersion_raw_%s.%s' % (event_type, options.plot_format)),
                                options=options)

    return (disp_raw, disp_raw_conv)


def fit_dispersion(counts, disp_raw, disp_conv, sf, options, dmatrix1, event_type):

    mean_count = np.mean(counts / sf, axis=1)[:, np.newaxis]
    index = np.where(disp_conv)[0]

    lowerBound = np.percentile(np.unique(disp_raw[index]), 1)
    upperBound = np.percentile(np.unique(disp_raw[index]), 99)

    ### events without a raw estimate (NaN, filtered) are not used for the fit
    ### and keep NaN, so that they are skipped in the subsequent steps
    with np.errstate(invalid='ignore'):
        idx = np.where((disp_raw > lowerBound) & (disp_raw < upperBound))[0]

    ### the trend has two parameters; with fewer than two events between the
    ### bounds (or a failed fit) it cannot be fitted, so use a constant trend:
    ### the median of the converged raw estimates
    Lambda = None
    if idx.shape[0] >= 2:
        matrix = np.ones((idx.shape[0], 2), dtype='float')
        matrix[:, 0] /= mean_count[idx].ravel()

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            modGamma = sm.GLM(disp_raw[idx], matrix, family=sm.families.Gamma(sm.families.links.Identity()))
            try:
                Lambda = modGamma.fit().params
            except ValueError:
                Lambda = None
        if Lambda is not None and not np.all(np.isfinite(Lambda)):
            Lambda = None
    if Lambda is None:
        idx = index
        Lambda = np.array([0.0, np.median(disp_raw[idx])])
        warnings.warn('Too few %s events (%i with a converged dispersion estimate) to fit a dispersion trend; using a constant fitted dispersion of %.3g' % (event_type, index.shape[0], Lambda[1]))

    disp_fitted = disp_raw.copy()
    ok_idx = np.where(~np.isnan(disp_fitted))[0]
    disp_fitted[ok_idx] = Lambda[0] / mean_count[ok_idx] + Lambda[1]

    ### the identity link does not constrain the trend to positive values;
    ### a non-positive dispersion is undefined, so clamp it to the smallest
    ### raw dispersion used for the fit
    neg_idx = np.where(disp_fitted <= 0)[0]
    if neg_idx.shape[0] > 0:
        min_disp = max(lowerBound, 1e-8)
        warnings.warn('The fitted dispersion trend is not positive for %i of %i %s events; setting their fitted dispersion to %.3g' % (neg_idx.shape[0], ok_idx.shape[0], event_type, min_disp))
        disp_fitted[neg_idx] = min_disp

    if np.sum(disp_fitted[ok_idx] > 0) > 0:
        print("Found dispersion fit")

    if options.diagnose_plots:
        plot.mean_variance_plot(counts=counts,
                                disp=disp_fitted,
                                matrix=dmatrix1,
                                figtitle='Fitted Dispersion Estimate',
                                filename=os.path.join(options.plot_dir, 'dispersion_fitted_%s.%s' % (event_type, options.plot_format)),
                                options=options)

    return (disp_fitted, Lambda, idx)


def adj_loglikelihood_shrink_scalar_onedisper(disp, explanatory, response, yhat, dispFitted, varPrior, sign):
    """
    """

    loglik_adj = adj_loglikelihood_scalar(disp, explanatory, response, yhat, 1.0)
    logprior = (np.log(disp) - np.log(dispFitted)) ** 2 / (2 * varPrior ** 2)
    loglik_adj_shrk = loglik_adj - logprior

    return loglik_adj_shrk * sign


def adj_loglikelihood_scalar(disp, X, y, mu, sign):

    n = 1 / disp
    p = n / (n + mu)
    loglik = sum(nbinom.logpmf(y, n, p))

    diagVec = mu / (1 + mu * disp)
    diagWM = np.diag(diagVec)
    xtwx = np.dot(np.dot(X.T, diagWM), X)
    coxreid = 0.5 * np.log(np.linalg.det(xtwx))

    return (loglik - coxreid) * sign


def adjust_dispersion_chunk(counts, dmatrix1, disp_raw, disp_fitted, varPrior, sf, options, idx, log=False):

    disp_adj = np.empty((counts.shape[0], 1))
    disp_adj.fill(np.nan)
    disp_adj_conv = np.zeros_like(disp_adj, dtype='bool')
    error_cnt = 0

    for i in range(idx.shape[0]):

        if log:
            log_progress(i, idx.shape[0])

        if not np.isnan(disp_raw[i]):

            ### init dispersion and response
            disp = 0.1
            resp = counts[i, :].astype('int')

            ### run for max 10 iterations
            for j in range(10):
                modNB = sm.GLM(resp, dmatrix1, family=sm.families.NegativeBinomial(alpha=disp), offset=np.log(sf))
                result = modNB.fit()

                dispBef = disp
                yhat = result.mu
                sign = -1.0
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    try:
                        res = minimize_scalar(adj_loglikelihood_shrink_scalar_onedisper, args=(dmatrix1, resp, yhat, disp_fitted[i], varPrior, sign), method='Bounded', bounds=(0, 10.0), tol=1e-5)
                    except TypeError:
                        disp_adj[i] = disp
                        disp_adj_conv[i] = False
                        error_cnt += 1
                        break
                disp = res.x

                if abs(np.log(disp) - np.log(dispBef)) < 1e-4:
                    disp_adj[i] = disp
                    disp_adj_conv[i] = True
                    break
            else:
                disp_adj[i] = disp
                disp_adj_conv[i] = False
    if log:
        log_progress(idx.shape[0], idx.shape[0])
        print('')

    #if error_cnt > 0:
    #    print 'Warning: %i events did not fit due to a TypeError' % error_cnt

    return (disp_adj, disp_adj_conv, idx)


def adjust_dispersion(counts, dmatrix1, disp_raw, disp_fitted, idx, sf, options, event_type):

    if options.verbose:
        print('Estimating adjusted dispersions.')

    varLogDispSamp = polygamma(1, (dmatrix1.shape[0] - dmatrix1.shape[1] ) / 2) ## number of samples - number of coefficients
    varPrior = calculate_varPrior(disp_raw, disp_fitted, idx, varLogDispSamp)

    if options.parallel > 1:
        disp_adj = np.empty((counts.shape[0], 1))
        disp_adj.fill(np.nan)
        disp_adj_conv = np.zeros_like(disp_adj, dtype='bool')

        pool = mp.Pool(processes=options.parallel, initializer=init_worker)
        binsize = 30
        idx_chunks = [np.arange(x, min(x + binsize, counts.shape[0])) for x in range(0, counts.shape[0], binsize)]

        try:
            result = [pool.apply_async(adjust_dispersion_chunk, args=(counts[cidx, :], dmatrix1, disp_raw[cidx], disp_fitted[cidx], varPrior, sf, options, cidx,)) for cidx in idx_chunks]
            res_cnt = 0
            while result:
                tmp = result.pop(0).get()
                for i, j in enumerate(tmp[2]):
                    if options.verbose:
                        log_progress(res_cnt, counts.shape[0])
                        res_cnt += 1
                    disp_adj[j] = tmp[0][i]
                    disp_adj_conv[j] = tmp[1][i]
            if options.verbose:
                log_progress(counts.shape[0], counts.shape[0])
                print('')
            pool.terminate()
            pool.join()
        except KeyboardInterrupt:
            print('Keyboard Interrupt - exiting', file=sys.stderr)
            pool.terminate()
            pool.join()
            sys.exit(1)
    else:
        (disp_adj, disp_adj_conv, _) = adjust_dispersion_chunk(counts, dmatrix1, disp_raw, disp_fitted, varPrior, sf, options, np.arange(counts.shape[0]), log=options.verbose)

    if options.diagnose_plots:
        plot.mean_variance_plot(counts=counts,
                           disp=disp_adj,
                           matrix=dmatrix1,
                           figtitle='Adjusted Dispersion Estimate',
                           filename=os.path.join(options.plot_dir, 'dispersion_adjusted_%s.%s' % (event_type, options.plot_format)),
                           options=options)

    return (disp_adj, disp_adj_conv)


def test_count_chunk(gene_counts, disp_adj, sf, dmatrix0, dmatrix1, options, test_idx, idx, log=False):

    pval = np.zeros((gene_counts.shape[0], 1), dtype='float')
    pval.fill(np.nan)
    npr.seed(23)

    for i in range(idx.shape[0]):

        if log:
            log_progress(i, idx.shape[0])

        if np.isnan(disp_adj[i]) or not test_idx[i]:
            continue

        response = gene_counts[i, :].astype('int')
        modNB0 = sm.GLM(response, dmatrix0, family=sm.families.NegativeBinomial(alpha=disp_adj[i]), offset=np.log(sf))
        modNB1 = sm.GLM(response, dmatrix1, family=sm.families.NegativeBinomial(alpha=disp_adj[i]), offset=np.log(sf))
        try:
            result0 = modNB0.fit()
            result1 = modNB1.fit()
        except Exception as e:
            print('\nWARNING: model fit failed (%s) - skipping' % str(e), file=sys.stderr)
            #traceback.print_exc(file=sys.stderr)
            continue

        pval[i] = chi2.sf(result0.deviance - result1.deviance, dmatrix1.shape[1] - dmatrix0.shape[1])

    if log:
        log_progress(idx.shape[0], idx.shape[0])
        print('')

    return (pval, idx)


def test_count(gene_counts, disp_adj, sf, dmatrix0, dmatrix1, options, test_idx):

    if options.verbose:
        print('Running the statistical test.')

    if options.parallel > 1:
        pval = np.zeros((gene_counts.shape[0], 1), dtype='float')
        pval.fill(np.nan)

        pool = mp.Pool(processes=options.parallel, initializer=init_worker)
        binsize = 30
        idx_chunks = [np.arange(x, min(x + binsize, gene_counts.shape[0])) for x in range(0, gene_counts.shape[0], binsize)]

        try:
            result = [pool.apply_async(test_count_chunk, args=(gene_counts[cidx, :], disp_adj[cidx], sf, dmatrix0, dmatrix1, options, test_idx[cidx], cidx)) for cidx in idx_chunks]
            res_cnt = 0
            while result:
                tmp = result.pop(0).get()
                for i, j in enumerate(tmp[1]):
                    if options.verbose:
                        log_progress(res_cnt, gene_counts.shape[0])
                        res_cnt += 1
                    pval[j] = tmp[0][i]
            if options.verbose:
                log_progress(gene_counts.shape[0], gene_counts.shape[0])
                print('')
            pool.terminate()
            pool.join()
        except KeyboardInterrupt:
            print('Keyboard Interrupt - exiting', file=sys.stderr)
            pool.terminate()
            pool.join()
            sys.exit(1)
    else:
        (pval, _) = test_count_chunk(gene_counts, disp_adj, sf, dmatrix0, dmatrix1, options, test_idx, np.arange(gene_counts.shape[0]), log=options.verbose)

    if options.verbose:
        print('')

    return pval


def adj_pval(pvals, options):
    """
    Perform multiple testing correction.
    """

    pvals_adj = pvals.copy()
    idx = ~np.isnan(pvals)

    if options.correction == 'BH':
        method = 'fdr_bh'
    elif options.correction == 'Bonferroni':
        method = 'bonferroni'
    elif options.correction == 'Holm':
        method = 'holm'
    elif options.correction == 'Hochberg':
        method = 'simes-hochberg'
    elif options.correction == 'Hommel':
        method = 'hommel'
    elif options.correction == 'BY':
        method = 'fdr_by'
    elif options.correction == 'TSBH':
        method = 'tsbh'
    else:
        sys.stderr.write('ERROR: The methods for multiple test correction can only accept \'Bonferroni\', \'Holm\', \'Hochberg\', \'Hommel\', \'BH\', \'BY\' or \'TSBH\' as its input.\n')
        sys.exit(1)

    ### no event was tested (all p-values are nan)
    if not np.any(idx):
        return pvals_adj

    mtc = multipletests(pvals[idx], alpha=0.1, method=method, returnsorted=False)

    pvals_adj[idx] = mtc[1]

    return pvals_adj


def calculate_varPrior(disp_raw, disp_fitted, idx, varLogDispSamp):

    logRes = np.log(disp_raw[idx]) - np.log(disp_fitted[idx])
    stdLogRes = np.median(abs(logRes - np.median(logRes))) * 1.4826

    varLogRes = stdLogRes ** 2
    varPrior = varLogRes - varLogDispSamp

    return max(varPrior, 0.1)


def run_testing(cov, dmatrix0, dmatrix1, sf, options, event_type, test_idx, est_idx=None):
    """test_idx selects the isoforms to test, est_idx the ones to estimate a
    dispersion for (default: test_idx); isoforms that pass the coverage filter
    but not the dPSI filter still help to fit the dispersion trend"""

    if est_idx is None:
        est_idx = test_idx

    ### estimate dispersion
    (disp_raw, disp_raw_conv) = estimate_dispersion(cov, dmatrix1, sf, options, event_type, est_idx)

    ### fit dispersion
    (disp_fitted, Lambda, disp_idx) = fit_dispersion(cov, disp_raw, disp_raw_conv[:, 0][:, np.newaxis], sf, options, dmatrix1, event_type)

    ### adjust dispersion estimates
    (disp_adj, disp_adj_conv) = adjust_dispersion(cov, dmatrix1, disp_raw, disp_fitted, disp_idx, sf, options, event_type)

    ### do test
    pvals = test_count(cov, disp_adj, sf, dmatrix0, dmatrix1, options, test_idx)

    ### reshape and adjust p-values
    pvals = pvals.reshape((2, int(pvals.shape[0] / 2))).T
    m_idx = np.zeros(shape=(pvals.shape[0],), dtype='int')
    #for i in range(pvals.shape[0]):
    #    if np.all(np.isnan(pvals[i, :])):
    #        continue
    #    elif np.isnan(pvals[i, 0]):
    #        m_idx[i] = 1
    #    elif np.isnan(pvals[i, 1]):
    #        m_idx[i] = 0
    #    else:
    #        m_idx[i] = np.argmin(pvals[i, :])
    #pvals = 2 * np.array([pvals[i, m_idx[i]] for i in range(pvals.shape[0])], dtype='float')
    for i in range(pvals.shape[0]):
        if np.all(np.isnan(pvals[i, :])):
            continue
        elif np.isnan(pvals[i, 0]):
            #pvals[i, 1] = np.nan
            m_idx[i] = 1
        elif np.isnan(pvals[i, 1]):
            #pvals[i, 0] = np.nan
            m_idx[i] = 0
        else:
            m_idx[i] = np.argmax(pvals[i, :])
            #m_idx[i] = np.argmin(pvals[i, :])
            #pvals[i, m_idx[i]] = min(1, 2*pvals[i, m_idx[i]])

    pvals = np.array([pvals[i, m_idx[i]] for i in range(pvals.shape[0])], dtype='float')

    offset = int(cov.shape[0] / 2)
    cov_used = np.array([cov[i, :] if m_idx[i] == 0 else cov[i + offset, :] for i in range(pvals.shape[0])], dtype=cov.dtype)
    disp_raw_used = np.array([disp_raw[i] if m_idx[i] == 0 else disp_raw[i + offset] for i in range(pvals.shape[0])], dtype=disp_raw.dtype)
    disp_adj_used = np.array([disp_adj[i] if m_idx[i] == 0 else disp_adj[i + offset] for i in range(pvals.shape[0])], dtype=disp_adj.dtype)
    ### events that were not tested keep p-value NaN and are excluded from
    ### multiple testing correction
    pvals[pvals > 1] = 1

    return (pvals, cov_used, disp_raw_used, disp_adj_used)


def spladder_test(options):

    ### parse parameters from options object
    options = settings.parse_args(options, identity='test')

    non_alt_tag = ''
    if options.non_alt_norm:
        non_alt_tag = '.non_alt'

    ### generate output directory
    outdir = os.path.join(options.outdir, 'testing%s' % non_alt_tag)
    if options.timestamp:
        outdir = '%s_%s' % (outdir, str(datetime.datetime.now()).replace(' ', '_'))
    if options.labelA != 'condA' and options.labelB != 'condB':
        outdir = '%s_%s_vs_%s' % (outdir, options.labelA, options.labelB)
    if options.out_tag != '-':
        outdir += '_%s' % options.out_tag
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    if options.diagnose_plots:
        options.plot_dir = os.path.join(outdir, 'plots')
        if not os.path.exists(options.plot_dir):
            os.makedirs(options.plot_dir)

    val_tag = ''
    if options.validate_sg:
        val_tag = '.validated'

    options.fname_genes = os.path.join(options.outdir, 'spladder', 'genes_graph_conf%i.%s%s.pickle' % (options.confidence, options.merge, val_tag))
    options.fname_count_in = os.path.join(options.outdir, 'spladder', 'genes_graph_conf%i.%s%s.count.hdf5' % (options.confidence, options.merge, val_tag))
    options.fname_exp_hdf5 = os.path.join(options.outdir, 'spladder', 'genes_graph_conf%i.%s%s.gene_exp.hdf5' % (options.confidence, options.merge, val_tag))

    ### make sure spladder build has been run with matching settings
    if not os.path.exists(options.fname_exp_hdf5):
        found = sorted(glob.glob(os.path.join(options.outdir, 'spladder', 'genes_graph_conf*.gene_exp.hdf5')))
        sys.stderr.write('\nERROR: Could not find the gene expression file %s\n' % options.fname_exp_hdf5)
        sys.stderr.write('Its name follows from --confidence (%i), --merge-strat (%s) and --validate-sg (%s), which must match the settings of spladder build.\n' % (options.confidence, options.merge, 'on' if options.validate_sg else 'off'))
        if len(found) > 0:
            sys.stderr.write('Files found in %s:\n  %s\n\n' % (os.path.join(options.outdir, 'spladder'), '\n  '.join([os.path.basename(x) for x in found])))
        else:
            sys.stderr.write('No gene expression files were found in %s. Please run spladder build with this output directory first.\n\n' % os.path.join(options.outdir, 'spladder'))
        sys.exit(1)

    condition_samples = np.r_[np.array(options.conditionA), np.array(options.conditionB)]
    if options.verbose:
        print('Loading expression counts from %s' % options.fname_exp_hdf5)
    gene_counts, gene_samples, gene_sample_idx, gene_ids, gene_symbols = _get_gene_expression(options, options.fname_exp_hdf5, sample_subset=condition_samples)

    gene_samples = np.array([x.split(':')[1] if ':' in x else x for x in gene_samples])

    ### get index of samples for difftest
    idx1 = gene_sample_idx[:len(options.conditionA)]
    idx2 = gene_sample_idx[len(options.conditionA):]

    ### estimate size factors for library size normalization
    sf_ge = get_size_factors(gene_counts, options)
    no_sf = _samples_without_size_factor(sf_ge, gene_samples)
    if len(no_sf) > 0:
        sys.stderr.write('\nERROR: %i sample(s) have no gene expression counts, so they cannot be normalized: %s\nPlease check their alignments and remove them from the conditions.\n\n' % (len(no_sf), ', '.join(no_sf)))
        sys.exit(1)

    ### handle outliers (mask with capped value)
    if options.cap_exp_outliers:
        outlier_cnt = 0
        for gidx in range(gene_counts.shape[0]):
            log_counts = np.log2(gene_counts[gidx, :] / sf_ge + 1)
            p25 = scoreatpercentile(log_counts, 25)
            p75 = scoreatpercentile(log_counts, 75)
            iqr = (p75 - p25)
            if iqr > 0:
                o_idx = np.where(log_counts > p75+(1.5*iqr))[0]
                if o_idx.shape[0] > 0:
                    cap = 2**(p75+(1.5*iqr))-1
                    gene_counts[gidx, o_idx] = (cap * sf_ge[o_idx])
                    outlier_cnt += o_idx.shape[0]
        if outlier_cnt > 0:
            total_cnt = gene_counts.shape[0] * gene_counts.shape[1]
            sys.stdout.write('\nCapped %i/%i outlier expression counts (%.2f percent)\n' % (outlier_cnt, total_cnt, float(outlier_cnt) / total_cnt * 100))

    ### test each event type individually
    for event_type in options.event_types:

        if options.verbose:
            print('Testing %s events' % event_type)

        options.fname_event_counts = os.path.join(options.outdir, '%s_%s_C%i.counts.hdf5' % (options.merge, event_type, options.confidence))
        options.fname_events = os.path.join(options.outdir, '%s_%s_C%i.pickle' % (options.merge, event_type, options.confidence))

        ### check whether we have any events at all
        if not os.path.exists(options.fname_event_counts):
            print('SKIPPING: no %s event counts found (%s); run spladder build with --event-types including %s\n' % (event_type, options.fname_event_counts, event_type), file=sys.stderr)
            continue
        with h5py.File(options.fname_event_counts, 'r') as IN:
            if not 'conf_idx' in IN:
                print('SKIPPING: no events of type %s available for testing in file %s\n' % (event_type, options.fname_event_counts), file=sys.stderr)
                continue

        ### quantify events
        (cov, psi, gene_idx, event_idx, event_samples) = quantify.quantify_from_counted_events(options.fname_event_counts, idx1, idx2, event_type, options, high_mem=options.high_memory)

        ### load confident events (for coordinate use later)
        events = None
        if len(event_idx) > 0:
            events = pickle.load(open(options.fname_events, 'rb'))[event_idx]

        if options.cap_outliers:
            log_counts = np.log2(cov[0] + 1)
            p25 = scoreatpercentile(log_counts, 25, axis=1)
            p75 = scoreatpercentile(log_counts, 75, axis=1)
            iqr = (p75 - p25)
            cap = 2**(p75 + (3*iqr)) - 1
            for c in np.where(iqr > 0)[0]:
                cov[0][c, log_counts[c, :] > (p75[c] + 3*iqr[c])] = cap[c]
            log_counts = np.log2(cov[1] + 1)
            p25 = scoreatpercentile(log_counts, 25, axis=1)
            p75 = scoreatpercentile(log_counts, 75, axis=1)
            iqr = (p75 - p25)
            cap = 2**(p75 + (3*iqr)) - 1
            for c in np.where(iqr > 0)[0]:
                cov[1][c, log_counts[c, :] > (p75[c] + 3*iqr[c])] = cap[c]

        ### estimate size factors
        sf_ev = get_size_factors(np.vstack(cov), options)
        no_sf = _samples_without_size_factor(sf_ev, gene_samples)
        if len(no_sf) > 0:
            print('SKIPPING: %i sample(s) have no counts for any %s event, so they cannot be normalized: %s\n' % (len(no_sf), event_type, ', '.join(no_sf)), file=sys.stderr)
            continue

        sf = np.r_[sf_ev, sf_ge]
        #sf = np.r_[sf_ge, sf_ge]

        assert(np.all(gene_samples == event_samples))

        ### map gene expression to event order
        curr_gene_counts = gene_counts[gene_idx, :]

        ### filter for junction coverage (zero fraction and min count)
        k_idx1 = coverage_filter(cov[0], sf_ev, idx1.shape[0], options)
        k_idx2 = coverage_filter(cov[1], sf_ev, idx1.shape[0], options)

        ### compute delta PSI
        naidx = np.all(np.isnan(psi[:, :idx1.shape[0]]), axis=1) | \
                np.all(np.isnan(psi[:, idx1.shape[0]:]), axis=1)
        psi[naidx, :] = 0
        delta_psi = np.nanmean(psi[:, :idx1.shape[0]], axis=1) - np.nanmean(psi[:, idx1.shape[0]:], axis=1)
    
        k_idx = np.where(k_idx1 | k_idx2)[0]

        if options.verbose:
            print('Exclude %i of %i %s events (%.2f percent) from testing due to low coverage' % (cov[0].shape[0] - k_idx.shape[0], cov[0].shape[0], event_type, (1 - float(k_idx.shape[0]) / cov[0].shape[0]) * 100))
        if k_idx.shape[0] == 0:
            print('All events of type %s were filtered out due to low coverage. Please try re-running with less stringent filter criteria' % event_type)
            continue

        cov[0] = cov[0][k_idx, :]
        cov[1] = cov[1][k_idx, :]
        curr_gene_counts = curr_gene_counts[k_idx, :]
        event_idx = event_idx[k_idx]
        events = events[k_idx]
        gene_idx = gene_idx[k_idx]
        k_idx1 = k_idx1[k_idx]
        k_idx2 = k_idx2[k_idx]
        delta_psi = delta_psi[k_idx]

        cov[0] = np.around(np.hstack([cov[0], curr_gene_counts + 0.5]))
        cov[1] = np.around(np.hstack([cov[1], curr_gene_counts + 0.5]))
        cov = np.vstack(cov)
        test_idx = np.r_[k_idx1, k_idx2]
        est_idx = test_idx.copy()

        tidx = np.arange(idx1.shape[0])

    #if options.debug:
    #    for i in range(cov.shape[0]):
    #        fig = plt.figure(figsize=(8, 6), dpi=100)
    #        ax = fig.add_subplot(111)
    #        ax.hist(cov[i, :] * sf, 50, histtype='bar', rwidth=0.8)
    #        #ax.plot(np.arange(cov.shape[1]), sorted(cov[i, :]), 'bo')
    #        ax.set_title('Count Distribution - Sample %i' % i )
    #        plt.savefig('count_dist.%i.pdf' % i, format='pdf', bbox_inches='tight')
    #        plt.close(fig)

        ### build design matrix for testing
        dmatrix1 = np.zeros((cov.shape[1], 4), dtype='int')
        dmatrix1[:, 0] = 1                      # intercept
        dmatrix1[tidx, 1] = 1                   # delta splice
        dmatrix1[tidx, 2] = 1                   # delta gene exp
        dmatrix1[tidx + (idx1.shape[0] + idx2.shape[0]), 2] = 1         # delta gene exp
        dmatrix1[(idx1.shape[0] + idx2.shape[0]):, 3] = 1         # is gene exp
        #dmatrix1[:(idx1.shape[0] + idx2.shape[0]), 4] = 1         # is splice
        dmatrix0 = dmatrix1[:, [0, 2, 3]]
        #dmatrix0 = dmatrix1[:, [0, 2, 3, 4]]

        if options.diagnose_plots:
            plot.count_histogram(counts=cov[test_idx, :],
                                 matrix=dmatrix1,
                                 figtitle='Count Distributions',
                                 filename=os.path.join(options.plot_dir, 'count_distribution.%s.%s' % (event_type, options.plot_format)),
                                 options=options)

        ### filter for dPSI
        k_idx3 = (np.absolute(delta_psi) >= options.min_dpsi)
        test_idx = test_idx & np.hstack((k_idx3, k_idx3))
        if options.verbose:
            old = np.sum(k_idx1 | k_idx2)
            now = np.sum((k_idx1 | k_idx2) & k_idx3)
            print('Excluding %i fof %i events from testing due to current delta PSI threshold of %.2f. Testing %i events.' % (old - now, old, options.min_dpsi,now))

        ### run testing
        try:
            (pvals, cov_used, disp_raw_used, disp_adj_used) = run_testing(cov, dmatrix0, dmatrix1, sf, options, event_type, test_idx, est_idx)
        except TestingSkipped as e:
            print('SKIPPING: %s events cannot be tested: %s\n' % (event_type, e), file=sys.stderr)
            continue
        pvals_adj = adj_pval(pvals, options)

        ### compute means and fold changes
        s = event_samples.shape[0]
        m_ev1 = np.nanmean(cov_used[:, :idx1.shape[0]] / sf_ev[:idx1.shape[0]], axis=1)
        m_ev2 = np.nanmean(cov_used[:, idx1.shape[0]:s] / sf_ev[idx1.shape[0]:], axis=1)
        m_ge1 = np.nanmean(cov_used[:, s:s+idx1.shape[0]] / sf_ge[:idx1.shape[0]], axis=1)
        m_ge2 = np.nanmean(cov_used[:, s+idx1.shape[0]:] / sf_ge[idx1.shape[0]:], axis=1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fc_ev = np.log2(m_ev1) - np.log2(m_ev2)
            fc_ge = np.log2(m_ge1) - np.log2(m_ge2)
        m_all = np.c_[m_ev1, m_ev2, fc_ev, m_ge1, m_ge2, fc_ge]

        if options.diagnose_plots:
            plot.qq_plot(pvals=pvals_adj,
                         figtitle='Quantile-Quantile Plot (Adjusted)',
                         filename=os.path.join(options.plot_dir, 'qq_plot_%s.adj.%s' % (event_type, options.plot_format)),
                         options=options)
            plot.qq_plot(pvals=pvals,
                         figtitle='Quantile-Quantile Plot',
                         filename=os.path.join(options.plot_dir, 'qq_plot_%s.%s' % (event_type, options.plot_format)),
                         options=options)
            plot.ma_plot(pvals=pvals_adj,
                         counts=np.nanmean(np.c_[m_ev1, m_ev2], axis=1),
                         fc=(fc_ev - fc_ge),
                         figtitle='MA Plot',
                         filename=os.path.join(options.plot_dir, 'ma_plot_%s.%s' % (event_type, options.plot_format)),
                         options=options)


        ###
        ### OUTPUT
        ###

        ### write test summary (what has been tested, which bam files, etc. ...)
        pickle.dump({'gene_samples':gene_samples,
                     'event_samples':event_samples,
                     'dmatrix0':dmatrix0,
                     'dmatrix1':dmatrix1,
                     'event_type':event_type,
                     'labels':[options.labelA, options.labelB]},
                     open(os.path.join(outdir, 'test_setup_C%i_%s.pickle' % (options.confidence, event_type)), 'wb'), -1)

        ### write test results
        s_idx = np.argsort(pvals)
        header = np.array(['event_id', 'chrm', 'exon_pos', 'alt_usage', 'gene_id', 'gene_name', 'p_val', 'p_val_adj', 'dPSI', 'mean_event_count_A', 'mean_event_count_B', 'log2FC_event_count', 'mean_gene_exp_A', 'mean_gene_exp_B', 'log2FC_gene_exp'])
        event_ids = np.array(['%s.%i' % (event_type, i + 1) for i in event_idx], dtype='str')

        event_pos = np.array([_.get_exon_coordinate_strings() for _ in events])
        event_chrm = np.array([_.chr for _ in events])

        out_fname = os.path.join(outdir, 'test_results_C%i_%s.tsv' % (options.confidence, event_type))
        if options.verbose:
            print('Writing test results to %s' % out_fname)
        data_out = np.c_[event_ids[s_idx], event_chrm[s_idx], event_pos[s_idx, 0], event_pos[s_idx, 1], gene_ids[gene_idx[s_idx]], gene_symbols[gene_idx[s_idx]], pvals[s_idx].astype('str'), pvals_adj[s_idx].astype('str'), delta_psi[s_idx].astype('str'), m_all[s_idx, :]]
        np.savetxt(out_fname, np.r_[header[np.newaxis, :], data_out], delimiter='\t', fmt='%s')

        ### write extended output
        out_fname = os.path.join(outdir, 'test_results_extended_C%i_%s.tsv' % (options.confidence, event_type))
        if options.verbose:
            print('Writing extended test results to %s' % out_fname)
        header_long = np.r_[header, ['event_count:%s' % x for x in event_samples], ['gene_exp:%s' % x for x in event_samples], ['disp_raw', 'disp_adj']]

        data_out = np.c_[data_out, (cov_used[s_idx, :] / sf).astype('str'), disp_raw_used[s_idx].astype('str'), disp_adj_used[s_idx].astype('str')]
        np.savetxt(out_fname, np.r_[header_long[np.newaxis, :], data_out], delimiter='\t', fmt='%s')

        ### write output unique over genes
        out_fname = os.path.join(outdir, 'test_results_C%i_%s.gene_unique.tsv' % (options.confidence, event_type))
        if options.verbose:
            print('Writing gene unique test results to %s' % out_fname)
        ks_idx = []
        taken = set()
        for i in s_idx:
            gid = gene_ids[gene_idx[i]]
            if gid in taken:
                continue
            ks_idx.append(i)
            taken.add(gid)
        ks_idx = np.array(ks_idx)

        data_out = np.c_[event_ids[ks_idx], event_chrm[ks_idx], event_pos[ks_idx, 0], event_pos[ks_idx, 1], gene_ids[gene_idx[ks_idx]], gene_symbols[gene_idx[ks_idx]], pvals[ks_idx].astype('str'), pvals_adj[ks_idx].astype('str'), delta_psi[ks_idx].astype('str'), m_all[ks_idx, :]]
        data_out = np.r_[header[np.newaxis, :], data_out]
        np.savetxt(out_fname, data_out, delimiter='\t', fmt='%s')

