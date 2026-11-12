"""
MLE distribution fitting for fracture length data.

Wraps the ``powerlaw`` package (Alstott et al. 2014, PLOS ONE)
to fit power-law, lognormal, exponential, and truncated power-law
distributions using the Clauset et al. (2007) KS-optimal xmin method.

The comparison workflow follows Alstott et al. (2014) §Comparing
Candidate Distributions:

1. Fit all candidate distributions to the tail above xmin.
2. Compare every pair via loglikelihood ratio test (R, p).
   - R > 0: first distribution favoured.
   - R < 0: second distribution favoured.
   - p < 0.05: the preference is statistically significant.
3. Summarise: identify the best-fitting distribution, flag ties,
   and report whether the data is heavy-tailed at all.

Reference workflow: ``FittingData.ipynb`` in powerlaw-master/.
"""

import warnings

import numpy as np
import powerlaw


# ---------------------------------------------------------------------------
# Core fitting
# ---------------------------------------------------------------------------

def fit_distribution(data, distributions=None, verbose=False,
                     xmin=None, xmax=None, sigma_threshold=None):
    """Fit data to one or more heavy-tailed distributions via MLE.

    Parameters
    ----------
    data : array-like
        Positive values (e.g. trace lengths, segment lengths).
        Duplicates are kept (unlike the notebook which calls np.unique);
        pass deduplicated data if desired.
    distributions : list of str, optional
        Which distributions to compare.  Default:
        ``['power_law', 'lognormal', 'exponential', 'truncated_power_law']``.
    verbose : bool
        If True, print progress during xmin search.
    xmin : float, optional
        Fix xmin instead of optimising it.  If None, Clauset et al. (2007)
        KS-optimal method is used.
    xmax : float, optional
        Upper bound for the fitted distributions.
    sigma_threshold : float, optional
        Upper limit on standard error of the power-law fit.  If no valid
        fit is found below this threshold, the best fit is returned and
        ``noise_flag`` is set to True (see Alstott et al. §No Possible Fits).

    Returns
    -------
    dict with keys:

    ``'fit'``
        The ``powerlaw.Fit`` object (for advanced use / plotting).
    ``'xmin'``
        Optimal xmin from KS minimisation.
    ``'noise_flag'``
        True if no valid fit was found within sigma_threshold.
    ``'n_tail'``
        Number of data points in the tail (x >= xmin).
    ``'power_law'``
        ``{'alpha', 'sigma'}`` — exponent and standard error.
    ``'lognormal'``
        ``{'mu', 'sigma'}`` (if requested).
    ``'exponential'``
        ``{'Lambda'}`` (if requested).
    ``'truncated_power_law'``
        ``{'alpha', 'Lambda'}`` (if requested).
    ``'comparisons'``
        Dict of ``(dist_a, dist_b) -> {'R', 'p', 'favoured', 'significant'}``
        for every unique pair in *distributions*.
    ``'best'``
        Name of the best-fitting distribution, determined by majority
        of significant pairwise wins.  ``None`` if no distribution is
        significantly better than all others (a tie).
    ``'summary'``
       	Summary string of the comparison results.
    """
    if distributions is None:
        distributions = [
            'power_law', 'lognormal', 'exponential', 'truncated_power_law',
        ]

    data = np.asarray(data, dtype=float)
    data = data[data > 0]

    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', category=DeprecationWarning,
                                module='powerlaw')
        fit = powerlaw.Fit(data, verbose=verbose, xmin=xmin, xmax=xmax,
                           sigma_threshold=sigma_threshold)

    n_tail = int(np.sum(data >= fit.xmin))

    result = {
        'fit': fit,
        'xmin': float(fit.xmin),
        'noise_flag': bool(getattr(fit, 'noise_flag', False)),
        'n_tail': n_tail,
    }

    # --- Extract fitted parameters for each distribution ---
    # Suppress powerlaw v2.0.0 DeprecationWarnings for .sigma access
    # (the library's own internals trigger them during fitting)
    _pw = warnings.catch_warnings()
    _pw.__enter__()
    warnings.filterwarnings('ignore', category=DeprecationWarning,
                            module='powerlaw')

    if 'power_law' in distributions:
        # v2.0.0 deprecated .sigma in favour of .standard_err
        sigma = float(getattr(fit.power_law, 'standard_err',
                              fit.power_law.sigma))
        result['power_law'] = {
            'alpha': float(fit.power_law.alpha),
            'sigma': sigma,
        }

    if 'lognormal' in distributions:
        ln_sigma = float(getattr(fit.lognormal, 'standard_err',
                                 fit.lognormal.sigma))
        result['lognormal'] = {
            'mu': float(fit.lognormal.mu),
            'sigma': ln_sigma,
        }

    if 'exponential' in distributions:
        result['exponential'] = {
            'Lambda': float(fit.exponential.parameter1),
        }

    if 'truncated_power_law' in distributions:
        result['truncated_power_law'] = {
            'alpha': float(fit.truncated_power_law.alpha),
            'Lambda': float(fit.truncated_power_law.parameter2),
        }

    # --- Pairwise loglikelihood ratio comparisons ---
    comparisons = {}
    for i, da in enumerate(distributions):
        for db in distributions[i + 1:]:
            R, p = fit.distribution_compare(da, db, normalized_ratio=True)
            if R > 0:
                favoured = da
            elif R < 0:
                favoured = db
            else:
                favoured = None
            comparisons[(da, db)] = {
                'R': float(R),
                'p': float(p),
                'favoured': favoured,
                'significant': bool(p < 0.05),
            }

    result['comparisons'] = comparisons
    _pw.__exit__(None, None, None)

    # --- Determine best-fitting distribution ---
    best, summary = _assess_best_fit(distributions, comparisons, result)
    result['best'] = best
    result['summary'] = summary

    return result


def _assess_best_fit(distributions, comparisons, result):
    """Determine the best-fitting distribution from pairwise comparisons.

    Logic (following Alstott et al. 2014):
    1. Count significant wins for each distribution.
    2. The distribution with the most significant wins is "best".
    3. If there is a tie, report None (no clear winner).
    4. Special case: if exponential beats power_law significantly,
       the data may not be heavy-tailed at all.

    Returns ``(best_name_or_None, summary_string)``.
    """
    n_dist = len(distributions)
    wins = {d: 0 for d in distributions}
    lines = []

    for (da, db), cmp in comparisons.items():
        R, p = cmp['R'], cmp['p']
        fav = cmp['favoured']
        sig = cmp['significant']

        if sig and fav is not None:
            wins[fav] += 1
            direction = f'{fav} preferred'
        elif fav is not None:
            direction = f'{fav} slightly preferred (not significant)'
        else:
            direction = 'indistinguishable'

        lines.append(f'  {da} vs {db}: R={R:+.4f}, p={p:.4f} → {direction}')

    # Find winner
    max_wins = max(wins.values())
    winners = [d for d, w in wins.items() if w == max_wins and w > 0]

    if len(winners) == 1:
        best = winners[0]
    else:
        best = None

    # Build summary
    summary_parts = ['Loglikelihood ratio tests (Alstott et al. 2014):']
    summary_parts.extend(lines)
    summary_parts.append('')

    # Special check: is the data heavy-tailed?
    exp_key = None
    for (da, db), cmp in comparisons.items():
        if da == 'exponential' and db == 'power_law':
            exp_key = (da, db)
        elif da == 'power_law' and db == 'exponential':
            exp_key = (da, db)

    if exp_key is not None:
        cmp = comparisons[exp_key]
        da, db = exp_key
        # If exponential is significantly favoured over power_law
        if cmp['significant'] and cmp['favoured'] == 'exponential':
            summary_parts.append(
                'WARNING: Exponential is significantly preferred over '
                'power law — the distribution may not be heavy-tailed.')
        elif not cmp['significant']:
            summary_parts.append(
                'Note: Power law vs exponential is not significant — '
                'heavy-tailedness is not conclusively established.')

    if best is not None:
        summary_parts.append(f'Best fit: {best} ({wins[best]} significant wins)')
    else:
        summary_parts.append(
            'No clear winner: distributions are not significantly '
            'distinguishable (consider domain-specific mechanisms).')

    xmin = result['xmin']
    alpha = result.get('power_law', {}).get('alpha', None)
    sigma = result.get('power_law', {}).get('sigma', None)
    n_tail = result['n_tail']
    summary_parts.append(f'xmin={xmin:.2f}, n_tail={n_tail}')
    if alpha is not None:
        summary_parts.append(f'Power law: alpha={alpha:.3f} ± {sigma:.3f}')

    return best, '\n'.join(summary_parts)


# ---------------------------------------------------------------------------
# xmin diagnostics (§Multiple Possible Fits / §No Possible Fits)
# ---------------------------------------------------------------------------

def xmin_diagnostics(fit_result):
    """Extract xmin diagnostic arrays for inspecting multiple local minima.

    Following Alstott et al. (2014) §Multiple Possible Fits: the KS
    distance D may have multiple local minima across xmin values, each
    yielding different alpha.  This function returns the arrays needed
    to plot D(xmin), alpha(xmin), and sigma(xmin).

    Parameters
    ----------
    fit_result : dict
        Output from :func:`fit_distribution`.

    Returns
    -------
    dict with keys ``'xmins'``, ``'Ds'``, ``'alphas'``, ``'sigmas'``
    (all np.ndarray of the same length).
    """
    fit = fit_result['fit']

    # powerlaw v2.0.0 stores diagnostics in xmin_fitting_results dict;
    # v1.x stored them as direct attributes (fit.xmins, fit.Ds, etc.)
    if hasattr(fit, 'xmin_fitting_results'):
        r = fit.xmin_fitting_results
        return {
            'xmins': np.asarray(r['xmins']),
            'Ds': np.asarray(r['distances']),
            'alphas': np.asarray(r['alphas']),
            'sigmas': np.asarray(r['sigmas']),
        }
    else:
        # Fallback for powerlaw v1.x
        return {
            'xmins': np.asarray(fit.xmins),
            'Ds': np.asarray(fit.Ds),
            'alphas': np.asarray(fit.alphas),
            'sigmas': np.asarray(fit.sigmas),
        }


# ---------------------------------------------------------------------------
# Text report export
# ---------------------------------------------------------------------------

def export_fit_report(fit_result, filepath):
    """Write the fit results and comparison summary to a text file.

    Parameters
    ----------
    fit_result : dict
        Output from :func:`fit_distribution`.
    filepath : str
        Output path.
    """
    r = fit_result

    with open(filepath, 'w') as f:
        f.write('# FracPaQPy — MLE Distribution Fit Report\n')
        f.write(f'# n_data: {len(r["fit"].data)}\n')
        f.write(f'# n_tail (x >= xmin): {r["n_tail"]}\n')
        f.write(f'# xmin: {r["xmin"]:.4f}\n')
        if r['noise_flag']:
            f.write('# WARNING: noise_flag=True (no valid fit within '
                    'sigma_threshold)\n')
        f.write('#\n')

        # Fitted parameters
        f.write('# === FITTED PARAMETERS ===\n')
        for dist_name in ['power_law', 'lognormal', 'exponential',
                          'truncated_power_law']:
            if dist_name in r:
                params = r[dist_name]
                param_str = ', '.join(f'{k}={v:.6f}' for k, v in params.items())
                f.write(f'{dist_name}\t{param_str}\n')
        f.write('#\n')

        # Pairwise comparisons
        f.write('# === LOGLIKELIHOOD RATIO TESTS ===\n')
        f.write('# dist_a\tdist_b\tR\tp\tfavoured\tsignificant\n')
        for (da, db), cmp in r['comparisons'].items():
            fav = cmp['favoured'] or 'none'
            sig = 'yes' if cmp['significant'] else 'no'
            f.write(f'{da}\t{db}\t{cmp["R"]:.6f}\t{cmp["p"]:.6f}'
                    f'\t{fav}\t{sig}\n')
        f.write('#\n')

        # Best fit
        f.write('# === ASSESSMENT ===\n')
        if r['best'] is not None:
            f.write(f'best_fit\t{r["best"]}\n')
        else:
            f.write('best_fit\tindeterminate\n')
        f.write('#\n')

        # Full summary
        f.write('# === SUMMARY ===\n')
        for line in r['summary'].split('\n'):
            f.write(f'# {line}\n')


# ---------------------------------------------------------------------------
# Standalone length file loader
# ---------------------------------------------------------------------------

def load_lengths_file(filepath):
    """Load a standalone trace-length file (one value per line).

    Handles files like ``Tracelengths_H12Z.txt`` and ``Tullo_Moye_All.txt``
    that contain only length values (no coordinate pairs).

    Parameters
    ----------
    filepath : str
        Path to text file with one length value per line.

    Returns
    -------
    np.ndarray
        1-D array of positive length values.
    """
    data = np.genfromtxt(filepath)
    data = data[np.isfinite(data)]
    data = data[data > 0]
    return data
