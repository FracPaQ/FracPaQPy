"""Tests for fracpaqpy.analysis.statistics — MLE distribution fitting."""

import os
import numpy as np
import pytest

from fracpaqpy.analysis.statistics import (
    fit_distribution,
    load_lengths_file,
    xmin_diagnostics,
    export_fit_report,
)
from fracpaqpy.core.io import load_node_file


DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
H12Z_FILE = os.path.join(DATA_DIR, 'Tracelengths_H12Z.txt')
TULLO_FILE = os.path.join(DATA_DIR, 'Tullo_Moye_All.txt')
FAULTS_FILE = os.path.join(DATA_DIR, 'Faults_LiDAR.txt')


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

class TestLoadLengthsFile:
    def test_h12z_count(self):
        data = load_lengths_file(H12Z_FILE)
        assert len(data) > 1700  # 1738 values with duplicates

    def test_h12z_positive(self):
        data = load_lengths_file(H12Z_FILE)
        assert np.all(data > 0)

    def test_tullo_moye(self):
        data = load_lengths_file(TULLO_FILE)
        assert len(data) > 500


# ---------------------------------------------------------------------------
# Fit result structure
# ---------------------------------------------------------------------------

class TestFitResultStructure:
    @pytest.fixture(scope='class')
    def h12z_result(self):
        data = load_lengths_file(H12Z_FILE)
        return fit_distribution(data, verbose=False)

    def test_has_required_keys(self, h12z_result):
        required = ['fit', 'xmin', 'noise_flag', 'n_tail',
                     'power_law', 'lognormal', 'exponential',
                     'truncated_power_law', 'comparisons',
                     'best', 'summary']
        for key in required:
            assert key in h12z_result, f'Missing key: {key}'

    def test_xmin_positive(self, h12z_result):
        assert h12z_result['xmin'] > 0

    def test_alpha_reasonable(self, h12z_result):
        alpha = h12z_result['power_law']['alpha']
        assert 1.0 < alpha < 10.0

    def test_sigma_positive(self, h12z_result):
        assert h12z_result['power_law']['sigma'] > 0

    def test_n_tail_positive(self, h12z_result):
        assert h12z_result['n_tail'] > 0

    def test_noise_flag_is_bool(self, h12z_result):
        assert isinstance(h12z_result['noise_flag'], bool)


# ---------------------------------------------------------------------------
# Pairwise comparisons
# ---------------------------------------------------------------------------

class TestComparisons:
    @pytest.fixture(scope='class')
    def h12z_result(self):
        data = load_lengths_file(H12Z_FILE)
        return fit_distribution(data, verbose=False)

    def test_all_pairs_present(self, h12z_result):
        dists = ['power_law', 'lognormal', 'exponential',
                 'truncated_power_law']
        comparisons = h12z_result['comparisons']
        for i, da in enumerate(dists):
            for db in dists[i + 1:]:
                assert (da, db) in comparisons

    def test_comparison_keys(self, h12z_result):
        for cmp in h12z_result['comparisons'].values():
            assert 'R' in cmp
            assert 'p' in cmp
            assert 'favoured' in cmp
            assert 'significant' in cmp

    def test_p_values_in_range(self, h12z_result):
        for cmp in h12z_result['comparisons'].values():
            assert 0.0 <= cmp['p'] <= 1.0

    def test_significant_is_bool(self, h12z_result):
        for cmp in h12z_result['comparisons'].values():
            assert isinstance(cmp['significant'], bool)

    def test_favoured_consistent_with_R(self, h12z_result):
        for (da, db), cmp in h12z_result['comparisons'].items():
            if cmp['R'] > 0:
                assert cmp['favoured'] == da
            elif cmp['R'] < 0:
                assert cmp['favoured'] == db


# ---------------------------------------------------------------------------
# Best fit determination
# ---------------------------------------------------------------------------

class TestBestFit:
    def test_best_is_string_or_none(self):
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, verbose=False)
        assert result['best'] is None or isinstance(result['best'], str)

    def test_summary_is_string(self):
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, verbose=False)
        assert isinstance(result['summary'], str)
        assert 'Loglikelihood ratio tests' in result['summary']

    def test_subset_distributions(self):
        """Fit with only 2 distributions."""
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, distributions=['power_law', 'exponential'],
                                  verbose=False)
        assert 'lognormal' not in result
        assert len(result['comparisons']) == 1


# ---------------------------------------------------------------------------
# xmin diagnostics
# ---------------------------------------------------------------------------

class TestXminDiagnostics:
    def test_returns_arrays(self):
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, verbose=False)
        diag = xmin_diagnostics(result)
        assert 'xmins' in diag
        assert 'Ds' in diag
        assert 'alphas' in diag
        assert 'sigmas' in diag
        assert len(diag['xmins']) == len(diag['Ds'])

    def test_optimal_xmin_in_array(self):
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, verbose=False)
        diag = xmin_diagnostics(result)
        # xmin should be one of the values tested
        assert np.min(np.abs(diag['xmins'] - result['xmin'])) < 1e-6


# ---------------------------------------------------------------------------
# Export report
# ---------------------------------------------------------------------------

class TestExportFitReport:
    def test_creates_file(self, tmp_path):
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, verbose=False)
        outfile = str(tmp_path / 'fit_report.txt')
        export_fit_report(result, outfile)
        assert os.path.isfile(outfile)

    def test_contains_sections(self, tmp_path):
        data = load_lengths_file(H12Z_FILE)
        result = fit_distribution(data, verbose=False)
        outfile = str(tmp_path / 'fit_report.txt')
        export_fit_report(result, outfile)
        with open(outfile) as f:
            text = f.read()
        assert 'FITTED PARAMETERS' in text
        assert 'LOGLIKELIHOOD RATIO TESTS' in text
        assert 'ASSESSMENT' in text
        assert 'SUMMARY' in text


# ---------------------------------------------------------------------------
# Faults_LiDAR trace lengths
# ---------------------------------------------------------------------------

class TestFaultsLiDARFit:
    def test_faults_trace_lengths(self):
        """Smoke test: fit Faults_LiDAR trace lengths."""
        net = load_node_file(FAULTS_FILE)
        lengths = [t.polyline_length for t in net.traces]
        result = fit_distribution(lengths, verbose=False)
        assert result['xmin'] > 0
        assert 1.0 < result['power_law']['alpha'] < 10.0
