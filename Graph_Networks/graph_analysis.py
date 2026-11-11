#!/usr/bin/env python3
"""
graph_analysis.py — Fracture-network to abstract-graph transformation and analysis.

Implements the dual-graph approach of Andresen et al. (2013)
  Front. Physics 1:7. doi: 10.3389/fphy.2013.00007

Each fracture trace becomes a node.  Whenever two traces intersect (X-node)
or abut (Y-node), a link is placed between their nodes.  The resulting
"equivalent network" is characterised by its degree distribution, clustering
coefficient, global efficiency, assortativity, and degree correlation matrix.

Supports one or two fracture sets.  Input can be:
  • FracPaQ node (.txt) files  — one or two files via --input
  • SVG files                  — one file via --svg

Usage examples
--------------
Single set from TXT:
    python graph_analysis.py --input tests/data/Faults_LiDAR.txt

Two sets from TXT:
    python graph_analysis.py --input faults.txt joints.txt \\
        --set-labels "Faults,Joints" --snap-radius 2.0

Single set from SVG:
    python graph_analysis.py --svg network.svg --output-dir ./out

Skip slow correlation matrix on large networks:
    python graph_analysis.py --input big.txt --skip-corr-matrix

Outputs (written to --output-dir, default: results/)
------------------------------------------------------
fracture_traces.png              original trace map
dual_graph_geographic.png        dual graph, nodes at trace centroids
dual_graph_abstract.png          dual graph, spring layout
degree_ccdf.png                  degree CCDF with power-law fit (Fig 4)
degree_correlation_matrix.png    C(k1,k2) heatmap (Fig 5)  [if not skipped]
degree_correlation_<Set>.png     per-set heatmaps (two-set mode only)
topology_summary.csv             Table 1 equivalent
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import matplotlib
matplotlib.use('Agg')  # non-interactive backend — safe for scripting
import matplotlib.pyplot as plt

# Allow running from Graph_Networks/ without installing fracpaqpy as a package
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from fracpaqpy.core.io import load_node_file, load_svg_file   # type: ignore
from topology import (
    fit_degree_distribution,
    degree_correlation_matrix,
    topology_summary,
    build_combined_dual_graph,
    merge_networks,
)
from topology_plots import (
    plot_fracture_traces,
    plot_dual_graph_geographic,
    plot_dual_graph_abstract,
    plot_degree_ccdf,
    plot_degree_correlation_heatmap,
    export_summary_csv,
)


# ── helpers ───────────────────────────────────────────────────────────────────

def _log(msg: str) -> None:
    print(f'[{time.strftime("%H:%M:%S")}]  {msg}', flush=True)


def _load(path: str, y_is_north: bool):
    ext = os.path.splitext(path)[1].lower()
    if ext == '.svg':
        return load_svg_file(path, y_is_north=y_is_north)
    return load_node_file(path, y_is_north=y_is_north)


def _safe_name(label: str) -> str:
    return label.replace(' ', '_').replace('/', '_').replace('\\', '_')


def _save(fig, path: str) -> None:
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    _log(f'  Saved: {path}')


# ── argument parser ───────────────────────────────────────────────────────────

def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog='graph_analysis.py',
        description=(
            'Fracture network → dual graph analysis  '
            '(Andresen et al. 2013, Front. Physics 1:7)'
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split('Usage examples')[1],
    )

    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument(
        '--input', metavar='FILE', nargs='+',
        help='One or two FracPaQ node TXT files  (1 = single set, 2 = two sets)',
    )
    src.add_argument(
        '--svg', metavar='FILE',
        help='SVG file with fracture traces (single network)',
    )

    p.add_argument(
        '--set-labels', metavar='LABELS', default=None,
        help='Comma-separated set names, e.g. "Faults,Joints"  '
             '(default: derived from filename)',
    )
    p.add_argument(
        '--snap-radius', type=float, default=1.0, metavar='R',
        help='Y-node snap radius in map units  (default: 1.0)',
    )
    p.add_argument(
        '--n-rewire', type=int, default=1000, metavar='N',
        help='Rewired realisations for null model  (default: 1000)',
    )
    p.add_argument(
        '--n-random', type=int, default=1000, metavar='N',
        help='Random-graph realisations for null model  (default: 1000)',
    )
    p.add_argument(
        '--seed', type=int, default=42,
        help='Random seed  (default: 42)',
    )
    p.add_argument(
        '--output-dir', metavar='DIR', default='results',
        help='Output directory for figures and CSV  (default: results/)',
    )
    p.add_argument(
        '--skip-corr-matrix', action='store_true',
        help='Skip degree correlation matrix (slow for large networks)',
    )
    p.add_argument(
        '--y-is-north', action='store_true',
        help='Input uses Y-up (mathematical) coordinates  '
             '(default: Y-down / screen coordinates as used by FracPaQ)',
    )
    return p


# ── main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = _build_parser()
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # ── 1. Load input ─────────────────────────────────────────────────────────
    _log('Loading input data …')

    if args.svg:
        network = _load(args.svg, y_is_north=args.y_is_north)
        raw_labels = (args.set_labels.split(',') if args.set_labels
                      else [os.path.splitext(os.path.basename(args.svg))[0]])
        network_dict = {raw_labels[0]: network}

    else:  # --input
        files = args.input
        if len(files) > 2:
            parser.error('--input accepts at most 2 files')

        if args.set_labels:
            raw_labels = args.set_labels.split(',')
        else:
            raw_labels = [os.path.splitext(os.path.basename(f))[0] for f in files]

        set_labels = [
            raw_labels[i] if i < len(raw_labels) else f'Set{i + 1}'
            for i in range(len(files))
        ]

        network_dict: dict = {}
        for label, fpath in zip(set_labels, files):
            _log(f'  {label}: {fpath}')
            network_dict[label] = _load(fpath, y_is_north=args.y_is_north)

    for label, net in network_dict.items():
        _log(f'  {label}: {net.n_traces} traces, {net.n_segments} segments')

    # Validate: at least one trace must be present in every set
    empty = [lbl for lbl, net in network_dict.items() if net.n_traces == 0]
    if empty:
        print(
            f'\nERROR: No traces loaded for set(s): {", ".join(empty)}\n'
            f'  graph_analysis.py expects FracPaQ node files (multi-column XY\n'
            f'  trace files), not standalone length files.  Check your input.\n'
            f'  Compatible files: Faults_LiDAR.txt, Tullo1.txt, Tullo2.txt, …\n'
            f'  Incompatible:     Tullo_Moye_All.txt, Tracelengths_H12Z.txt\n'
            f'  (those contain raw length values, not trace coordinates)\n',
            file=sys.stderr,
        )
        sys.exit(1)

    combined_label = ' + '.join(network_dict.keys())
    multi_set = len(network_dict) > 1

    # ── 2. Build combined dual graph ──────────────────────────────────────────
    _log(f'Building dual graph  (snap_radius={args.snap_radius}) …')
    G, set_membership = build_combined_dual_graph(
        network_dict, snap_radius=args.snap_radius
    )
    _log(
        f'  Nodes: {G.number_of_nodes()}  '
        f'Edges: {G.number_of_edges()}  '
        f'Connected components: {sum(1 for _ in __import__("networkx").connected_components(G))}'
    )

    # Reference network for geographic layout (merged if two sets)
    if multi_set:
        ref_network, _ = merge_networks(network_dict)
        ref_network_dict = {'Combined': ref_network}
    else:
        ref_network_dict = network_dict

    # ── 3. Topology metrics ───────────────────────────────────────────────────
    _log(
        f'Computing topology metrics  '
        f'(n_rewire={args.n_rewire}, n_random={args.n_random}) …'
    )
    metrics_combined = topology_summary(
        G,
        n_rewire=args.n_rewire,
        n_random=args.n_random,
        seed=args.seed,
    )
    if 'C' not in metrics_combined:
        print('ERROR: dual graph is empty — no topology metrics to compute.',
              file=sys.stderr)
        sys.exit(1)
    _log(
        f'  C={metrics_combined["C"]:.4f}  C_RW={metrics_combined["C_RW"]:.5f}  '
        f'E={metrics_combined["E"]:.4f}  '
        f'Small-world: {metrics_combined["small_world"]}  '
        f'r={metrics_combined["assortativity"]:.4f}'
    )

    results_for_csv: dict = {combined_label: metrics_combined}

    # Per-set metrics when two sets are loaded
    if multi_set:
        import networkx as nx
        for label in network_dict:
            _log(f'  Per-set metrics: {label} …')
            nodes_in_set = [n for n, sid in set_membership.items() if sid == label]
            G_sub = G.subgraph(nodes_in_set).copy()
            results_for_csv[label] = topology_summary(
                G_sub,
                n_rewire=args.n_rewire,
                n_random=args.n_random,
                seed=args.seed,
            )

    # ── 4. Degree distribution fit ────────────────────────────────────────────
    _log('Fitting degree distribution …')
    fit = fit_degree_distribution(G)
    if fit is not None:
        _log(
            f'  Power-law: α_k={fit.power_law.alpha:.2f}  '
            f'x_min={fit.xmin}  n_tail={int(fit.n_tail)}'
        )
    else:
        _log('  Too few nodes for power-law fit.')

    # ── 5. Degree correlation matrix ──────────────────────────────────────────
    C_matrix, k_vals = None, []
    if not args.skip_corr_matrix:
        _log(f'Computing degree correlation matrix  (n_rewire={args.n_rewire}) …')
        C_matrix, k_vals = degree_correlation_matrix(
            G, n_rewire=args.n_rewire, seed=args.seed
        )
        _log('  Done.')

    # ── 6. Figures ────────────────────────────────────────────────────────────
    _log('Generating figures …')

    # Fig 1A — fracture traces
    fig1, _ = plot_fracture_traces(
        network_dict,
        title=f'Fracture traces — {combined_label}',
    )
    _save(fig1, os.path.join(args.output_dir, 'fracture_traces.png'))

    # Fig 1B (geo) — dual graph, geographic layout
    fig2, _ = plot_dual_graph_geographic(
        G,
        network_dict=ref_network_dict if not multi_set else {
            k: v for k, v in network_dict.items()
        },
        set_membership=set_membership,
        title=f'Dual graph — geographic  ({combined_label})',
    )
    _save(fig2, os.path.join(args.output_dir, 'dual_graph_geographic.png'))

    # Fig 1B (abstract) — spring layout
    fig3, _ = plot_dual_graph_abstract(
        G,
        set_membership=set_membership,
        seed=args.seed,
        title=f'Dual graph — spring layout  ({combined_label})',
    )
    _save(fig3, os.path.join(args.output_dir, 'dual_graph_abstract.png'))

    # Fig 4 — degree CCDF
    fig4, _ = plot_degree_ccdf(
        G,
        set_membership=set_membership if multi_set else None,
        fit_result=fit,
        title=f'Degree CCDF — {combined_label}',
    )
    _save(fig4, os.path.join(args.output_dir, 'degree_ccdf.png'))

    # Fig 5 — degree correlation matrix (combined)
    if C_matrix is not None and k_vals:
        fig5, _ = plot_degree_correlation_heatmap(
            C_matrix, k_vals,
            title=f'Degree correlation — {combined_label}',
        )
        _save(fig5, os.path.join(args.output_dir, 'degree_correlation_matrix.png'))

        # Per-set correlation matrices
        if multi_set:
            import networkx as nx
            for label in network_dict:
                nodes_in_set = [n for n, sid in set_membership.items() if sid == label]
                G_sub = G.subgraph(nodes_in_set).copy()
                if G_sub.number_of_edges() < 2:
                    _log(f'  {label}: too few edges for correlation matrix — skipped')
                    continue
                C_sub, k_sub = degree_correlation_matrix(
                    G_sub, n_rewire=args.n_rewire, seed=args.seed
                )
                fig_s, _ = plot_degree_correlation_heatmap(
                    C_sub, k_sub,
                    title=f'Degree correlation — {label}',
                )
                _save(
                    fig_s,
                    os.path.join(
                        args.output_dir,
                        f'degree_correlation_{_safe_name(label)}.png',
                    ),
                )

    # ── 7. CSV export ─────────────────────────────────────────────────────────
    csv_path = os.path.join(args.output_dir, 'topology_summary.csv')
    export_summary_csv(results_for_csv, csv_path)
    _log(f'  Saved: {csv_path}')

    # ── 8. Console summary (Table 1 style) ───────────────────────────────────
    hdr = (
        f'\n{"Set":<28} {"N":>6} {"M":>6} {"k_max":>6} {"k̄":>7} '
        f'{"C":>8} {"C_RW":>9} {"C_RA":>9} '
        f'{"E":>8} {"E_RW":>8} {"E_RA":>8} {"r":>7}  SW'
    )
    print(hdr)
    print('-' * len(hdr))
    for label, m in results_for_csv.items():
        sw = 'Yes' if m.get('small_world') else 'No'
        r_str = (f'{m["assortativity"]:>7.4f}'
                 if isinstance(m.get('assortativity'), float) else '    nan')
        print(
            f'{label:<28} {m["n_nodes"]:>6} {m["n_edges"]:>6} '
            f'{m["k_max"]:>6} {m["k_mean"]:>7.3f} '
            f'{m["C"]:>8.4f} {m["C_RW"]:>9.5f} {m["C_RA"]:>9.5f} '
            f'{m["E"]:>8.4f} {m["E_RW"]:>8.4f} {m["E_RA"]:>8.4f} '
            f'{r_str}  {sw}'
        )
    print()
    _log('Done.')


if __name__ == '__main__':
    main()
