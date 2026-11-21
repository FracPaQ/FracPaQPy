#!/usr/bin/env python3
"""
FracPaQPy — Complete fracture pattern quantification workflow.

Toggle each analysis block on/off by setting the flag to True/False.
Adjust the configuration section to match your dataset.

Usage:
    python run_fracpaqpy.py
"""

import numpy as np
import matplotlib.pyplot as plt

# =====================================================================
# CONFIGURATION — edit this section for your dataset
# =====================================================================

# --- Input ---
INPUT_FILE = "input/All_fractures_v2.svg"   # .svg or .txt
SCALE = 0.1           # metres per pixel (1.0 = no scaling)
Y_IS_NORTH = False    # False for screen/SVG/MATLAB coords, True for geographic

# --- Network topology ---
SNAP_RADIUS = 0.5     # Maximum distance (map units) for snapping trace 
                      # endpoints to nearby traces during I/Y/X node classification.  
                      # Increasing this value causes near-miss I-nodes 
                      # (isolated endpoints) to be
                      # promoted to Y-nodes (abutting junctions), raising
                      # CY and lowering CI. 

CENSORED = False      # remove I-nodes on domain boundary
BOUNDARY_TOLERANCE = 0.0  # with CENSORED: also I-nodes this close (map units)

# --- Geomechanics ---
SIGMA1 = 100.0        # maximum principal stress
SIGMA2 = 50.0         # minimum principal stress
THETA = 25.0           # orientation of sigma1 from North, degrees

# --- Permeability ---
APERTURE = 1e-4       # constant aperture in map units
# Power-law aperture: set these to use t = factor * L^exponent instead
APERTURE_FACTOR = None    # e.g. 0.001
APERTURE_EXPONENT = None  # e.g. 0.5
CONNECTIVITY = 1.0    # dimensionless connectivity parameter lambda

# --- Intensity / Density ---
# Set RADIUS to a value to override auto-radius, or leave as None
RADIUS = None         # scan circle radius (None = auto)
N_CIRCLES = None      # number of circles per axis (None = auto)

# --- Statistics ---
MLE_DISTRIBUTIONS = None  # None = all four; or e.g. ['power_law', 'lognormal']

# --- Output ---
SAVE_FIGURES = True
OUTPUT_DIR = "output"
DPI = 400

# --- Block toggles ---
RUN_MAPS = True
RUN_DISTRIBUTIONS = True
RUN_STATISTICS = True
RUN_NETWORK = True
RUN_INTENSITY = True
RUN_GEOMECHANICS = True
RUN_PERMEABILITY = True


# =====================================================================
# SETUP — do not edit below unless you know what you're doing
# =====================================================================

import os
if SAVE_FIGURES:
    os.makedirs(OUTPUT_DIR, exist_ok=True)

def _save(fig, name):
    if SAVE_FIGURES:
        fig.savefig(os.path.join(OUTPUT_DIR, name), dpi=DPI, bbox_inches="tight")


# --- Load data ---
if INPUT_FILE.lower().endswith(".svg"):
    from fracpaqpy.core.io import load_svg_file
    network = load_svg_file(INPUT_FILE, y_is_north=Y_IS_NORTH, scale=SCALE)
else:
    from fracpaqpy.core.io import load_node_file
    network = load_node_file(INPUT_FILE, y_is_north=Y_IS_NORTH, scale=SCALE)

print(f"Loaded: {len(network.traces)} traces, {network.n_segments} segments")
print(f"Domain bounds: {network.domain_bounds}")
print(f"Domain area: {network.domain_area:.2f}")

# Pre-extract arrays used by multiple blocks
seg_lengths = np.array([s.length for t in network.traces for s in t.segments])
seg_angles = np.array([s.angle for t in network.traces for s in t.segments])
trace_lengths = np.array([t.polyline_length for t in network.traces])

# Export length arrays to text files (one value per line)
if SAVE_FIGURES:
    np.savetxt(os.path.join(OUTPUT_DIR, "trace_lengths.txt"), trace_lengths, fmt="%.6f")
    np.savetxt(os.path.join(OUTPUT_DIR, "segment_lengths.txt"), seg_lengths, fmt="%.6f")
    print(f"Lengths saved: trace_lengths.txt ({len(trace_lengths)} values), "
          f"segment_lengths.txt ({len(seg_lengths)} values)")


# =====================================================================
# 1. MAPS
# =====================================================================
if RUN_MAPS:
    from fracpaqpy.plotting.maps import (
        plot_trace_length_map,
        plot_segment_length_map,
        plot_segment_angle_map,
    )

    # Trace length map
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_trace_length_map(network, ax=ax)
    _save(fig, "trace_length_map.png")

    # Segment length map
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_segment_length_map(network, ax=ax)
    _save(fig, "segment_length_map.png")

    # Segment angle map
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_segment_angle_map(network, ax=ax)
    _save(fig, "segment_angle_map.png")

    print("Maps: done")


# =====================================================================
# 2. DISTRIBUTIONS
# =====================================================================
if RUN_DISTRIBUTIONS:
    from fracpaqpy.plotting.distributions import (
        plot_length_histogram,
        plot_angle_histogram,
        plot_length_loglog,
        plot_angle_length_crossplot,
    )
    from fracpaqpy.plotting.rose import plot_rose

    # Trace length histogram
    fig, ax = plt.subplots(figsize=(8, 5))
    plot_length_histogram(trace_lengths, ax=ax, xlabel="Trace length",
                          title=f"Trace lengths, n={len(trace_lengths)}")
    _save(fig, "trace_length_hist.png")

    # Segment length histogram
    fig, ax = plt.subplots(figsize=(8, 5))
    plot_length_histogram(seg_lengths, ax=ax, xlabel="Segment length",
                          title=f"Segment lengths, n={len(seg_lengths)}")
    _save(fig, "segment_length_hist.png")

    # Angle histogram
    fig, ax = plt.subplots(figsize=(8, 5))
    plot_angle_histogram(seg_angles, ax=ax,
                         title=f"Segment angles, n={len(seg_angles)}")
    _save(fig, "segment_angle_hist.png")

    # Trace length log-log
    fig, ax = plt.subplots(figsize=(8, 5))
    plot_length_loglog(trace_lengths, ax=ax, xlabel="Trace length",
                       title="Trace length log-log")
    _save(fig, "trace_length_loglog.png")

    # Angle vs length cross-plot
    fig, ax = plt.subplots(figsize=(6, 6))
    plot_angle_length_crossplot(seg_angles, seg_lengths, ax=ax)
    _save(fig, "angle_length_crossplot.png")

    # Rose diagrams
    fig, ax = plt.subplots(figsize=(6, 6), subplot_kw={"projection": "polar"})
    plot_rose(seg_angles, ax=ax, title="Rose diagram (standard)")
    _save(fig, "rose_standard.png")

    fig, ax = plt.subplots(figsize=(6, 6), subplot_kw={"projection": "polar"})
    plot_rose(seg_angles, ax=ax, equal_area=True, title="Rose diagram (equal-area)")
    _save(fig, "rose_equal_area.png")

    print("Distributions: done")


# =====================================================================
# 3. MLE STATISTICS
# =====================================================================
if RUN_STATISTICS:
    from fracpaqpy.analysis.statistics import (
        fit_distribution,
        xmin_diagnostics,
        export_fit_report,
    )
    from fracpaqpy.plotting.distributions import (
        plot_ccdf_with_fits,
        plot_pdf_with_fit,
        plot_xmin_diagnostics,
    )

    fit_result = fit_distribution(trace_lengths, distributions=MLE_DISTRIBUTIONS)
    print(f"\nMLE fit: xmin={fit_result['xmin']:.2f}, "
          f"alpha={fit_result['power_law']['alpha']:.2f} "
          f"+/- {fit_result['power_law']['sigma']:.2f}")
    print(f"Best fit: {fit_result['best']}")
    print(fit_result['summary'])

    # CCDF with fitted lines
    fig, ax = plt.subplots(figsize=(8, 6))
    plot_ccdf_with_fits(fit_result, ax=ax, xlabel="Trace length",
                        title="CCDF — fracture trace lengths")
    _save(fig, "ccdf_with_fits.png")

    # PDF with power-law fit
    fig, ax = plt.subplots(figsize=(8, 6))
    plot_pdf_with_fit(fit_result, ax=ax, xlabel="Trace length",
                      title="PDF — fracture trace lengths")
    _save(fig, "pdf_with_fit.png")

    # xmin diagnostics
    fig, axes = plot_xmin_diagnostics(fit_result)
    _save(fig, "xmin_diagnostics.png")

    # Export text report
    if SAVE_FIGURES:
        export_fit_report(fit_result, os.path.join(OUTPUT_DIR, "mle_report.txt"))

    print("MLE statistics: done")


# =====================================================================
# 4. NETWORK TOPOLOGY
# =====================================================================
if RUN_NETWORK:
    from fracpaqpy.analysis.network import (
        classify_nodes,
        connectivity_fractions,
        build_graph,
        build_dual_graph,
        topology_metrics,
        compare_with_random,
        export_graph_metrics,
    )
    from fracpaqpy.plotting.node_map import (
        plot_node_map,
        plot_primal_graph,
        plot_dual_graph_map,
        plot_dual_graph_abstract,
    )
    from fracpaqpy.plotting.connectivity import plot_ternary

    # Classify nodes
    network = classify_nodes(network, snap_radius=SNAP_RADIUS, censored=CENSORED,
                             boundary_tolerance=BOUNDARY_TOLERANCE)
    fracs = connectivity_fractions(network)
    print(f"\nNodes: I={len(network.nodes_I)}, Y={len(network.nodes_Y)}, "
          f"X={len(network.nodes_X)}")
    print(f"Connectivity: CI={fracs['CI']:.3f}, CY={fracs['CY']:.3f}, "
          f"CX={fracs['CX']:.3f}")

    # Node map
    fig, ax = plot_node_map(network)
    _save(fig, "node_map.png")

    # Ternary plot
    fig, ax = plot_ternary(network)
    _save(fig, "ternary.png")

    # Primal graph
    G = build_graph(network)
    network.graph = G
    fig, ax = plot_primal_graph(network)
    _save(fig, "primal_graph.png")

    # Dual graph
    G_dual = build_dual_graph(network, snap_radius=SNAP_RADIUS)
    fig, ax = plot_dual_graph_map(network, G_dual)
    _save(fig, "dual_graph_map.png")
    fig, ax = plot_dual_graph_abstract(G_dual)
    _save(fig, "dual_graph_abstract.png")

    # Topology metrics
    metrics = topology_metrics(G_dual)
    print(f"Dual graph: {metrics['n_nodes']} nodes, {metrics['n_edges']} edges, "
          f"{metrics['n_components']} components")

    sw = compare_with_random(G_dual)
    C_orig = sw['original']['clustering_coefficient']
    C_rw = sw['rewired']['clustering_coefficient']
    E_orig = sw['original']['efficiency']
    E_rw = sw['rewired']['efficiency']
    print(f"Small-world: C/C_rw={C_orig/C_rw:.1f}, "
          f"E/E_rw={E_orig/E_rw:.2f}" if C_rw > 0 else
          f"Small-world: C_rw=0 (no clustering in rewired model)")

    # Export metrics
    if SAVE_FIGURES:
        export_graph_metrics(network, os.path.join(OUTPUT_DIR, "graph_metrics.txt"),
                             snap_radius=SNAP_RADIUS)

    print("Network topology: done")


# =====================================================================
# 5. INTENSITY & DENSITY
# =====================================================================
if RUN_INTENSITY:
    from fracpaqpy.analysis.intensity_density import (
        compute_intensity,
        suggest_radius,
        export_intensity_density,
    )
    from fracpaqpy.plotting.maps import (
        plot_intensity_map,
        plot_density_map,
        plot_scan_circles,
    )

    scan_result = compute_intensity(network, n_circles=N_CIRCLES, radius=RADIUS)
    print(f"\nScan circles: radius={scan_result.radius:.2f}, "
          f"grid={len(scan_result.x_centres)}x{len(scan_result.y_centres)}")
    print(f"P21 range: [{scan_result.P21.min():.4f}, {scan_result.P21.max():.4f}]")
    print(f"P20 range: [{scan_result.P20.min():.4f}, {scan_result.P20.max():.4f}]")

    # Intensity map (P21)
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_intensity_map(scan_result, network=network, ax=ax)
    _save(fig, "intensity_P21.png")

    # Density map (P20)
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_density_map(scan_result, network=network, ax=ax)
    _save(fig, "density_P20.png")

    # Scan circles
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_scan_circles(scan_result, network=network, ax=ax)
    _save(fig, "scan_circles.png")

    # Export
    if SAVE_FIGURES:
        export_intensity_density(
            scan_result,
            intensity_path=os.path.join(OUTPUT_DIR, "intensity_P21.txt"),
            density_path=os.path.join(OUTPUT_DIR, "density_P20.txt"),
        )

    print("Intensity & density: done")


# =====================================================================
# 6. GEOMECHANICS
# =====================================================================
if RUN_GEOMECHANICS:
    from fracpaqpy.analysis.geomechanics import compute_geomechanics
    from fracpaqpy.plotting.maps import (
        plot_slip_tendency_map,
        plot_dilation_tendency_map,
    )

    geomech = compute_geomechanics(network, sigma1=SIGMA1, sigma2=SIGMA2,
                                   theta=THETA)
    print(f"\nGeomechanics: Ts_max={geomech.ts_max:.4f}, "
          f"Ts range=[{geomech.slip_tendency_norm.min():.3f}, "
          f"{geomech.slip_tendency_norm.max():.3f}]")
    print(f"Td range=[{geomech.dilation_tendency.min():.3f}, "
          f"{geomech.dilation_tendency.max():.3f}]")

    # Slip tendency map
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_slip_tendency_map(network, geomech, ax=ax)
    _save(fig, "slip_tendency.png")

    # Dilation tendency map
    fig, ax = plt.subplots(figsize=(8, 8))
    plot_dilation_tendency_map(network, geomech, ax=ax)
    _save(fig, "dilation_tendency.png")

    print("Geomechanics: done")


# =====================================================================
# 7. PERMEABILITY
# =====================================================================
if RUN_PERMEABILITY:
    from fracpaqpy.analysis.permeability import compute_permeability
    from fracpaqpy.plotting.permeability_plot import (
        plot_permeability_polar,
        plot_fabric_tensor_polar,
        plot_permeability_summary,
    )

    perm_kwargs = dict(connectivity=CONNECTIVITY)
    if APERTURE_FACTOR is not None:
        perm_kwargs["aperture_factor"] = APERTURE_FACTOR
        perm_kwargs["aperture_exponent"] = APERTURE_EXPONENT
    else:
        perm_kwargs["aperture"] = APERTURE

    perm = compute_permeability(network, **perm_kwargs)
    print(f"\nPermeability: K_max={perm.K_max:.2e}, K_min={perm.K_min:.2e}")
    print(f"Anisotropy ratio: {perm.K_max / perm.K_min:.1f}" if perm.K_min > 0
          else "Anisotropy ratio: inf")
    print(f"tr(F2) = {np.trace(perm.F2):.4f}")

    # Permeability polar plot
    fig, ax = plt.subplots(figsize=(6, 6), subplot_kw={"projection": "polar"})
    plot_permeability_polar(perm, ax=ax)
    _save(fig, "permeability_polar.png")

    # Fabric tensor polar plot
    fig, ax = plt.subplots(figsize=(6, 6), subplot_kw={"projection": "polar"})
    plot_fabric_tensor_polar(perm, ax=ax)
    _save(fig, "fabric_tensor_polar.png")

    # Two-panel summary
    fig = plot_permeability_summary(perm)
    _save(fig, "permeability_summary.png")

    print("Permeability: done")


# =====================================================================
# FINISH
# =====================================================================
if SAVE_FIGURES:
    print(f"\nAll figures saved to {OUTPUT_DIR}/")
plt.show()
print("FracPaQPy analysis complete.")
