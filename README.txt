================================================================================
FracPaQPy — Fracture Pattern Quantification in Python
================================================================================

A Python reimplementation of the MATLAB toolbox FracPaQ v2.8 (Healy & Rizzo,
2021).  FracPaQPy quantifies 2-D fracture patterns from traced coordinate files
or SVG input, targeting structural geologists and rock mechanics researchers.

Authors:  Roberto Rizzo, David Healy
Licence:  See LICENSE file


WHAT FRACPAQPY DOES
================================================================================

  - Trace and segment length analysis (chord length and polyline length)
  - Strike angle analysis (geological convention, measured from North)
  - Connectivity and topology (I/Y/X node classification, primal and dual
    graph analysis following Andresen et al. 2013)
  - MLE distribution fitting (power-law, lognormal, exponential,
    truncated power-law via the powerlaw package — Alstott et al. 2014)
  - Fracture intensity and density (P20/P21 scan circle method following
    Mauldon et al. 2001)
  - Permeability estimation (Oda 1986 crack tensor, parallel plate model)
  - Geomechanics (slip tendency and dilation tendency — Morris et al. 1996)
  - SVG import with Bezier curve and arc support, optional colour grouping
  - Publication-quality plots: maps, histograms, rose diagrams, CCDF,
    ternary diagrams, polar permeability plots


REQUIREMENTS
================================================================================

Python >= 3.10

Third-party packages (runtime):

  numpy          Numerical computation
  matplotlib     Plotting
  networkx       Graph topology analysis
  powerlaw       MLE distribution fitting (Alstott et al. 2014)
  scipy          Statistical utilities (required by powerlaw)

Optional:

  notebook       Jupyter notebook interface (for the notebook workflow)

Standard library modules used (no installation needed):

  xml.etree.ElementTree, dataclasses, pathlib, argparse, re, warnings, os,
  collections, itertools, math


INSTALLATION
================================================================================

macOS / Linux
-------------

The recommended way to install FracPaQPy is with the provided Makefile:

  make install       Install the package in editable mode + dev tools
  make test          Run the full test suite (254 tests)
  make build         Build a distributable wheel

Alternatively, install manually:

  pip install -e ".[dev]"

Windows
-------

The Makefile requires the Unix ``make`` utility, which is not available on
a standard Windows installation.  Use the pip commands directly instead:

  pip install -e ".[dev]"          Install the package + dev tools
  pytest tests/                    Run the full test suite (254 tests)
  python -m build                  Build a distributable wheel

If you see an error mentioning ``Cannot import 'setuptools.backends.legacy'``,
upgrade setuptools first:

  pip install --upgrade setuptools

Then re-run the install command.

All platforms
-------------

All runtime dependencies (numpy, matplotlib, networkx, powerlaw, scipy) are
declared in pyproject.toml and installed automatically.  The [dev] extras
add pytest and the build tool.

For the graphical interface, add the [gui] extra (PySide6):

  pip install -e ".[gui]"

To use the Jupyter notebook workflow, also install:

  pip install notebook


QUICK START — GRAPHICAL INTERFACE
================================================================================

FracPaQPy has a desktop window laid out like the MATLAB FracPaQ GUI.  It uses
Qt (PySide6, LGPL), an optional extra:

  pip install -e ".[gui]"

Then start it with any of:

  python run_gui.py  [optional node or SVG file]
  python -m fracpaqpy.gui
  fracpaqpy-gui                    (after installation)

  - Left:   Browse... for a node file (.txt) or SVG file, set the scaling,
            the length unit (px, mm, cm, m or km) and the y-axis convention.
            The unit only labels plots and tables, e.g. x [km], P21 [km^-1];
            nothing is converted. "Statistics for selected file" lists the
            trace and segment numbers.
  - Right:  pick an analysis group (Maps, Lengths, Angles, Network,
            Geomechanics, Fluid flow), set its parameters, then press a
            plot's "Plot" button, or tick several plots and press Run.
            Network includes intensity P21 and density P20; Geomechanics has
            slip and dilation tendency maps and rose diagrams coloured on the
            same scale as the maps.
  - Centre: each plot opens in its own tab with the matplotlib toolbar (zoom,
            pan) and "Save figure..." (PNG, TIFF or PDF, at the DPI set on
            the right).  Tick "Keep previous plots" to compare settings side
            by side instead of replacing a plot's tab.  Under
            the plots, "Results" tabulates the key numbers (node counts,
            connectivity, MLE fit, P21/P20, permeability) and "Log" keeps the
            full text output.
  - File menu: save the open plots or run every plot into a folder named
            after the "Filename tag for this run", save lengths, the results
            table (CSV) and the log; convert SVG to node files.

If PySide6 is not installed, the same commands open the simpler tkinter
window (fracpaqpy/gui/app.py).  Both windows use fracpaqpy/gui/controller.py,
which can also be scripted directly.  Screenshots: docs/gui_screenshots/.


QUICK START — JUPYTER NOTEBOOK
================================================================================

The recommended workflow uses the Jupyter notebook, which provides an
interactive, section-by-section analysis with inline plots.

  1. Install dependencies (see INSTALLATION section above).

  2. Open the notebook:

       jupyter notebook FracPaQPy_notebook.ipynb

  3. Edit the configuration cell (Section 0) to set:
       - INPUT_FILE   Path to your fracture trace file (.txt or .svg)
       - SCALE         Scale factor (metres per pixel; 1.0 = no scaling)
       - Y_IS_NORTH    Coordinate convention (False for screen/MATLAB coords)
       - Analysis parameters (snap_radius, stress state, aperture, etc.)

  4. Run cells sequentially or select individual sections.

Notebook sections:

  0. Configuration        User-editable parameters
  1. Load Data            Load .txt or .svg file, build FractureNetwork
  2. Maps                 Trace length, segment length, segment angle maps
  3. Distributions        Histograms, log-log plots, rose diagrams, crossplots
  4. MLE Statistics       Power-law and other distribution fits, CCDF, xmin
  5. Network Topology     I/Y/X classification, ternary plot, primal/dual graphs
  6. Intensity & Density  P21/P20 scan circle maps with auto-radius
  7. Geomechanics         Slip and dilation tendency maps
  8. Permeability         Oda crack tensor, permeability tensor, polar plots


QUICK START — STANDALONE SCRIPT
================================================================================

For batch processing or non-interactive use:

  python run_fracpaqpy.py

Edit the configuration section at the top of run_fracpaqpy.py to set input
file, parameters, and output options.  Block toggles let you enable or disable
individual analysis phases:

  RUN_MAPS           = True    Trace/segment length/angle maps
  RUN_DISTRIBUTIONS  = True    Histograms, log-log, rose, crossplots
  RUN_STATISTICS     = True    MLE fitting, CCDF, xmin diagnostics
  RUN_NETWORK        = True    Node classification, graphs, ternary plot
  RUN_INTENSITY      = True    P21/P20 scan circles
  RUN_GEOMECHANICS   = True    Slip and dilation tendency
  RUN_PERMEABILITY   = True    Crack tensor, permeability tensor

Output options:

  SAVE_FIGURES = True          Save all plots to file
  OUTPUT_DIR   = "output"      Output directory
  DPI          = 300           Figure resolution


INPUT FORMATS
================================================================================

FracPaQ node file (.txt)
------------------------

Tab-delimited text file.  Each trace is a sequence of (x, y) coordinate pairs,
one per line.  Traces are separated by a pair of NaN values.  Example:

  100.0    200.0
  110.5    215.3
  125.0    230.0
  NaN      NaN
  300.0    400.0
  310.0    420.0
  NaN      NaN

Coordinates are normalised to a (0, 0) origin on load (minimum x and y
subtracted from all values).

SVG files
---------

FracPaQPy reads <path>, <polyline>, and <line> elements from SVG files.
All SVG path commands are supported, including Bezier curves (C/c/S/s/Q/q/T/t)
and elliptical arcs (A/a).  Curve segments are represented by their endpoints,
which is the scientifically correct approximation for fracture traces.

SVG converter CLI
-----------------

Convert an SVG file to FracPaQ node format (two equivalent forms):

  fracpaqpy-convert-svg input.svg
  python -m fracpaqpy.utils.convert_svg input.svg

The first form (fracpaqpy-convert-svg) is available after installation via
make install or pip install -e .

Options:

  fracpaqpy-convert-svg input.svg -o output.txt
  fracpaqpy-convert-svg input.svg --split-colours

The --split-colours flag produces one output file per stroke colour, enabling
analysis of different fracture sets (e.g. faults vs joints) from a single SVG.


CONFIGURATION PARAMETERS
================================================================================

Parameter            Default    Description
---------            -------    -----------
scale                1.0        Scale factor applied to all coordinates on load
                                (metres per pixel, or any length unit per pixel)

y_is_north           False      Coordinate convention.  False = screen/MATLAB
                                coords (Y increases downward).  True = geographic
                                coords (Y increases northward).

snap_radius          1.0        Maximum distance (map units) for snapping trace
                                endpoints to nearby traces during I/Y/X node
                                classification.  Increasing this value causes
                                near-miss I-nodes (isolated endpoints) to be
                                promoted to Y-nodes (abutting junctions), raising
                                CY and lowering CI.  X-node count is unaffected
                                because X-nodes are detected geometrically, not
                                by proximity.  Lower values (e.g. 0.5) suit
                                high-precision digitised datasets; higher values
                                (e.g. 2.0–5.0) are appropriate when trace
                                endpoints are approximate or snapping tolerance
                                is coarser.

censored             False      When True, remove I-nodes lying exactly on the
                                domain boundary (ambiguous due to map truncation).

sigma1               100.0      Maximum principal stress (for geomechanics).
sigma2               50.0       Minimum principal stress (for geomechanics).
theta                0.0        Orientation of sigma1 from North, degrees.

aperture             1e-3       Constant fracture aperture in map units (for
                                permeability estimation).
aperture_factor      None       Power-law aperture scaling: t = factor * L^exp.
aperture_exponent    None       Set both factor and exponent to enable scaling.
connectivity         1.0        Lambda parameter for permeability (dimensionless).

radius               None       Scan circle radius for P20/P21.  None = auto
                                (median trace chord length).
n_circles            None       Number of scan circles per axis.  When set,
                                overrides auto-radius to match MATLAB behaviour.


MODULE REFERENCE
================================================================================

core/data_model.py — Data structures and trace builder
------------------------------------------------------
  FractureSegment          Dataclass: single segment between two nodes
  FractureTrace            Dataclass: polyline trace with derived attributes
  FractureNetwork          Dataclass: collection of traces + topology data
  build_trace()            Build a FractureTrace from coordinate array

core/io.py — File loading
------------------------------------------------------
  load_node_file()         Load FracPaQ tab-delimited node file (.txt)
  load_svg_file()          Load SVG file (path/polyline/line elements)

core/geometry.py — Geometric computations
------------------------------------------------------
  segment_angle()          Strike angle of a segment (geological convention)
  segment_length()         Euclidean length of a segment
  chord_length()           Straight-line distance between trace endpoints
  polyline_length()        Sum of segment lengths along a trace
  segment_centroid()       Midpoint of a segment
  polyline_centroid()      Length-weighted centroid of a polyline
  circular_mean()          Weighted circular mean for axial data
  circular_std()           Circular standard deviation

analysis/network.py — Topology and graph analysis
------------------------------------------------------
  classify_nodes()         Detect I/Y/X nodes by geometry (not proximity)
  connectivity_fractions() Compute CI, CY, CX fractions
  build_graph()            Build primal graph (nodes and edges)
  build_dual_graph()       Build dual graph (Andresen et al. 2013)
  topology_metrics()       Compute graph metrics (clustering, efficiency, etc.)
  compare_with_random()    Small-world assessment vs null models
  export_graph_metrics()   Export metrics to text file

analysis/statistics.py — MLE distribution fitting
------------------------------------------------------
  fit_distribution()       Fit power-law + 3 alternatives, pairwise comparison
  xmin_diagnostics()       Extract D/alpha/sigma arrays for xmin analysis
  export_fit_report()      Export structured text report
  load_lengths_file()      Load standalone length data file

analysis/intensity_density.py — P20/P21 scan circles
------------------------------------------------------
  ScanCircleResult         Dataclass: scan circle grid results
  suggest_radius()         Auto-radius heuristic (median chord length)
  compute_intensity()      Compute P20/P21 on scan circle grid
  export_intensity_density()  Export results to text files

analysis/geomechanics.py — Slip and dilation tendency
------------------------------------------------------
  GeomechanicsResult       Dataclass: per-segment tendency values
  compute_geomechanics()   Compute Ts and Td (Morris et al. 1996)

analysis/permeability.py — Crack tensor and permeability
------------------------------------------------------
  PermeabilityResult       Dataclass: tensors and derived quantities
  compute_permeability()   Oda (1986) crack tensor and permeability tensor

plotting/node_map.py — Trace and topology maps
------------------------------------------------------
  plot_node_map()          Trace map with I/Y/X node markers
  plot_primal_graph()      Primal graph overlaid on trace map
  plot_dual_graph_map()    Dual graph with geographic layout
  plot_dual_graph_abstract()  Dual graph with force-directed layout

plotting/connectivity.py — Ternary diagram
------------------------------------------------------
  plot_ternary()           Manzocchi (2002) I-Y-X ternary with CL contours

plotting/distributions.py — Statistical plots
------------------------------------------------------
  plot_length_histogram()  Length histogram with count and frequency axes
  plot_angle_histogram()   Angle histogram with count and frequency axes
  plot_length_loglog()     Binned log-log density plot
  plot_ccdf_with_fits()    CCDF with all fitted distribution lines
  plot_pdf_with_fit()      PDF with power-law fit overlay
  plot_xmin_diagnostics()  3-panel D/alpha/sigma vs xmin plot
  plot_angle_length_crossplot()  Angle vs length scatter plot

plotting/rose.py — Rose diagrams
------------------------------------------------------
  plot_rose()              Bidirectional compass rose (equal-area option)

plotting/maps.py — Spatial analysis maps
------------------------------------------------------
  plot_intensity_map()     P21 intensity colour map
  plot_density_map()       P20 density colour map
  plot_scan_circles()      Scan circle overlay on trace map
  plot_slip_tendency_map()      Slip tendency colour map
  plot_dilation_tendency_map()  Dilation tendency colour map
  plot_trace_length_map()       Trace length colour map
  plot_segment_length_map()     Segment length colour map
  plot_segment_angle_map()      Segment angle colour map

plotting/permeability_plot.py — Permeability plots
------------------------------------------------------
  plot_permeability_polar()   Polar plot of directional permeability
  plot_fabric_tensor_polar()  Polar plot of fabric tensor
  plot_permeability_summary() Combined summary figure

utils/convert_svg.py — SVG to node file converter
------------------------------------------------------
  convert_svg()            Parse SVG to list of coordinate arrays
  write_node_file()        Write coordinate arrays to FracPaQ node format
  convert_svg_to_txt()     Full conversion pipeline (SVG to .txt)


REFERENCES
================================================================================

Healy, D. and Rizzo, R.E. (2021). FracPaQ v2.8 — Fracture Pattern
  Quantification. User Guide and MATLAB toolbox.

Clauset, A., Shalizi, C.R. and Newman, M.E.J. (2009). Power-law distributions
  in empirical data. SIAM Review, 51(4), 661-703.

Alstott, J., Bullmore, E. and Plenz, D. (2014). powerlaw: a Python package
  for analysis of heavy-tailed distributions. PLOS ONE, 9(1), e85777.

Mauldon, M., Dunne, W.M. and Rohrbaugh, M.B. Jr (2001). Circular scanlines
  and circular windows: new tools for characterizing the geometry of fracture
  traces. Journal of Structural Geology, 23(2-3), 247-258.

Manzocchi, T. (2002). The connectivity of two-dimensional networks of spatially
  correlated fractures. Water Resources Research, 38(9), 1162.

Sanderson, D.J. and Nixon, C.W. (2015). The use of topology in fracture
  network characterization. Journal of Structural Geology, 72, 55-66.

Oda, M. (1986). An equivalent continuum model for coupled stress and fluid
  flow analysis in jointed rock masses. Water Resources Research, 22(13),
  1845-1856.

Morris, A., Ferrill, D.A. and Henderson, D.B. (1996). Slip-tendency analysis
  and fault reactivation. Geology, 24(3), 275-278.

Andresen, C.A., Hansen, A., Le Goc, R., Davy, P. and Hope, S.M. (2013).
  Topology of fracture networks. Frontiers in Physics, 1:7.

================================================================================
