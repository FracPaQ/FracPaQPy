================================================================================
FracPaQPy — Fracture Pattern Quantification in Python
================================================================================

A Python reimplementation of the MATLAB toolbox FracPaQ v2.8 (Healy & Rizzo,
2021).  FracPaQPy quantifies 2-D fracture patterns from traced coordinate files
or SVG input, targeting structural geologists and rock mechanics researchers.

Version:  0.1.0
Authors:  Roberto Rizzo, David Healy
Licence:  GNU General Public License v3 (GPL-3.0); see LICENSE.txt

FracPaQPy can be used in three ways: a desktop window laid out like the MATLAB
FracPaQ GUI, a Jupyter notebook, or a stand-alone script.  All three call the
same fracpaqpy package.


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
  - Permeability estimation (Oda 1986 crack tensor, parallel plate model),
    with optional Brown & Bruhn (1998) extensions: tanh aperture-length law,
    lambda fitted from F0 with a percolation threshold, matrix permeability,
    and stress-dependent aperture (Walsh closure, shear dilation on slip)
  - Geomechanics (slip tendency and dilation tendency — Morris et al. 1996),
    as maps and as rose diagrams coloured by tendency
  - SVG import with Bezier curve and arc support, optional colour grouping
  - Publication-quality plots: maps, histograms, rose diagrams, CCDF,
    ternary diagrams, polar permeability plots; saved as PNG, TIFF or PDF
  - A desktop graphical interface (Qt) for running every analysis without
    writing code


REQUIREMENTS
================================================================================

Python >= 3.10

Third-party packages (runtime):

  numpy          Numerical computation
  matplotlib     Plotting
  networkx       Graph topology analysis
  powerlaw       MLE distribution fitting (Alstott et al. 2014)
  scipy          Statistical utilities (required by powerlaw)
  cmcrameri      Scientific colour maps (Crameri 2018) for the length maps

Optional:

  PySide6        Qt desktop interface (the [gui] extra; LGPL).  Without it
                 the interface falls back to a simpler tkinter window.
  notebook       Jupyter notebook interface (for the notebook workflow)

Standard library modules used (no installation needed):

  xml.etree.ElementTree, dataclasses, pathlib, argparse, re, warnings, os,
  collections, itertools, math


INSTALLATION
================================================================================

From PyPI (to use FracPaQPy)
----------------------------

FracPaQPy is on PyPI (https://pypi.org/project/fracpaqpy/).  Install it with
the graphical interface into your active Python or conda environment:

  python -m pip install "fracpaqpy[gui]"

and start the window with "fracpaqpy-gui".  Without "[gui]" you get the
package only, plus the simpler tkinter window.  With uv, the window can be
started without installing anything first:

  uvx --from "fracpaqpy[gui]" fracpaqpy-gui

The notebook, the stand-alone script, the example inputs and the tests are
not part of the PyPI package; for them, download the source code from
https://github.com/FracPaQ/FracPaQPy and install it as below.

From the source code
--------------------

There are two ways to install FracPaQPy from the source code: with uv
(recommended) or with pip into an existing Python or conda environment.
Both use the same pyproject.toml.

With uv (recommended, all platforms)
------------------------------------

uv (https://docs.astral.sh/uv/) creates a private environment for the project
in a .venv folder and installs the exact package versions recorded in
uv.lock, the versions the test suite was run with.  It does not touch your
Anaconda or system Python.  Install uv once:

  macOS / Linux:   curl -LsSf https://astral.sh/uv/install.sh | sh
                   (or: brew install uv)
  Windows:         powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
                   (or: winget install --id=astral-sh.uv -e)

Then, in the FracPaQPy folder:

  uv sync                          Create .venv and install FracPaQPy (editable),
                                   PySide6 for the GUI and the test tools

Prefix commands with "uv run" to use that environment (no activation needed):

  uv run fracpaqpy-gui             Start the graphical interface
  uv run python run_fracpaqpy.py   Run the stand-alone script
  uv run pytest                    Run the test suite (see RUNNING THE TESTS)

uv uses Python 3.12 (set in .python-version), taking it from your computer if
present and downloading it otherwise.  To install only the package and the
GUI, without the test tools: uv sync --no-dev --extra gui.

With pip (or into an Anaconda environment)
------------------------------------------

Use "python -m pip" rather than plain "pip": it installs into the Python you
are running, which avoids packages ending up in another environment.  With
Anaconda, activate the environment first (Windows: in the Anaconda Prompt):

  conda create -n fracpaqpy python=3.12      (once; optional)
  conda activate fracpaqpy
  python -m pip install -e ".[gui]"          FracPaQPy (editable) + PySide6

Without ".[gui]" (python -m pip install -e .) you get the package only and
the simpler tkinter window.  The test tools are a dependency group, not an
extra; install them with

  python -m pip install --group dev          (pip 25.1 or newer)
  python -m pip install pytest pytest-cov    (any pip)

All runtime dependencies (numpy, matplotlib, networkx, powerlaw, scipy,
cmcrameri) are declared in pyproject.toml and installed automatically.  The
package is built with the uv_build backend, which pip downloads on its own:
uv itself is not needed for a pip install.

Makefile (macOS / Linux)
------------------------

The Makefile wraps the uv commands:

  make install       uv sync (package, GUI and test tools)
  make test          Run the full test suite
  make build         Build a wheel and source distribution in dist/

Windows has no "make"; type the uv commands above instead.

Jupyter notebook
----------------

The notebook needs Jupyter, which is not a FracPaQPy dependency:

  uv run --with notebook jupyter notebook FracPaQPy_notebook.ipynb
  (pip: python -m pip install notebook)


RUNNING THE TESTS
================================================================================

  uv run pytest -q                 (pip: python -m pytest -q)

The GUI tests in tests/gui_qt need PySide6 (they are skipped without it).  On
a computer without a display (e.g. a server), run them off screen:

  QT_QPA_PLATFORM=offscreen uv run pytest -q          (macOS / Linux)
  set "QT_QPA_PLATFORM=offscreen" && uv run pytest -q (Windows cmd)


USING THE GRAPHICAL INTERFACE
================================================================================

FracPaQPy has a desktop window laid out like the MATLAB FracPaQ GUI.  It uses
Qt (PySide6, LGPL), an optional extra installed by "uv sync" (pip:
python -m pip install -e ".[gui]").

Start it with any of:

  uv run fracpaqpy-gui  [optional node or SVG file]
  uv run python run_gui.py  [optional node or SVG file]
  uv run python -m fracpaqpy.gui

With a pip/conda install, drop "uv run" (e.g. fracpaqpy-gui, or
python run_gui.py) in the activated environment.

If PySide6 is not installed, the same commands open a simpler tkinter window
(fracpaqpy/gui/app.py).  It offers the original analyses, but not the newer
permeability options described under PERMEABILITY below.

The window
----------

  - Left:   the input file, its settings and "Statistics for selected file"
            (numbers of traces and segments, domain area, lengths, mean
            strike; it scrolls when the window is short).  Below it: the
            filename tag for this run, the resolution and format for saved
            figures, Run / Exit, and the progress of the running step.
  - Centre: one tab per plot, with the matplotlib toolbar (zoom, pan) and
            "Save figure...".  Under the plots, "Results" tabulates the key
            numbers and "Log" keeps the full text output.
  - Right:  one button per analysis group (Maps, Lengths, Angles, Network,
            Geomechanics, Fluid flow).  Each group shows its parameters and
            its plots, using the full height of the window.

Step by step
------------

  1. Load a file.  Press Browse... (or File > Open) and choose a node file
     (.txt) or an SVG file; tick the matching "Input file type".  The trace
     map is drawn straight away and the statistics panel filled in.

  2. Check the file settings, on the left:
       Scaling        units per pixel, applied to all coordinates on load
                      (1.0 = no scaling).
       Unit           the length unit after scaling: px, mm, cm, m or km.  It
                      labels plots and tables (e.g. x [km], P21 [km^-1]) and
                      is used as "metres per map unit" by the stress-dependent
                      permeability options; nothing else is converted.
       Y axis points north
                      untick for screen/image coordinates (Y increases
                      downward, as in MATLAB FracPaQ); tick for geographic
                      coordinates.  Maps are drawn the same way up as the
                      data.
     Changing any of them reloads the file.  Preview redraws the trace map.

  3. Pick an analysis group on the right and set its parameters:
       Maps           trace maps coloured by trace length, segment length or
                      strike.
       Lengths        trace and segment length histograms, log-log plot, and
                      maximum-likelihood fits (power law against lognormal,
                      exponential and truncated power law; Alstott et al.
                      2014): CCDF, PDF and xmin diagnostics.
       Angles         strike histogram, rose diagram (standard or equal-area),
                      strike vs length.
       Network        I/Y/X node map and ternary plot (snap radius in pixels
                      of the input file, boundary censoring with a band in
                      pixels); intensity P21 and density P20 from scan
                      circles (radius and circles per axis, blank = automatic);
                      primal and dual graphs and topology metrics.
       Geomechanics   sigma 1, sigma 2 and the sigma 1 azimuth (degrees from
                      North); slip and dilation tendency maps and roses.  The
                      same stresses, read in MPa, are used by the Fluid flow
                      group when the aperture is stress dependent.
       Fluid flow     aperture, connectivity lambda, matrix permeability and
                      stress-dependent aperture; fabric tensor and
                      permeability polar plots.  See "The Fluid flow group"
                      below.

  4. Draw plots.  Press a plot's "Plot" button, or tick several plots (in any
     groups; "Tick all" / "Untick all" per group) and press Run.  Each plot
     opens in its own tab.  Tick "Keep previous plots" to keep the earlier
     tab when you redraw a plot with other settings, to compare them side by
     side.  Plots marked "(slow)" (MLE fits, node classification, graphs,
     scan circles) run in the background; the window stays responsive.
     The progress panel under Run shows what is running, a progress bar and
     the time elapsed.  The bar shows a percentage where the step can count
     its work (e.g. building the primal graph, or several plots at once);
     otherwise it moves back and forth while the step runs.  On large maps
     (thousands of traces) some graph plots still take several seconds.

  5. Read the numbers.  The Results tab lists, for each analysis, the key
     values (node counts, CI/CY/CX, MLE fit, P21/P20, permeability, ...);
     the Log tab has the full text, including any warnings.

  6. Save.  "Save figure..." on a plot tab, or the File menu:
       Save current figure / Save open plots to folder
       Run every plot and save to folder   all plots of the ticked groups,
                                           in a folder named after the
                                           "Filename tag for this run"
       Save trace and segment lengths, Save results table (CSV), Save log
       Convert SVG to node file
     Figures are saved as PNG, TIFF or PDF at the resolution set on the
     left, under the statistics.  Some groups have extra buttons (save fit report, P21/P20 grids,
     graph metrics file).

The Fluid flow group
--------------------

  Aperture
    Mode               constant, power law (factor x length ^ exponent) or
                       tanh (c0 + c1 tanh(length / c2), Brown & Bruhn 1998).
    Length used        segment (default) or whole trace: the length that sets
                       the power-law and tanh apertures and the amount of slip.
  Connectivity (lambda)
    Lambda             fixed (0-1), or "fit from F0" (Brown & Bruhn 1998,
                       eq. 8).
    Percolation threshold
                       with the fit: lambda = 0 when the mean number of
                       intersections per line is below this value (default
                       3.6).  Untick to use the fit without a threshold.
  Matrix permeability
    Unticked           impermeable host rock (default).
    Ticked             k max, k min and the azimuth of k max, added to the
                       fracture permeability (same units as K).
  Stress-dependent aperture
    Closure            Walsh closure of each fracture under its normal stress.
    Dilation           extra aperture on fractures that slip (shear stress >
                       friction x normal stress); C, D, mu and beta as in
                       Brown & Bruhn (1998, Table 1); "variances add"
                       (default) or "t0 + 3 sigma" for the slipped aperture.
    Metres per map unit
                       blank = taken from the Unit setting (mm, cm, m or km);
                       required if the unit is px or not set.
    Stresses           sigma 1, sigma 2 and azimuth from the Geomechanics
                       group, in MPa.  An orange warning reminds you of both
                       unit assumptions whenever closure or dilation is on.
  Plots                permeability (polar), fabric tensor (polar), and both
                       side by side.

  Results: K_max, K_min, anisotropy, K_max azimuth (degrees from North),
  tr(F2) and lambda; with a fitted lambda also the intersections per line
  and the observed connections per line C_L; with stress also the mean
  aperture and the number of segments slipping.  Warnings (fit outside its
  data range, network below the percolation threshold, C_L disagreeing with
  the random-network estimate, units) appear in the Log.

Input checks
------------

The window refuses values that make no physical sense and says why in a
dialog.  For example: both principal stresses must be positive (compressive;
tensile stresses are not allowed) and sigma 1 >= sigma 2; lambda must be
between 0 and 1; the fractal dimension D must be between 2 and 3; beta must
be in (0, 1]; matrix k max must be >= k min; metres per map unit is required
for stress-dependent aperture.  Other errors are written to the Log with the
full Python traceback.

Scripting the window's controller
---------------------------------

Both windows use fracpaqpy/gui/controller.py, which can be scripted directly
with the same parameter names as the window:

  from fracpaqpy.gui.controller import Session, DEFAULTS
  params = dict(DEFAULTS, unit="m")
  s = Session()
  s.load("input/Faults_LiDAR.txt", params)
  out = s.run("node_map", params)        # out.figure, out.text, out.values
  s.run_all("output/Run1", params, fmt="pdf")

  params.update(closure_on=True, slip_on=True, sigma1=10.0, sigma2=2.0)
  print(s.run("perm_polar", params).text)

Screenshots of the window are in docs/gui_screenshots/ (regenerate them with
python tools/gui_screenshots.py).


QUICK START — JUPYTER NOTEBOOK
================================================================================

The recommended workflow uses the Jupyter notebook, which provides an
interactive, section-by-section analysis with inline plots.

  1. Install dependencies (see INSTALLATION section above).

  2. Open the notebook:

       uv run --with notebook jupyter notebook FracPaQPy_notebook.ipynb
       (pip/conda: jupyter notebook FracPaQPy_notebook.ipynb)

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

  uv run python run_fracpaqpy.py       (pip/conda: python run_fracpaqpy.py)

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

Text file with one trace per line: the x y coordinates of its nodes, in
order, separated by tabs or spaces (x1 y1 x2 y2 ...).  Lines with fewer than
two nodes are skipped.  Example (two traces, of three and two nodes):

  100.0    200.0    110.5    215.3    125.0    230.0
  300.0    400.0    310.0    420.0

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

The first form (fracpaqpy-convert-svg) is available after installation (uv
sync, make install or python -m pip install -e .); with uv, prefix it with
"uv run".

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
                                CY and lowering CI.  X-nodes are detected
                                geometrically, but a crossing whose tail ends
                                within the snap radius of the crossed trace (an
                                overshoot) counts as a Y-node, not X + Y, so the
                                X-node count can fall as the radius grows.
                                In the graphical interface the snap radius is in
                                pixels (input file units, before scaling) and is
                                multiplied by the scale, so node counts do not
                                change with the scaling; in the Python functions
                                it is in map units.  Lower values (e.g. 0.5) suit
                                high-precision digitised datasets; higher values
                                (e.g. 2.0–5.0) are appropriate when trace
                                endpoints are approximate or snapping tolerance
                                is coarser.

censored             False      When True, remove I-nodes on the domain boundary
                                (ambiguous due to map truncation).  They are drawn
                                on the node map as grey crosses and left out of
                                the counts.

boundary_tolerance   0.0        With censored: also remove I-nodes within this
                                distance of the boundary (map units; the GUI's
                                "Boundary band" is in pixels, default 5 px).
                                0 = only nodes exactly on it, which usually
                                removes just the few ends that define the box.

y_count              per_end    How Y-nodes are counted.  per_end: one Y-node
                                per trace end within the snap radius of another
                                trace, so N_I + N_Y = 2 x traces, the identity
                                behind C_L = 4(N_Y + N_X)/(N_I + N_Y) (Sanderson
                                & Nixon 2015).  merged: Y ends closer than the
                                snap radius to each other count once, as in
                                MATLAB FracPaQ (also merges separate abutments
                                at larger radii).  Python API only: the GUI
                                always counts one Y-node per trace end.

sigma1               100.0      Maximum principal stress (for geomechanics).
sigma2               50.0       Minimum principal stress (for geomechanics).
                                Both must be > 0 (compressive positive; tensile
                                stresses are rejected) and sigma1 >= sigma2.
theta                0.0        Orientation of sigma1 from North, degrees
                                (0-360).

aperture             1e-3       Constant fracture aperture, in metres when
                                metres_per_unit is given (always in the GUI).
aperture_factor      None       Power-law aperture scaling: t = factor * L^exp.
aperture_exponent    None       Set both factor and exponent to enable scaling.
connectivity         1.0        Lambda, the Oda (1986) connectivity / finite-
                                size factor (dimensionless, 0 to 1).  The
                                permeability is K = (lambda/12)(tr(P) I - P), so
                                the 1/12 of the cubic law is kept separate.
                                0 = disconnected network; 1 = infinitely long,
                                fully connected fractures.

                                compute_permeability() also takes the Brown &
                                Bruhn (1998) options: see PERMEABILITY below.

radius               None       Scan circle radius for P20/P21.  None = auto
                                (median trace chord length).
n_circles            None       Number of scan circles per axis.  When set,
                                overrides auto-radius to match MATLAB behaviour.

unit (GUI only)      none       Length unit of the coordinates after scaling
                                (px, mm, cm, m or km).  Labels plots and tables
                                only; no conversion is applied.


PERMEABILITY
================================================================================

The model
---------

FracPaQPy estimates a 2-D permeability tensor from the fracture map with
Oda's (1986) crack tensor and the parallel-plate (cubic) law:

  F2 = (1/A) sum L^2 n n          fabric tensor (dimensionless)
  P  = (1/A) sum t^3 L n n        crack tensor
  K  = (lambda/12) (tr(P) I - P) + K_matrix

where L is the segment length, t its aperture, n the unit pole to the
segment, and A the map area (the bounding box of the traces).  The sums run
over segments.  lambda (0-1) is Oda's connectivity factor; the 1/12 of the
cubic law is kept separate, so lambda = 1 means infinitely long, fully
connected fractures and lambda = 0 a disconnected network.

K_max lies along the dominant fracture strike (flow runs along the
fractures); the fabric tensor F2 peaks perpendicular to it, along the poles.
Results give K_max, K_min, their ratio, the K_max azimuth (degrees from
North) and polar plots of K and F2.

With the default settings (constant aperture 1e-3 map units, lambda = 1, no
matrix, no stress) the results are those of earlier FracPaQPy versions; on
tests/data/Faults_LiDAR.txt: K_max 1.07e-12, K_min 9.60e-14, anisotropy
11.2, K_max azimuth 22.4 deg, tr(F2) 0.247.

Options after Brown & Bruhn (1998)
----------------------------------

All are off by default.  They integrate the Oda2d code of Brown & Bruhn
(1998), kept in legacy/Oda2d/; docs/oda2d_comparison.md compares the two
codes and records every scientific decision behind these options.

  Aperture from length (tanh)
      t = c0 + c1 tanh(L / c2): proportional to length for short fractures,
      tending to c0 + c1 for long ones.  Default (0, 1e-3, 100): about 1 mm
      for fractures much longer than 100 m (Brown & Bruhn 1998, Fig. 3).
      Like the power law, it uses the segment length unless "trace" is
      chosen.

  Fitted lambda, with a percolation threshold
      lambda = 12 (0.0162 + 0.0021 F0), at most 1, with F0 = tr(F2) =
      sum L^2 / A (Brown & Bruhn 1998, eq. 8, a fit to Oda et al. 1987).
      The data behind the fit span F0 = 7-22; outside that range a warning
      says the fit is extrapolated.
      Because the fit does not reach 0 for a sparse network, lambda is set
      to 0 when the network is below the percolation threshold: the mean
      number of intersections per line of an equivalent network of randomly
      placed fractures with the same lengths and orientations,
      N <L_i L_j |sin(theta_i - theta_j)|> / A (Balberg et al. 1984), is
      below 3.6 (adjustable, or off).  It is computed on whole traces.
      The observed number of connections per line, C_L = 4 (N_Y + N_X) /
      (N_I + N_Y) from the I/Y/X nodes, is reported next to it.  When the two
      differ by more than 3x, a warning says the network is more (or less)
      connected than Oda's random-position model assumes, and K should be
      treated with caution.

  Matrix permeability
      k_max, k_min and the azimuth of k_max, added to the fracture tensor.
      The default is an impermeable host rock, with all flow in the
      fractures.  Use the same units as K.

  Stress-dependent aperture
      Stresses sigma 1 >= sigma 2 > 0 in MPa (compressive positive; tensile
      stresses are rejected), with the sigma 1 azimuth from North, as for
      slip and dilation tendency.  Two effects, applied in this order:
        Dilation on slip: a segment slips when its shear stress exceeds
          mu x its normal stress; the slip is beta x its length, and the
          aperture variance created by slip follows Brown (1995) as given by
          Brown & Bruhn (1998, eq. 13), with roughness constants C and D.
          Defaults C = 8.3e-6, D = 2.41, mu = 0.6, beta = 0.001 (their
          Table 1).  The new aperture is sqrt(t0^2 + 9 sigma^2) (default:
          the initial and slip apertures add as independent variances), or
          t0 + 3 sigma as in Brown & Bruhn's code.
        Closure: Walsh's law, closure = a + sigma_e ln(sigma_n), with
          sigma_e = t/6 and a = t/3 (Brown & Bruhn 1998, Table 1); no closure
          below sigma_n = e^-2 MPa; an aperture that would close completely
          is set to 1e-6 m.
      These options need lengths in metres: give "metres per map unit".
      Apertures are then in metres and K in m^2.

Units
-----

Permeability is an area: K is computed in SI units, m^2.  In the graphical
interface it needs a length unit (mm, cm, m or km on the Data tab, or a
typed metres per map unit): lengths, apertures and the tanh c2 are then in
metres, and K in m^2.  Without one the K plots cannot be drawn (the fabric
tensor, which has no unit, still can).  K can be shown in m^2, darcy or
millidarcy (1 D = 9.869233e-13 m^2); matrix permeability is typed in the
same unit.  Stresses are in MPa.

In Python, compute_permeability(metres_per_unit=...) does the conversion;
without it (allowed only without closure or slip) everything stays in map
units and K in map units squared.  plot_permeability_polar(k_unit="D")
shows K in darcy.

Things to keep in mind
----------------------

  - Faults_LiDAR.txt is far below the percolation threshold (0.083
    intersections per line on whole traces), so a fitted lambda with the
    default threshold gives lambda = 0 and K = 0.  Its observed C_L (1.00) is
    12x the random-network estimate, so the C_L warning also appears.
  - Walsh closure is strong: with the Geomechanics defaults (100 and 50
    MPa), almost every aperture closes to the 1e-6 m floor.  Brown & Bruhn's
    examples use stresses of 0.5-16 MPa.
  - The lambda fit was made on 3-D data; using it with a 2-D F0 is an
    assumption.

From Python
-----------

  from fracpaqpy.core.io import load_node_file
  from fracpaqpy.analysis.network import classify_nodes
  from fracpaqpy.analysis.permeability import compute_permeability

  net = load_node_file("tests/data/Faults_LiDAR.txt")
  r = compute_permeability(net)                         # Oda, defaults
  print(r.K_max, r.K_min, r.K_max_azimuth)

  r = compute_permeability(net, aperture_model="tanh",
                           aperture_tanh=(0.0, 1e-3, 100.0))

  net = classify_nodes(net, snap_radius=1.0)            # for C_L
  r = compute_permeability(net, connectivity="fit")     # threshold 3.6
  print(r.connectivity, r.intersections_per_line, r.connections_per_line)
  print(r.warnings)

  r = compute_permeability(
      net,
      stress=(10.0, 2.0, 0.0),                          # MPa, sigma 1 to North
      closure=True,
      slip=dict(C=8.3e-6, D=2.41, mu=0.6, beta=0.001),
      slip_rule="variance",
      matrix_permeability=(1e-15, 1e-15, 0.0),
      metres_per_unit=1.0,
  )
  print(r.K_max, r.apertures.mean(), r.slipped.sum())

Parameters (all keyword arguments of compute_permeability):

  aperture=1e-3                    constant aperture
  aperture_factor, aperture_exponent   power law t = factor * L^exponent
  aperture_model="constant"|"power_law"|"tanh"
  aperture_tanh=(0.0, 1e-3, 100.0) c0, c1, c2 of the tanh law
  scale_with="segment"|"trace"     length used by the aperture laws and slip
  connectivity=1.0 | "fit"         fixed lambda (0-1) or the fit
  connectivity_threshold=3.6       intersections per line below which
                                   lambda = 0 (fit only); None = off
  matrix_permeability=None | (k_max, k_min, azimuth)
  stress=None | (sigma1, sigma2, azimuth)    MPa
  closure=False                    Walsh closure
  slip=None | dict(C=, D=, mu=, beta=)       dilation on slip
  slip_rule="variance"|"table1"
  metres_per_unit=None             required with closure or slip

The result (PermeabilityResult) holds the tensors (F2, P, K, K_fracture,
K_matrix), K_max, K_min, K_max_azimuth, the apertures before and after
stress (apertures_initial, apertures), which segments slipped, the normal
and shear stresses, lambda (connectivity), F0, intersections_per_line,
connections_per_line and a list of warnings.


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
  compute_permeability()   Oda (1986) crack tensor and permeability tensor,
                           with the Brown & Bruhn (1998) options
  intersections_per_line() Random-stick percolation parameter N<A_ex>/A
  connections_per_line()   C_L from classified I-Y-X nodes
  lambda_fit()             Brown & Bruhn (1998) eq. 8, x12
  walsh_closure(), slip_aperture_variance()   stress-dependent aperture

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
  plot_rose_coloured()     Rose with petals coloured by the mean of a
                           per-segment value (e.g. slip or dilation tendency)

plotting/maps.py — Spatial analysis maps
------------------------------------------------------
  plot_intensity_map()     P21 intensity colour map
  plot_density_map()       P20 density colour map
  plot_scan_circles()      Scan circle overlay on trace map
  plot_slip_tendency_map()      Slip tendency colour map
  plot_dilation_tendency_map()  Dilation tendency colour map
  plot_trace_length_map()       Trace length colour map (log scale, batlow)
  plot_segment_length_map()     Segment length colour map (log scale, lipari)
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

gui/ — Graphical interface
------------------------------------------------------
  controller.py            Session (load, run, run_all, exports), the list of
                           actions and parameter checks; no GUI code
  qt_app.py                Qt (PySide6) window
  app.py                   tkinter window (fallback when PySide6 is missing)
  resources/               FracPaQ logo and application icon


PROJECT LAYOUT
================================================================================

  fracpaqpy/                 The package (core, analysis, plotting, utils, gui)
  tests/                     pytest suite; tests/data holds the reference
                             datasets, tests/gui_qt the GUI tests
  run_fracpaqpy.py           Stand-alone script (see above)
  run_gui.py                 Starts the graphical interface
  FracPaQPy_notebook.ipynb   Notebook workflow (see above)
  input/                     Example trace files (.txt and .svg)
  output/                    Example outputs of run_fracpaqpy.py
  docs/gui_screenshots/      Screenshots of the graphical interface
  tools/                     Helper scripts (GUI screenshots and icon)
  Graph_Networks/            Graph-network analysis scripts and literature
  legacy/                    Earlier stand-alone scripts, kept for reference


REFERENCES
================================================================================

Healy, D. and Rizzo, R.E. (2021). FracPaQ v2.8 — Fracture Pattern
  Quantification. User Guide and MATLAB toolbox.

Healy, D., Rizzo, R.E., Cornwell, D.G., Farrell, N.J.C., Watkins, H.,
  Timms, N.E., Gomez-Rivas, E. and Smith, M. (2017). FracPaQ: A MATLAB
  toolbox for the quantification of fracture patterns. Journal of Structural
  Geology, 95, 1-16.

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

Brown, S.R. and Bruhn, R.L. (1998). Fluid permeability of deformable
  fracture networks. Journal of Geophysical Research, 103(B2), 2489-2500.

Balberg, I., Anderson, C.H., Alexander, S. and Wagner, N. (1984). Excluded
  volume and its relation to the onset of percolation. Physical Review B,
  30(7), 3933-3943.

Morris, A., Ferrill, D.A. and Henderson, D.B. (1996). Slip-tendency analysis
  and fault reactivation. Geology, 24(3), 275-278.

Andresen, C.A., Hansen, A., Le Goc, R., Davy, P. and Hope, S.M. (2013).
  Topology of fracture networks. Frontiers in Physics, 1:7.

================================================================================
