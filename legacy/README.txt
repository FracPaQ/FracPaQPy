Older stand-alone scripts kept for reference. They were in tests/ but are not
part of the test suite and are not used by the fracpaqpy package:

  fpq*.py                      early one-plot-per-script ports of MATLAB FracPaQ
  fracpaq.py                   early single-file version
  Fracture_Network_Analysis.py early network/graph analysis script
  convert_svg_*.py             early SVG converters (now fracpaqpy/utils/convert_svg.py)
  fracture_network_debug.gexf  graph exported for debugging (21 MB)
  Oda2d/                       Brown & Bruhn (1998) Oda 2-D permeability code:
                               the fixed Python port and the MATLAB originals.
                               Now integrated into
                               fracpaqpy/analysis/permeability.py; see
                               docs/oda2d_comparison.md. The port is still run
                               by tools/oda2d_compare.py.
