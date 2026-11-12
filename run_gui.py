#!/usr/bin/env python3
"""Start the FracPaQPy GUI:  python run_gui.py [node_or_svg_file]

Opens the Qt window (PySide6), or the tkinter one if PySide6 is not installed.
"""
import sys

from fracpaqpy.gui import main

if __name__ == "__main__":
    sys.exit(main())
