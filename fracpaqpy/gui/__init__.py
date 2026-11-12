"""FracPaQPy graphical interface.

    python -m fracpaqpy.gui        python run_gui.py        fracpaqpy-gui

Starts the Qt (PySide6) window, qt_app.py, or the tkinter window, app.py, if
PySide6 is not installed (pip install -e ".[gui]" adds it).  controller.py
holds all the analysis calls and can be used with neither.
"""


def main(argv=None):
    """Start the Qt GUI, or the tkinter one if PySide6 is missing."""
    try:
        import PySide6  # noqa: F401
    except ImportError:
        print("PySide6 is not installed: starting the tkinter GUI instead "
              "(pip install PySide6 for the Qt one).")
        from .app import main as tk_main
        return tk_main()
    from .qt_app import main as qt_main
    return qt_main(argv)
