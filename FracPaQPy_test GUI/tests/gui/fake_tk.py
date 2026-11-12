"""
fake_tk.py -- a strict stand-in for tkinter, for testing the GUI wiring where no
Tk is available (headless CI, or Python built without tkinter).

It checks what most often breaks a tkinter GUI at run time:
  * widget options that the widget type does not accept (real Tk: TclError);
  * pack/grid options that do not exist;
  * pack and grid mixed among the children of one container (real Tk hangs or
    raises);
  * pack(before=...) pointing at a widget that is not packed in the same container.
It does not draw anything, so layout and appearance are not tested.

install() puts fake tkinter, tkinter.ttk/filedialog/messagebox and
matplotlib.backends.backend_tkagg modules into sys.modules.
"""
import sys
import types

from matplotlib.backends.backend_agg import FigureCanvasAgg


class TclError(Exception):
    pass


_COMMON = {"class_", "cursor", "style", "takefocus", "name"}
VALID = {
    "Tk": set(),
    "Frame": _COMMON | {"borderwidth", "relief", "padding", "width", "height"},
    "LabelFrame": _COMMON | {"borderwidth", "relief", "padding", "width", "height", "text",
                             "labelanchor", "labelwidget", "underline"},
    "Label": _COMMON | {"anchor", "background", "font", "foreground", "justify", "padding",
                        "relief", "text", "textvariable", "wraplength", "image", "compound",
                        "width", "underline", "state", "borderwidth"},
    "Button": _COMMON | {"command", "default", "width", "text", "textvariable", "image",
                         "compound", "padding", "underline", "state"},
    "Checkbutton": _COMMON | {"command", "offvalue", "onvalue", "variable", "text",
                              "textvariable", "width", "state", "padding", "underline",
                              "image", "compound"},
    "Radiobutton": _COMMON | {"command", "value", "variable", "text", "textvariable", "width",
                              "state", "padding", "underline", "image", "compound"},
    "Entry": _COMMON | {"exportselection", "invalidcommand", "justify", "show", "state",
                        "textvariable", "validate", "validatecommand", "width", "font",
                        "foreground", "background", "xscrollcommand"},
    "Notebook": _COMMON | {"height", "padding", "width"},
    "PanedWindow": _COMMON | {"orient", "width", "height"},
    "Progressbar": _COMMON | {"orient", "length", "mode", "maximum", "value", "variable", "phase"},
    "Scrollbar": _COMMON | {"command", "orient"},
    "Separator": _COMMON | {"orient"},
    "Text": {"height", "width", "wrap", "font", "state", "yscrollcommand", "xscrollcommand",
             "padx", "pady", "bg", "fg", "background", "foreground", "relief", "borderwidth",
             "undo", "cursor", "takefocus", "highlightthickness", "insertbackground",
             "selectbackground", "spacing1", "spacing2", "spacing3", "tabs"},
    "Canvas": None,      # matplotlib's own widget: accept anything
}
PACK_OPTS = {"side", "fill", "expand", "padx", "pady", "ipadx", "ipady", "anchor", "before",
             "after", "in_"}
GRID_OPTS = {"row", "column", "rowspan", "columnspan", "sticky", "padx", "pady", "ipadx",
             "ipady", "in_"}
NB_ADD = {"text", "padding", "sticky", "state", "image", "compound", "underline"}
PW_ADD = {"weight"}

ALL_WIDGETS = []


class Widget:
    kind = "Frame"

    def __init__(self, master=None, **kw):
        self._check(kw)
        self.master = master
        self.kw = dict(kw)
        self.children = []
        self.manager = None          # 'pack' / 'grid' / 'add'
        self.destroyed = False
        if master is not None:
            master.children.append(self)
        ALL_WIDGETS.append(self)

    def _check(self, kw):
        kw = {k: v for k, v in kw.items() if not k.startswith("_")}
        valid = VALID[self.kind]
        if valid is None:
            return
        bad = set(kw) - valid
        if bad:
            raise TclError(f'unknown option(s) {sorted(bad)} for {self.kind}')

    # geometry ---------------------------------------------------------------
    def _manage(self, kind, opts, valid):
        bad = set(opts) - valid
        if bad:
            raise TclError(f'bad {kind} option(s) {sorted(bad)} on {self.kind}')
        if self.master is None:
            raise TclError(f'{kind} on a toplevel')
        others = {c.manager for c in self.master.children
                  if c is not self and not c.destroyed and c.manager in ("pack", "grid")}
        if others and kind not in others:
            raise TclError(f'cannot use {kind} inside {self.master.kind} '
                           f'which already has slaves managed by {others}')
        self.manager = kind

    def pack(self, **kw):
        before = kw.get("before")
        if before is not None and (before.master is not self.master or before.manager != "pack"):
            raise TclError("pack before= must name a packed sibling")
        self._manage("pack", kw, PACK_OPTS)

    def grid(self, **kw):
        self._manage("grid", kw, GRID_OPTS)

    def configure(self, **kw):
        self._check(kw)
        self.kw.update(kw)

    config = configure

    def cget(self, key):
        return self.kw.get(key)

    def columnconfigure(self, *a, **k):
        pass

    def bind(self, event, func):
        self.kw.setdefault("_bindings", {})[event] = func

    def tkraise(self, above=None):
        if self.master is not None:
            self.master.children.remove(self)
            self.master.children.append(self)      # last = on top

    rowconfigure = columnconfigure

    def destroy(self):
        self.destroyed = True
        self.manager = None
        for c in list(self.children):
            c.destroy()

    def winfo_exists(self):
        return not self.destroyed


class Tk(Widget):
    kind = "Tk"

    def __init__(self):
        super().__init__(None)
        self._after = []

    def title(self, t=None):
        self.kw["title"] = t

    def geometry(self, g=None):
        pass

    def minsize(self, *a):
        pass

    def protocol(self, name, func):
        self.kw[name] = func

    def after(self, ms, func):
        self._after.append(func)

    def mainloop(self):
        pass

    def quit(self):
        pass


class Text(Widget):
    kind = "Text"

    def __init__(self, master=None, **kw):
        super().__init__(master, **kw)
        self.content = ""

    def insert(self, index, text):
        if self.kw.get("state") == "disabled":
            raise AssertionError("insert into a disabled Text does nothing in real Tk")
        self.content += text

    def delete(self, a, b=None):
        if self.kw.get("state") == "disabled":
            raise AssertionError("delete in a disabled Text does nothing in real Tk")
        self.content = ""

    def get(self, a, b=None):
        return self.content

    def see(self, index):
        pass

    def yview(self, *a):
        pass


class _Var:
    def __init__(self, master=None, value=None):
        self._v = value

    def get(self):
        return self._v

    def set(self, v):
        self._v = v


class StringVar(_Var):
    def __init__(self, master=None, value=""):
        super().__init__(master, value)


class BooleanVar(_Var):
    def __init__(self, master=None, value=False):
        super().__init__(master, value)

    def get(self):
        return bool(self._v)


def _ttk_class(kind):
    class W(Widget):
        pass
    W.kind = kind
    W.__name__ = kind
    return W


class Notebook(Widget):
    kind = "Notebook"

    def add(self, child, **kw):
        bad = set(kw) - NB_ADD
        if bad:
            raise TclError(f"bad Notebook.add option(s) {sorted(bad)}")
        child.manager = "add"


class PanedWindow(Widget):
    kind = "PanedWindow"

    def add(self, child, **kw):
        bad = set(kw) - PW_ADD
        if bad:
            raise TclError(f"bad PanedWindow.add option(s) {sorted(bad)}")
        child.manager = "add"


class Scrollbar(Widget):
    kind = "Scrollbar"

    def set(self, *a):
        pass


class Progressbar(Widget):
    kind = "Progressbar"

    def start(self, interval=None):
        self.running = True

    def stop(self):
        self.running = False


STYLE_OPTS = {"TNotebook": {"tabposition", "tabmargins", "padding", "background"},
              "TNotebook.Tab": {"padding", "font", "anchor", "expand", "background",
                                "foreground", "width"}}


class Style:
    def __init__(self, master=None):
        pass

    def theme_use(self, name=None):
        return "default"

    def configure(self, style, **kw):
        base = style.split(".", 1)[1] if style.count(".") >= 1 and not style.startswith("T") \
            else style
        allowed = STYLE_OPTS.get(base)
        if allowed is not None and set(kw) - allowed:
            raise TclError(f"style {style}: unexpected option(s) {sorted(set(kw) - allowed)}")
        if base == "TNotebook" and "tabposition" in kw and kw["tabposition"] not in (
                "n", "s", "e", "w", "nw", "ne", "sw", "se", "wn", "ws", "en", "es"):
            raise TclError(f"bad tabposition {kw['tabposition']}")


class Font:
    def __init__(self, name="TkDefaultFont", size=10, weight="normal"):
        self.opts = {"size": size, "weight": weight, "family": "Helvetica"}

    def cget(self, k):
        return self.opts[k]

    def configure(self, **kw):
        bad = set(kw) - {"size", "weight", "family", "slant", "underline", "overstrike"}
        if bad:
            raise TclError(f"bad font option(s) {sorted(bad)}")
        self.opts.update(kw)

    def copy(self):
        f = Font()
        f.opts = dict(self.opts)
        return f


NAMED_FONTS = {}


def nametofont(name):
    if name not in ("TkDefaultFont", "TkTextFont", "TkMenuFont", "TkHeadingFont",
                    "TkCaptionFont", "TkTooltipFont", "TkFixedFont", "TkSmallCaptionFont",
                    "TkIconFont"):
        raise TclError(f'named font "{name}" does not exist')
    return NAMED_FONTS.setdefault(name, Font(name, -12 if name == "TkFixedFont" else 9))


# filedialog / messagebox answers, set by the tests ---------------------------------
ANSWERS = {"askopenfilename": "", "asksaveasfilename": "", "askdirectory": ""}
MESSAGES = []


def install():
    tk = types.ModuleType("tkinter")
    tk.TclError = TclError
    tk.Tk = Tk
    tk.Text = Text
    tk.StringVar = StringVar
    tk.BooleanVar = BooleanVar
    for name in ("HORIZONTAL", "VERTICAL", "BOTH", "X", "Y", "LEFT", "RIGHT", "TOP", "BOTTOM"):
        setattr(tk, name, name.lower())

    ttk = types.ModuleType("tkinter.ttk")
    for kind in ("Frame", "LabelFrame", "Label", "Button", "Checkbutton", "Radiobutton",
                 "Entry", "Separator"):
        setattr(ttk, kind, _ttk_class(kind))
    ttk.Notebook = Notebook
    ttk.PanedWindow = PanedWindow
    ttk.Progressbar = Progressbar
    ttk.Scrollbar = Scrollbar
    ttk.Style = Style

    fd = types.ModuleType("tkinter.filedialog")
    for name in ANSWERS:
        setattr(fd, name, (lambda n: (lambda **kw: ANSWERS[n]))(name))
    mb = types.ModuleType("tkinter.messagebox")
    mb.showerror = lambda title, msg: MESSAGES.append(("error", msg))
    mb.showinfo = lambda title, msg: MESSAGES.append(("info", msg))

    fontmod = types.ModuleType("tkinter.font")
    fontmod.nametofont = nametofont
    fontmod.Font = Font
    tk.ttk, tk.filedialog, tk.messagebox, tk.font = ttk, fd, mb, fontmod

    backend = types.ModuleType("matplotlib.backends.backend_tkagg")

    class FigureCanvasTkAgg:
        def __init__(self, figure, master=None):
            self.figure = figure
            self.agg = FigureCanvasAgg(figure)
            self.widget = _ttk_class("Canvas")(master)

        def draw(self):
            self.agg.draw()          # really renders the figure

        def get_tk_widget(self):
            return self.widget

    class NavigationToolbar2Tk(Widget):
        kind = "Frame"

        def __init__(self, canvas, window, pack_toolbar=True):
            super().__init__(window)
            if pack_toolbar:
                self.pack(side="bottom", fill="x")

        def update(self):
            pass

    backend.FigureCanvasTkAgg = FigureCanvasTkAgg
    backend.NavigationToolbar2Tk = NavigationToolbar2Tk

    sys.modules.update({"tkinter": tk, "tkinter.ttk": ttk, "tkinter.filedialog": fd,
                        "tkinter.font": fontmod,
                        "tkinter.messagebox": mb,
                        "matplotlib.backends.backend_tkagg": backend})
