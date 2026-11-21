"""
Convert SVG fracture trace files to FracPaQ-format node text files.

Handles ``<path>``, ``<polyline>``, and ``<line>`` SVG elements.
Traces with different stroke colours are optionally written to separate
files and/or returned grouped by colour.

Adapted from the legacy ``convert_svg_to_txt.py`` script (David Healy).

Usage as CLI::

    python -m fracpaqpy.utils.convert_svg input.svg [-o output.txt]

Usage as library::

    from fracpaqpy.utils.convert_svg import convert_svg
    traces = convert_svg("input.svg")                # list of (N,2) arrays
    traces = convert_svg("input.svg", by_colour=True) # dict[colour] → list
"""

from __future__ import annotations

import argparse
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# SVG element parsers
# ---------------------------------------------------------------------------

def _extract_stroke_colour(elem: ET.Element) -> str:
    """Return the stroke colour of an SVG element, or '#000000' as default."""
    stroke = elem.get("stroke")
    if stroke:
        return stroke.strip().upper()

    style = elem.get("style")
    if style:
        m = re.search(r"stroke:\s*(#[0-9A-Fa-f]{6})", style)
        if m:
            return m.group(1).strip().upper()

    return "#000000"


def _parse_path(elem: ET.Element) -> list[float]:
    """Parse a ``<path>`` element's ``d`` attribute into flat [x1,y1,x2,y2,...] coords."""
    d = elem.get("d")
    if not d:
        return []

    d = d.replace(",", " ")
    tokens = re.findall(
        r"([MmLlHhVvZzCcSsQqTtAa])([^MmLlHhVvZzCcSsQqTtAa]*)", d
    )

    cur = [0.0, 0.0]
    points: list[list[float]] = []

    for cmd, param_str in tokens:
        params = [float(s) for s in re.findall(r"[-+]?[0-9]*\.?[0-9]+", param_str)]
        i = 0

        if cmd == "M":
            while i < len(params) - 1:
                cur = [params[i], params[i + 1]]
                points.append(cur[:])
                i += 2
        elif cmd == "m":
            while i < len(params) - 1:
                cur = [cur[0] + params[i], cur[1] + params[i + 1]]
                points.append(cur[:])
                i += 2
        elif cmd == "L":
            while i < len(params) - 1:
                cur = [params[i], params[i + 1]]
                points.append(cur[:])
                i += 2
        elif cmd == "l":
            while i < len(params) - 1:
                cur = [cur[0] + params[i], cur[1] + params[i + 1]]
                points.append(cur[:])
                i += 2
        elif cmd in ("H", "h"):
            while i < len(params):
                x = params[i] if cmd == "H" else cur[0] + params[i]
                cur = [x, cur[1]]
                points.append(cur[:])
                i += 1
        elif cmd in ("V", "v"):
            while i < len(params):
                y = params[i] if cmd == "V" else cur[1] + params[i]
                cur = [cur[0], y]
                points.append(cur[:])
                i += 1
        elif cmd in ("Z", "z"):
            pass

        # --- Cubic Bézier: C/c (6 params) and S/s (4 params) ---
        elif cmd == "C":
            while i < len(params) - 5:
                cur = [params[i + 4], params[i + 5]]
                points.append(cur[:])
                i += 6
        elif cmd == "c":
            while i < len(params) - 5:
                cur = [cur[0] + params[i + 4], cur[1] + params[i + 5]]
                points.append(cur[:])
                i += 6
        elif cmd == "S":
            while i < len(params) - 3:
                cur = [params[i + 2], params[i + 3]]
                points.append(cur[:])
                i += 4
        elif cmd == "s":
            while i < len(params) - 3:
                cur = [cur[0] + params[i + 2], cur[1] + params[i + 3]]
                points.append(cur[:])
                i += 4

        # --- Quadratic Bézier: Q/q (4 params) and T/t (2 params) ---
        elif cmd == "Q":
            while i < len(params) - 3:
                cur = [params[i + 2], params[i + 3]]
                points.append(cur[:])
                i += 4
        elif cmd == "q":
            while i < len(params) - 3:
                cur = [cur[0] + params[i + 2], cur[1] + params[i + 3]]
                points.append(cur[:])
                i += 4
        elif cmd == "T":
            while i < len(params) - 1:
                cur = [params[i], params[i + 1]]
                points.append(cur[:])
                i += 2
        elif cmd == "t":
            while i < len(params) - 1:
                cur = [cur[0] + params[i], cur[1] + params[i + 1]]
                points.append(cur[:])
                i += 2

        # --- Elliptical arc: A/a (7 params) ---
        elif cmd == "A":
            while i < len(params) - 6:
                cur = [params[i + 5], params[i + 6]]
                points.append(cur[:])
                i += 7
        elif cmd == "a":
            while i < len(params) - 6:
                cur = [cur[0] + params[i + 5], cur[1] + params[i + 6]]
                points.append(cur[:])
                i += 7

    coords: list[float] = []
    for pt in points:
        coords.extend(pt)
    return coords


def _parse_polyline(elem: ET.Element) -> list[float]:
    """Parse a ``<polyline>`` element into flat coords."""
    pts = elem.get("points")
    if not pts:
        return []
    return [float(s) for s in re.sub(r"[, ]+", " ", pts.strip()).split()]


def _parse_line(elem: ET.Element) -> list[float]:
    """Parse a ``<line>`` element into flat coords."""
    try:
        return [
            float(elem.get("x1", "0")),
            float(elem.get("y1", "0")),
            float(elem.get("x2", "0")),
            float(elem.get("y2", "0")),
        ]
    except (TypeError, ValueError):
        return []


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def _drop_repeated_points(arr: np.ndarray) -> np.ndarray:
    """Remove consecutive points that coincide (2026-11-21, Roberto).

    Drawing tools write repeated points (e.g. ``v 0 0``, or the same
    coordinate twice); each one gave a zero-length segment with strike 0
    (Altamura_final.svg: 59).  Points closer than 1e-9 of the coordinate
    magnitude to the previous kept point are dropped.
    """
    if len(arr) < 2:
        return arr
    tol = 1e-9 * max(float(np.max(np.abs(arr))), 1.0)
    keep = [0]
    for i in range(1, len(arr)):
        if np.max(np.abs(arr[i] - arr[keep[-1]])) > tol:
            keep.append(i)
    return arr[keep]


def convert_svg(
    svg_path: str | Path,
    by_colour: bool = False,
) -> list[np.ndarray] | dict[str, list[np.ndarray]]:
    """Read an SVG file and return extracted trace coordinates.

    Parameters
    ----------
    svg_path : str or Path
        Path to the SVG file.
    by_colour : bool
        If True, return a dict mapping stroke colour (e.g. ``'#FF0000'``)
        to a list of (N, 2) coordinate arrays.  If False (default),
        return a flat list of (N, 2) arrays ignoring colour.

    Returns
    -------
    list[np.ndarray] or dict[str, list[np.ndarray]]
    """
    tree = ET.parse(str(svg_path))
    root = tree.getroot()

    colour_map: dict[str, list[np.ndarray]] = {}

    parsers = {"path": _parse_path, "polyline": _parse_polyline, "line": _parse_line}

    for elem in root.iter():
        tag = re.sub(r"\{.*\}", "", elem.tag)
        if tag not in parsers:
            continue

        coords = parsers[tag](elem)
        if not coords or len(coords) < 4:
            continue

        arr = _drop_repeated_points(np.array(coords).reshape(-1, 2))
        if len(arr) < 2:
            continue                      # a single point is not a trace
        colour = _extract_stroke_colour(elem)
        colour_map.setdefault(colour, []).append(arr)

    if by_colour:
        return colour_map

    # Flatten all colours into a single list
    all_traces: list[np.ndarray] = []
    for traces in colour_map.values():
        all_traces.extend(traces)
    return all_traces


def write_node_file(
    traces: list[np.ndarray],
    output_path: str | Path,
) -> None:
    """Write traces as a FracPaQ-format tab-delimited node file.

    Parameters
    ----------
    traces : list of (N, 2) arrays
        Each array is one trace (sequence of x, y nodes).
    output_path : str or Path
    """
    with open(output_path, "w") as f:
        for arr in traces:
            for row in arr:
                f.write(f"{row[0]:12.8f}\t{row[1]:12.8f}\n")
            # Blank line separates traces (FracPaQ convention)
            f.write("\n")


def convert_svg_to_txt(
    svg_path: str | Path,
    output_path: str | Path | None = None,
    split_colours: bool = False,
) -> list[Path]:
    """Convert an SVG file to one or more FracPaQ node text files.

    Parameters
    ----------
    svg_path : str or Path
        Input SVG file.
    output_path : str or Path, optional
        Output file path.  Defaults to ``<input_stem>_converted.txt``.
    split_colours : bool
        If True, write a separate file per stroke colour plus a combined file.

    Returns
    -------
    list[Path]
        Paths of all files written.
    """
    svg_path = Path(svg_path)
    colour_map = convert_svg(svg_path, by_colour=True)

    if not colour_map:
        raise ValueError(f"No trace elements found in {svg_path}")

    written: list[Path] = []

    if not split_colours or len(colour_map) == 1:
        # Single output file
        if output_path is None:
            output_path = svg_path.with_name(f"{svg_path.stem}_converted.txt")
        output_path = Path(output_path)

        all_traces = [t for traces in colour_map.values() for t in traces]
        write_node_file(all_traces, output_path)
        written.append(output_path)
    else:
        # One file per colour + combined
        all_traces = []
        for colour, traces in colour_map.items():
            colour_str = re.sub(r"[^0-9A-Fa-f]", "", colour)
            out = svg_path.with_name(f"{svg_path.stem}_colour{colour_str}_converted.txt")
            write_node_file(traces, out)
            written.append(out)
            all_traces.extend(traces)

        combined = svg_path.with_name(f"{svg_path.stem}_colour000000_converted.txt")
        write_node_file(all_traces, combined)
        written.append(combined)

    return written


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Convert SVG fracture trace file to FracPaQ node text file."
    )
    parser.add_argument("svg_file", help="Path to the SVG file.")
    parser.add_argument("-o", "--output", default=None,
                        help="Output file path (default: <input>_converted.txt)")
    parser.add_argument("--split-colours", action="store_true",
                        help="Write separate files per stroke colour.")

    args = parser.parse_args()
    paths = convert_svg_to_txt(args.svg_file, args.output, args.split_colours)

    for p in paths:
        print(f"Written: {p}")


if __name__ == "__main__":
    main()
