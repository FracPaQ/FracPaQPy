"""
Tests for fracpaqpy.utils.convert_svg
"""

import numpy as np
import pytest
from pathlib import Path

from fracpaqpy.utils.convert_svg import (
    convert_svg,
    write_node_file,
    convert_svg_to_txt,
    _parse_path,
    _parse_polyline,
    _parse_line,
    _extract_stroke_colour,
)
import xml.etree.ElementTree as ET


# =========================================================================
# Tests: element parsers
# =========================================================================

class TestParsePath:

    def test_absolute_move_and_line(self):
        elem = ET.fromstring('<path d="M 10 20 L 30 40"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 20, 30, 40])

    def test_relative_move_and_line(self):
        elem = ET.fromstring('<path d="m 10 20 l 5 5"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 20, 15, 25])

    def test_horizontal_vertical(self):
        elem = ET.fromstring('<path d="M 0 0 H 10 V 20"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 10, 0, 10, 20])

    def test_empty_d(self):
        elem = ET.fromstring('<path/>')
        assert _parse_path(elem) == []

    def test_comma_separated(self):
        elem = ET.fromstring('<path d="M10,20 L30,40"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 20, 30, 40])

    # --- Bézier curve commands ---

    def test_absolute_cubic_bezier(self):
        """C command: 6 params (x1,y1,x2,y2,x,y), only endpoint kept."""
        elem = ET.fromstring('<path d="M 10 20 C 15 25 25 35 30 40"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 20, 30, 40])

    def test_relative_cubic_bezier(self):
        """c command: 6 relative params, endpoint = cur + (dx, dy)."""
        elem = ET.fromstring('<path d="M 10 20 c 5 5 15 15 20 20"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 20, 30, 40])

    def test_multiple_cubic_segments(self):
        """C with repeated param groups = multiple curve segments."""
        elem = ET.fromstring(
            '<path d="M 0 0 C 1 1 2 2 10 10 11 11 12 12 20 20"/>'
        )
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 10, 10, 20, 20])

    def test_mixed_move_cubic_line(self):
        """Mixed m...c...C...l path (the real-world pattern from Altamura SVG)."""
        elem = ET.fromstring(
            '<path d="m 100,200 c 0,0 29,66 29,83'
            ' C 129,300 165,400 165,400'
            ' l 68,139"/>'
        )
        coords = _parse_path(elem)
        # m 100,200 → (100, 200)
        # c 0,0 29,66 29,83 → (100+29, 200+83) = (129, 283)
        # C 129,300 165,400 165,400 → (165, 400)
        # l 68,139 → (165+68, 400+139) = (233, 539)
        assert coords == pytest.approx([100, 200, 129, 283, 165, 400, 233, 539])

    def test_smooth_cubic_S(self):
        """S command: 4 params (x2,y2,x,y), only endpoint kept."""
        elem = ET.fromstring('<path d="M 0 0 S 50 50 100 100"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 100, 100])

    def test_smooth_cubic_s_relative(self):
        """s command: 4 relative params."""
        elem = ET.fromstring('<path d="M 10 10 s 5 5 20 20"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 10, 30, 30])

    def test_quadratic_Q(self):
        """Q command: 4 params (x1,y1,x,y)."""
        elem = ET.fromstring('<path d="M 0 0 Q 50 50 100 0"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 100, 0])

    def test_quadratic_q_relative(self):
        """q command: 4 relative params."""
        elem = ET.fromstring('<path d="M 10 10 q 40 40 90 -10"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 10, 100, 0])

    def test_smooth_quadratic_T(self):
        """T command: 2 params (x,y)."""
        elem = ET.fromstring('<path d="M 0 0 Q 50 50 100 0 T 200 0"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 100, 0, 200, 0])

    def test_smooth_quadratic_t_relative(self):
        """t command: 2 relative params."""
        elem = ET.fromstring('<path d="M 0 0 Q 50 50 100 0 t 100 0"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 100, 0, 200, 0])

    def test_arc_A(self):
        """A command: 7 params (rx,ry,rot,large,sweep,x,y)."""
        elem = ET.fromstring('<path d="M 0 0 A 25 25 0 0 1 50 50"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([0, 0, 50, 50])

    def test_arc_a_relative(self):
        """a command: 7 relative params."""
        elem = ET.fromstring('<path d="M 10 10 a 25 25 0 0 1 40 40"/>')
        coords = _parse_path(elem)
        assert coords == pytest.approx([10, 10, 50, 50])


class TestParsePolyline:

    def test_basic(self):
        elem = ET.fromstring('<polyline points="10,20 30,40 50,60"/>')
        coords = _parse_polyline(elem)
        assert coords == pytest.approx([10, 20, 30, 40, 50, 60])

    def test_space_separated(self):
        elem = ET.fromstring('<polyline points="10 20 30 40"/>')
        coords = _parse_polyline(elem)
        assert coords == pytest.approx([10, 20, 30, 40])

    def test_empty(self):
        elem = ET.fromstring('<polyline/>')
        assert _parse_polyline(elem) == []


class TestParseLine:

    def test_basic(self):
        elem = ET.fromstring('<line x1="10" y1="20" x2="30" y2="40"/>')
        coords = _parse_line(elem)
        assert coords == pytest.approx([10, 20, 30, 40])

    def test_defaults_to_zero(self):
        elem = ET.fromstring('<line x1="5" y2="10"/>')
        coords = _parse_line(elem)
        assert coords == pytest.approx([5, 0, 0, 10])


class TestExtractStrokeColour:

    def test_direct_attribute(self):
        elem = ET.fromstring('<line stroke="#FF0000"/>')
        assert _extract_stroke_colour(elem) == "#FF0000"

    def test_style_attribute(self):
        elem = ET.fromstring('<line style="stroke:#00ff00; fill:none"/>')
        assert _extract_stroke_colour(elem) == "#00FF00"

    def test_default(self):
        elem = ET.fromstring('<line/>')
        assert _extract_stroke_colour(elem) == "#000000"


# =========================================================================
# Tests: convert_svg (integration with SVG files)
# =========================================================================

@pytest.fixture
def simple_svg(tmp_path):
    """Create a minimal SVG with two traces."""
    svg_content = """\
<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100">
  <line x1="10" y1="20" x2="30" y2="40" stroke="#FF0000"/>
  <polyline points="50,60 70,80 90,10" stroke="#0000FF"/>
  <path d="M 0 0 L 50 50 L 100 0" stroke="#FF0000"/>
</svg>
"""
    p = tmp_path / "test.svg"
    p.write_text(svg_content)
    return p


class TestConvertSvg:

    def test_returns_list(self, simple_svg):
        traces = convert_svg(simple_svg)
        assert isinstance(traces, list)
        assert len(traces) == 3

    def test_traces_are_arrays(self, simple_svg):
        traces = convert_svg(simple_svg)
        for t in traces:
            assert isinstance(t, np.ndarray)
            assert t.ndim == 2
            assert t.shape[1] == 2

    def test_by_colour(self, simple_svg):
        result = convert_svg(simple_svg, by_colour=True)
        assert isinstance(result, dict)
        assert "#FF0000" in result
        assert "#0000FF" in result
        assert len(result["#FF0000"]) == 2  # line + path
        assert len(result["#0000FF"]) == 1  # polyline

    def test_line_coords(self, simple_svg):
        result = convert_svg(simple_svg, by_colour=True)
        line_trace = result["#FF0000"][0]  # first red element = line
        np.testing.assert_allclose(line_trace, [[10, 20], [30, 40]])

    def test_polyline_coords(self, simple_svg):
        result = convert_svg(simple_svg, by_colour=True)
        poly = result["#0000FF"][0]
        np.testing.assert_allclose(poly, [[50, 60], [70, 80], [90, 10]])


# =========================================================================
# Tests: write_node_file
# =========================================================================

class TestWriteNodeFile:

    def test_roundtrip(self, tmp_path):
        traces = [
            np.array([[1.0, 2.0], [3.0, 4.0]]),
            np.array([[5.0, 6.0], [7.0, 8.0], [9.0, 10.0]]),
        ]
        out = tmp_path / "out.txt"
        write_node_file(traces, out)

        text = out.read_text()
        lines = text.strip().split("\n")
        # 2 nodes + blank + 3 nodes = 5 non-empty + 2 blanks (one trailing stripped)
        non_empty = [l for l in lines if l.strip()]
        assert len(non_empty) == 5


# =========================================================================
# Tests: convert_svg_to_txt
# =========================================================================

class TestConvertSvgToTxt:

    def test_creates_file(self, simple_svg):
        paths = convert_svg_to_txt(simple_svg)
        assert len(paths) == 1
        assert paths[0].exists()
        assert paths[0].name == "test_converted.txt"

    def test_split_colours(self, simple_svg):
        paths = convert_svg_to_txt(simple_svg, split_colours=True)
        # 2 colours + 1 combined = 3 files
        assert len(paths) == 3
        names = {p.name for p in paths}
        assert "test_colourFF0000_converted.txt" in names
        assert "test_colour0000FF_converted.txt" in names
        assert "test_colour000000_converted.txt" in names

    def test_custom_output(self, simple_svg, tmp_path):
        out = tmp_path / "custom.txt"
        paths = convert_svg_to_txt(simple_svg, output_path=out)
        assert paths[0] == out
        assert out.exists()

    def test_empty_svg_raises(self, tmp_path):
        svg = tmp_path / "empty.svg"
        svg.write_text('<svg xmlns="http://www.w3.org/2000/svg"></svg>')
        with pytest.raises(ValueError, match="No trace elements"):
            convert_svg_to_txt(svg)


class TestRepeatedPoints:
    """Repeated consecutive points are dropped (2026-11-21): they gave
    zero-length segments with strike 0 (Altamura_final.svg: 59)."""

    def _svg(self, tmp_path, d):
        p = tmp_path / "rep.svg"
        p.write_text('<svg xmlns="http://www.w3.org/2000/svg">'
                     f'<path d="{d}" stroke="#000000"/></svg>')
        return p

    def test_v_zero_dropped(self, tmp_path):
        traces = convert_svg(self._svg(tmp_path, "M 0,0 10,20 v 0 0"))
        assert len(traces) == 1
        np.testing.assert_allclose(traces[0], [[0, 0], [10, 20]])

    def test_repeated_absolute_point_dropped(self, tmp_path):
        traces = convert_svg(self._svg(tmp_path, "M 0,0 L 5,5 5,5 10,0"))
        np.testing.assert_allclose(traces[0], [[0, 0], [5, 5], [10, 0]])

    def test_return_to_earlier_point_kept(self, tmp_path):
        # only consecutive repeats go; a trace may come back to a point
        traces = convert_svg(self._svg(tmp_path, "M 0,0 L 5,5 0,0"))
        assert len(traces[0]) == 3

    def test_path_of_one_repeated_point_dropped(self, tmp_path):
        assert convert_svg(self._svg(tmp_path, "M 3,4 l 0,0 0,0")) == []

    def test_no_zero_length_segments_in_loaded_network(self, tmp_path):
        from fracpaqpy.core.io import load_svg_file
        net = load_svg_file(self._svg(tmp_path, "m 1275,493.75 v 100 0 6.25"))
        assert net.n_traces == 1
        assert all(s.length > 0 for t in net.traces for s in t.segments)
        assert len(net.traces[0].segments) == 2
