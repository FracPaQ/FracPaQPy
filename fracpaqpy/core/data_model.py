"""
Core data model: FractureSegment, FractureTrace, FractureNetwork.
"""

from dataclasses import dataclass, field
import numpy as np
import networkx as nx

from .geometry import (
    segment_angle,
    segment_length,
    segment_centroid,
    chord_length as _chord_length,
    polyline_length as _polyline_length,
    polyline_centroid,
    circular_mean,
)


@dataclass
class FractureSegment:
    """A single straight-line segment between two consecutive trace nodes."""

    nodes: np.ndarray          # shape (2, 2): [[x1,y1],[x2,y2]]
    trace_id: int
    segment_id: int
    length: float              # Euclidean segment length
    angle: float               # geological strike [0, 180)
    centroid: np.ndarray       # shape (2,): midpoint
    node_types: tuple = ('I', 'I')  # updated during network analysis

    def __repr__(self) -> str:
        return (
            f"FractureSegment(trace={self.trace_id}, seg={self.segment_id}, "
            f"length={self.length:.3f}, angle={self.angle:.1f}°)"
        )


@dataclass
class FractureTrace:
    """A polyline trace composed of one or more segments."""

    nodes: np.ndarray                # shape (N, 2), N >= 2
    trace_id: int
    segments: list[FractureSegment] = field(default_factory=list)
    chord_length: float = 0.0       # straight-line end-to-end
    polyline_length: float = 0.0    # sum of segment lengths
    mean_angle: float = 0.0         # length-weighted circular mean
    centroid: np.ndarray = field(default_factory=lambda: np.zeros(2))

    def __repr__(self) -> str:
        return (
            f"FractureTrace(id={self.trace_id}, n_segments={len(self.segments)}, "
            f"chord={self.chord_length:.3f}, polyline={self.polyline_length:.3f}, "
            f"angle={self.mean_angle:.1f}°)"
        )


def _correct_angle_for_y_down(angle: float) -> float:
    """Convert an angle computed with Y-down (screen) coords to true geographic strike.

    When input data uses screen/image coordinates (Y increases downward),
    ``atan2(dx, dy)`` measures the angle from the +Y direction which is
    South, not North.  The correction is ``180 - angle``, keeping the
    result in [0, 180) with the same 179.5 threshold.
    """
    corrected = 180.0 - angle
    if corrected >= 179.5:
        corrected = 0.0
    if corrected < 0:
        corrected += 180.0
    return corrected


def build_trace(nodes: np.ndarray, trace_id: int,
                y_is_north: bool = True) -> FractureTrace:
    """Construct a FractureTrace from an (N, 2) array of node coordinates.

    Computes all segments, lengths, angles, and centroid.

    Parameters
    ----------
    nodes : ndarray, shape (N, 2)
    trace_id : int
    y_is_north : bool
        If True, the Y-axis points North (geographic / projected coords).
        If False, Y increases downward (screen / image coords, e.g. MATLAB
        ``axis ij``), and segment angles are corrected to true geographic
        strike via ``180 - angle``.
    """
    nodes = np.asarray(nodes, dtype=float)
    if nodes.ndim != 2 or nodes.shape[1] != 2 or nodes.shape[0] < 2:
        raise ValueError(f"nodes must be shape (N>=2, 2), got {nodes.shape}")

    segments = []
    for i in range(len(nodes) - 1):
        p1, p2 = nodes[i], nodes[i + 1]
        angle = segment_angle(p1, p2)
        if not y_is_north:
            angle = _correct_angle_for_y_down(angle)
        seg = FractureSegment(
            nodes=np.array([p1, p2]),
            trace_id=trace_id,
            segment_id=i,
            length=segment_length(p1, p2),
            angle=angle,
            centroid=segment_centroid(p1, p2),
        )
        segments.append(seg)

    seg_lengths = np.array([s.length for s in segments])
    seg_angles = np.array([s.angle for s in segments])

    trace = FractureTrace(
        nodes=nodes,
        trace_id=trace_id,
        segments=segments,
        chord_length=_chord_length(nodes),
        polyline_length=_polyline_length(nodes),
        mean_angle=circular_mean(seg_angles, weights=seg_lengths),
        centroid=polyline_centroid(nodes),
    )
    return trace


@dataclass
class FractureNetwork:
    """Collection of fracture traces with optional network topology."""

    traces: list[FractureTrace] = field(default_factory=list)
    domain_area: float | None = None
    domain_bounds: tuple | None = None  # (xmin, xmax, ymin, ymax)
    nodes_I: list = field(default_factory=list)
    nodes_Y: list = field(default_factory=list)
    nodes_X: list = field(default_factory=list)
    # I-nodes removed by boundary censoring (classify_nodes(censored=True)):
    # not counted, but still trace ends (drawn on the node map, kept in the
    # primal graph with censored=True).
    nodes_censored: list = field(default_factory=list)
    graph: nx.Graph | None = None
    # Coordinate convention of the source data.  False (default) = screen/image
    # coordinates (Y increases downward, as in MATLAB FracPaQ); plots then
    # invert the Y axis.  True = geographic coordinates (Y = North); plots keep
    # the Y axis upright.
    y_is_north: bool = False

    @property
    def n_traces(self) -> int:
        return len(self.traces)

    @property
    def n_segments(self) -> int:
        return sum(len(t.segments) for t in self.traces)

    def __repr__(self) -> str:
        return (
            f"FractureNetwork(traces={self.n_traces}, segments={self.n_segments})"
        )
