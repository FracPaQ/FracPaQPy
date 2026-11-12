"""
Geometric computations for fracture segments and traces.

Angle convention: geological strike measured from Y-axis (North), range [0, 180).
Uses arctan2(dx, dy) — note dx/dy order, not the mathematical dy/dx.
"""

import numpy as np


def segment_angle(p1: np.ndarray, p2: np.ndarray) -> float:
    """Geological strike angle of the segment from p1 to p2.

    Preserved exactly from fracpaq.py getSegAngles().

    Parameters
    ----------
    p1, p2 : array-like, shape (2,)
        Endpoint coordinates [x, y].

    Returns
    -------
    float
        Strike angle in degrees, range [0, 180).
    """
    dx = p2[0] - p1[0]
    dy = p2[1] - p1[1]
    angle = np.arctan2(dx, dy) * 180.0 / np.pi  # dx/dy: geological convention
    if angle < 0:
        angle += 180.0
    if angle >= 179.5:  # 179.5 threshold from FracPaQ, not 180.0
        angle = 0.0
    return angle


def segment_length(p1: np.ndarray, p2: np.ndarray) -> float:
    """Euclidean distance between two points."""
    return float(np.linalg.norm(np.asarray(p2) - np.asarray(p1)))


def chord_length(nodes: np.ndarray) -> float:
    """Straight-line distance from first to last node of a trace.

    Parameters
    ----------
    nodes : array, shape (N, 2)
    """
    return segment_length(nodes[0], nodes[-1])


def polyline_length(nodes: np.ndarray) -> float:
    """Sum of segment lengths along a polyline trace.

    Parameters
    ----------
    nodes : array, shape (N, 2)
    """
    diffs = np.diff(nodes, axis=0)
    return float(np.sum(np.linalg.norm(diffs, axis=1)))


def segment_centroid(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
    """Midpoint of a segment."""
    return (np.asarray(p1) + np.asarray(p2)) / 2.0


def polyline_centroid(nodes: np.ndarray) -> np.ndarray:
    """Length-weighted centroid of a polyline trace.

    Each segment's midpoint is weighted by that segment's length.

    Parameters
    ----------
    nodes : array, shape (N, 2)

    Returns
    -------
    ndarray, shape (2,)
    """
    midpoints = (nodes[:-1] + nodes[1:]) / 2.0
    lengths = np.linalg.norm(np.diff(nodes, axis=0), axis=1)
    total = lengths.sum()
    if total == 0:
        return midpoints.mean(axis=0)
    return np.average(midpoints, axis=0, weights=lengths)


def circular_mean(angles: np.ndarray, weights: np.ndarray | None = None) -> float:
    """Circular mean for axial data in [0, 180).

    Uses the doubling method: double the angles, compute vector mean,
    halve the result. Formula matches MATLAB circStat.m.

    Parameters
    ----------
    angles : array of float
        Angles in degrees, [0, 180).
    weights : array of float, optional
        Weights (e.g. segment lengths). If None, uniform weights.

    Returns
    -------
    float
        Mean angle in degrees, [0, 180).
    """
    rad2 = np.deg2rad(2.0 * np.asarray(angles))
    if weights is not None:
        w = np.asarray(weights)
        V = np.sum(w * np.cos(rad2))
        W = np.sum(w * np.sin(rad2))
    else:
        V = np.sum(np.cos(rad2))
        W = np.sum(np.sin(rad2))
    mean = np.degrees(np.arctan2(W, V)) / 2.0
    if mean < 0:
        mean += 180.0
    return float(mean)


def circular_std(angles: np.ndarray) -> float:
    """Circular standard deviation for axial data in [0, 180).

    Matches MATLAB circStat.m formula.
    """
    n = len(angles)
    rad2 = np.deg2rad(2.0 * np.asarray(angles))
    V = np.sum(np.cos(rad2))
    W = np.sum(np.sin(rad2))
    R = np.sqrt(V**2 + W**2) / n
    return float(180.0 * np.sqrt(2.0 * (1.0 - R)) / np.pi)
