import numpy as np

from shapely.geometry import LineString, Point
from shapely.ops import substring

from . import bezier
from .model import Surface


def arc(
    surface: Surface,
    n: int,
    c: tuple[float, float],
    r: float | None = None,
    num: int = 100,
) -> np.ndarray:
    """Fit a Bézier curve to a circular arc slip surface.

    Intersects a circle centred at (cx, cy) with radius r with the slope
    surface to find the entry and exit points, then fits n Bézier control
    points to the sampled arc.

    Args:
        surface: Surface instance (the slope ground line).
        n:       number of Bézier control points.
        c:       (cx, cy) circle centre coordinates.
        r:       radius [m]; defaults to cy if omitted.
        num:     number of sample points along the arc (default 100).

    Returns:
        (n, 2) array of Bézier control points.
    """
    cx, cy = c
    if r is None:
        r = cy
    line = LineString(zip(surface.x, surface.z))
    circ = Point(cx, cy).buffer(r).boundary
    pts = sorted(getattr(line.intersection(circ), "geoms", []), key=lambda p: p.x)[:2]
    if len(pts) != 2:
        raise ValueError("circle does not cut the surface twice")
    x0, z0 = pts[0].x, pts[0].y
    x1, z1 = pts[1].x, pts[1].y
    a0 = np.arctan2(z0 - cy, x0 - cx)
    a1 = np.arctan2(z1 - cy, x1 - cx)
    ang = np.linspace(a0, a1, num)
    samples = np.column_stack((cx + r * np.cos(ang), cy + r * np.sin(ang)))
    return bezier.fit(samples, samples[0], samples[-1], n)


def pwl(
    surface: Surface,
    n: int,
    points: np.ndarray,
    num: int = 100,
) -> np.ndarray:
    """Fit a Bézier curve to a piecewise-linear slip surface.

    Clips the polyline to the segment between its two intersections with
    the slope surface.

    Args:
        surface: Surface instance (the slope ground line).
        n:       number of Bézier control points.
        points:  (m, 2) array defining the polyline.
        num:     number of sample points along the clipped line (default 100).

    Returns:
        (n, 2) array of Bézier control points.
    """
    surf = LineString(zip(surface.x, surface.z))
    sline = LineString(np.asarray(points, float))
    inter = sline.intersection(surf)
    pts = sorted(getattr(inter, "geoms", [inter]), key=lambda p: p.x)[:2]
    if len(pts) != 2:
        raise ValueError("pwl does not cut the surface twice")
    d0 = sline.project(pts[0])
    d1 = sline.project(pts[1])
    sub = substring(sline, min(d0, d1), max(d0, d1))
    ds = np.linspace(0, sub.length, num)
    samples = np.array([sub.interpolate(d).coords[0] for d in ds])
    return bezier.fit(samples, samples[0], samples[-1], n)


def surface(t: np.ndarray, pts: np.ndarray, crack_x: float | None) -> np.ndarray:
    xy = bezier.curve(t, pts)
    if crack_x is None:
        return xy
    idx = np.argmax(xy[:, 0] >= crack_x)
    top = np.array([[crack_x, float(np.interp(crack_x, xy[:, 0], xy[:, 1]))]])
    return np.vstack([top, xy[idx:]])
