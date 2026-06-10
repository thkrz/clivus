import numpy as np

from shapely.geometry import LineString, Point
from shapely.ops import substring

from . import bezier


def arc(surface, n, c, r=None, num=100):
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


def pwl(surface, n, points, num=100):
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
