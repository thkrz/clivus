from shapely.geometry import box
from shapely.ops import unary_union


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _outline(s):
    polys = [L.polygon for L in s.layers.values() if not L.polygon.is_empty]
    return unary_union(polys)


def _bedrock(s, below):
    union = _outline(s)
    minx, miny, maxx, maxy = union.bounds
    bed = box(minx, miny - below, maxx, maxy)
    return bed.difference(union)
