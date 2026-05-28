from shapely.geometry import box, Polygon
from shapely.ops import unary_union


def _bedrock(slope, below):
    union = _outline(slope)
    minx, miny, maxx, maxy = union.bounds
    bed = box(minx, miny - below, maxx, maxy)
    return bed.intersection(_under_surface(slope, miny - below)).difference(union)


def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]


def _outline(slope):
    polys = [L.polygon for L in slope.layers.values() if not L.polygon.is_empty]
    return unary_union(polys)


def _under_surface(slope, ymin):
    xs, zs = slope.surface.x, slope.surface.z
    coords = list(zip(xs, zs)) + [(xs[-1], ymin), (xs[0], ymin)]
    return Polygon(coords)
