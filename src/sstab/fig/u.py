def _polys(geom):
    return geom.geoms if hasattr(geom, "geoms") else [geom]
