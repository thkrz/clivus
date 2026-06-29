import glfw
import OpenGL.GL as gl
import yaml
from slimgui import imgui
from slimgui.imgui import (
    WindowFlags,
    ChildFlags,
    TableFlags,
    TableColumnFlags,
    InputTextFlags,
    TreeNodeFlags,
)
from slimgui.integrations.glfw import GlfwRenderer

from .data import SLOPE_YAML

APP_TITLE = "Slope YAML Editor"
WINDOW_W = 1440
WINDOW_H = 920

_PP_TYPES = ["water_table_scalar", "water_table_polyline", "raster"]
_PP_LABELS = ["Water table (flat)", "Water table (polyline)", "Raster (AAIGrid)"]


class App:
    def __init__(self):
        self.load(SLOPE_YAML)
        self.path = "slope.yaml"

    def dump_yaml(self):
        return yaml.dump(self.doc, sort_keys=False, allow_unicode=True)

    def new(self):
        self.load(SLOPE_YAML)
        self.path = "slope.yaml"

    def load(self, path):
        with open(path, "r", encoding="utf-8") as f:
            self.doc = yaml.safe_load(f) or {}
        self.path = path

    def save(self, path):
        with open(path, "w", encoding="utf-8") as f:
            f.write(self.dump_yaml())
        self.path = path

    def mirror_surface(self):
        pts = self.doc.get("surface", [])
        if not pts:
            return
        xs = [p[0] for p in pts]
        x_min, x_max = min(xs), max(xs)
        mirrored = [[x_min + x_max - p[0], p[1]] for p in reversed(pts)]
        self.doc["surface"] = mirrored

    def _layer_above(self, index):
        """Compute the 'above' value for layer at index from stacking order."""
        layers = self.doc.get("layers", [])
        if index == 0:
            return "surface"
        return layers[index - 1].get("id", f"layer_{index}")

    def rebuild_above(self):
        """Rewrite all 'above' fields to match current list order."""
        layers = self.doc.get("layers", [])
        for i, layer in enumerate(layers):
            layer["above"] = self._layer_above(i)

    def move_layer(self, index, direction):
        layers = self.doc.get("layers", [])
        j = index + direction
        if 0 <= j < len(layers):
            layers[index], layers[j] = layers[j], layers[index]
            self.rebuild_above()


def _pp_variant(pp):
    """Return one of the _PP_TYPES keys for the current pore_pressure dict."""
    if pp.get("type") == "raster":
        return "raster"
    if "points" in pp:
        return "water_table_polyline"
    return "water_table_scalar"


def render_points_table(points, table_id):
    removed = -1
    if imgui.begin_table(table_id, 4, TableFlags.BORDERS | TableFlags.ROW_BG):
        imgui.table_setup_column("#", TableColumnFlags.WIDTH_FIXED, 40)
        imgui.table_setup_column("x")
        imgui.table_setup_column("z")
        imgui.table_setup_column("", TableColumnFlags.WIDTH_FIXED, 50)
        imgui.table_headers_row()
        for i, p in enumerate(points):
            imgui.table_next_row()
            imgui.table_set_column_index(0)
            imgui.text(str(i))
            imgui.table_set_column_index(1)
            changed, v = imgui.input_double(f"##{table_id}_x_{i}", float(p[0]))
            if changed:
                p[0] = v
            imgui.table_set_column_index(2)
            changed, v = imgui.input_double(f"##{table_id}_z_{i}", float(p[1]))
            if changed:
                p[1] = v
            imgui.table_set_column_index(3)
            if imgui.button(f"Del##{table_id}_{i}"):
                removed = i
        imgui.end_table()
    if removed >= 0 and len(points) > 2:
        points.pop(removed)


def _draw_surface(app):
    expanded, _ = imgui.collapsing_header("surface", flags=TreeNodeFlags.DEFAULT_OPEN)
    if not expanded:
        return
    if imgui.button("Add point##surface"):
        pts = app.doc.setdefault("surface", [])
        if pts:
            pts.append([pts[-1][0] + 1.0, pts[-1][1]])
        else:
            pts.extend([[0.0, 0.0], [1.0, 0.0]])
    imgui.same_line()
    if imgui.button("Mirror X##surface"):
        app.mirror_surface()
    render_points_table(app.doc.setdefault("surface", []), "surface")


def _draw_layers(app):
    expanded, _ = imgui.collapsing_header("layers", flags=TreeNodeFlags.DEFAULT_OPEN)
    if not expanded:
        return
    if imgui.button("Add layer"):
        layers = app.doc.setdefault("layers", [])
        n = len(layers) + 1
        above = layers[-1].get("id", "surface") if layers else "surface"
        layers.append(
            {
                "id": f"layer_{n}",
                "name": f"Layer {n}",
                "above": above,
                "material": {"gamma": 18.0, "c": 0.0, "phi": 30.0},
                "geometry": {
                    "type": "thickness",
                    "value": 1.0,
                    "dip": 0.0,
                    "anchor_x": "begin",
                },
            }
        )
    layers = app.doc.setdefault("layers", [])
    i = 0
    while i < len(layers):
        layer = layers[i]
        title = f"{i}: {layer.get('name') or layer.get('id') or 'Layer'}"
        if imgui.tree_node(f"{title}##{i}"):
            # order buttons
            if imgui.button(f"Up##{i}") and i > 0:
                app.move_layer(i, -1)
                imgui.tree_pop()
                break
            imgui.same_line()
            if imgui.button(f"Down##{i}") and i < len(layers) - 1:
                app.move_layer(i, 1)
                imgui.tree_pop()
                break
            imgui.same_line()
            if imgui.button(f"Delete##{i}"):
                layers.pop(i)
                app.rebuild_above()
                imgui.tree_pop()
                break

            # show computed 'above' as read-only info
            imgui.text(f"above: {layer.get('above', '?')}")

            changed, v = imgui.input_text(f"id##{i}", layer.get("id", ""))
            if changed:
                layer["id"] = v
                app.rebuild_above()
            changed, v = imgui.input_text(f"name##{i}", layer.get("name", ""))
            if changed:
                layer["name"] = v

            mat = layer.setdefault("material", {})
            changed, v = imgui.input_double(f"gamma##{i}", mat.get("gamma", 0.0))
            if changed:
                mat["gamma"] = v
            changed, v = imgui.input_double(f"c##{i}", mat.get("c", 0.0))
            if changed:
                mat["c"] = v
            changed, v = imgui.input_double(f"phi##{i}", mat.get("phi", 0.0))
            if changed:
                mat["phi"] = v

            g = layer.setdefault("geometry", {})
            geo_types = ["thickness", "depth", "bottom"]
            cur_geo = g.get("type", "thickness")
            cur_idx = geo_types.index(cur_geo) if cur_geo in geo_types else 0
            changed, new_idx = imgui.combo(f"type##{i}", cur_idx, geo_types)
            if changed:
                g["type"] = geo_types[new_idx]

            if g.get("type") in ("thickness", "depth"):
                changed, v = imgui.input_double(f"value##{i}", g.get("value", 0.0))
                if changed:
                    g["value"] = v
                changed, v = imgui.input_double(f"dip##{i}", g.get("dip", 0.0))
                if changed:
                    g["dip"] = v
                changed, v = imgui.input_text(
                    f"anchor_x##{i}", str(g.get("anchor_x", "begin"))
                )
                if changed:
                    g["anchor_x"] = v
            else:
                if imgui.button(f"Add##bottom_{i}"):
                    pts = g.setdefault("points", [])
                    if pts:
                        pts.append([pts[-1][0] + 1.0, pts[-1][1]])
                    else:
                        pts.extend([[0.0, 0.0], [1.0, 0.0]])
                render_points_table(g.setdefault("points", []), f"bottom_{i}")

            i += 1
            imgui.tree_pop()
        else:
            i += 1


def _draw_base(app):
    expanded, _ = imgui.collapsing_header("base", flags=TreeNodeFlags.DEFAULT_OPEN)
    if not expanded:
        return
    base = app.doc.setdefault("base", {})
    changed, v = imgui.input_text("name##base", base.get("name", ""))
    if changed:
        base["name"] = v
    mat = base.setdefault("material", {})
    changed, v = imgui.input_double("gamma##base", mat.get("gamma", 0.0))
    if changed:
        mat["gamma"] = v
    changed, v = imgui.input_double("c##base", mat.get("c", 0.0))
    if changed:
        mat["c"] = v
    changed, v = imgui.input_double("phi##base", mat.get("phi", 0.0))
    if changed:
        mat["phi"] = v


def _draw_pore_pressure(app):
    expanded, _ = imgui.collapsing_header(
        "pore_pressure", flags=TreeNodeFlags.DEFAULT_OPEN
    )
    if not expanded:
        return
    p = app.doc.setdefault("pore_pressure", {"type": "water_table", "value": 0.0})

    variant = _pp_variant(p)
    cur_idx = _PP_TYPES.index(variant) if variant in _PP_TYPES else 0
    changed, new_idx = imgui.combo("mode##pore", cur_idx, _PP_LABELS)
    if changed:
        new_variant = _PP_TYPES[new_idx]
        # migrate to new variant, keeping only what's reusable
        if new_variant == "water_table_scalar":
            app.doc["pore_pressure"] = {
                "type": "water_table",
                "value": p.get("value", 0.0),
            }
        elif new_variant == "water_table_polyline":
            pts = p.get("points", [[0.0, 0.0], [1.0, 0.0]])
            app.doc["pore_pressure"] = {"type": "water_table", "points": pts}
        else:  # raster
            app.doc["pore_pressure"] = {
                "type": "raster",
                "file": p.get("file", "seepage.asc"),
            }
        p = app.doc["pore_pressure"]

    if variant == "water_table_scalar":
        changed, v = imgui.input_double("elevation##pore", p.get("value", 0.0))
        if changed:
            p["value"] = v
        # optional aquitard
        layers = app.doc.get("layers", [])
        layer_ids = ["(none)"] + [l.get("id", "") for l in layers]
        aq = p.get("aquitard", "")
        aq_idx = layer_ids.index(aq) if aq in layer_ids else 0
        changed, new_aq = imgui.combo("aquitard##pore", aq_idx, layer_ids)
        if changed:
            if new_aq == 0:
                p.pop("aquitard", None)
            else:
                p["aquitard"] = layer_ids[new_aq]

    elif variant == "water_table_polyline":
        if imgui.button("Add point##pore"):
            pts = p.setdefault("points", [])
            if pts:
                pts.append([pts[-1][0] + 1.0, pts[-1][1]])
            else:
                pts.extend([[0.0, 0.0], [1.0, 0.0]])
        render_points_table(p.setdefault("points", []), "pore_pts")

    else:  # raster
        changed, v = imgui.input_text("file##pore", p.get("file", "seepage.asc"))
        if changed:
            p["file"] = v


def draw_ui(app):
    io = imgui.get_io()
    w, h = io.display_size
    imgui.set_next_window_pos((0, 0))
    imgui.set_next_window_size((w, h))
    flags = (
        WindowFlags.NO_TITLE_BAR
        | WindowFlags.NO_RESIZE
        | WindowFlags.NO_MOVE
        | WindowFlags.NO_COLLAPSE
    )
    visible, _ = imgui.begin(APP_TITLE, flags=flags)
    if visible:
        if imgui.button("New"):
            app.new()
        imgui.same_line()
        changed, path = imgui.input_text("##path", app.path)
        if changed:
            app.path = path
        imgui.same_line()
        if imgui.button("Load"):
            try:
                app.load(app.path)
            except Exception:
                pass
        imgui.same_line()
        if imgui.button("Save"):
            try:
                app.save(app.path)
            except Exception:
                pass

        left_w = w * 0.6
        imgui.begin_child("left", (left_w, 0), ChildFlags.BORDERS)
        _draw_surface(app)
        _draw_layers(app)
        _draw_base(app)
        _draw_pore_pressure(app)
        imgui.end_child()

        imgui.same_line()
        _render_right(app)
    imgui.end()


def _render_right(app):
    imgui.begin_child("right", (0, 0), ChildFlags.BORDERS)
    imgui.text("YAML")
    imgui.input_text_multiline(
        "##yaml",
        app.dump_yaml(),
        size=(-1, -1),
        flags=InputTextFlags.READ_ONLY,
    )
    imgui.end_child()


def run(args):
    app = App()

    if not glfw.init():
        raise RuntimeError("GLFW init failed")
    glfw.window_hint(glfw.CONTEXT_VERSION_MAJOR, 3)
    glfw.window_hint(glfw.CONTEXT_VERSION_MINOR, 3)
    glfw.window_hint(glfw.OPENGL_FORWARD_COMPAT, glfw.TRUE)
    glfw.window_hint(glfw.OPENGL_PROFILE, glfw.OPENGL_CORE_PROFILE)
    window = glfw.create_window(WINDOW_W, WINDOW_H, APP_TITLE, None, None)
    if not window:
        glfw.terminate()
        raise RuntimeError("window failed")
    glfw.make_context_current(window)
    glfw.swap_interval(1)

    imgui.create_context()
    imgui.style_colors_dark()
    renderer = GlfwRenderer(window)
    imgui.get_io().ini_filename = None

    try:
        while not glfw.window_should_close(window):
            glfw.poll_events()
            gl.glClear(int(gl.GL_COLOR_BUFFER_BIT) | int(gl.GL_DEPTH_BUFFER_BIT))
            renderer.new_frame()
            imgui.new_frame()
            draw_ui(app)
            imgui.render()
            fb_w, fb_h = glfw.get_framebuffer_size(window)
            gl.glViewport(0, 0, fb_w, fb_h)
            gl.glClearColor(0.10, 0.10, 0.11, 1.0)
            gl.glClear(gl.GL_COLOR_BUFFER_BIT)
            renderer.render(imgui.get_draw_data())
            glfw.swap_buffers(window)
    finally:
        renderer.shutdown()
        imgui.destroy_context(None)
        glfw.terminate()
