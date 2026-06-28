import copy
import sys

import glfw
import imgui
import OpenGL.GL as gl
import yaml
from imgui.integrations.glfw import GlfwRenderer

from .data import SLOPE_YAML as DEFAULT_DOC

APP_TITLE = "Slope YAML Editor"
WINDOW_W = 1440
WINDOW_H = 920

class App:
    def __init__(self):
        self.doc = copy.deepcopy(DEFAULT_DOC)
        self.path = "slope.yaml"

    def dump_yaml(self):
        return yaml.dump(self.doc, sort_keys=False, allow_unicode=True)

    def new(self):
        self.doc = copy.deepcopy(DEFAULT_DOC)
        self.path = "slope.yaml"

    def load(self, path):
        with open(path, "r", encoding="utf-8") as f:
            self.doc = yaml.safe_load(f) or {}
        self.path = path

    def save(self, path):
        with open(path, "w", encoding="utf-8") as f:
            f.write(self.dump_yaml())
        self.path = path


def render_points_table(points, table_id):
    removed = -1
    if imgui.begin_table(table_id, 4, imgui.TABLE_BORDERS | imgui.TABLE_ROW_BACKGROUND):
        imgui.table_setup_column("#", imgui.TABLE_COLUMN_WIDTH_FIXED, 40)
        imgui.table_setup_column("x")
        imgui.table_setup_column("z")
        imgui.table_setup_column("", imgui.TABLE_COLUMN_WIDTH_FIXED, 50)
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


def draw_ui(app):
    io = imgui.get_io()
    imgui.set_next_window_position(0, 0)
    imgui.set_next_window_size(io.display_size.x, io.display_size.y)
    flags = (
        imgui.WINDOW_NO_TITLE_BAR
        | imgui.WINDOW_NO_RESIZE
        | imgui.WINDOW_NO_MOVE
        | imgui.WINDOW_NO_COLLAPSE
    )
    imgui.begin(APP_TITLE, flags=flags)
    if imgui.button("New"):
        app.new()
    imgui.same_line()
    changed, p = imgui.input_text("##path", app.path, 512)
    if changed:
        app.path = p
    imgui.same_line()
    if imgui.button("Load"):
        try:
            app.load(app.path)
        except:
            pass
    imgui.same_line()
    if imgui.button("Save"):
        try:
            app.save(app.path)
        except:
            pass
    left_w = io.display_size.x * 0.6
    imgui.begin_child("left", left_w, 0, border=True)
    if imgui.collapsing_header("surface", flags=imgui.TREE_NODE_DEFAULT_OPEN):
        if imgui.button("Add point"):
            pts = app.doc.setdefault("surface", [])
            if pts:
                pts.append([pts[-1][0] + 1.0, pts[-1][1]])
            else:
                pts.extend([[0.0, 0.0], [1.0, 0.0]])
        render_points_table(app.doc.setdefault("surface", []), "surface")
    if imgui.collapsing_header("layers", flags=imgui.TREE_NODE_DEFAULT_OPEN):
        if imgui.button("Add layer"):
            layers = app.doc.setdefault("layers", [])
            n = len(layers) + 1
            layers.append(
                {
                    "id": f"layer_{n}",
                    "name": f"Layer {n}",
                    "above": "surface",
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
        for i in range(len(layers)):
            layer = layers[i]
            title = f"{i}: {layer.get('name') or layer.get('id') or 'Layer'}"
            if imgui.tree_node(title):
                if imgui.button(f"Delete##{i}"):
                    layers.pop(i)
                    imgui.tree_pop()
                    break
                changed, v = imgui.input_text(f"id##{i}", layer.get("id", ""))
                if changed:
                    layer["id"] = v
                changed, v = imgui.input_text(f"name##{i}", layer.get("name", ""))
                if changed:
                    layer["name"] = v
                changed, v = imgui.input_text(
                    f"above##{i}", layer.get("above", "surface")
                )
                if changed:
                    layer["above"] = v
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
                changed, v = imgui.input_text(f"type##{i}", g.get("type", "thickness"))
                if changed:
                    g["type"] = v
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
                imgui.tree_pop()
    if imgui.collapsing_header("base", flags=imgui.TREE_NODE_DEFAULT_OPEN):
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
    if imgui.collapsing_header("pore_pressure", flags=imgui.TREE_NODE_DEFAULT_OPEN):
        p = app.doc.setdefault("pore_pressure", {})
        changed, v = imgui.input_text("type##pore", p.get("type", "water_table"))
        if changed:
            p["type"] = v
        changed, v = imgui.input_double("value##pore", p.get("value", 0.0))
        if changed:
            p["value"] = v
    imgui.end_child()
    imgui.same_line()
    render_right(app)
    imgui.end()


def render_right(app):
    imgui.begin_child("right", 0, 0, border=True)
    imgui.text("YAML")
    imgui.input_text_multiline(
        "##yaml", app.dump_yaml(), -1, -1, imgui.INPUT_TEXT_READ_ONLY
    )
    imgui.end_child()


def impl_glfw_init():
    if not glfw.init():
        raise RuntimeError("GLFW init failed")
    glfw.window_hint(glfw.CONTEXT_VERSION_MAJOR, 3)
    glfw.window_hint(glfw.CONTEXT_VERSION_MINOR, 3)
    glfw.window_hint(glfw.OPENGL_PROFILE, glfw.OPENGL_CORE_PROFILE)
    if sys.platform == "darwin":
        glfw.window_hint(glfw.OPENGL_FORWARD_COMPAT, gl.GL_TRUE)
    window = glfw.create_window(WINDOW_W, WINDOW_H, APP_TITLE, None, None)
    if not window:
        glfw.terminate()
        raise RuntimeError("window failed")
    glfw.make_context_current(window)
    glfw.swap_interval(1)
    return window


def run(args):
    app = App()
    window = impl_glfw_init()
    imgui.create_context()
    imgui.style_colors_dark()
    renderer = GlfwRenderer(window)
    imgui.get_io().ini_file_name = None
    try:
        while not glfw.window_should_close(window):
            glfw.poll_events()
            renderer.process_inputs()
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
        imgui.destroy_context()
        glfw.terminate()
