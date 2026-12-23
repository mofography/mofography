"""Build and render a Blender scene from prepare.py output."""
import argparse
from itertools import product
import json
import math
import sys
from pathlib import Path

import bpy
from mathutils import Vector

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("geometry", type=Path)
parser.add_argument("--output-dir", type=Path, required=True)
parser.add_argument("--style", choices=("all", "ball_and_stick", "stick", "space_filling"), default="all")
parser.add_argument("--device", choices=("cpu", "metal"), default="cpu")
parser.add_argument("--samples", type=int, default=24)
parser.add_argument("--resolution", type=int, default=1180, help="Width and height in pixels")
parser.add_argument("--projection", choices=("perspective", "orthographic"), default="perspective")
parser.add_argument("--camera-position", nargs=3, type=float, default=(42, -57, 38), metavar=("X", "Y", "Z"))
parser.add_argument("--camera-target", nargs=3, type=float, default=(0, 0, -0.8), metavar=("X", "Y", "Z"))
parser.add_argument("--lens", type=float, default=56, help="Perspective focal length in mm")
parser.add_argument("--ortho-scale", type=float, default=46, help="Width of the orthographic view")
parser.add_argument("--key-position", nargs=3, type=float, default=(-22, -30, 50), metavar=("X", "Y", "Z"))
parser.add_argument("--fill-position", nargs=3, type=float, default=(34, -12, 19), metavar=("X", "Y", "Z"))
parser.add_argument("--rim-position", nargs=3, type=float, default=(8, 38, 41), metavar=("X", "Y", "Z"))
parser.add_argument("--ambient-strength", type=float, default=0.42)
parser.add_argument("--atom-scale", type=float, default=1, help="Atom sphere radius multiplier")
parser.add_argument("--bond-scale", type=float, default=1, help="Bond cylinder radius multiplier")
parser.add_argument("--atom-opacity", type=float, default=1)
parser.add_argument("--bond-opacity", type=float, default=1)
parser.add_argument("--surface-opacity", type=float, default=1)
cell_options = parser.add_mutually_exclusive_group()
cell_options.add_argument("--show-cell", dest="show_cell", action="store_true", default=True,
                          help="Draw the lattice edges and labeled a, b, c directions (default)")
cell_options.add_argument("--no-cell", dest="show_cell", action="store_false", help="Hide the lattice guides")
parser.add_argument("--background", help="Solid or bottom background color as RRGGBB")
parser.add_argument("--background-top", help="Top gradient color as RRGGBB, used with --background")
parser.add_argument("--no-rings", action="store_true", help="Hide aromatic outlines and highlights")
parser.add_argument("--no-graph", action="store_true", help="Hide the pore graph and window markers")
parser.add_argument("--scene-only", action="store_true", help="Save the editable scene without rendering PNGs")
args = parser.parse_args(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])
for option in ("resolution", "samples", "lens", "ortho_scale", "atom_scale", "bond_scale"):
    value = getattr(args, option)
    if not math.isfinite(value) or value <= 0:
        parser.error(f"--{option.replace('_', '-')} must be positive and finite")
for option in ("atom_opacity", "bond_opacity", "surface_opacity"):
    if not 0 <= getattr(args, option) <= 1:
        parser.error(f"--{option.replace('_', '-')} must be between 0 and 1")
if not math.isfinite(args.ambient_strength) or args.ambient_strength < 0:
    parser.error("--ambient-strength must be finite and nonnegative")
for option in ("camera_position", "camera_target", "key_position", "fill_position", "rim_position"):
    if not all(math.isfinite(value) for value in getattr(args, option)):
        parser.error(f"--{option.replace('_', '-')} must contain finite coordinates")
if tuple(args.camera_position) == tuple(args.camera_target):
    parser.error("--camera-position and --camera-target must differ")
for option in ("background", "background_top"):
    color = getattr(args, option)
    if color is not None:
        color = color.removeprefix("#")
        if len(color) != 6 or any(digit not in "0123456789abcdefABCDEF" for digit in color):
            parser.error(f"--{option.replace('_', '-')} takes a six-digit hex color")
        setattr(args, option, color)
if args.background_top and not args.background:
    parser.error("--background-top requires --background")
root = args.output_dir.resolve()
root.mkdir(parents=True, exist_ok=True)
data = json.loads(args.geometry.read_text())
if args.show_cell and "cell" not in data:
    parser.error("Unit-cell guides require lattice vectors. Regenerate the geometry with prepare.py or pass --no-cell.")
cell_scale = max(data["cell_lengths"]) / 25.832
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene

def collection(name):
    result = bpy.data.collections.new(name)
    scene.collection.children.link(result)
    return result

def move(obj, target):
    for source in list(obj.users_collection):
        source.objects.unlink(obj)
    target.objects.link(obj)

def material(name, color, metallic=0.0, roughness=0.35):
    result = bpy.data.materials.new(name)
    result.diffuse_color = (*color, 1)
    result.use_nodes = True
    shader = result.node_tree.nodes.get("Principled BSDF")
    shader.inputs["Base Color"].default_value = (*color, 1)
    shader.inputs["Metallic"].default_value = metallic
    shader.inputs["Roughness"].default_value = roughness
    return result

def srgb(hex_color):
    values = (int(hex_color[index:index+2], 16) / 255 for index in (0, 2, 4))
    return tuple((value / 12.92 if value < .04045 else ((value + .055) / 1.055) ** 2.4)
                 for value in values)

def mesh_object(name, vertices, faces, surface, target):
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(vertices, [], faces)
    mesh.update()
    obj = bpy.data.objects.new(name, mesh)
    target.objects.link(obj)
    mesh.materials.append(surface)
    mesh.polygons.foreach_set("use_smooth", [True] * len(mesh.polygons))
    return obj

def set_transparency(surface, opacity):
    nodes = surface.node_tree.nodes
    shader = nodes.get("Principled BSDF")
    shader.inputs["Alpha"].default_value = opacity
    surface.diffuse_color = (*surface.diffuse_color[:3], opacity)


pockets = collection("Pockets — select by notebook label")
studio = collection("Studio")
colors = ("48bfd2", "f3b954", "aa8fee", "eb7788", "70d2a1", "5e93ec", "e59acb", "ff784f")
for number, geom in data["pockets"].items():
    name = f"Pocket {int(number):02d}"
    surface = material(name, srgb(colors[(int(number) - 1) % len(colors)]), metallic=.08)
    set_transparency(surface, args.surface_opacity)
    obj = mesh_object(name, geom["vertices"], geom["faces"], surface, pockets)
    obj["Segmentation label"] = int(number)
    obj["Clearance cutoff (Å)"] = data["probe_radius"]

def triples(values):
    return zip(values[::3], values[1::3], values[2::3])


def instance(name, template, target, position, scale, surface, rotation=None):
    obj = bpy.data.objects.new(name, template)
    target.objects.link(obj)
    obj.location = position
    obj.scale = scale
    if rotation is not None:
        obj.rotation_mode = "QUATERNION"
        obj.rotation_quaternion = rotation
    obj.material_slots[0].link = "OBJECT"
    obj.material_slots[0].material = surface
    return obj


def take_template(surface):
    obj = bpy.context.object
    mesh = obj.data
    mesh.materials.append(surface)
    for poly in mesh.polygons:
        poly.use_smooth = True
    bpy.data.objects.remove(obj, do_unlink=True)
    return mesh


def material_for_rgb(rgb, opacity, cache):
    key = (*rgb, opacity)
    if key not in cache:
        surface = material(f"Framework {key}", rgb, metallic=.11, roughness=.32)
        set_transparency(surface, opacity)
        cache[key] = surface
    return cache[key]


template_material = material("Framework template", (.3, .3, .3))
bpy.ops.mesh.primitive_uv_sphere_add(segments=24, ring_count=16, radius=1)
sphere = take_template(template_material)
sphere.name = "Shared atom sphere"
bpy.ops.mesh.primitive_cylinder_add(vertices=16, radius=1, depth=1)
cylinder = take_template(template_material)
cylinder.name = "Shared bond cylinder"

labels = {"ball_and_stick": "Ball and stick", "stick": "Stick",
          "space_filling": "Van der Waals spheres"}
frameworks = {}
for mode, group in data["framework"].items():
    target = frameworks[mode] = collection(labels[mode])
    atoms = group["atoms"]
    cache = {}
    for idx, (xyz, radius, color, symbol) in enumerate(zip(
        triples(atoms["positions"]), atoms["radii"], triples(atoms["colors"]), atoms["symbols"]
    )):
        surface = material_for_rgb(color, args.atom_opacity, cache)
        instance(f"{symbol} {idx + 1}", sphere, target, xyz, (radius * args.atom_scale,) * 3, surface)
    if "bonds" in group:
        bonds = group["bonds"]
        radius = bonds["radius"] * args.bond_scale
        for idx, (start, end, color) in enumerate(zip(
            triples(bonds["start_positions"]), triples(bonds["end_positions"]), triples(bonds["colors"])
        )):
            start, end = Vector(start), Vector(end)
            delta = end - start
            surface = material_for_rgb(color, args.bond_opacity, cache)
            instance(f"Bond {idx + 1}", cylinder, target, (start + end) * .5,
                     (radius, radius, delta.length), surface, delta.to_track_quat("Z", "Y"))

if data["rings"] and not args.no_rings:
    rings = collection("Aromatic rings and highlights")
    outlines = data["rings"]["outlines"]
    outline_material = material("Aromatic outlines", (.95, .95, .95), roughness=.43)
    shader = outline_material.node_tree.nodes.get("Principled BSDF")
    shader.inputs["Emission Color"].default_value = (.75, .85, 1, 1)
    shader.inputs["Emission Strength"].default_value = .25
    bpy.ops.mesh.primitive_torus_add(major_segments=outlines["radial_segments"], minor_segments=8,
                                    major_radius=1, minor_radius=.032)
    torus = take_template(outline_material)
    for idx, (center, normal, radius) in enumerate(zip(
            triples(outlines["centers"]), triples(outlines["normals"]), outlines["inner_radii"])):
        instance(f"Aromatic circle {idx + 1}", torus, rings, center, (radius,) * 3,
                 outline_material, Vector(normal).to_track_quat("Z", "Y"))

    highlight_material = material("Aromatic highlights", (.20, .55, .95), roughness=.5)
    set_transparency(highlight_material, .3)
    mesh_object("Aromatic ring fills", data["rings"]["vertices"], data["rings"]["faces"],
                highlight_material, rings)

floor_size = 2000 * cell_scale if args.projection == "perspective" else 200
bpy.ops.mesh.primitive_plane_add(size=floor_size, location=(0, 0, -13.2 * cell_scale))
floor = bpy.context.object
floor.name = "Studio floor"
move(floor, studio)
floor.data.materials.append(material("Floor", (.035, .052, .082), roughness=.62))

def aim(obj, center):
    obj.rotation_euler = (Vector(center) - obj.location).to_track_quat("-Z", "Y").to_euler()

for name, coords, energy, size, color in (
    ("Key", args.key_position, 35500, 35, (1, .87, .73)),
    ("Fill", args.fill_position, 23000, 30, (.58, .76, 1)),
    ("Rim", args.rim_position, 47000, 26, (.73, .85, 1)),
):
    light = bpy.data.lights.new(name, "AREA")
    light.energy = energy * cell_scale**2
    light.shape, light.size, light.color = "DISK", size * cell_scale, color
    obj = bpy.data.objects.new(name, light)
    studio.objects.link(obj)
    obj.location = Vector(coords) * cell_scale
    aim(obj, (0, 0, 0))

scene.world = bpy.data.worlds.new("Studio world")
scene.world.use_nodes = True
scene.world.node_tree.nodes["Background"].inputs[0].default_value = (.16, .22, .32, 1)
scene.world.node_tree.nodes["Background"].inputs[1].default_value = args.ambient_strength
camera = bpy.data.cameras.new("Camera")
obj = bpy.data.objects.new("Camera", camera)
studio.objects.link(obj)
camera.type = "PERSP" if args.projection == "perspective" else "ORTHO"
scene.camera = obj
scene.render.engine = "CYCLES"
scene.cycles.device = "CPU"
if args.device == "metal":
    prefs = bpy.context.preferences.addons["cycles"].preferences
    prefs.compute_device_type = "METAL"
    prefs.refresh_devices()
    for device in prefs.devices:
        device.use = device.type == "METAL"
    if not any(device.use for device in prefs.devices):
        raise RuntimeError("No Metal device is available. Use --device cpu.")
    scene.cycles.device = "GPU"
scene.cycles.samples = args.samples
scene.cycles.adaptive_threshold = .035
scene.cycles.use_denoising = True
scene.render.resolution_x = args.resolution
scene.render.resolution_y = args.resolution
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"

obj.location = Vector(args.camera_position) * cell_scale
aim(obj, Vector(args.camera_target) * cell_scale)
camera.lens = args.lens
camera.ortho_scale = args.ortho_scale * cell_scale


if args.background:
    # Keep world lighting independent of the camera backdrop.
    floor.hide_render = True
    nodes = scene.world.node_tree.nodes
    links = scene.world.node_tree.links
    backdrop = nodes.new("ShaderNodeBackground")
    backdrop.inputs["Color"].default_value = (*srgb(args.background), 1)
    if args.background_top:
        coordinates = nodes.new("ShaderNodeTexCoord")
        vertical = nodes.new("ShaderNodeSeparateXYZ")
        links.new(coordinates.outputs["Window"], vertical.inputs[0])
        colors = nodes.new("ShaderNodeMixRGB")
        colors.inputs[1].default_value = (*srgb(args.background), 1)
        colors.inputs[2].default_value = (*srgb(args.background_top), 1)
        links.new(vertical.outputs["Y"], colors.inputs[0])
        links.new(colors.outputs[0], backdrop.inputs["Color"])
    light_path = nodes.new("ShaderNodeLightPath")
    world_mix = nodes.new("ShaderNodeMixShader")
    links.new(light_path.outputs["Is Camera Ray"], world_mix.inputs[0])
    links.new(nodes.get("Background").outputs[0], world_mix.inputs[1])
    links.new(backdrop.outputs[0], world_mix.inputs[2])
    links.new(world_mix.outputs[0], nodes.get("World Output").inputs[0])


def guide_material(name, color, emission=.65):
    surface = material(name, color, roughness=.6)
    shader = surface.node_tree.nodes.get("Principled BSDF")
    shader.inputs["Emission Color"].default_value = (*color, 1)
    shader.inputs["Emission Strength"].default_value = emission
    return surface

def draw_segments(name, segments, width, surface, target):
    curve = bpy.data.curves.new(name, "CURVE")
    curve.dimensions = "3D"
    curve.bevel_depth = width * cell_scale
    curve.bevel_resolution = 2
    for start, end in segments:
        spline = curve.splines.new("POLY")
        spline.points.add(1)
        spline.points[0].co = (*start, 1)
        spline.points[1].co = (*end, 1)
    curve.materials.append(surface)
    target.objects.link(bpy.data.objects.new(name, curve))


def cell_guides(vectors, camera_obj):
    guides = collection("Unit cell and lattice directions")
    origin = -(vectors[0] + vectors[1] + vectors[2]) / 2
    corners = {
        bits: origin + sum((bit * vector for bit, vector in zip(bits, vectors)), Vector((0, 0, 0)))
        for bits in product((0, 1), repeat=3)
    }
    floor.location.z = min(floor.location.z, min(point.z for point in corners.values()) - 1.4 * cell_scale)

    edges = [
        (start, corners[bits[:axis] + (1,) + bits[axis + 1:]])
        for bits, start in corners.items() for axis, bit in enumerate(bits)
        if bit == 0
    ]
    draw_segments("Cell edges", edges, .045, guide_material("Cell edges", (.42, .51, .62)), guides)
    # Anchor the arrows at one corner. Extending them beyond the box leaves room for labels.
    for axis, vector, color in zip("abc", vectors, ((.93, .23, .16), (.19, .74, .28), (.22, .62, 1))):
        direction = vector.normalized()
        tip = origin + vector + direction * 1.8 * cell_scale
        arrow_length = .78 * cell_scale
        surface = guide_material(f"Lattice {axis}", color)
        shaft_end = tip - direction * arrow_length
        draw_segments(f"{axis} direction", [(origin, shaft_end)], .078, surface, guides)
        bpy.ops.mesh.primitive_cone_add(
            vertices=16, radius1=.24 * cell_scale, radius2=0, depth=arrow_length,
            location=tip - direction * arrow_length / 2,
        )
        arrow = bpy.context.object
        arrow.name = f"{axis} arrowhead"
        arrow.rotation_euler = direction.to_track_quat("Z", "Y").to_euler()
        arrow.data.materials.append(surface)
        move(arrow, guides)

        text = bpy.data.curves.new(f"{axis} label", "FONT")
        text.body = axis
        text.align_x = "CENTER"
        text.align_y = "CENTER"
        text.size = 1.6 * cell_scale
        text.materials.append(surface)
        label = bpy.data.objects.new(f"{axis} label", text)
        guides.objects.link(label)
        label.location = tip + direction * .8 * cell_scale
        label.rotation_euler = camera_obj.rotation_euler


if args.show_cell:
    cell_guides(tuple(map(Vector, data["cell"])), obj)

graph = data.get("pore_graph")
if graph and graph["segments"] and not args.no_graph:
    graph_collection = collection("Pore graph and windows")
    styles = graph.get("styles", {
        "internal_connections": {"color": 0xFF0000, "linewidth": 1.5},
        "internal_nodes": {"color": 0x66CCFF, "size": 12.5},
        "internal_windows": {"color": 0xFFE600, "size": 5.0},
    })
    rotation = obj.rotation_euler.to_matrix()
    forward = rotation @ Vector((0, 0, -1))

    def pixel_size(point):
        width = (2 * math.tan(camera.angle_x / 2) * (point - obj.location).dot(forward)
                 if camera.type == "PERSP" else camera.ortho_scale)
        return width / args.resolution

    def graph_material(name, style):
        color = srgb(f'{style["color"]:06x}')
        result = material(name, color)
        nodes = result.node_tree.nodes
        emission = nodes.new("ShaderNodeEmission")
        emission.inputs["Color"].default_value = (*color, 1)
        result.node_tree.links.new(emission.outputs[0], nodes.get("Material Output").inputs["Surface"])
        return result

    line = styles["internal_connections"]
    draw_segments("Pore graph edges", graph["segments"], line["linewidth"] * pixel_size(Vector()) / (2 * cell_scale),
                  graph_material("Pore graph edges", line), graph_collection)

    def graph_markers(name, points, style):
        sides = 24
        circle = [rotation @ Vector((math.cos(angle), math.sin(angle), 0))
                  for angle in (i * math.tau / sides for i in range(sides))]
        vertices = []
        for point in map(Vector, points):
            radius = style["size"] * pixel_size(point) / 2
            vertices.extend(point + direction * radius for direction in circle)
        faces = [tuple(range(index, index + sides)) for index in range(0, len(vertices), sides)]
        if faces:
            mesh_object(name, vertices, faces, graph_material(name, style), graph_collection)

    graph_markers("Pore maxima", graph["maxima"], styles["internal_nodes"])
    graph_markers("Pore windows", graph["windows"], styles["internal_windows"])

for screen in bpy.data.screens:
    for area in screen.areas:
        if area.type == "VIEW_3D":
            area.spaces.active.region_3d.view_perspective = "CAMERA"
            area.spaces.active.shading.type = "SOLID"
            area.spaces.active.shading.color_type = "MATERIAL"

scene.cycles.transparent_max_bounces = 32
modes = {}
for mode, label in labels.items():
    layer = scene.view_layers[0] if mode == "ball_and_stick" else scene.view_layers.new(label)
    layer.name = label
    modes[mode] = layer
    for hidden_mode, framework in frameworks.items():
        layer.layer_collection.children[framework.name].exclude = hidden_mode != mode

selected = "ball_and_stick" if args.style == "all" else args.style
bpy.context.window.view_layer = modes[selected]
scene.render.filepath = "//" + selected.replace("_", "-") + ".png"
bpy.ops.wm.save_as_mainfile(filepath=str(root / "pore-framework.blend"))
for mode, layer in modes.items():
    if args.scene_only or args.style not in ("all", mode):
        continue
    scene.render.filepath = "//" + mode.replace("_", "-") + ".png"
    print(f"Rendering {layer.name}", flush=True)
    bpy.ops.render.render(write_still=True, layer=layer.name)
