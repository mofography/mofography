"""Build and render a Blender scene from prepare.py output."""
import argparse
import json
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
args = parser.parse_args(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])
root = args.output_dir.resolve()
root.mkdir(parents=True, exist_ok=True)
data = json.loads(args.geometry.read_text())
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

pockets = collection("Pockets — select by notebook label")
studio = collection("Studio")
colors = ("48bfd2", "f3b954", "aa8fee", "eb7788", "70d2a1", "5e93ec", "e59acb", "ff784f")
for number, geom in data["pockets"].items():
    name = f"Pocket {int(number):02d}"
    surface = material(name, srgb(colors[(int(number) - 1) % len(colors)]), metallic=.08)
    obj = mesh_object(name, geom["vertices"], geom["faces"], surface, pockets)
    obj["Segmentation label"] = int(number)
    obj["Clearance cutoff (Å)"] = data["probe_radius"]

def set_transparency(surface, opacity):
    nodes = surface.node_tree.nodes
    shader = nodes.get("Principled BSDF")
    shader.inputs["Alpha"].default_value = opacity
    surface.diffuse_color = (*surface.diffuse_color[:3], opacity)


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


def material_for_rgb(rgb, cache):
    key = tuple(rgb)
    if key not in cache:
        surface = material(f"Framework {key}", key, metallic=.11, roughness=.32)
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
        surface = material_for_rgb(color, cache)
        instance(f"{symbol} {idx + 1}", sphere, target, xyz, (radius,) * 3, surface)
    if "bonds" in group:
        bonds = group["bonds"]
        radius = bonds["radius"]
        for idx, (start, end, color) in enumerate(zip(
            triples(bonds["start_positions"]), triples(bonds["end_positions"]), triples(bonds["colors"])
        )):
            start, end = Vector(start), Vector(end)
            delta = end - start
            surface = material_for_rgb(color, cache)
            instance(f"Bond {idx + 1}", cylinder, target, (start + end) * .5,
                     (radius, radius, delta.length), surface, delta.to_track_quat("Z", "Y"))

if data["rings"]:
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

bpy.ops.mesh.primitive_plane_add(size=200, location=(0, 0, -13.2 * cell_scale))
floor = bpy.context.object
floor.name = "Studio floor"
move(floor, studio)
floor.data.materials.append(material("Floor", (.035, .052, .082), roughness=.62))

def aim(obj, center):
    obj.rotation_euler = (Vector(center) - obj.location).to_track_quat("-Z", "Y").to_euler()

for name, coords, energy, size, color in (
    ("Key", (-22, -30, 50), 35500, 35, (1, .87, .73)),
    ("Fill", (34, -12, 19), 23000, 30, (.58, .76, 1)),
    ("Rim", (8, 38, 41), 47000, 26, (.73, .85, 1)),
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
scene.world.node_tree.nodes["Background"].inputs[1].default_value = .42
camera = bpy.data.cameras.new("Camera")
obj = bpy.data.objects.new("Camera", camera)
studio.objects.link(obj)
camera.type = "ORTHO"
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
scene.render.resolution_x = 1180
scene.render.resolution_y = 1180
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"

obj.location = Vector((42, -57, 38)) * cell_scale
aim(obj, (0, 0, -.8 * cell_scale))
camera.ortho_scale = 46 * cell_scale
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
    if args.style not in ("all", mode):
        continue
    scene.render.filepath = "//" + mode.replace("_", "-") + ".png"
    print(f"Rendering {layer.name}", flush=True)
    bpy.ops.render.render(write_still=True, layer=layer.name)
