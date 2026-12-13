# Renders several models side by side in one wide Cycles picture, on a
# dark studio floor like render_film.py's. Each model is scaled so it
# covers about a metre of floor (a watch and an engine then stand
# together; a tall one is held to 0.8 m high), set on the floor, and the
# row is staggered front and back.
#
#   CAD_RENDER_EXPORT=1 ./build/cad_<model> <ply dir> --pictures    (for each model)
#   blender -b -P tools/render_lineup.py -- <ply dir> <out> <model>,<model>,... [--samples N] [--scale S] [--video SECONDS]
#
# Reads <ply dir>/<model>_render_<kind>.ply (the meshes exportForRender
# writes, one per material kind). Without --video, writes one PNG <out>,
# 3840 x 1280 times the scale, of the whole row. With --video, <out> is a
# directory: every frame is kept there as f_0001.png, f_0002.png, ... (24
# a second) while the camera starts close on the left end, tracks along
# the row and pulls back to the whole of it. Frames already there are
# skipped, so a render that stops can be started again and goes on where
# it stopped; join them with ffmpeg.

import math
import os
import sys

import bpy
from mathutils import Vector

argv = sys.argv[sys.argv.index("--") + 1:]
plydir, outfile, models = argv[0], argv[1], argv[2].split(",")
opts = {argv[i]: argv[i + 1] for i in range(3, len(argv) - 1, 2)}
samples = int(opts.get("--samples", "128"))
scale = float(opts.get("--scale", "1.0"))
video = float(opts["--video"]) if "--video" in opts else None

# The empty scene, the materials and direction() are render_film.py's: its
# text from the imports to the model loading is run here (the file itself
# renders as soon as it is imported).
here = os.path.dirname(os.path.abspath(__file__))
source = open(os.path.join(here, "render_film.py")).read()
namespace = {}
exec(source[: source.index("# a0/a1:")], namespace)
exec(source[source.index("def direction(") : source.index("# ---- the model")], namespace)
MATERIALS, material, direction = namespace["MATERIALS"], namespace["material"], namespace["direction"]
scene = bpy.context.scene


def bounds(objects):
    low = Vector((min(min((ob.matrix_world @ Vector(c))[i] for c in ob.bound_box) for ob in objects) for i in range(3)))
    top = Vector((max(max((ob.matrix_world @ Vector(c))[i] for c in ob.bound_box) for ob in objects) for i in range(3)))
    return low, top


# ---- the models, one metre each, in a staggered row

spacing = 1.22
row = []
for k, model in enumerate(models):
    objects = []
    for kind, build in MATERIALS.items():
        path = os.path.join(plydir, f"{model}_render_{kind}.ply")
        if not os.path.exists(path):
            continue
        bpy.ops.wm.ply_import(filepath=path, merge_verts=False, import_colors="SRGB")
        ob = bpy.context.selected_objects[0]
        ob.name = f"{model} {kind}"
        if ob.data.color_attributes:
            ob.data.color_attributes[0].name = "Col"
        ob.data.materials.append(material(kind, build))
        ob.data.shade_smooth()
        ob.data.set_sharp_from_angle(angle=math.radians(35.0))
        objects.append(ob)
    if not objects:
        print(f"no meshes for {model}", flush=True)
        continue
    bpy.context.view_layer.update()
    low, top = bounds(objects)
    size = top - low
    grow = min(1.0 / max(size.x, size.y), 0.8 / size.z)
    middle = (low + top) * 0.5
    x = (k - 0.5 * (len(models) - 1)) * spacing
    y = 0.32 if k % 2 else -0.32
    for ob in objects:
        ob.scale = (grow,) * 3
        ob.location = Vector((x, y, 0.0)) - Vector((middle.x, middle.y, low.z)) * grow
    row.append((model, objects))
    print(f"{model}: {len(objects)} meshes, grown {grow:.4f}", flush=True)

bpy.context.view_layer.update()
low, top = bounds([ob for _, obs in row for ob in obs])
centre, size = (low + top) * 0.5, top - low
radius = 0.5 * size.length

# ---- the studio

world = bpy.data.worlds.new("world")
scene.world = world
world.use_nodes = True
background = world.node_tree.nodes["Background"]
background.inputs["Color"].default_value = (0.012, 0.014, 0.018, 1.0)
background.inputs["Strength"].default_value = 1.0
bpy.ops.mesh.primitive_plane_add(size=1.0)
floor = bpy.context.active_object
floor.scale = (radius * 40.0, radius * 40.0, 1.0)
floor.location = (centre.x, centre.y, 0.0)
m = bpy.data.materials.new("floor")
m.use_nodes = True
bsdf = m.node_tree.nodes["Principled BSDF"]
bsdf.inputs["Base Color"].default_value = (0.010, 0.011, 0.013, 1.0)
bsdf.inputs["Roughness"].default_value = 0.45
floor.data.materials.append(m)


def area(name, azimuth, elevation, distance, size, power, colour, at):
    lamp = bpy.data.lights.new(name, "AREA")
    lamp.shape = "DISK"
    lamp.size = size
    lamp.energy = power
    lamp.color = colour
    ob = bpy.data.objects.new(name, lamp)
    d = direction(azimuth, elevation)
    ob.location = at + d * distance
    ob.rotation_euler = d.to_track_quat("Z", "Y").to_euler()
    scene.collection.objects.link(ob)


# A key, rim and top light over each model, so the row is lit evenly, and
# one broad fill for the whole of it.
for model, objects in row:
    lo, hi = bounds(objects)
    at = (lo + hi) * 0.5
    area(f"key {model}", -125.0, 52.0, 2.2, 1.2, 110.0, (1.0, 0.90, 0.78), at)
    area(f"rim {model}", 60.0, 32.0, 2.2, 1.0, 140.0, (0.62, 0.76, 1.0), at)
    area(f"top {model}", -110.0, 85.0, 2.0, 1.2, 25.0, (1.0, 1.0, 1.0), at)
area("fill", -190.0, 15.0, 3.5 * radius, 2.5 * radius, 3.0 * radius * radius, (0.85, 0.9, 1.0), centre)

# ---- the camera: from the front, a little above, framing the whole row

width, height = 3840, 1280
cam_data = bpy.data.cameras.new("camera")
cam_data.lens = 35.0
cam_data.sensor_fit = "HORIZONTAL"
cam_data.clip_start = 0.01
cam_data.clip_end = 1000.0
cam = bpy.data.objects.new("camera", cam_data)
scene.collection.objects.link(cam)
scene.camera = cam
half = 0.5 * size.x + 0.55
fov = 2.0 * math.atan(0.5 * cam_data.sensor_width / cam_data.lens)
distance = half / math.tan(0.5 * fov)


def aim(x, dist, azimuth, elevation):
    target = Vector((x, centre.y, 0.22 * size.z))
    eye = target + direction(azimuth, elevation) * dist
    cam.location = eye
    cam.rotation_euler = (target - eye).to_track_quat("-Z", "Y").to_euler()


def ease(t):
    return t * t * (3.0 - 2.0 * t)


def lerp(a, b, t):
    return a + (b - a) * t


aim(centre.x, distance, -90.0, 27.0)
fps = 24
if video is not None:
    # Close: the frame takes in about four models. The first 72 % of the
    # time tracks from the left end to the right, the rest pulls back to
    # the whole row; each part starts and ends at rest.
    close = 0.42 * distance
    seen = close * math.tan(0.5 * fov)
    left, right = low.x + seen - 0.3, top.x - seen + 0.3
    frames = int(round(video * fps))
    for f in range(1, frames + 1):
        t = (f - 1) / (frames - 1)
        if t < 0.72:
            s = ease(t / 0.72)
            aim(lerp(left, right, s), close, lerp(-96.0, -84.0, s), 24.0)
        else:
            s = ease((t - 0.72) / 0.28)
            aim(lerp(right, centre.x, s), lerp(close, distance, s), lerp(-84.0, -90.0, s), lerp(24.0, 27.0, s))
        cam.keyframe_insert("location", frame=f)
        cam.keyframe_insert("rotation_euler", frame=f)
    scene.render.fps = fps
    scene.frame_start, scene.frame_end = 1, frames

# ---- rendering

scene.render.engine = "CYCLES"
prefs = bpy.context.preferences.addons["cycles"].preferences
prefs.compute_device_type = "METAL"
prefs.get_devices()
for d in prefs.devices:
    d.use = True
scene.cycles.device = "GPU"
scene.cycles.samples = samples
scene.cycles.use_adaptive_sampling = True
scene.cycles.adaptive_threshold = 0.02
scene.cycles.use_denoising = True
# Denoise on the GPU too: OpenImageDenoise on the CPU left the GPU idle
# about half of every frame.
scene.cycles.denoising_use_gpu = True
scene.cycles.max_bounces = 6
scene.cycles.glossy_bounces = 3
scene.cycles.transmission_bounces = 2
scene.cycles.diffuse_bounces = 3
scene.render.resolution_x = int(width * scale)
scene.render.resolution_y = int(height * scale)
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.view_settings.view_transform = "AgX"
try:
    scene.view_settings.look = "AgX - Punchy"
except TypeError:
    pass
scene.render.use_persistent_data = True
if video is None:
    scene.render.filepath = outfile
    bpy.ops.render.render(write_still=True)
else:
    os.makedirs(outfile, exist_ok=True)
    scene.render.filepath = os.path.join(outfile, "f_")
    # Keep every frame: skip those already written, and mark a frame being
    # rendered with a placeholder so a second Blender can share the work.
    scene.render.use_overwrite = False
    scene.render.use_placeholder = True
    bpy.ops.render.render(animation=True)
print("done", flush=True)
