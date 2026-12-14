# Renders one of the big assembly examples with Blender's Cycles for the
# short film: materials by what each part is made of, a sky and the sun over
# water or ground, or a dark studio with area lights; the camera moving
# slowly round the model.
#
# First let the example write its meshes, sorted by material:
#   CAD_RENDER_EXPORT=1 ./build/cad_<model> <ply dir> --pictures
# then
#   blender -b -P tools/render_film.py -- <model> <ply dir> <frames dir> [--still T] [--samples N] [--frames A-B] [--scale S] [--portrait 1]
# --still T renders the one frame at T (0..1) of the shot to <frames dir>/<model>_still_T.png.
# --portrait 1 renders 1080x1920 for phones, with the camera moves in PORTRAIT.
# --orbit D circles the camera D degrees round the model's centre, which it
# keeps looking at, at the shot's first height and distance; --seconds N
# sets the length. Frames already written are skipped, so a stopped render
# can be started again and goes on where it stopped.

import math
import os
import sys

import bpy
from mathutils import Vector

# a0/a1: azimuth (the examples' convention: the eye towards
# (-cos a cos e, sin a cos e, sin e)), e0/e1: elevation, k0/k1: distance in
# radii of the bounding sphere, aim0/aim1: the point looked at, as fractions
# of the bounding box from its centre; sun: azimuth and elevation in the same
# convention.
SHOTS = {
    "turbofan": dict(env="studio", seconds=6, a0=-80, a1=-35, e0=10, e1=18, k0=2.3, k1=1.9, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-20, 40)),
    "genset": dict(env="studio", seconds=6, a0=-30, a1=-75, e0=24, e1=16, k0=2.2, k1=1.9, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-10, 45)),
    "marine": dict(env="studio", seconds=6, a0=-60, a1=-20, e0=6, e1=20, k0=2.0, k1=2.1, aim0=(0, 0, -0.1), aim1=(0, 0, 0), sun=(-80, 45)),
    "tbm": dict(env="studio", seconds=6, a0=-100, a1=-50, e0=14, e1=22, k0=2.15, k1=1.7, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-20, 40)),
    "excavator": dict(env="ground", seconds=6, a0=-165, a1=-120, e0=8, e1=18, k0=1.9, k1=1.8, aim0=(0, 0, -0.1), aim1=(0, 0, 0), sun=(-60, 28)),
    "jackup": dict(env="sea", seconds=6, a0=-160, a1=-110, e0=6, e1=16, k0=2.0, k1=1.9, aim0=(0, 0, -0.15), aim1=(0, 0, 0), sun=(-40, 14)),
    "port": dict(env="sea", seconds=6, a0=95, a1=140, e0=32, e1=20, k0=1.8, k1=1.5, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(170, 22)),
    "bridge": dict(env="sea", seconds=8, a0=150, a1=100, e0=4, e1=14, k0=1.45, k1=1.6, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(60, 9)),
    "wind_turbine": dict(env="sea", seconds=6, a0=-70, a1=-40, e0=8, e1=10, k0=0.55, k1=0.5, aim0=(0, 0, 0.27), aim1=(0, 0, 0.27), sun=(-15, 16), lens=30),
    "tube_sheet": dict(env="studio", seconds=6, a0=-60, a1=-48, e0=48, e1=44, k0=2.5, k1=2.4, aim0=(0.0, 0.0, 0.0), aim1=(0.0, 0.0, 0.0), sun=(-110, 50), lens=50, grow=1.5),
    "showerhead": dict(env="studio", seconds=6, a0=-60, a1=-48, e0=46, e1=42, k0=2.6, k1=2.5, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-110, 50), lens=50, grow=4),
    "spinneret": dict(env="studio", seconds=6, a0=-60, a1=-48, e0=44, e1=40, k0=2.4, k1=2.3, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-110, 50), lens=50, grow=5),
    "pin_chuck": dict(env="studio", seconds=6, a0=-60, a1=-48, e0=44, e1=40, k0=2.4, k1=2.3, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-110, 50), lens=50, grow=5),
    "gpu_cooler": dict(env="studio", seconds=6, a0=-62, a1=-50, e0=46, e1=42, k0=2.2, k1=2.1, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-120, 48), lens=50, grow=4),
    "dual_cold_plate": dict(env="studio", seconds=6, a0=-118, a1=-106, e0=46, e1=42, k0=2.9, k1=2.8, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-120, 48), lens=50, grow=4),
    "wavy_cold_plate": dict(env="studio", seconds=6, a0=-50, a1=-38, e0=46, e1=42, k0=5.0, k1=4.9, aim0=(0, 0, 0), aim1=(0, 0, 0), sun=(-120, 48), lens=50, grow=4),
    "cold_plate": dict(env="studio", seconds=6, a0=-60, a1=-48, e0=42, e1=38, k0=2.6, k1=2.5, aim0=(0.0, 0.0, 0.0), aim1=(0.0, 0.0, 0.0), sun=(-110, 50), lens=50, grow=4.0),
    "injector_plate": dict(env="studio", seconds=6, a0=-65, a1=-50, e0=50, e1=46, k0=2.8, k1=2.7, aim0=(0.0, 0.0, 0.0), aim1=(0.0, 0.0, 0.0), sun=(-110, 50), lens=50, grow=4.0),
    "radial_engine": dict(env="studio", seconds=6, a0=-150, a1=-135, e0=16, e1=20, k0=2.45, k1=2.35, aim0=(0.05, 0.0, 0.0), aim1=(0.05, 0.0, 0.0), sun=(-120, 40), lens=40),
    "watch": dict(env="studio", seconds=6, a0=-70, a1=-50, e0=42, e1=38, k0=2.25, k1=2.15, aim0=(0.0, 0.0, 0.3), aim1=(0.0, 0.0, 0.3), sun=(-40, 45), lens=50, grow=100.0),
    "hydropower": dict(env="ground", seconds=6, a0=52, a1=40, e0=26, e1=22, k0=1.5, k1=1.45, aim0=(0.0, 0.08, -0.02), aim1=(0.0, 0.08, -0.02), sun=(20, 32), lens=35),
}

# --portrait 1: a 9:16 frame for phones; these replace the keys above so that
# the machine fills the narrow frame (long axes turned into depth, the camera
# closer, the lens wider where it helps).
PORTRAIT = {
    "turbofan": dict(a0=-45, a1=-20, e0=12, e1=22, k0=1.8, k1=1.55, lens=30),
    "genset": dict(a0=-20, a1=-55, e0=30, e1=18, k0=1.65, k1=1.45, lens=30),
    "marine": dict(a0=-45, a1=-25, e0=10, e1=22, k0=1.65, k1=1.55, aim0=(0, 0, 0.05), aim1=(0, 0, 0.05), lens=30),
    "tbm": dict(a0=-40, a1=-15, e0=14, e1=26, k0=1.45, k1=1.15, lens=28),
    "excavator": dict(a0=-150, a1=-128, e0=22, e1=32, k0=1.15, k1=1.05, aim0=(0.05, 0, -0.2), aim1=(0.05, 0, -0.15), lens=30),
    "jackup": dict(a0=-160, a1=-120, e0=4, e1=14, k0=1.5, k1=1.35, aim0=(0, 0, 0.05), aim1=(0, 0, 0.05), lens=30),
    "port": dict(a0=150, a1=170, e0=26, e1=16, k0=1.1, k1=0.95, lens=28),
    "bridge": dict(a0=172, a1=160, e0=5, e1=10, k0=1.0, k1=1.1, lens=30),
}

argv = sys.argv[sys.argv.index("--") + 1:]
model, plydir, outdir = argv[0], argv[1], argv[2]
opts = {argv[i]: argv[i + 1] for i in range(3, len(argv) - 1, 2)}
portrait = opts.get("--portrait", "0") == "1"
shot = dict(SHOTS[model], **(PORTRAIT[model] if portrait else {}))
if "--orbit" in opts:
    shot.update(a1=shot["a0"] + float(opts["--orbit"]), e1=shot["e0"], k1=shot["k0"], aim0=(0.0, 0.0, 0.0), aim1=(0.0, 0.0, 0.0))
if "--seconds" in opts:
    shot["seconds"] = float(opts["--seconds"])
still = float(opts["--still"]) if "--still" in opts else None
samples = int(opts.get("--samples", "64"))
scale = float(opts.get("--scale", "1.0"))


def direction(azimuth, elevation):
    a, e = math.radians(azimuth), math.radians(elevation)
    return Vector((-math.cos(a) * math.cos(e), math.sin(a) * math.cos(e), math.sin(e)))


# ---- the scene, empty

bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene

# ---- materials


def material(name, build):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    bsdf = nt.nodes["Principled BSDF"]
    colour = nt.nodes.new("ShaderNodeAttribute")
    colour.attribute_type = "GEOMETRY"
    colour.attribute_name = "Col"
    build(nt, bsdf, colour.outputs["Color"])
    return m


def link(nt, a, b):
    nt.links.new(a, b)


def noise_bump(nt, bsdf, scale, strength, distance=0.02):
    coord = nt.nodes.new("ShaderNodeNewGeometry")
    noise = nt.nodes.new("ShaderNodeTexNoise")
    noise.inputs["Scale"].default_value = scale
    noise.inputs["Detail"].default_value = 8.0
    link(nt, coord.outputs["Position"], noise.inputs["Vector"])
    bump = nt.nodes.new("ShaderNodeBump")
    bump.inputs["Strength"].default_value = strength
    bump.inputs["Distance"].default_value = distance
    link(nt, noise.outputs["Fac"], bump.inputs["Height"])
    link(nt, bump.outputs["Normal"], bsdf.inputs["Normal"])
    return noise


def paint(nt, bsdf, col):
    link(nt, col, bsdf.inputs["Base Color"])
    bsdf.inputs["Roughness"].default_value = 0.32
    bsdf.inputs["Coat Weight"].default_value = 0.35
    bsdf.inputs["Coat Roughness"].default_value = 0.06


def metal(nt, bsdf, col):
    link(nt, col, bsdf.inputs["Base Color"])
    bsdf.inputs["Metallic"].default_value = 1.0
    bsdf.inputs["Roughness"].default_value = 0.27


def dark(nt, bsdf, col):
    link(nt, col, bsdf.inputs["Base Color"])
    bsdf.inputs["Metallic"].default_value = 0.4
    bsdf.inputs["Roughness"].default_value = 0.42


def rubber(nt, bsdf, col):
    link(nt, col, bsdf.inputs["Base Color"])
    bsdf.inputs["Roughness"].default_value = 0.8


def glass(nt, bsdf, col):
    # Tinted glass seen from outside: dark and glossy, no light through it.
    mix = nt.nodes.new("ShaderNodeMix")
    mix.data_type = "RGBA"
    mix.inputs["Factor"].default_value = 0.6
    link(nt, col, mix.inputs["A"])
    mix.inputs["B"].default_value = (0.01, 0.02, 0.03, 1.0)
    link(nt, mix.outputs["Result"], bsdf.inputs["Base Color"])
    bsdf.inputs["Roughness"].default_value = 0.03
    bsdf.inputs["Coat Weight"].default_value = 1.0
    bsdf.inputs["Coat Roughness"].default_value = 0.0


def light(nt, bsdf, col):
    link(nt, col, bsdf.inputs["Base Color"])
    link(nt, col, bsdf.inputs["Emission Color"])
    bsdf.inputs["Emission Strength"].default_value = 6.0


def concrete(nt, bsdf, col):
    noise = noise_bump(nt, bsdf, 2.5, 0.25)
    vary = nt.nodes.new("ShaderNodeMix")
    vary.data_type = "RGBA"
    vary.blend_type = "MULTIPLY"
    vary.inputs["Factor"].default_value = 0.35
    link(nt, col, vary.inputs["A"])
    link(nt, noise.outputs["Color"], vary.inputs["B"])
    link(nt, vary.outputs["Result"], bsdf.inputs["Base Color"])
    bsdf.inputs["Roughness"].default_value = 0.92


def clear(nt, bsdf, col):
    # Clear crystal seen through: a watch glass. Its anti-reflective coating
    # is imitated by an index near 1, so that the dome neither mirrors the
    # room nor magnifies the dial, and keeps a faint sheen.
    bsdf.inputs["Base Color"].default_value = (1.0, 1.0, 1.0, 1.0)
    bsdf.inputs["Transmission Weight"].default_value = 1.0
    bsdf.inputs["Roughness"].default_value = 0.0
    bsdf.inputs["IOR"].default_value = 1.04
    # Shadow rays pass straight through, so the lamps light the dial.
    path = nt.nodes.new("ShaderNodeLightPath")
    through = nt.nodes.new("ShaderNodeBsdfTransparent")
    mix = nt.nodes.new("ShaderNodeMixShader")
    link(nt, path.outputs["Is Shadow Ray"], mix.inputs["Fac"])
    link(nt, bsdf.outputs["BSDF"], mix.inputs[1])
    link(nt, through.outputs["BSDF"], mix.inputs[2])
    link(nt, mix.outputs["Shader"], nt.nodes["Material Output"].inputs["Surface"])


MATERIALS = dict(paint=paint, metal=metal, dark=dark, rubber=rubber, glass=glass, clear=clear, light=light, concrete=concrete)

# ---- the model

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
    # Smooth across gentle edges only: where a hole meets a flat face the
    # mesh shares its vertices, and averaged normals would smear the face.
    ob.data.set_sharp_from_angle(angle=math.radians(35.0))
    objects.append(ob)
    print(f"{kind}: {len(ob.data.polygons)} triangles", flush=True)

# A small model is grown in the scene (a watch is a few centimetres), so
# that the camera's near clipping and the lights suit it as they do the rest.
if "grow" in shot:
    for ob in objects:
        ob.scale = (shot["grow"],) * 3
    bpy.context.view_layer.update()

low = Vector((min(min((ob.matrix_world @ Vector(c))[i] for c in ob.bound_box) for ob in objects) for i in range(3)))
top = Vector((max(max((ob.matrix_world @ Vector(c))[i] for c in ob.bound_box) for ob in objects) for i in range(3)))
centre, size = (low + top) * 0.5, top - low
radius = 0.5 * size.length
print(f"bounds {tuple(round(v, 2) for v in low)} .. {tuple(round(v, 2) for v in top)}, radius {radius:.1f} m", flush=True)

# ---- surroundings and light

world = bpy.data.worlds.new("world")
scene.world = world
world.use_nodes = True
background = world.node_tree.nodes["Background"]
sun_dir = direction(*shot["sun"])

if shot["env"] in ("sea", "ground"):
    sky = world.node_tree.nodes.new("ShaderNodeTexSky")
    sky.sky_type = "MULTIPLE_SCATTERING"
    sky.sun_disc = False
    sky.sun_elevation = math.radians(shot["sun"][1])
    sky.sun_rotation = math.atan2(sun_dir.y, sun_dir.x)
    world.node_tree.links.new(sky.outputs["Color"], background.inputs["Color"])
    background.inputs["Strength"].default_value = 0.35
    sun = bpy.data.lights.new("sun", "SUN")
    sun.energy = 4.5
    sun.angle = math.radians(0.6)
    sun.color = (1.0, 0.86, 0.70) if shot["sun"][1] < 20 else (1.0, 0.95, 0.88)
    sob = bpy.data.objects.new("sun", sun)
    sob.rotation_euler = sun_dir.to_track_quat("Z", "Y").to_euler()
    scene.collection.objects.link(sob)

    bpy.ops.mesh.primitive_plane_add(size=1.0)
    ground = bpy.context.active_object
    m = bpy.data.materials.new("surface")
    m.use_nodes = True
    nt = m.node_tree
    bsdf = nt.nodes["Principled BSDF"]
    if shot["env"] == "sea":
        ground.scale = (60000.0, 60000.0, 1.0)
        ground.location = (centre.x, centre.y, 0.0)
        bsdf.inputs["Base Color"].default_value = (0.004, 0.022, 0.03, 1.0)
        bsdf.inputs["Roughness"].default_value = 0.05
        bsdf.inputs["IOR"].default_value = 1.33
        coord = nt.nodes.new("ShaderNodeNewGeometry")
        waves = nt.nodes.new("ShaderNodeTexNoise")
        waves.noise_dimensions = "4D"
        waves.inputs["Scale"].default_value = 0.25
        waves.inputs["Detail"].default_value = 10.0
        waves.inputs["Roughness"].default_value = 0.6
        stretch = nt.nodes.new("ShaderNodeMapping")
        stretch.inputs["Scale"].default_value = (1.0, 2.5, 1.0)
        link(nt, coord.outputs["Position"], stretch.inputs["Vector"])
        link(nt, stretch.outputs["Vector"], waves.inputs["Vector"])
        bump = nt.nodes.new("ShaderNodeBump")
        bump.inputs["Strength"].default_value = 0.5
        bump.inputs["Distance"].default_value = 0.6
        link(nt, waves.outputs["Fac"], bump.inputs["Height"])
        link(nt, bump.outputs["Normal"], bsdf.inputs["Normal"])
    else:
        ground.scale = (8000.0, 8000.0, 1.0)
        ground.location = (centre.x, centre.y, low.z)
        coord = nt.nodes.new("ShaderNodeNewGeometry")
        noise = nt.nodes.new("ShaderNodeTexNoise")
        noise.inputs["Scale"].default_value = 0.03
        noise.inputs["Detail"].default_value = 12.0
        link(nt, coord.outputs["Position"], noise.inputs["Vector"])
        ramp = nt.nodes.new("ShaderNodeValToRGB")
        ramp.color_ramp.elements[0].color = (0.10, 0.065, 0.04, 1.0)
        ramp.color_ramp.elements[1].color = (0.30, 0.21, 0.13, 1.0)
        link(nt, noise.outputs["Fac"], ramp.inputs["Fac"])
        link(nt, ramp.outputs["Color"], bsdf.inputs["Base Color"])
        bsdf.inputs["Roughness"].default_value = 0.95
        noise_bump(nt, bsdf, 1.5, 0.4, 0.1)
    ground.data.materials.append(m)
else:
    background.inputs["Color"].default_value = (0.012, 0.014, 0.018, 1.0)
    background.inputs["Strength"].default_value = 1.0
    bpy.ops.mesh.primitive_plane_add(size=1.0)
    floor = bpy.context.active_object
    floor.scale = (radius * 40.0, radius * 40.0, 1.0)
    floor.location = (centre.x, centre.y, low.z)
    m = bpy.data.materials.new("floor")
    m.use_nodes = True
    bsdf = m.node_tree.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = (0.035, 0.037, 0.042, 1.0)
    bsdf.inputs["Roughness"].default_value = 0.22
    floor.data.materials.append(m)

    def area(name, azimuth, elevation, distance, size, power, colour):
        lamp = bpy.data.lights.new(name, "AREA")
        lamp.shape = "DISK"
        lamp.size = size
        lamp.energy = power
        lamp.color = colour
        ob = bpy.data.objects.new(name, lamp)
        d = direction(azimuth, elevation)
        ob.location = centre + d * distance
        ob.rotation_euler = d.to_track_quat("Z", "Y").to_euler()
        scene.collection.objects.link(ob)

    az, el = shot["sun"]
    r = radius
    area("key", az, el, 3.0 * r, 2.0 * r, 260.0 * r * r, (1.0, 0.90, 0.78))
    area("rim", az + 160.0, 30.0, 3.0 * r, 1.6 * r, 320.0 * r * r, (0.62, 0.76, 1.0))
    area("fill", az - 80.0, 15.0, 3.5 * r, 2.5 * r, 60.0 * r * r, (0.85, 0.9, 1.0))
    area("top", az, 85.0, 2.5 * r, 2.0 * r, 70.0 * r * r, (1.0, 1.0, 1.0))

# ---- the camera

cam_data = bpy.data.cameras.new("camera")
cam_data.lens = shot.get("lens", 35.0)
cam_data.clip_start = max(0.01, radius * 0.002)
cam_data.clip_end = 200000.0
cam = bpy.data.objects.new("camera", cam_data)
scene.collection.objects.link(cam)
scene.camera = cam

fps = 24
frames = int(round(shot["seconds"] * fps))
scene.render.fps = fps
scene.frame_start, scene.frame_end = 1, frames


def ease(t):
    return t * t * (3.0 - 2.0 * t)


def lerp(a, b, t):
    return a + (b - a) * t


def place(t):
    s = ease(t)
    aim = Vector(tuple(lerp(a, b, s) for a, b in zip(shot["aim0"], shot["aim1"])))
    target = centre + Vector((aim.x * size.x, aim.y * size.y, aim.z * size.z))
    eye = target + direction(lerp(shot["a0"], shot["a1"], s), lerp(shot["e0"], shot["e1"], s)) * (lerp(shot["k0"], shot["k1"], s) * radius)
    if shot["env"] != "studio":
        eye.z = max(eye.z, 2.0)
    cam.location = eye
    cam.rotation_euler = (target - eye).to_track_quat("-Z", "Y").to_euler()


for f in range(1, frames + 1):
    place((f - 1) / (frames - 1))
    cam.keyframe_insert("location", frame=f)
    cam.keyframe_insert("rotation_euler", frame=f)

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
scene.render.use_persistent_data = True
width, height = (1080, 1920) if portrait else (1920, 1080)
scene.render.resolution_x = int(width * scale)
scene.render.resolution_y = int(height * scale)
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.view_settings.view_transform = "AgX"
try:
    scene.view_settings.look = "AgX - Punchy"
except TypeError:
    pass
scene.view_settings.exposure = 0.0

os.makedirs(outdir, exist_ok=True)
if still is not None:
    scene.frame_set(1 + round(still * (frames - 1)))
    scene.render.filepath = os.path.join(outdir, f"{model}_still_{still:.2f}.png")
    bpy.ops.render.render(write_still=True)
else:
    first, last = 1, frames
    if "--frames" in opts:
        first, last = (int(x) for x in opts["--frames"].split("-"))
    scene.frame_start, scene.frame_end = first, last
    scene.render.filepath = os.path.join(outdir, model, "f_")
    scene.render.use_overwrite = False
    scene.render.use_placeholder = True
    bpy.ops.render.render(animation=True)
print("done", flush=True)
