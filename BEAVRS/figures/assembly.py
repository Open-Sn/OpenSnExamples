# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Render a stepped section of G8 from the reference XML in Blender (background mode)."""
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import bpy
from mathutils import Vector

HERE = Path(__file__).resolve().parent
xml = ET.parse(HERE.parent / "reference/g8.xml")
lattice = xml.find("geometry/lattice")
pins = [int(v) for v in lattice.findtext("universes").split()]
pitch = float(lattice.findtext("pitch").split()[0])
r = {int(v.get("id")): float(v.get("coeffs").split()[-1])
     for v in xml.findall("geometry/surface") if v.get("type") == "z-cylinder"}
assert len(pins) == 289 and pins.count(37) == 16 and pins.count(17) == 264

bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.render.engine = "CYCLES"
scene.cycles.samples = 10 if "--draft" in sys.argv else 48
scene.cycles.use_denoising = True
scene.cycles.max_bounces = 5
scene.render.threads_mode = "FIXED"
scene.render.threads = 6
scene.render.film_transparent = True
scene.render.resolution_x = 2100
scene.render.resolution_y = 1700
scene.render.resolution_percentage = 35 if "--draft" in sys.argv else 100
scene.render.filepath = str(HERE / "rods.png")
scene.render.image_settings.color_mode = "RGBA"
scene.world = bpy.data.worlds.new("Studio")
scene.world.color = (.13, .18, .26)
scene.view_settings.view_transform = "AgX"
scene.view_settings.look = "AgX - Medium High Contrast"


def material(name, color, metal, rough):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    shader = m.node_tree.nodes.get("Principled BSDF")
    for key, value in [("Base Color", (*color, 1)), ("Metallic", metal), ("Roughness", rough)]:
        shader.inputs[key].default_value = value
    return m


clad = material("Zircaloy", (.33, .435, .56), .8, .29)
steel = material("Stainless steel", (.57, .64, .7), .76, .23)
fuel = material("Fuel", (.94, .35, .055), .35, .34)
glass = material("Borosilicate", (.003, .74, .58), .18, .22)

# Annular solids are made from concentric rings. The display bevel is 0.006 cm.
meshes = {}


def tube(x, y, inner, outer, top, mat):
    key = inner, outer, top, mat
    if key not in meshes:
        n = 72
        verts, faces = [], []
        for radius, z in [(outer, 0), (outer, top), (inner, top), (inner, 0)]:
            for j in range(n):
                a = math.tau * j / n
                verts.append((radius * math.cos(a), radius * math.sin(a), z))
        if inner == 0:
            verts = verts[:2 * n]
            faces.extend([tuple(range(n, 2 * n)), tuple(reversed(range(n)))])
        for k in range(4 if inner else 1):
            i, m = k * n, (k + 1) % 4 * n
            for j in range(n):
                h = (j + 1) % n
                faces.append((i + j, i + h, m + h, m + j))
        mesh = bpy.data.meshes.new(mat.name)
        mesh.from_pydata(verts, [], faces)
        mesh.materials.append(mat)
        for f in mesh.polygons:
            f.use_smooth = f.index // n in (0, 2) if inner else f.index >= 2
        meshes[key] = mesh
    ob = bpy.data.objects.new(mat.name, meshes[key])
    scene.collection.objects.link(ob)
    ob.location = x, y, 0
    bevel = ob.modifiers.new("Edge", "BEVEL")
    bevel.width = .006
    bevel.segments = 2
    bevel.harden_normals = True


for i, pin in enumerate(pins):
    row, col = divmod(i, 17)
    x, y = (col - 8) * pitch, (8 - row) * pitch
    # Step the clipping plane, not the modeled geometry. Outer tubes are cut lower.
    h = 9.5 - 1.65 * (row // 4)
    if pin == 17:
        tube(x, y, 0, r[35], h, fuel)
        tube(x, y, r[36], r[37], h - (.65 if row >= 8 else .16), clad)
    else:
        tube(x, y, r[44], r[45], h + .12, clad)
        if pin == 37:
            tube(x, y, r[53], r[54], h + 2.65, steel)
            tube(x, y, r[55], r[56], h + 2.42, glass)
            tube(x, y, r[57], r[58], h + 1.05, steel)


def point_at(ob, target):
    ob.rotation_euler = (Vector(target) - ob.location).to_track_quat("-Z", "Y").to_euler()


for loc, size, watts, color in [
        ((-12, -10, 30), 23, 11500, (1, .92, .8)),
        ((12, 16, 14), 19, 15500, (.65, .84, 1)),
        ((15, -20, 10), 14, 6000, (.85, .91, 1))]:
    bpy.ops.object.light_add(type="AREA", location=loc)
    light = bpy.context.object
    point_at(light, (0, 0, 4))
    light.data.energy = watts
    light.data.size = size
    light.data.color = color
bpy.ops.object.camera_add(location=(21, -46, 39))
cam = bpy.context.object
point_at(cam, (0, 0, 5))
cam.data.type = "ORTHO"
cam.data.ortho_scale = 30.8
scene.camera = cam
bpy.ops.render.render(write_still=True)
