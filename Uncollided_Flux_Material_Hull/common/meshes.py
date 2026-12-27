"""Reads and writes the mesh files that the scripts of the example need."""

import os
import re

import numpy as np


def write_msh(path, nodes, tetrahedra, blocks):
    """Gmsh 2.2 text file of a tetrahedral mesh; blocks is the block of each cell."""
    with open(path, "w") as file:
        file.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        file.write(f"$Nodes\n{len(nodes)}\n")
        for number, (x, y, z) in enumerate(nodes.tolist(), start=1):
            file.write(f"{number} {x!r} {y!r} {z!r}\n")
        file.write(f"$EndNodes\n$Elements\n{len(tetrahedra)}\n")
        for number, (cell, block) in enumerate(zip((tetrahedra + 1).tolist(), blocks), start=1):
            file.write(f"{number} 4 2 {block} {block} {cell[0]} {cell[1]} {cell[2]} {cell[3]}\n")
        file.write("$EndElements\n")


def orient(nodes, tetrahedra):
    """The tetrahedra with their nodes in the order of a positive volume, and the volumes."""
    volume = np.linalg.det(nodes[tetrahedra[:, 1:]] - nodes[tetrahedra[:, :1]])
    tetrahedra = tetrahedra.copy()
    flip = volume < 0.0
    tetrahedra[flip, 2:] = tetrahedra[flip, :1:-1]
    return tetrahedra, np.abs(volume) / 6.0


def foam_list(path):
    """Count and body of the list of an ASCII OpenFOAM file."""
    text = re.sub(r"/\*.*?\*/|//[^\n]*", "", open(path).read(), flags=re.S)
    text = text[text.index("}", text.index("FoamFile")) + 1:]
    match = re.search(r"(\d+)\s*\(", text)
    return int(match.group(1)), text[match.end():text.rindex(")")]


def read_foam_cells(path):
    """Points [n, 3] of an ASCII OpenFOAM mesh and, for each cell, its vertices and its faces.

    OpenSn numbers the nodes of a cell by increasing vertex; each face is given as these local
    numbers, in order around the face.
    """
    folder = os.path.join(path, "constant", "polyMesh")
    count, body = foam_list(os.path.join(folder, "points"))
    points = np.array([p.split() for p in re.findall(r"\(([^()]*)\)", body)], dtype=float)
    assert len(points) == count
    count, body = foam_list(os.path.join(folder, "faces"))
    faces = [np.array(f.split(), dtype=int) for f in re.findall(r"\d+\s*\(([^()]*)\)", body)]
    assert len(faces) == count
    cell_faces = {}
    for name in ("owner", "neighbour"):
        count, body = foam_list(os.path.join(folder, name))
        cells = np.array(body.split(), dtype=int)
        assert len(cells) == count
        for face, cell in zip(faces, cells):
            cell_faces.setdefault(int(cell), []).append(face)
    vertices = [np.unique(np.concatenate(cell_faces[c])) for c in range(len(cell_faces))]
    local = [[np.searchsorted(vertices[c], face) for face in cell_faces[c]]
             for c in range(len(cell_faces))]
    return points, vertices, local
