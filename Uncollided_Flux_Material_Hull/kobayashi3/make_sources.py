#!/usr/bin/env python3
"""Writes the point sources that stand for the cubic source of Kobayashi problem 3.

usage: make_sources.py MESH.msh N OUTPUT.json

The source of 1 /cm^3/s in the cube [0, 10 cm]^3 becomes the N^3 points of a tensor
Gauss-Legendre rule, with strengths that sum to 1000 /s. OpenSn does not accept a point source
within 1e-6 cm of a face between two cells, and some of the points lie on faces of the mesh. Each
of these is replaced by two points of half the strength, 0.01 cm on either side of it along the
normal of the face. This keeps the strength and the first moments of the rule.
"""

import json
import sys

import numpy as np

CLEARANCE = 1.0e-4  # a point closer than this to a face of its cell is split (cm)
SHIFT = 1.0e-2      # distance from the point to each of its two halves (cm)


def source_cells(path):
    """Vertices [cells, 4, 3] of the tetrahedra of block 1 of a Gmsh 4.1 text file."""
    lines = open(path).read().splitlines()

    def section(name):
        return lines.index(name) + 1

    row = section("$Entities")
    points, curves, surfaces, volumes = map(int, lines[row].split())
    row += 1 + points + curves + surfaces
    block = {}
    for line in lines[row:row + volumes]:
        fields = line.split()
        block[int(fields[0])] = int(fields[8]) if int(fields[7]) else 0

    nodes = {}
    row = section("$Nodes")
    entities, row = int(lines[row].split()[0]), row + 1
    for _ in range(entities):
        count = int(lines[row].split()[3])
        for i in range(row + 1, row + 1 + count):
            nodes[int(lines[i])] = [float(value) for value in lines[i + count].split()]
        row += 1 + 2 * count

    cells = []
    row = section("$Elements")
    entities, row = int(lines[row].split()[0]), row + 1
    for _ in range(entities):
        dimension, entity, _, count = map(int, lines[row].split())
        if dimension == 3 and block[entity] == 1:
            cells += [[nodes[int(tag)] for tag in line.split()[1:5]]
                      for line in lines[row + 1:row + 1 + count]]
        row += 1 + count
    return np.array(cells)


class Locator:
    """Finds the cell of a point and the distances from the point to the faces of that cell."""

    def __init__(self, cells):
        self.cells = cells
        edges = np.swapaxes(cells[:, 1:] - cells[:, :1], 1, 2)
        self.inverse = np.linalg.inv(edges)
        # A barycentric coordinate times the height over the opposite face is a distance.
        volume6 = np.abs(np.linalg.det(edges))
        self.height = np.stack([volume6 / np.linalg.norm(self.normal(slice(None), j), axis=-1)
                                for j in range(4)], axis=1)

    def normal(self, cell, j):
        """Normal of the face opposite to vertex j; its length is twice the area."""
        face = np.delete(self.cells[cell], j, axis=-2)
        return np.cross(face[..., 1, :] - face[..., 0, :], face[..., 2, :] - face[..., 0, :])

    def __call__(self, point):
        last = np.einsum("cij,cj->ci", self.inverse, point - self.cells[:, 0])
        barycentric = np.column_stack([1.0 - last.sum(axis=1), last])
        cell = np.argmax(barycentric.min(axis=1))
        return cell, barycentric[cell] * self.height[cell]


def main():
    mesh, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    locate = Locator(source_cells(mesh))
    x, w = np.polynomial.legendre.leggauss(n)
    x = 5.0 * x + 5.0
    points = np.stack(np.meshgrid(x, x, x, indexing="ij"), axis=-1).reshape(-1, 3)
    strengths = 1000.0 / 8.0 * np.einsum("i,j,k->ijk", w, w, w).ravel()

    sources = []
    for point, strength in zip(points, strengths):
        cell, distance = locate(point)
        if distance.min() >= CLEARANCE:
            sources.append({"location": point.tolist(), "strength": strength})
            continue
        # Along the normal of a face, or another direction that is clear of every face.
        directions = [locate.normal(cell, j) for j in np.flatnonzero(distance < CLEARANCE)]
        for direction in directions + [*np.eye(3), np.array([1.0, 2.0, 3.0])]:
            step = SHIFT * direction / np.linalg.norm(direction)
            halves = [point + step, point - step]
            if all(locate(half)[1].min() >= 0.25 * SHIFT for half in halves):
                break
        else:
            raise RuntimeError(f"the point {point} cannot be moved clear of the faces")
        sources += [{"location": half.tolist(), "strength": 0.5 * strength} for half in halves]
    assert abs(sum(source["strength"] for source in sources) - 1000.0) < 1.0e-6
    with open(out, "w") as file:
        json.dump(sources, file, indent=1)
    print(f"{len(sources)} point sources for {n**3} Gauss points")


if __name__ == "__main__":
    main()
