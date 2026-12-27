#!/usr/bin/env python3
"""Writes the mesh of the cube [0, 24 cm]^3 of two materials.

usage: make_mesh.py B OUTPUT.msh

The cube is cut into 24^3 boxes and every box into the six tetrahedra that share its diagonal
from the corner nearest the origin. Blocks 1 and 2 alternate as a checkerboard of cubes of B
boxes per side, with block 1 at the origin. With B = 0 the block of each tetrahedron is drawn at
random, except for the six tetrahedra at the origin, which are in block 1: the ray tracer does
not accept a point source on the interface of two materials.
"""

import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from meshes import orient, write_msh

N, SIDE = 24, 24.0


def main():
    b, out = int(sys.argv[1]), sys.argv[2]
    axis = np.arange(N + 1)
    nodes = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
    axis = np.arange(N)
    boxes = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
    # A tetrahedron follows the edges of its box along the three axes, in one of six orders.
    cells = []
    for order in itertools.permutations(range(3)):
        path = [boxes]
        for direction in order:
            path.append(path[-1] + np.eye(3, dtype=int)[direction])
        cells.append(np.stack([(p[:, 0] * (N + 1) + p[:, 1]) * (N + 1) + p[:, 2] for p in path],
                              axis=1))
    nodes = nodes * (SIDE / N)
    cells, volume = orient(nodes, np.concatenate(cells))
    assert abs(volume.sum() - SIDE**3) < 1.0e-12 * SIDE**3
    if b == 0:
        blocks = np.random.default_rng(1).integers(1, 3, len(cells))
        blocks[::len(boxes)] = 1
    else:
        blocks = np.tile(1 + (boxes // b).sum(axis=1) % 2, 6)
    write_msh(out, nodes, cells, blocks.tolist())
    print(f"{len(cells)} tetrahedra")


if __name__ == "__main__":
    main()
