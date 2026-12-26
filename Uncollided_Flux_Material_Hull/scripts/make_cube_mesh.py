#!/usr/bin/env python3
"""Writes a tetrahedral mesh of the cube [0, side]^3 as a Gmsh 2.2 text file.

usage: make_cube_mesh.py N [--side 1.0] [--grading 1.0] [--jitter 0.0] [--seed 1]
                         [--blocks B] [--out FILE]

The cube is cut into N^3 boxes and every box into six tetrahedra that share its diagonal
from the corner nearest the origin (the Kuhn subdivision), so the mesh is conforming and
doubling N refines every tetrahedron of the coarser mesh into eight.

    --grading p   node planes at side * (i / N)^p: p > 1 makes the cells smaller towards the
                  origin, where a point source at that corner is singular
    --jitter f    moves every node by up to f times the local spacing, in each direction in
                  which it is not on the boundary of the cube, so that the mesh is no longer
                  aligned with the diagonal of the cube; meshes with jitter are not nested

    --blocks B    two materials: blocks 1 and 2 alternate as a three-dimensional checkerboard
                  of cubes of B boxes per side (the corner cube at the origin is block 1);
                  B = 0 gives every tetrahedron block 1 or 2 at random (--seed), except
                  the six at the origin, which are in block 1

Without --blocks all cells are in block 1. No boundary faces are written.
"""

import argparse
import itertools
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def cube_mesh(n, side=1.0, grading=1.0, jitter=0.0, seed=1):
    """Node coordinates [(n+1)^3, 3] and tetrahedra [6 n^3, 4] of positive volume."""
    planes = side * (np.arange(n + 1) / n) ** grading
    i, j, k = np.meshgrid(np.arange(n + 1), np.arange(n + 1), np.arange(n + 1), indexing="ij")
    index = np.stack([i, j, k], axis=-1).reshape(-1, 3)
    nodes = planes[index]
    if jitter > 0.0:
        random = np.random.default_rng(seed)
        spacing = np.minimum(planes[np.minimum(index + 1, n)] - planes[index],
                             planes[index] - planes[np.maximum(index - 1, 0)])
        interior = (index > 0) & (index < n)
        spacing = np.where(interior, np.where(spacing > 0.0, spacing, 0.0), 0.0)
        nodes = nodes + jitter * spacing * random.uniform(-1.0, 1.0, nodes.shape)

    def number(a, b, c):
        return (a * (n + 1) + b) * (n + 1) + c

    a, b, c = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    base = np.stack([a, b, c], axis=-1).reshape(-1, 3)
    tets = []
    for permutation in itertools.permutations(range(3)):
        corner = base.copy()
        path = [number(*corner.T)]
        for axis in permutation:
            corner = corner.copy()
            corner[:, axis] += 1
            path.append(number(*corner.T))
        tets.append(np.stack(path, axis=1))
    tets = np.concatenate(tets)
    edges = nodes[tets[:, 1:]] - nodes[tets[:, :1]]
    negative = np.linalg.det(edges) < 0.0
    tets[negative, 2], tets[negative, 3] = tets[negative, 3].copy(), tets[negative, 2].copy()
    volume = np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]]) / 6.0
    assert volume.min() > 0.0, "the jitter is too large: a tetrahedron is inverted"
    assert abs(volume.sum() - side**3) < 1.0e-12 * side**3
    return nodes, tets


def checkerboard(n, blocks, seed=1):
    """Block id (1 or 2) of each tetrahedron of cube_mesh(n), in its order."""
    if blocks == 0:
        block = np.random.default_rng(seed).integers(1, 3, 6 * n**3)
        # The six tetrahedra at the origin share one material: the material-hull tracer does
        # not accept a point source on an interface between two materials.
        block[:: n**3] = 1
        return block
    a, b, c = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    parity = (a // blocks + b // blocks + c // blocks).ravel() % 2
    return np.tile(1 + parity, 6)


def write_msh(path, nodes, tets, block=1):
    """Gmsh 2.2 text file of a tetrahedral mesh; block is one id or one id for each cell."""
    blocks = np.broadcast_to(np.asarray(block), (len(tets),)).tolist()
    with open(path, "w") as file:
        file.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        file.write(f"$Nodes\n{len(nodes)}\n")
        for number, (x, y, z) in enumerate(nodes.tolist(), start=1):
            file.write(f"{number} {x!r} {y!r} {z!r}\n")
        file.write(f"$EndNodes\n$Elements\n{len(tets)}\n")
        for number, (tet, b) in enumerate(zip((tets + 1).tolist(), blocks), start=1):
            file.write(f"{number} 4 2 {b} {b} {tet[0]} {tet[1]} {tet[2]} {tet[3]}\n")
        file.write("$EndElements\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("n", type=int)
    parser.add_argument("--side", type=float, default=1.0)
    parser.add_argument("--grading", type=float, default=1.0)
    parser.add_argument("--jitter", type=float, default=0.0)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--blocks", type=int)
    parser.add_argument("--out")
    args = parser.parse_args()
    nodes, tets = cube_mesh(args.n, args.side, args.grading, args.jitter, args.seed)
    name = f"cube_n{args.n}_g{args.grading:g}_j{args.jitter:g}.msh"
    block = 1
    if args.blocks is not None:
        block = checkerboard(args.n, args.blocks, args.seed)
        name = f"blocks_n{args.n}_b{args.blocks}.msh"
    out = args.out or os.path.join(REPO, "meshes", name)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    write_msh(out, nodes.astype(float), tets, block)
    print(f"wrote {out}: {len(nodes)} nodes, {len(tets)} tetrahedra")


if __name__ == "__main__":
    main()
