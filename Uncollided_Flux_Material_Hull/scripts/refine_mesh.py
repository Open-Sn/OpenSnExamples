#!/usr/bin/env python3
"""Refines a Gmsh mesh uniformly: every tetrahedron is split into eight.

usage: refine_mesh.py INPUT.msh OUTPUT.msh [--times N]

Gmsh splits every edge at its midpoint, so the refined mesh contains the nodes of the coarse
one and its cells are nested in the coarse cells; the blocks (physical groups) are kept. The
111,272-cell dog-leg mesh of the OpenSn test suite is the refinement of its 13,909-cell mesh
made this way: `--check FILE` compares the result with an existing mesh (same number of cells
and the same set of nodes).

Needs the gmsh Python module (see README.md).
"""

import argparse

import gmsh
import numpy as np


def nodes_and_cells():
    _, coordinates, _ = gmsh.model.mesh.getNodes()
    cells, _ = gmsh.model.mesh.getElementsByType(4)
    return np.unique(np.round(coordinates.reshape(-1, 3), 9), axis=0), len(cells)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--times", type=int, default=1)
    parser.add_argument("--check")
    args = parser.parse_args()

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(args.input)
    _, before = nodes_and_cells()
    for _ in range(args.times):
        gmsh.model.mesh.refine()
    nodes, after = nodes_and_cells()
    assert after == before * 8**args.times
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(args.output)
    print(f"wrote {args.output}: {before} -> {after} tetrahedra, {len(nodes)} nodes, "
          f"Gmsh {gmsh.option.getString('General.Version')}")
    if args.check:
        gmsh.clear()
        gmsh.open(args.check)
        other, count = nodes_and_cells()
        same = count == after and other.shape == nodes.shape and np.array_equal(other, nodes)
        verdict = "same number of cells and same nodes" if same else "DIFFERENT"
        print(f"check against {args.check}: {verdict}")
        assert same
    gmsh.finalize()


if __name__ == "__main__":
    main()
