#!/usr/bin/env python3
"""Refines a tetrahedral Gmsh mesh uniformly: every tetrahedron is cut into eight.

usage: refine_mesh.py INPUT.msh OUTPUT.msh

The blocks are kept. Needs the gmsh Python module.
"""

import sys

import gmsh


def main():
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(sys.argv[1])
    gmsh.model.mesh.refine()
    cells, _ = gmsh.model.mesh.getElementsByType(4)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(sys.argv[2])
    gmsh.finalize()
    print(f"{len(cells)} tetrahedra")


if __name__ == "__main__":
    main()
