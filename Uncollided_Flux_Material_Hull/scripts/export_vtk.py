#!/usr/bin/env python3
"""Converts flux files of the campaign to VTK files for VisIt.

usage: export_vtk.py {dogleg,chamber} [--out DIR]

Reads runs/<set>/ (the flux files behind the tables; their hashes are in
data/<set>_<commit>/meta.json) and writes to vtk/ (not tracked).

dogleg, for the meshes T2 and T3:

    dogleg_<mesh>_<strategy>.vtk   the cells with their own nodes (the flux is
        discontinuous): nodal flux `phi`, exact flux at the nodes `phi_exact`, and per cell
        the relative L2 error `cell_error`, the region (0 source region, 1 duct, 2 shield)
        and, for strategy C, the deviation of the scale factor `alpha_deviation` = |alpha - 1|
    dogleg_hull_<mesh>.vtk         the faces of the material hull: `kind` is 0 on the
        domain boundary, 1 between duct and shield, 2 around the source region; `plane` is
        0 for an interface and 1 to 6 for a boundary face on x = 0, x = 60, y = 0, y = 100,
        z = 0, z = 60

chamber, for one mesh (--mesh, h7 by default):

    chamber_<mesh>_<strategy>.vtk  as above, with `region` 1 chamber, 2 wall, 3 shield, 4 air
        and `cut` = 1 for a cell cut by the edge of a port's beam
    chamber_hull_<mesh>.vtk        the faces of the material hull: `kind` is 0 on the domain
        boundary, else 10 * (larger region) + (smaller region) of its two sides; `radius` is
        the distance of the face from the source

The hull is rebuilt here from the cells of the flux file: a face is kept when it has one
cell only or when its two cells are in different regions. OpenSn splits every kept face into
three triangles, so three times the number of faces written here must equal the number of
hull triangles in the log of the run; the script stops if it does not.
"""

import argparse
import json
import os

import numpy as np

import campaign_io as io
import kobayashi as kb
import target_chamber as tc

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def write_vtk(path, title, points, cells, cell_type, point_data, cell_data):
    """Legacy binary VTK file; cells is [n, k] point indices.

    cell_type is the VTK type of the cells of an unstructured grid, or None for a surface
    (polygonal data), which VisIt must be given as such to draw it as a surface.
    """
    n, k = cells.shape
    with open(path, "wb") as file:
        def text(line):
            file.write((line + "\n").encode())

        text("# vtk DataFile Version 3.0")
        text(title)
        text("BINARY")
        text("DATASET POLYDATA" if cell_type is None else "DATASET UNSTRUCTURED_GRID")
        text(f"POINTS {len(points)} double")
        file.write(points.astype(">f8").tobytes())
        text(f"\n{'POLYGONS' if cell_type is None else 'CELLS'} {n} {n * (k + 1)}")
        file.write(np.hstack([np.full((n, 1), k), cells]).astype(">i4").tobytes())
        if cell_type is not None:
            text(f"\nCELL_TYPES {n}")
            file.write(np.full(n, cell_type, dtype=">i4").tobytes())
        for kind, count, fields in (("POINT_DATA", len(points), point_data),
                                    ("CELL_DATA", n, cell_data)):
            if not fields:
                continue
            text(f"\n{kind} {count}")
            for name, values in fields.items():
                text(f"SCALARS {name} double 1")
                text("LOOKUP_TABLE default")
                file.write(np.asarray(values).astype(">f8").tobytes())
                text("")
    print("wrote", path)


def hull_faces(nodes, region):
    """Faces of the material hull of a tetrahedral mesh given by the nodes of its cells.

    Returns the vertices, the faces, and the regions on the two sides of each face (the
    larger one first; -1 stands for the exterior).
    """
    flat = np.round(nodes.reshape(-1, 3), 9)
    vertices, index = np.unique(flat, axis=0, return_inverse=True)
    tets = index.reshape(-1, 4)
    local = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    faces = np.sort(tets[:, local].reshape(-1, 3), axis=1)
    owner = np.repeat(np.arange(len(tets)), 4)
    unique, inverse, counts = np.unique(faces, axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.ravel()
    assert counts.max() <= 2
    # Regions on the two sides of each face; -1 stands for the exterior.
    first = np.full(len(unique), -1)
    second = np.full(len(unique), -1)
    order = np.argsort(inverse, kind="stable")
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    first[:] = region[owner[order[starts]]]
    paired = counts == 2
    second[paired] = region[owner[order[starts[paired] + 1]]]
    keep = first != second
    sides = np.sort(np.column_stack([first[keep], second[keep]]), axis=1)[:, ::-1]
    return vertices, unique[keep], sides


def check_hull(name, faces, log):
    if 3 * len(faces) != log["hull_triangles"]:
        raise RuntimeError(f"{name}: {len(faces)} hull faces here, but OpenSn reports "
                           f"{log['hull_triangles']} triangles (three per face)")


def alpha_deviation(prefix, ids):
    diagnostics = io.read_diagnostics(prefix + "_diagnostics.h5")
    deviation = np.zeros(len(ids))
    deviation[np.searchsorted(ids, diagnostics["cell ids 0"])] = np.abs(
        diagnostics["alpha 0"] - 1.0)
    return deviation


def exact_at_nodes(xyz, exact):
    radius = np.linalg.norm(xyz, axis=1)
    safe = np.where(radius[:, None] > 0.0, xyz, 1.0)
    return np.where(radius > 0.0, exact(safe), 0.0)


def export_dogleg(out, args):
    for mesh in ("T2", "T3"):
        for strategy in ("A", "C"):
            prefix = os.path.join(REPO, "runs", "dogleg", f"dogleg_{mesh}_{strategy}_np1_nt1")
            ids, nodes, phi, _, _ = io.read_flux(prefix + ".h5")
            phi = phi[:, :, 0]
            assert nodes.shape[1] == 4, "only tetrahedral meshes are exported"
            error, norm, _ = io.tet_error_terms(nodes, phi, kb.exact_flux)
            region = kb.regions(nodes.mean(axis=1))
            cell_data = {"cell_error": np.sqrt(error / norm), "region": region.astype(float)}
            if strategy == "C":
                cell_data["alpha_deviation"] = alpha_deviation(prefix, ids)
            xyz = nodes.reshape(-1, 3)
            write_vtk(os.path.join(out, f"dogleg_{mesh}_{strategy}.vtk"),
                      f"Dog-leg, mesh {mesh}, strategy {strategy}", xyz,
                      np.arange(len(xyz)).reshape(-1, 4), 10,
                      {"phi": phi.ravel(), "phi_exact": exact_at_nodes(xyz, kb.exact_flux)},
                      cell_data)

        vertices, faces, sides = hull_faces(nodes, region)
        check_hull(mesh, faces, io.read_log(prefix + ".log"))
        kind = np.where(sides[:, 1] == -1, 0, np.where(sides[:, 1] == 0, 2, 1))
        centers = vertices[faces].mean(axis=1)
        plane = np.zeros(len(faces))
        for number, (axis, value) in enumerate(
                [(0, 0.0), (0, 60.0), (1, 0.0), (1, 100.0), (2, 0.0), (2, 60.0)], start=1):
            plane[(kind == 0) & (np.abs(centers[:, axis] - value) < 1.0e-6)] = number
        assert np.all(plane[kind == 0] > 0)
        write_vtk(os.path.join(out, f"dogleg_hull_{mesh}.vtk"), f"Material hull, mesh {mesh}",
                  vertices, faces, None, {}, {"kind": kind.astype(float), "plane": plane})
        print(json.dumps({"mesh": mesh, "hull_faces": int(len(faces)),
                          "faces_on_domain_boundary": int((kind == 0).sum()),
                          "faces_between_duct_and_shield": int((kind == 1).sum()),
                          "faces_around_source_region": int((kind == 2).sum())}))


def export_chamber(out, args):
    mesh = args.mesh
    folder = os.path.join(REPO, "runs", "chamber")
    block = {value: key for key, value in tc.SIGMA_T.items()}
    # A on one rank; C and U (C without the conservation correction) on 16 ranks, or on 32
    # for a mesh that has no case on 16. U is left out when it was not run.
    for strategy, choices in (("A", (1,)), ("U", (16, 32)), ("C", (16, 32))):
        prefixes = [os.path.join(folder, f"chamber_{mesh}_{strategy}_np{ranks}_nt1")
                    for ranks in choices]
        prefix = next((p for p in prefixes if os.path.exists(p + ".h5")), None)
        if prefix is None:
            if strategy == "U":
                continue
            raise SystemExit(f"no flux file for chamber_{mesh}_{strategy}")
        ids, nodes, phi, sigma_t, _ = io.read_flux(prefix + ".h5")
        phi = phi[:, :, 0]
        error, norm, _ = io.tet_error_terms(nodes, phi, tc.exact_flux)
        region = np.array([block[value] for value in sigma_t[:, 0]])
        flat = nodes.reshape(-1, 3)
        length = np.maximum(np.linalg.norm(flat, axis=1), 1.0e-300)
        leave = np.clip(tc.port_exit_radius(flat / length[:, None]).reshape(-1, 4),
                        tc.R_CHAMBER, tc.R_SHIELD)
        cut = (np.ptp(leave, axis=1) > 1.0e-9) & (np.linalg.norm(nodes, axis=2).max(axis=1)
                                                  > tc.R_CHAMBER)
        cell_data = {"cell_error": np.sqrt(error / norm), "region": region.astype(float),
                     "cut": cut.astype(float)}
        if strategy == "C":
            cell_data["alpha_deviation"] = alpha_deviation(prefix, ids)
        write_vtk(os.path.join(out, f"chamber_{mesh}_{strategy}.vtk"),
                  f"Target chamber, mesh {mesh}, strategy {strategy}", flat,
                  np.arange(len(flat)).reshape(-1, 4), 10,
                  {"phi": phi.ravel(), "phi_exact": exact_at_nodes(flat, tc.exact_flux)},
                  cell_data)

    vertices, faces, sides = hull_faces(nodes, region)
    check_hull(mesh, faces, io.read_log(prefix + ".log"))
    kind = np.where(sides[:, 1] == -1, 0, 10 * sides[:, 0] + sides[:, 1])
    radius = np.linalg.norm(vertices[faces].mean(axis=1), axis=1)
    write_vtk(os.path.join(out, f"chamber_hull_{mesh}.vtk"), f"Material hull, mesh {mesh}",
              vertices, faces, None, {}, {"kind": kind.astype(float), "radius": radius})
    values, counts = np.unique(kind, return_counts=True)
    print(json.dumps({"mesh": mesh, "hull_faces": int(len(faces)),
                      "faces_by_kind": {int(v): int(c) for v, c in zip(values, counts)}}))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("problem", choices=["dogleg", "chamber"])
    parser.add_argument("--out", default=os.path.join(REPO, "vtk"))
    parser.add_argument("--mesh", default="h7")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    {"dogleg": export_dogleg, "chamber": export_chamber}[args.problem](args.out, args)


if __name__ == "__main__":
    main()
