"""Readers of the files that OpenSn writes for a case of the campaign."""

import hashlib
import os
import re

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TET_RULE_8 = np.loadtxt(os.path.join(HERE, "tet_rule_degree8.txt"), delimiter=",")
PHASES = ["Material hull", "Cell ordering", "Ray tracing", "Conservation correction",
          "Bulk sweep", "Image sources", "Balance and moments", "Output"]
LOG_PATTERNS = [
    ("alpha_min", r"Smallest scale factor alpha\s+= ([0-9.eE+-]+)", float),
    ("alpha_max", r"Largest scale factor alpha\s+= ([0-9.eE+-]+)", float),
    ("max_cell_residual_logged", r"Largest cell balance residual\s+= ([0-9.eE+-]+)", float),
    ("removal_rate", r"Removal rate\s+= ([0-9.eE+-]+)", float),
    ("production_rate", r"Production rate\s+= ([0-9.eE+-]+)", float),
    ("outflow_rate", r"Out-flow rate\s+= ([0-9.eE+-]+)", float),
    ("conservation_error", r"Conservation error\s+= ([0-9.eE+-]+)", float),
    ("hull_triangles", r"Material hull: (\d+) triangles", int),
    ("hull_build_seconds", r"Material hull: .* built in ([0-9.eE+-]+) s", float),
    ("traced_cells", r"Conservation correction of (\d+) cells", int),
    ("cells_corrected_above_1_percent", r"Near-source consistency: (\d+) / \d+ cells", int),
    ("exact_neighbor_cells", r"Exact near-source leakage: (\d+) neighbor cells", int),
    ("leakage_fallback_pairs", r"Pairs whose outgoing faces share source = (\d+)", int),
    ("cell_walk_edge_paths", r"Cell-walk ray tracing: (\d+) paths", int),
    ("hull_retraced_paths", r"Material-hull ray tracing: (\d+) paths", int),
    ("peak_memory_gb", r"Total peak host memory usage: ([0-9.eE+-]+) GB", float),
    ("opensn_version", r"OpenSn version (\S+)", str),
    ("solver_execute_seconds", r"SolverExecuteSeconds=([0-9.eE+-]+)", float),
]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as file:
        for block in iter(lambda: file.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def read_log(path):
    """Phase times, conservation report and memory of a run, from its log."""
    text = open(path).read()
    result = {"phase_times": {}}
    for phase in PHASES:
        match = re.search(rf"{phase}\s+= ([0-9.eE+-]+)", text)
        result["phase_times"][phase] = float(match.group(1)) if match else None
    for key, pattern, convert in LOG_PATTERNS:
        match = re.search(pattern, text)
        result[key] = convert(match.group(1)) if match else None
    # Time before the solver starts (mesh, partition, problem set-up), 0.1 s resolution.
    match = re.search(r"(\d+):(\d+):([0-9.]+) Starting solver execution", text)
    if match:
        result["setup_seconds"] = (3600 * int(match.group(1)) + 60 * int(match.group(2))
                                   + float(match.group(3)))
    return result


def read_flux(path):
    """Cells of a flux file in the order of their ids.

    Returns ids [cells], nodes [cells, n, 3], phi [cells, n, groups], sigma_t [cells, groups]
    and the attributes of the file. All cells must have the same number of nodes n.
    """
    with h5py.File(path, "r") as file:
        ids = file["cell ids"][()]
        counts = file["cell node counts"][()].astype(int)
        attributes = {key: float(value) for key, value in file.attrs.items()}
        groups = int(attributes["num groups"])
        n = int(counts[0])
        if not np.all(counts == n):
            raise ValueError("cells with different numbers of nodes")
        xyz = np.stack([file["nodes x"][()], file["nodes y"][()], file["nodes z"][()]], 1)
        # The moment-0 fluxes are stored node by node, with the groups of a node together.
        phi = file["0,0"][()].reshape(len(ids), n, groups)
        sigma_t = file["cell sigma_t"][()].reshape(len(ids), groups)
    order = np.argsort(ids)
    return ids[order], xyz.reshape(len(ids), n, 3)[order], phi[order], sigma_t[order], attributes


def read_flux_any(path):
    """As read_flux for a mesh whose cells have different numbers of nodes: flat arrays.

    Returns ids, node counts, node coordinates [nodes, 3] and nodal fluxes [nodes, groups],
    with the nodes of the cells in the order of the cell ids.
    """
    with h5py.File(path, "r") as file:
        ids = file["cell ids"][()]
        counts = file["cell node counts"][()].astype(int)
        groups = int(file.attrs["num groups"])
        xyz = np.stack([file["nodes x"][()], file["nodes y"][()], file["nodes z"][()]], 1)
        phi = file["0,0"][()].reshape(-1, groups)
    order = np.argsort(ids)
    start = np.concatenate([[0], np.cumsum(counts)[:-1]])
    index = np.repeat(start[order], counts[order]) + (
        np.arange(counts.sum()) - np.repeat(np.cumsum(counts[order]) - counts[order],
                                            counts[order]))
    return ids[order], counts[order], xyz[index], phi[index]


def _foam_list(path):
    """Count and body of the list of an ASCII OpenFOAM file, without its header and comments."""
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    text = text[text.index("}", text.index("FoamFile")) + 1:]
    match = re.search(r"(\d+)\s*\(", text)
    return int(match.group(1)), text[match.end():text.rindex(")")]


def read_foam_cells(folder):
    """Cells of an ASCII OpenFOAM polyMesh (folder holds points, faces, owner, neighbour) as
    OpenSn reads them (framework/mesh/io/foam_io.cc): cell c is cell c of the mesh, its faces
    are those it owns, then those it neighbours, and its nodes are its vertices in increasing
    order, as a flux file gives them.

    Returns the points [vertices, 3], and for each cell its vertex ids [n] and its faces, each
    the vertex ids in order around the face.
    """
    count, body = _foam_list(os.path.join(folder, "points"))
    points = np.array([p.split() for p in re.findall(r"\(([^()]*)\)", body)], dtype=float)
    assert len(points) == count
    count, body = _foam_list(os.path.join(folder, "faces"))
    faces = [[int(v) for v in face.split()] for face in re.findall(r"\d+\s*\(([^()]*)\)", body)]
    assert len(faces) == count
    count, body = _foam_list(os.path.join(folder, "owner"))
    owner = np.array(body.split(), dtype=int)
    assert len(owner) == count == len(faces)
    count, body = _foam_list(os.path.join(folder, "neighbour"))
    neighbour = np.array(body.split(), dtype=int)
    assert len(neighbour) == count
    cell_faces = [[] for _ in range(int(owner.max()) + 1)]
    for face, cell in enumerate(owner):
        cell_faces[cell].append(faces[face])
    for face, cell in enumerate(neighbour):
        cell_faces[cell].append(faces[face][::-1])
    cell_vertices = [np.unique(np.concatenate(cell)) for cell in cell_faces]
    return points, cell_vertices, cell_faces


def ordered_flux_sha256(path):
    """SHA-256 of the cells, nodes and fluxes of a flux file in the order of the cell ids.

    Two runs of a case on different numbers of ranks write their cells in different orders;
    they give the same flux, bit for bit, when this hash is the same.
    """
    digest = hashlib.sha256()
    for array in read_flux_any(path):
        digest.update(np.ascontiguousarray(array).tobytes())
    return digest.hexdigest()


def read_diagnostics(path):
    """Datasets of a diagnostics file. A run without the conservation correction (strategy U)
    writes no scale factors and no residuals: they are returned empty."""
    with h5py.File(path, "r") as file:
        found = {name: file[name][()] for name in file.keys()}
    for name in ("alpha 0", "balance residual 0", "bulk balance residual 0"):
        found.setdefault(name, np.zeros(0))
    for name in ("cell ids 0", "bulk cell ids 0"):
        found.setdefault(name, np.zeros(0, dtype=np.int64))
    return found


def largest(values):
    """Largest absolute value, or None when there is none."""
    return float(np.abs(values).max()) if len(values) else None


def tet_error_terms(nodes, phi, exact, rule=TET_RULE_8):
    """Squared L2 error, squared L2 norm of the exact flux and volume of each tetrahedron.

    nodes is [cells, 4, 3], phi [cells, 4] and exact a function of points [m, 3]. The
    numerical flux is linear, so it is evaluated exactly at the points of the rule.
    """
    volume6 = np.abs(np.linalg.det(nodes[:, 1:, :] - nodes[:, :1, :]))
    squared_error = np.zeros(len(nodes))
    squared_norm = np.zeros(len(nodes))
    for x, y, z, weight in rule:
        barycentric = np.array([1.0 - x - y - z, x, y, z])
        value = exact(np.einsum("i,cid->cd", barycentric, nodes))
        squared_error += weight * volume6 * (phi @ barycentric - value) ** 2
        squared_norm += weight * volume6 * value**2
    return squared_error, squared_norm, volume6 / 6.0


def split_tetrahedra(nodes, phi):
    """Each tetrahedron cut into eight at the middles of its edges; a linear function keeps
    its values. Used to check how much an error norm depends on the quadrature rule."""
    middle = {}
    for a in range(4):
        for b in range(a + 1, 4):
            middle[(a, b)] = (0.5 * (nodes[:, a] + nodes[:, b]), 0.5 * (phi[:, a] + phi[:, b]))
    corner = {a: (nodes[:, a], phi[:, a]) for a in range(4)}

    def m(a, b):
        return middle[(min(a, b), max(a, b))]

    pieces = [[corner[0], m(0, 1), m(0, 2), m(0, 3)], [corner[1], m(0, 1), m(1, 2), m(1, 3)],
              [corner[2], m(0, 2), m(1, 2), m(2, 3)], [corner[3], m(0, 3), m(1, 3), m(2, 3)],
              [m(0, 1), m(0, 2), m(0, 3), m(1, 3)], [m(0, 1), m(0, 2), m(1, 2), m(1, 3)],
              [m(0, 2), m(0, 3), m(1, 3), m(2, 3)], [m(0, 2), m(1, 2), m(1, 3), m(2, 3)]]
    new_nodes = np.stack([np.stack([v[0] for v in piece], axis=1) for piece in pieces], axis=1)
    new_phi = np.stack([np.stack([v[1] for v in piece], axis=1) for piece in pieces], axis=1)
    volume = np.abs(np.linalg.det(new_nodes[:, :, 1:] - new_nodes[:, :, :1])).sum(axis=1)
    assert np.allclose(volume, np.abs(np.linalg.det(nodes[:, 1:] - nodes[:, :1])), rtol=1e-10)
    return new_nodes.reshape(-1, 4, 3), new_phi.reshape(-1, 4)
