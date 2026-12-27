"""Reads what OpenSn writes for a case (flux file, diagnostics file, log) and computes the
relative L2 error of the uncollided flux against an exact solution."""

import concurrent.futures
import copy
import glob
import os
import re
import statistics

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUTPUT = os.environ.get("HULL_OUTPUT", os.path.dirname(HERE))  # as in run_case.sh
# Quadrature of degree 8 on the unit tetrahedron: x, y, z, weight; the weights sum to 1/6.
TET_RULE = np.loadtxt(os.path.join(HERE, "tet_rule_degree8.txt"), delimiter=",")
# Faces of a cell with 4, 6 or 8 nodes in the node order of OpenSn.
FACES = {
    4: [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]],
    6: [[0, 2, 1], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]],
    8: [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]],
}


def in_parallel(function, items):
    """[function(item) for item in items], computed by eight processes."""
    with concurrent.futures.ProcessPoolExecutor(8) as pool:
        return list(pool.map(function, items))


def folder(problem, name):
    """Folder `name` (runs, figures, vtk) of a problem, made if needed."""
    path = os.path.join(OUTPUT, problem, name)
    os.makedirs(path, exist_ok=True)
    return path


# ----------------------------------------------------------------------------------------
# Logs


def logs(prefix):
    """Texts of the logs of a case: its first run and its repetitions."""
    paths = [prefix + ".log"] + sorted(glob.glob(glob.escape(prefix) + ".[0-9]*.log"))
    texts = [open(path).read() for path in paths if os.path.exists(path)]
    return [text for text in texts if re.search(r"^RunDone", text, re.M)]


def log_value(prefix, label):
    """Mean over the runs of a case of the number that follows `label` in the log, or None."""
    found = [re.findall(re.escape(label) + r"\s*=\s*([-+0-9.eE]+)", text)
             for text in logs(prefix)]
    values = [float(matches[-1]) for matches in found if matches]
    return statistics.fmean(values) if values else None


def find(problem, name, ranks=(1,), threads=1):
    """Prefix of the files of the first complete run of a case on one of these numbers of
    processes, or None."""
    for count in ranks:
        prefix = os.path.join(folder(problem, "runs"), f"{name}_np{count}_nt{threads}")
        if logs(prefix):
            return prefix
    return None


def solver_seconds(prefix):
    """Mean wall time of solver.Execute() over the runs of a case, or None."""
    return log_value(prefix, "SolverExecuteSeconds") if prefix else None


def imbalance(prefix):
    """Global imbalance of a case as a fraction of the source strength, or None."""
    return f"{abs(log_value(prefix, 'Conservation error')):.1e}" if prefix else None


def hull_triangles(prefix):
    return int(re.search(r"Material hull: (\d+) triangles", logs(prefix)[0]).group(1))


# ----------------------------------------------------------------------------------------
# Flux files


def number_of_cells(prefix):
    with h5py.File(prefix + ".h5", "r") as file:
        return len(file["cell ids"])


class Flux:
    """Uncollided flux of a one-group case, with the cells in the order of their ids.

    counts [cells] is the number of nodes of each cell; nodes [n, 3] and phi [n] list the
    nodes cell after cell; sigma_t [cells] is the total cross section.
    """

    def __init__(self, prefix):
        with h5py.File(prefix + ".h5", "r") as file:
            ids = file["cell ids"][()]
            counts = file["cell node counts"][()].astype(int)
            nodes = np.stack([file[f"nodes {axis}"][()] for axis in "xyz"], 1)
            phi = file["0,0"][()]
            sigma_t = file["cell sigma_t"][()]
        order = np.argsort(ids)
        start = np.cumsum(counts) - counts
        self.ids, self.counts, self.sigma_t = ids[order], counts[order], sigma_t[order]
        index = np.repeat(start[order] - (np.cumsum(self.counts) - self.counts), self.counts)
        index += np.arange(len(phi))
        self.nodes, self.phi = nodes[index], phi[index]
        self.start = np.cumsum(self.counts) - self.counts

    def __len__(self):
        return len(self.ids)

    def subset(self, cells):
        """The flux on the cells of a mask only."""
        part, keep = copy.copy(self), np.repeat(cells, self.counts)
        part.ids, part.counts, part.sigma_t = self.ids[cells], self.counts[cells], \
            self.sigma_t[cells]
        part.nodes, part.phi = self.nodes[keep], self.phi[keep]
        part.start = np.cumsum(part.counts) - part.counts
        return part

    def per_cell(self, values):
        """values [n, ...] of the nodes as [cells, nodes per cell, ...]; one cell type only."""
        return values.reshape(len(self), self.counts[0], *values.shape[1:])

    def centroids(self):
        """Mean of the nodes of each cell."""
        return np.add.reduceat(self.nodes, self.start) / self.counts[:, None]


def scale_factors(prefix, flux):
    """Scale factor of the conservation correction of each cell; 1 in a cell without one."""
    alpha = np.ones(len(flux))
    with h5py.File(prefix + "_diagnostics.h5", "r") as file:
        alpha[np.searchsorted(flux.ids, file["cell ids 0"][()])] = file["alpha 0"][()]
    return alpha


# ----------------------------------------------------------------------------------------
# Errors
#
# OpenSn's flux is linear on a tetrahedron. On any other cell it is linear on the "sides" of
# the cell: the tetrahedra made of an edge of a face, the center of the face and the center of
# the cell. A center is the mean of its nodes, and the flux there is the mean of their values.


def sides(nodes, phi, faces):
    """Sides of cells of one type: nodes [cells, s, 4, 3] and fluxes [cells, s, 4]."""
    if nodes.shape[1] == 4:
        return nodes[:, None], phi[:, None]
    side_nodes, side_phi = [], []
    for face in faces:
        for a, b in zip(face, np.roll(face, -1)):
            side_nodes.append(np.stack([nodes[:, a], nodes[:, b], nodes[:, face].mean(axis=1),
                                        nodes.mean(axis=1)], axis=1))
            side_phi.append(np.stack([phi[:, a], phi[:, b], phi[:, face].mean(axis=1),
                                      phi.mean(axis=1)], axis=1))
    return np.stack(side_nodes, axis=1), np.stack(side_phi, axis=1)


def integrate(nodes, phi, faces, exact):
    side_nodes, side_phi = sides(nodes, phi, faces)
    volume6 = np.abs(np.linalg.det(side_nodes[:, :, 1:] - side_nodes[:, :, :1]))
    error, norm = np.zeros(len(nodes)), np.zeros(len(nodes))
    for x, y, z, weight in TET_RULE:
        barycentric = np.array([1.0 - x - y - z, x, y, z])
        points = np.einsum("i,csid->csd", barycentric, side_nodes)
        value = exact(points.reshape(-1, 3)).reshape(volume6.shape)
        error += weight * (volume6 * (side_phi @ barycentric - value) ** 2).sum(axis=1)
        norm += weight * (volume6 * value**2).sum(axis=1)
    return error, norm


def cell_errors(flux, exact, cell_faces=None):
    """Integrals over each cell of (phi - exact)^2 and of exact^2.

    exact is a function of points [n, 3]. A mesh of polyhedra needs cell_faces, the faces of
    each cell as local node numbers (meshes.read_foam_cells).
    """
    if cell_faces is not None:
        # Every side is integrated as a tetrahedron, and the sides of each cell are summed.
        parts = [slice(start, start + count) for start, count in zip(flux.start, flux.counts)]
        cut = [sides(flux.nodes[None, part], flux.phi[None, part], faces)
               for part, faces in zip(parts, cell_faces)]
        owner = np.repeat(np.arange(len(flux)), [phi.shape[1] for _, phi in cut])
        nodes = np.concatenate([nodes[0] for nodes, _ in cut])
        phi = np.concatenate([phi[0] for _, phi in cut])
        return [np.bincount(owner, values) for values in integrate(nodes, phi, None, exact)]
    error, norm = np.zeros(len(flux)), np.zeros(len(flux))
    nodes, phi = flux.per_cell(flux.nodes), flux.per_cell(flux.phi)
    for start in range(0, len(flux), 20000):  # in pieces, to limit the memory
        part = slice(start, start + 20000)
        error[part], norm[part] = integrate(nodes[part], phi[part], FACES[nodes.shape[1]], exact)
    return error, norm


def relative_error(error, norm, cells):
    """Relative L2 error over the selected cells."""
    return float(np.sqrt(error[cells].sum() / norm[cells].sum()))


def evaluate(flux, points):
    """Flux at points [m, 3] on a tetrahedral mesh; NaN for a point outside the mesh."""
    nodes, phi = flux.per_cell(flux.nodes), flux.per_cell(flux.phi)
    lower, upper = nodes.min(axis=1), nodes.max(axis=1)
    values = np.full(len(points), np.nan)
    for index, point in enumerate(points):
        near = np.flatnonzero(np.all((lower <= point) & (point <= upper), axis=1))
        edges = np.swapaxes(nodes[near, 1:] - nodes[near, :1], 1, 2)
        weights = np.linalg.solve(edges, (point - nodes[near, 0])[:, :, None])[:, :, 0]
        weights = np.column_stack([1.0 - weights.sum(axis=1), weights])
        inside = np.argmax(weights.min(axis=1))
        if weights[inside].min() >= -1.0e-10:
            values[index] = weights[inside] @ phi[near[inside]]
    return values


# ----------------------------------------------------------------------------------------
# Tables


def table(title, header, rows):
    """Prints a table in Markdown; None is shown as a dash."""
    rows = [["-" if value is None else str(value) for value in row] for row in rows]
    widths = [max(len(row[n]) for row in [header] + rows) for n in range(len(header))]
    print(f"\n{title}\n")
    for row in [header, ["-" * width for width in widths]] + rows:
        print("| " + " | ".join(value.rjust(width) for value, width in zip(row, widths)) + " |")


def percent(value):
    return None if value is None else f"{100.0 * value:.3g}"


def seconds(value):
    return None if value is None else f"{value:.3f}" if value < 1.0 else f"{value:.2f}"
