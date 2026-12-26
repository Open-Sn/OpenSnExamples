"""Evaluation of OpenSn's piecewise-linear discontinuous solution on hexahedra, prisms and
polyhedra.

On a polyhedral cell OpenSn's basis functions are piecewise linear on the "side" tetrahedra
of the cell: one for every edge of every face, made of the two nodes of the edge, the
centroid of the face and the centroid of the cell (both centroids are the averages of their
nodes). The solution is linear on each side, with the nodal values at the two nodes, the
average of the face's nodal values at the face centroid and the average of the cell's nodal
values at the cell centroid. On a tetrahedron this is the linear function of the four nodal
values.

The cells of a flux file are given by their nodes in OpenSn's order: for a hexahedron the
bottom face then the top face, each counter-clockwise seen from the top; for a prism the
bottom triangle then the top triangle. The faces of a polyhedron are not in the flux file;
polyhedron_side_tetrahedra takes them from the mesh (campaign_io.read_foam_cells).
"""

import numpy as np

FACES = {
    4: [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]],
    6: [[0, 2, 1], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]],
    8: [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]],
}


def side_tetrahedra(nodes, phi):
    """Sides of the cells: nodes [cells, sides, 4, 3] and values [cells, sides, 4].

    nodes is [cells, n, 3] and phi [cells, n], with n = 4, 6 or 8 nodes per cell.
    """
    faces = FACES[nodes.shape[1]]
    cell_center = nodes.mean(axis=1)
    cell_value = phi.mean(axis=1)
    side_nodes, side_values = [], []
    for face in faces:
        face_center = nodes[:, face].mean(axis=1)
        face_value = phi[:, face].mean(axis=1)
        # The faces of a flux file's cell must be planar for this decomposition to be valid.
        normal = np.cross(nodes[:, face[1]] - nodes[:, face[0]],
                          nodes[:, face[2]] - nodes[:, face[0]])
        offset = np.einsum("cd,cnd->cn", normal, nodes[:, face] - nodes[:, face[:1]])
        scale = np.linalg.norm(normal, axis=1)[:, None] * np.ptp(nodes, axis=(1, 2))[:, None]
        assert np.all(np.abs(offset) <= 1.0e-9 * scale), "a face is not planar"
        for a, b in zip(face, face[1:] + face[:1]):
            side_nodes.append(np.stack([nodes[:, a], nodes[:, b], face_center, cell_center], 1))
            side_values.append(np.stack([phi[:, a], phi[:, b], face_value, cell_value], 1))
    side_nodes = np.stack(side_nodes, axis=1)
    side_values = np.stack(side_values, axis=1)
    volume = np.abs(np.linalg.det(side_nodes[:, :, 1:] - side_nodes[:, :, :1])) / 6.0
    cell_volume = volume.sum(axis=1)
    assert np.all(cell_volume > 0.0)
    return side_nodes, side_values


def polyhedron_side_tetrahedra(nodes, phi, faces):
    """Sides of one cell of any shape, given by its faces: nodes [4, 3] and values [4] of each.

    nodes is [n, 3] and phi [n], the n nodes of the cell; faces is a list of faces, each the
    local indices of its nodes in order around the face. Unlike side_tetrahedra, it needs no
    known node order and no planar face, as OpenSn's basis on a polyhedron.
    """
    cell_center, cell_value = nodes.mean(axis=0), phi.mean()
    side_nodes, side_values = [], []
    for face in faces:
        face = np.asarray(face)
        face_center, face_value = nodes[face].mean(axis=0), phi[face].mean()
        following = np.roll(face, -1)
        count = len(face)
        side_nodes.append(np.stack([nodes[face], nodes[following],
                                    np.broadcast_to(face_center, (count, 3)),
                                    np.broadcast_to(cell_center, (count, 3))], axis=1))
        side_values.append(np.stack([phi[face], phi[following], np.full(count, face_value),
                                     np.full(count, cell_value)], axis=1))
    return np.concatenate(side_nodes), np.concatenate(side_values)


def evaluate(nodes, phi, points):
    """Value of the solution at each point [m, 3]; NaN for a point in no cell."""
    if nodes.shape[1] == 4:  # a tetrahedron is its own single side
        side_nodes, side_values = nodes[:, None], phi[:, None]
    else:
        side_nodes, side_values = side_tetrahedra(nodes, phi)
    lower, upper = nodes.min(axis=1), nodes.max(axis=1)
    values = np.full(len(points), np.nan)
    for index, point in enumerate(points):
        candidates = np.flatnonzero(np.all((lower <= point) & (point <= upper), axis=1))
        tets = side_nodes[candidates].reshape(-1, 4, 3)
        edges = np.swapaxes(tets[:, 1:] - tets[:, :1], 1, 2)
        weights = np.linalg.solve(edges, (point - tets[:, 0])[:, :, None])[:, :, 0]
        weights = np.column_stack([1.0 - weights.sum(axis=1), weights])
        inside = np.argmax(weights.min(axis=1))
        if weights[inside].min() >= -1.0e-10:
            values[index] = weights[inside] @ side_values[candidates].reshape(-1, 4)[inside]
    return values
