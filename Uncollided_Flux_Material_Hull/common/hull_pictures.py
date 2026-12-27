"""Pictures of the material hull (matplotlib) and VTK files for the maps of visit_maps.py."""

import os

import numpy as np
from matplotlib.colors import to_rgb
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import opensn_output as output
import plot_style as style

BLUE, ORANGE, DARK, GRAY = "#2a78d6", "#eb6834", "#a53d14", "#898781"


def hull_faces(nodes, region):
    """Faces of the material hull of a tetrahedral mesh, given by its nodes [cells, 4, 3] and the
    region of each cell: the faces with one cell or with two cells of different regions.

    Returns the points, the faces [f, 3] and the regions on their two sides [f, 2], the larger
    one first; -1 stands for the outside.
    """
    points, index = np.unique(np.round(nodes.reshape(-1, 3), 9), axis=0, return_inverse=True)
    local = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    faces = np.sort(index.reshape(-1, 4)[:, local].reshape(-1, 3), axis=1)
    owner = np.repeat(region, 4)
    order = np.lexsort(faces.T)
    faces, owner = faces[order], owner[order]
    first = np.append(True, np.any(faces[1:] != faces[:-1], axis=1))
    start = np.flatnonzero(first)
    paired = np.diff(np.append(start, len(faces))) == 2
    other = np.full(len(start), -1)
    other[paired] = owner[start[paired] + 1]
    sides = np.sort(np.column_stack([owner[start], other]), axis=1)[:, ::-1]
    keep = sides[:, 0] != sides[:, 1]
    return points, faces[start[keep]], sides[keep]


def draw_hull(problem, name, triangles, layers, view, width, shade=0.0, zoom=1.0, fade=None,
              dpi=250):
    """Draws triangles [f, 3, 3] with transparency and saves the cropped image.

    layers lists (mask, color, opacity, edge opacity, edge width). view is the elevation and the
    azimuth in degrees. shade darkens a face as it turns away from the viewer; fade multiplies
    the opacity of each face.
    """
    face_colors, edge_colors = np.zeros((len(triangles), 4)), np.zeros((len(triangles), 4))
    widths, drawn = np.zeros(len(triangles)), np.zeros(len(triangles), dtype=bool)
    for mask, color, opacity, edge_opacity, edge_width in layers:
        rgb = np.array(to_rgb(color))
        face_colors[mask], edge_colors[mask] = (*rgb, opacity), (*(0.6 * rgb), edge_opacity)
        widths[mask], drawn[mask] = edge_width, True
    if shade > 0.0:
        elevation, azimuth = np.radians(view)
        toward = np.array([np.cos(elevation) * np.cos(azimuth),
                           np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
        normal = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        face_colors[:, :3] *= (1.0 - shade * (1.0 - np.abs(normal @ toward)))[:, None]
    if fade is not None:
        face_colors[:, 3] *= fade
        edge_colors[:, 3] *= fade
    triangles = triangles[drawn]

    figure = style.plt.figure(figsize=(width, width), dpi=dpi)
    axis = figure.add_subplot(projection="3d", proj_type="ortho")
    axis.add_collection3d(Poly3DCollection(triangles, facecolors=face_colors[drawn],
                                           edgecolors=edge_colors[drawn],
                                           linewidths=widths[drawn]))
    low, high = triangles.min(axis=(0, 1)), triangles.max(axis=(0, 1))
    axis.set(xlim=(low[0], high[0]), ylim=(low[1], high[1]), zlim=(low[2], high[2]))
    axis.set_box_aspect(high - low, zoom=zoom)
    axis.view_init(elev=view[0], azim=view[1])
    axis.set_axis_off()
    figure.subplots_adjust(0, 0, 1, 1)
    figure.canvas.draw()
    image = np.asarray(figure.canvas.buffer_rgba()).copy()
    style.plt.close(figure)
    ink, pad = np.any(image[:, :, :3] < 250, axis=2), dpi // 20
    rows, columns = np.flatnonzero(ink.any(axis=1)), np.flatnonzero(ink.any(axis=0))
    image = image[max(rows[0] - pad, 0):rows[-1] + pad, max(columns[0] - pad, 0):columns[-1] + pad]
    path = os.path.join(output.folder(problem, "figures"), name + ".png")
    style.plt.imsave(path, image, dpi=dpi)
    print("wrote", path)


def write_vtk(problem, name, flux, fields):
    """Legacy VTK file of a tetrahedral mesh with values per cell, in the folder vtk."""
    path, cells = os.path.join(output.folder(problem, "vtk"), name + ".vtk"), len(flux)
    with open(path, "wb") as file:
        file.write(f"# vtk DataFile Version 3.0\n{name}\nBINARY\nDATASET UNSTRUCTURED_GRID\n"
                   f"POINTS {len(flux.nodes)} double\n".encode())
        file.write(flux.nodes.astype(">f8").tobytes())
        file.write(f"\nCELLS {cells} {5 * cells}\n".encode())
        numbers = np.arange(4 * cells).reshape(-1, 4)
        file.write(np.column_stack([np.full(cells, 4), numbers]).astype(">i4").tobytes())
        file.write(f"\nCELL_TYPES {cells}\n".encode())
        file.write(np.full(cells, 10, dtype=">i4").tobytes())
        file.write(f"\nCELL_DATA {cells}\n".encode())
        for field, values in fields.items():
            file.write(f"SCALARS {field} double 1\nLOOKUP_TABLE default\n".encode())
            file.write(values.astype(">f8").tobytes() + b"\n")
    print("wrote", path)


def error_map(problem, name, prefix, exact, corrected=False):
    """VTK file of the relative L2 error of each cell and, with the correction, of the change of
    its scale |alpha - 1|."""
    flux = output.Flux(prefix)
    error, norm = output.cell_errors(flux, exact)
    fields = {"cell_error": np.sqrt(error / norm)}
    if corrected:
        fields["scale_change"] = np.abs(output.scale_factors(prefix, flux) - 1.0)
    write_vtk(problem, name, flux, fields)
