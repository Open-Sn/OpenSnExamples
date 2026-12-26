"""VisIt pictures of the real Kobayashi problem 3 runs (kobayashi3_real.py with vtu=1), in the style
of the VisIt figures of ../scripts/visit_figures.py (white background,
upright Times, colour bar on the right without title, log scale), light theme only.

Run headless with VisIt 3.5.0 (module load visit/3.5.0):

    visit -nowin -cli -s kobayashi_visit_figures.py --pvtu RUN_uncollided.pvtu --name NAME \
          [--out FOLDER] [--min 1e-6] [--max 1e1] [--views planes cutaway] \
          [--collided | --minus OTHER.pvtu]

--pvtu is a file written by kobayashi3_real.py (array phi_g000_m00, the scalar flux at the nodes
of each cell). With --collided (a case ii _total.pvtu), the picture is of the collided flux
phi_g000_m00 - uncollided_phi_g000_m00, node by node. With --minus OTHER.pvtu, of the difference
to another file's flux interpolated by position (pos_cmfe; it smears the jumps between cells, so
--collided is preferred). Writes to --out:

    NAME_z5.png, NAME_z35.png, NAME_x35.png   the flux on the planes z = 5, z = 35 and x = 35 cm,
        log colour scale [--min, --max] (the same for every picture of a set, so that pictures
        side by side compare), black isolines at every decade, white outline of the duct and
        dashed-free outline of the source cube
    NAME_cutaway.png   the octant seen from above the reflecting planes x = 0 and y = 0, with the
        block {x < 35, z > 5} cut away: the cut face z = 5 goes through the axes of legs 1 and 2
        of the duct, the cut face x = 35 through the axes of legs 3 and 4 (white outline of the
        duct and of the source on the cut faces); isolines at every decade

Sizes: the planes at 1100 x 1350 (z planes; 1500 x 900 for x = 35), close to the paper's dog-leg
maps (1100 x 1500, printed at 0.49 \\linewidth); the cutaway at 1800 x 1500. The isolines of the
planes are drawn from the flux resampled on a 0.1 cm grid (the finite-element flux jumps between
cells, and isolines drawn cell by cell break up).
"""

import argparse
import math
import os
import sys

import visit

VAR = "phi_g000_m00"
DUCT = [((0.0, 10.0, 0.0), (10.0, 50.0, 10.0)), ((0.0, 50.0, 0.0), (30.0, 60.0, 10.0)),
        ((30.0, 50.0, 0.0), (40.0, 60.0, 30.0)), ((30.0, 50.0, 30.0), (40.0, 100.0, 40.0))]
SOURCE = ((0.0, 0.0, 0.0), (10.0, 10.0, 10.0))
INK = (11, 11, 11, 255)
WHITE = (255, 255, 255, 255)
SOURCE_COLOUR = (237, 161, 0, 255)  # paper_style.YELLOW
# Planes: name, axis index, value, window (2-D), image size; 2-D axes of the projected slice.
PLANES = [("z5", 2, 5.0, (0.0, 60.0, 0.0, 100.0), (1100, 1350), (0, 1)),
          ("z35", 2, 35.0, (0.0, 60.0, 0.0, 100.0), (1100, 1350), (0, 1)),
          ("x35", 0, 35.0, (0.0, 100.0, 0.0, 60.0), (1500, 900), (1, 2))]
AXIS_TITLES = ("x (cm)", "y (cm)", "z (cm)")


def parse_arguments():
    parser = argparse.ArgumentParser(prog="kobayashi_visit_figures.py")
    parser.add_argument("--pvtu", required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--out", default=".")
    parser.add_argument("--min", type=float, default=1.0e-6)
    parser.add_argument("--max", type=float, default=1.0e1)
    parser.add_argument("--views", nargs="+", default=["planes", "cutaway"])
    parser.add_argument("--minus", default=None)
    parser.add_argument("--collided", action="store_true",
                        help="draw phi_g000_m00 - uncollided_phi_g000_m00 of the same file (a "
                             "_total.pvtu of kobayashi3_real.py): the collided flux")
    args, _ = parser.parse_known_args(list(visit.Argv()))
    return args


def reset(two_d, titles=("x (cm)", "y (cm)")):
    visit.DeleteAllPlots()
    for name in visit.GetAnnotationObjectNames():
        visit.GetAnnotationObject(name).Delete()
    annotation = visit.AnnotationAttributes()
    annotation.userInfoFlag = 0
    annotation.databaseInfoFlag = 0
    annotation.timeInfoFlag = 0
    annotation.backgroundColor = WHITE
    annotation.foregroundColor = INK
    annotation.backgroundMode = annotation.Solid
    annotation.axes3D.visible = 0
    annotation.axes3D.bboxFlag = 0
    annotation.axes3D.triadFlag = 0 if two_d else 1
    annotation.axes2D.visible = 1 if two_d else 0
    annotation.axes2D.xAxis.title.userTitle = 1
    annotation.axes2D.xAxis.title.title = titles[0]
    annotation.axes2D.xAxis.title.userUnits = 1
    annotation.axes2D.xAxis.title.units = ""
    annotation.axes2D.yAxis.title.userTitle = 1
    annotation.axes2D.yAxis.title.title = titles[1]
    annotation.axes2D.yAxis.title.userUnits = 1
    annotation.axes2D.yAxis.title.units = ""
    for axis in (annotation.axes2D.xAxis, annotation.axes2D.yAxis):
        for text in (axis.label, axis.title):
            text.font.scale = 1.6
            text.font.font = text.font.Times
            text.font.bold = 0
            text.font.italic = 0
    visit.SetAnnotationAttributes(annotation)


def save(out, name, width, height):
    attributes = visit.SaveWindowAttributes()
    attributes.outputToCurrentDirectory = 0
    attributes.outputDirectory = out
    attributes.fileName = name
    attributes.family = 0
    attributes.format = attributes.PNG
    attributes.width = width
    attributes.height = height
    attributes.resConstraint = attributes.NoConstraint
    attributes.screenCapture = 0
    visit.SetSaveWindowAttributes(attributes)
    print("saved %s" % visit.SaveWindow())


def flux_plot(variable, args):
    visit.AddPlot("Pseudocolor", variable, 1, 0)
    attributes = visit.PseudocolorAttributes()
    attributes.scaling = attributes.Log
    attributes.minFlag, attributes.min = 1, args.min
    attributes.maxFlag, attributes.max = 1, args.max
    attributes.colorTableName = "viridis"
    attributes.legendFlag = 1
    attributes.lightingFlag = 0
    visit.SetPlotOptions(attributes)


def decades(args):
    low = int(math.ceil(math.log10(args.min) - 1e-9))
    high = int(math.floor(math.log10(args.max) + 1e-9))
    return tuple(10.0 ** e for e in range(low, high + 1))


def contour_plot(variable, args):
    visit.AddPlot("Contour", variable, 1, 0)
    attributes = visit.ContourAttributes()
    attributes.contourMethod = attributes.Value
    attributes.contourValue = decades(args)
    attributes.colorType = attributes.ColorBySingleColor
    attributes.singleColor = INK
    attributes.lineWidth = 2
    attributes.legendFlag = 0
    visit.SetPlotOptions(attributes)


def add_slice(axis, value):
    """Slice projected to 2-D: z planes keep (x, y); the x plane is drawn in (y, z)."""
    visit.AddOperator("Slice", 0)
    cut = visit.SliceAttributes()
    cut.project2d = 1
    if axis == 2:
        cut.originType = cut.Intercept
        cut.originIntercept = value
        cut.axisType = cut.ZAxis
    else:
        cut.originType = cut.Point
        cut.originPoint = (value, 0.0, 0.0)
        cut.axisType = cut.Arbitrary
        cut.normal = (1.0, 0.0, 0.0)
        cut.upAxis = (0.0, 0.0, 1.0)
    visit.SetOperatorOptions(cut, 0, 0)


def add_resample(window, spacing=0.1):
    """Resample a projected slice on a uniform grid: the flux is discontinuous between cells,
    and isolines of the resampled field are continuous lines."""
    visit.AddOperator("Resample", 0)
    resample = visit.ResampleAttributes()
    resample.useExtents = 0
    resample.startX, resample.endX = window[0] + 1e-6, window[1] - 1e-6
    resample.samplesX = int(round((window[1] - window[0]) / spacing))
    resample.startY, resample.endY = window[2] + 1e-6, window[3] - 1e-6
    resample.samplesY = int(round((window[3] - window[2]) / spacing))
    resample.is3D = 0
    visit.SetOperatorOptions(resample, 0, 0)


def legend_style(position, x_scale, y_scale, height, args=None):
    legend = visit.GetAnnotationObject(visit.GetPlotList().GetPlots(0).plotName)
    legend.controlTicks = 1
    legend.numTicks = len(decades(ARGS))
    legend.drawTitle = 0
    legend.drawMinMax = 0
    legend.managePosition = 0
    legend.numberFormat = "%.0e"
    legend.fontFamily = legend.Times
    legend.fontBold = 0
    legend.fontItalic = 0
    legend.position = position
    legend.xScale = x_scale
    legend.yScale = y_scale
    legend.fontHeight = height


def outline_2d(axis, value, window, viewport, axes2d):
    """Duct and source cut by the plane, as Line2D annotations (viewport coordinates)."""
    def to_viewport(u, v):
        return (viewport[0]
                + (u - window[0]) / (window[1] - window[0]) * (viewport[1] - viewport[0]),
                viewport[2]
                + (v - window[2]) / (window[3] - window[2]) * (viewport[3] - viewport[2]))

    boxes = [(lo, hi, WHITE) for lo, hi in DUCT] + [(SOURCE[0], SOURCE[1], SOURCE_COLOUR)]
    count = 0
    for lo, hi, colour in boxes:
        if not lo[axis] <= value <= hi[axis]:
            continue
        a, b = axes2d
        corners = [(lo[a], lo[b]), (hi[a], lo[b]), (hi[a], hi[b]), (lo[a], hi[b])]
        for p, q in zip(corners, corners[1:] + corners[:1]):
            line = visit.CreateAnnotationObject("Line2D", "outline%d" % count)
            count += 1
            line.position = to_viewport(*p)
            line.position2 = to_viewport(*q)
            line.width = 2
            line.color = colour
            line.useForegroundForLineColor = 0


def fitted_viewport(window, size, left, bottom, width_fraction):
    """Viewport whose aspect ratio equals the window's, so that VisIt does not shrink it."""
    width_px = width_fraction * size[0]
    height_px = width_px * (window[3] - window[2]) / (window[1] - window[0])
    return (left, left + width_fraction, bottom, bottom + height_px / size[1])


def planes(variable, args):
    for name, axis, value, window, size, axes2d in PLANES:
        if size[0] > size[1]:
            viewport = fitted_viewport(window, size, 0.11, 0.15, 0.71)
        else:
            viewport = fitted_viewport(window, size, 0.16, 0.09, 0.60)
        reset(True, (AXIS_TITLES[axes2d[0]], AXIS_TITLES[axes2d[1]]))
        flux_plot(variable, args)
        add_slice(axis, value)
        contour_plot(variable, args)
        add_slice(axis, value)
        add_resample(window)
        visit.DrawPlots()
        if size[0] > size[1]:
            legend_style((0.86, viewport[3]), 1.0, 2.0, 0.04)
        else:
            legend_style((0.80, viewport[3]), 1.0, 2.6, 0.035)
        view = visit.View2DAttributes()
        view.windowCoords = window
        view.viewportCoords = viewport
        visit.SetView2D(view)
        outline_2d(axis, value, window, viewport, axes2d)
        save(args.out, "%s_%s" % (args.name, name), size[0], size[1])


# Cutaway: the block {x < CUT_X, z > CUT_Z} is removed. The cut face z = 5 (x < 35) goes through
# the axes of legs 1 and 2, the cut face x = 35 (z > 5) through the axes of legs 3 and 4.
CUT_X, CUT_Z = 35.0, 5.0


def outline_file(path):
    """Legacy VTK polydata with the outline of the duct and of the source on the two cut faces,
    moved 0.05 cm towards the viewer so that the faces do not hide them."""
    lines = []
    for lo, hi in DUCT + [SOURCE]:
        if lo[2] <= CUT_Z <= hi[2] and lo[0] < CUT_X:  # face z = CUT_Z, x < CUT_X
            x1 = min(hi[0], CUT_X)
            c = [(lo[0], lo[1]), (x1, lo[1]), (x1, hi[1]), (lo[0], hi[1])]
            lines += [((p[0], p[1], CUT_Z + 0.05), (q[0], q[1], CUT_Z + 0.05))
                      for p, q in zip(c, c[1:] + c[:1])]
        if lo[0] <= CUT_X <= hi[0] and hi[2] > CUT_Z:  # face x = CUT_X, z > CUT_Z
            z0 = max(lo[2], CUT_Z)
            c = [(lo[1], z0), (hi[1], z0), (hi[1], hi[2]), (lo[1], hi[2])]
            lines += [((CUT_X - 0.05, p[0], p[1]), (CUT_X - 0.05, q[0], q[1]))
                      for p, q in zip(c, c[1:] + c[:1])]
    with open(path, "w") as f:
        f.write("# vtk DataFile Version 3.0\nduct outline\nASCII\nDATASET POLYDATA\n")
        f.write("POINTS %d double\n" % (2 * len(lines)))
        for a, b in lines:
            f.write("%g %g %g\n%g %g %g\n" % (a + b))
        f.write("LINES %d %d\n" % (len(lines), 3 * len(lines)))
        for i in range(len(lines)):
            f.write("2 %d %d\n" % (2 * i, 2 * i + 1))


def add_clip():
    visit.AddOperator("Clip", 0)
    clip = visit.ClipAttributes()
    clip.funcType = clip.Plane
    clip.plane1Status, clip.plane2Status, clip.plane3Status = 1, 1, 0
    # The removed region is the intersection of the sides the normals point to.
    clip.plane1Origin, clip.plane1Normal = (CUT_X, 0.0, 0.0), (-1.0, 0.0, 0.0)
    clip.plane2Origin, clip.plane2Normal = (0.0, 0.0, CUT_Z), (0.0, 0.0, 1.0)
    clip.planeInverse = 0
    visit.SetOperatorOptions(clip, 0, 0)


def cutaway(variable, database, args):
    reset(False)
    flux_plot(variable, args)
    add_clip()
    # Isolines: the flux resampled on a 0.5 cm grid (continuous), clipped, its external surface
    # contoured.
    contour_plot(variable, args)
    visit.AddOperator("Resample", 0)
    resample = visit.ResampleAttributes()
    resample.useExtents = 0
    resample.startX, resample.endX, resample.samplesX = 0.01, 59.99, 120
    resample.startY, resample.endY, resample.samplesY = 0.01, 99.99, 200
    resample.startZ, resample.endZ, resample.samplesZ = 0.01, 59.99, 120
    resample.is3D = 1
    visit.SetOperatorOptions(resample, 0, 0)
    add_clip()
    # Contours of the clipped surface are lines on the faces.
    visit.AddOperator("ExternalSurface", 0)
    outline = os.path.join(args.out, ".%s_duct_outline.vtk" % args.name)
    outline_file(outline)
    visit.OpenDatabase(outline)
    visit.AddPlot("Mesh", "mesh", 1, 0)
    mesh = visit.MeshAttributes()
    mesh.meshColorSource = mesh.MeshCustom
    mesh.meshColor = WHITE
    mesh.lineWidth = 3
    mesh.legendFlag = 0
    visit.SetPlotOptions(mesh)
    visit.ActivateDatabase(database)
    visit.DrawPlots()
    legend_style((0.86, 0.90), 1.0, 2.2, 0.03)
    view = visit.View3DAttributes()
    view.viewNormal = (-0.55, -0.50, 0.67)
    view.viewUp = (0.0, 0.0, 1.0)
    view.focus = (30.0, 50.0, 30.0)
    view.parallelScale = 66.0
    view.nearPlane = -250.0
    view.farPlane = 250.0
    view.perspective = 0
    view.imageZoom = 1.0
    visit.SetView3D(view)
    save(args.out, "%s_cutaway" % args.name, 1800, 1500)
    os.remove(outline)


ARGS = None


def main():
    global ARGS
    args = parse_arguments()
    ARGS = args
    out = os.path.abspath(args.out)
    args.out = out
    if not os.path.isdir(out):
        os.makedirs(out)
    database = os.path.abspath(args.pvtu)
    if not visit.OpenDatabase(database):
        raise RuntimeError("VisIt cannot open %s" % database)
    variable = VAR
    if args.collided:
        visit.DefineScalarExpression("collided_flux", "%s - uncollided_%s" % (VAR, VAR))
        variable = "collided_flux"
    elif args.minus:
        other = os.path.abspath(args.minus)
        mesh = visit.GetMetaData(database).GetMeshes(0).name
        visit.DefineScalarExpression("other_flux",
                                     'pos_cmfe(<%s:%s>, %s, 0.0)' % (other, VAR, mesh))
        visit.DefineScalarExpression("difference_flux", "%s - other_flux" % VAR)
        variable = "difference_flux"
    if "planes" in args.views:
        planes(variable, args)
    if "cutaway" in args.views:
        cutaway(variable, database, args)


main()
sys.exit(0)
