"""Renders the VisIt pictures of the manuscript. Run from the repository root:

    module load visit/3.5.0
    VISIT_FIGURES=dogleg visit -cli -nowin -s scripts/visit_figures.py     (or chamber, or
                                                                              dogleg_U)

Reads vtk/*.vtk, written by scripts/export_vtk.py, and writes figures/*.png:

    dogleg_hull_T2.png           the material hull: the surface of the duct and of the source
                                 region, and the domain boundary on the three far planes
    dogleg_error_T3_<A|C>_z<5|35>.png  relative L2 error of the cells on the planes z = 5 cm
                                 (first two legs of the duct) and z = 35 cm (last leg);
                                 dogleg_U renders the same two maps for U
    dogleg_alpha_T3_z<5|35>.png  |alpha - 1| of strategy C on the same planes
    chamber_hull_<mesh>.png      the material hull of the target chamber seen from the
                                 source side: inner surface of the wall and the ports
    chamber_flux_<mesh>_<A|C>.png, chamber_error_<mesh>_<A|C>.png, chamber_alpha_<mesh>.png
                                 flux, cell error and |alpha - 1| on the plane through the
                                 z axis at an azimuth of 45 degrees, which contains the axes
                                 of a port at 23.5 degrees from the pole and of one on the
                                 equator
"""

import os
import sys

ROOT = os.getcwd()
VTK = os.path.join(ROOT, "vtk")
FIGURES = os.path.join(ROOT, "figures")


def reset():
    DeleteAllPlots()
    annotation = AnnotationAttributes()
    annotation.userInfoFlag = 0
    annotation.databaseInfoFlag = 0
    annotation.timeInfoFlag = 0
    annotation.backgroundColor = (255, 255, 255, 255)
    annotation.foregroundColor = (11, 11, 11, 255)
    annotation.backgroundMode = annotation.Solid
    annotation.axes3D.visible = 0
    annotation.axes3D.bboxFlag = 0
    annotation.axes3D.triadFlag = 0
    annotation.axes2D.xAxis.title.userTitle = 1
    annotation.axes2D.xAxis.title.title = "x (cm)"
    annotation.axes2D.xAxis.title.userUnits = 1
    annotation.axes2D.xAxis.title.units = ""
    annotation.axes2D.yAxis.title.userTitle = 1
    annotation.axes2D.yAxis.title.title = "y (cm)"
    annotation.axes2D.yAxis.title.userUnits = 1
    annotation.axes2D.yAxis.title.units = ""
    # Upright Times, as in the figures drawn with matplotlib (scripts/style.py).
    for axis in (annotation.axes2D.xAxis, annotation.axes2D.yAxis):
        for text in (axis.label, axis.title):
            text.font.scale = 1.6
            text.font.font = text.font.Times
            text.font.bold = 0
            text.font.italic = 0
    SetAnnotationAttributes(annotation)


def save(name, width, height):
    attributes = SaveWindowAttributes()
    attributes.outputToCurrentDirectory = 0
    attributes.outputDirectory = FIGURES
    attributes.fileName = name
    attributes.family = 0
    attributes.format = attributes.PNG
    attributes.width = width
    attributes.height = height
    attributes.resConstraint = attributes.NoConstraint
    attributes.screenCapture = 0
    SetSaveWindowAttributes(attributes)
    print("saved", SaveWindow())


def threshold(variable, low, high):
    AddOperator("Threshold", 0)
    attributes = ThresholdAttributes()
    attributes.listedVarNames = (variable,)
    attributes.lowerBounds = (low,)
    attributes.upperBounds = (high,)
    SetOperatorOptions(attributes, 0, 0)


def discrete_table(name, colors):
    points = ColorControlPointList()
    points.discreteFlag = 1
    points.smoothing = points.NONE
    points.equalSpacingFlag = 1
    for n, color in enumerate(colors):
        point = ColorControlPoint()
        point.colors = color + (255,)
        point.position = n / float(len(colors) - 1)
        points.AddControlPoints(point)
    AddColorTable(name, points)


def hull(mesh):
    """Hull faces colored by kind: domain boundary (far planes only), duct, source region."""
    reset()
    discrete_table("hull_kinds", [(244, 243, 238), (244, 181, 154), (134, 182, 239)])
    OpenDatabase(os.path.join(VTK, "dogleg_hull_%s.vtk" % mesh))
    # The near planes x = 60, y = 0 and z = 60 would hide the duct: an expression moves them
    # out of the range that is drawn.
    DefineScalarExpression(
        "paint", "if(or(or(eq(plane, 2), eq(plane, 3)), eq(plane, 6)), -1, kind)")
    AddPlot("Pseudocolor", "paint", 1, 0)
    attributes = PseudocolorAttributes()
    attributes.minFlag = 1
    attributes.min = 0.0
    attributes.maxFlag = 1
    attributes.max = 2.0
    attributes.colorTableName = "hull_kinds"
    attributes.legendFlag = 0
    attributes.renderSurfaces = 1
    attributes.renderWireframe = 1
    attributes.wireframeColor = (110, 108, 100, 255)
    attributes.lightingFlag = 0
    SetPlotOptions(attributes)
    threshold("paint", -0.5, 2.5)
    DrawPlots()
    view = View3DAttributes()
    view.viewNormal = (0.62, -0.62, 0.48)
    view.viewUp = (0.0, 0.0, 1.0)
    view.focus = (30.0, 50.0, 30.0)
    view.parallelScale = 68.0
    # The default clipping planes keep only a thin slab around the focus.
    view.nearPlane = -250.0
    view.farPlane = 250.0
    view.perspective = 0
    view.imageZoom = 1.0
    SetView3D(view)
    save("dogleg_hull_%s" % mesh, 1800, 1500)


def plane_map(database, variable, low, high, table, name, z=None, number_format="%.0e"):
    """A field on the plane z = const (dog-leg) or on the plane of azimuth 45 degrees."""
    reset()
    OpenDatabase(os.path.join(VTK, database + ".vtk"))
    AddPlot("Pseudocolor", variable, 1, 0)
    attributes = PseudocolorAttributes()
    attributes.scaling = attributes.Log
    attributes.minFlag = 1
    attributes.min = low
    attributes.maxFlag = 1
    attributes.max = high
    attributes.colorTableName = table
    attributes.legendFlag = 1
    SetPlotOptions(attributes)
    AddOperator("Slice", 0)
    cut = SliceAttributes()
    cut.project2d = 1
    if z is not None:
        cut.originType = cut.Intercept
        cut.originIntercept = z
        cut.axisType = cut.ZAxis
    else:
        cut.originType = cut.Point
        cut.originPoint = (0.0, 0.0, 0.0)
        cut.axisType = cut.Arbitrary
        cut.normal = (0.7071067811865476, -0.7071067811865476, 0.0)
        cut.upAxis = (0.0, 0.0, 1.0)
    SetOperatorOptions(cut, 0, 0)
    DrawPlots()
    legend = GetAnnotationObject(GetPlotList().GetPlots(0).plotName)
    legend.drawTitle = 0
    legend.drawMinMax = 0
    legend.managePosition = 0
    legend.numberFormat = number_format
    legend.fontFamily = legend.Times
    legend.fontBold = 0
    legend.fontItalic = 0
    view = View2DAttributes()
    if z is not None:
        legend.position = (0.80, 0.90)
        legend.xScale = 1.0
        legend.yScale = 2.6
        legend.fontHeight = 0.035
        view.windowCoords = (0.0, 60.0, 0.0, 100.0)
        view.viewportCoords = (0.16, 0.76, 0.08, 0.97)
        SetView2D(view)
        save(name, 1100, 1500)
    else:
        annotation = GetAnnotationAttributes()
        annotation.axes2D.xAxis.title.title = "distance from the z axis (cm)"
        annotation.axes2D.yAxis.title.title = "z (cm)"
        SetAnnotationAttributes(annotation)
        legend.position = (0.86, 0.92)
        legend.xScale = 1.0
        legend.yScale = 2.4
        legend.fontHeight = 0.03
        ResetView()
        view = GetView2D()
        print("slice window", view.windowCoords)
        high_x = view.windowCoords[1]
        view.windowCoords = ((-800.0, 0.0) if high_x <= 1.0 else (0.0, 800.0)) + (0.0, 800.0)
        view.viewportCoords = (0.13, 0.84, 0.10, 0.97)
        SetView2D(view)
        save(name, 1500, 1500)


def chamber_hull(mesh):
    """Inner surface of the wall and the ports, seen from the source side."""
    reset()
    discrete_table("chamber_kinds", [(134, 182, 239), (244, 181, 154), (235, 104, 52),
                                     (225, 224, 217)])
    OpenDatabase(os.path.join(VTK, "chamber_hull_%s.vtk" % mesh))
    # 21: chamber or port against the wall, 31: port against the shield, 41: mouth of a
    # port in the air, 43: outside of the shield. The boundary (0) and the face between the
    # wall and the shield (32) are not drawn.
    DefineScalarExpression(
        "paint", "if(eq(kind, 21), 0, if(eq(kind, 31), 1, if(eq(kind, 41), 2, "
                 "if(eq(kind, 43), 3, -1))))")
    AddPlot("Pseudocolor", "paint", 1, 0)
    attributes = PseudocolorAttributes()
    attributes.minFlag = 1
    attributes.min = 0.0
    attributes.maxFlag = 1
    attributes.max = 3.0
    attributes.colorTableName = "chamber_kinds"
    attributes.legendFlag = 0
    attributes.lightingFlag = 1
    SetPlotOptions(attributes)
    threshold("paint", -0.5, 3.5)
    DrawPlots()
    view = View3DAttributes()
    view.viewNormal = VIEW_NORMAL
    view.viewUp = (0.0, 0.0, 1.0)
    view.focus = (290.0, 290.0, 290.0)
    view.parallelScale = 420.0
    view.nearPlane = -1500.0
    view.farPlane = 1500.0
    view.perspective = 0
    SetView3D(view)
    save("chamber_hull_%s%s" % (mesh, VIEW_NAME), 1800, 1700)


os.makedirs(FIGURES, exist_ok=True)
WHICH = os.environ.get("VISIT_FIGURES", "dogleg")
if WHICH == "dogleg":
    hull("T2")
    for z in (5.0, 35.0):
        for strategy in ("A", "C"):
            plane_map("dogleg_T3_%s" % strategy, "cell_error", 1.0e-4, 1.0, "inferno",
                      "dogleg_error_T3_%s_z%d" % (strategy, z), z)
        plane_map("dogleg_T3_C", "alpha_deviation", 1.0e-6, 1.0e-2, "viridis",
                  "dogleg_alpha_T3_z%d" % z, z)
elif WHICH == "dogleg_U":
    # Trace-Hull without the conservation correction; vtk/dogleg_T3_U.vtk is written by
    # record_49d968252/section6_recover.py error_map.
    for z in (5.0, 35.0):
        plane_map("dogleg_T3_U", "cell_error", 1.0e-4, 1.0, "inferno",
                  "dogleg_error_T3_U_z%d" % z, z)
else:
    MESH = os.environ.get("VISIT_CHAMBER_MESH", "h7")
    for VIEW_NAME, VIEW_NORMAL in (("", (-0.55, -0.62, -0.56)), ("_outside", (0.55, 0.62, 0.56))):
        chamber_hull(MESH)
    for strategy in ("A", "C"):
        plane_map("chamber_%s_%s" % (MESH, strategy), "phi", 1.0e-12, 1.0e-4, "viridis",
                  "chamber_flux_%s_%s" % (MESH, strategy))
        plane_map("chamber_%s_%s" % (MESH, strategy), "cell_error", 1.0e-4, 1.0, "inferno",
                  "chamber_error_%s_%s" % (MESH, strategy))
    plane_map("chamber_%s_C" % MESH, "alpha_deviation", 1.0e-4, 1.0, "viridis",
              "chamber_alpha_%s" % MESH)
    if os.path.exists(os.path.join(VTK, "chamber_%s_U.vtk" % MESH)):
        plane_map("chamber_%s_U" % MESH, "cell_error", 1.0e-4, 1.0, "inferno",
                  "chamber_error_%s_U" % MESH)
sys.exit(0)
