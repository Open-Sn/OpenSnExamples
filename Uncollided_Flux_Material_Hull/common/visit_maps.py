"""Draws the maps of the error of the cells of the duct and of the target chamber with VisIt.

    export HULL_OUTPUT=<folder of the output, if it is not this example>
    PROBLEM=duct visit -cli -nowin -s common/visit_maps.py      (or PROBLEM=chamber)

Run it from the folder of this example, after <problem>/pictures.py, which writes the VTK files.
The figures of the manuscript were made with VisIt 3.5.0.
"""

import os
import sys

PROBLEM = os.environ["PROBLEM"]
OUTPUT = os.path.join(os.environ.get("HULL_OUTPUT", os.getcwd()), PROBLEM)


def draw(name, variable, low, high, colors):
    """Map of a field on the plane z = 5 cm of the duct, or on the plane through the z axis of the
    chamber that contains the axes of three ports (azimuth 45 degrees)."""
    duct = PROBLEM == "duct"
    DeleteAllPlots()
    OpenDatabase(os.path.join(OUTPUT, "vtk", name + ".vtk"))
    AddPlot("Pseudocolor", variable, 1, 0)
    plot = PseudocolorAttributes()
    plot.scaling = plot.Log
    plot.minFlag, plot.min, plot.maxFlag, plot.max = 1, low, 1, high
    plot.colorTableName = colors
    SetPlotOptions(plot)
    AddOperator("Slice", 0)
    cut = SliceAttributes()
    cut.project2d = 1
    if duct:
        cut.originType, cut.originIntercept, cut.axisType = cut.Intercept, 5.0, cut.ZAxis
    else:
        cut.originType, cut.originPoint = cut.Point, (0.0, 0.0, 0.0)
        cut.axisType, cut.normal = cut.Arbitrary, (0.5**0.5, -0.5**0.5, 0.0)
        cut.upAxis = (0.0, 0.0, 1.0)
    SetOperatorOptions(cut, 0, 0)

    annotation = AnnotationAttributes()
    annotation.userInfoFlag = annotation.databaseInfoFlag = annotation.timeInfoFlag = 0
    annotation.backgroundColor = (255, 255, 255, 255)
    annotation.foregroundColor = (11, 11, 11, 255)
    annotation.backgroundMode = annotation.Solid
    titles = ("x (cm)", "y (cm)") if duct else ("distance from the z axis (cm)", "z (cm)")
    for axis, title in zip((annotation.axes2D.xAxis, annotation.axes2D.yAxis), titles):
        axis.title.userTitle, axis.title.title = 1, title
        axis.title.userUnits, axis.title.units = 1, ""
        for text in (axis.label, axis.title):
            text.font.scale, text.font.font = 1.6, text.font.Times
            text.font.bold = text.font.italic = 0
    SetAnnotationAttributes(annotation)
    DrawPlots()

    legend = GetAnnotationObject(GetPlotList().GetPlots(0).plotName)
    legend.drawTitle = legend.drawMinMax = legend.managePosition = 0
    legend.numberFormat, legend.fontFamily = "%.0e", legend.Times
    legend.fontBold = legend.fontItalic = 0
    legend.position = (0.80, 0.90) if duct else (0.84, 0.92)
    legend.xScale, legend.yScale = 1.0, 2.6 if duct else 2.4
    legend.fontHeight = 0.035 if duct else 0.03
    ResetView()
    view = GetView2D()
    if duct:
        view.windowCoords = (0.0, 60.0, 0.0, 100.0)
        view.viewportCoords = (0.16, 0.76, 0.08, 0.97)
    else:
        side = (-800.0, 0.0) if view.windowCoords[1] <= 1.0 else (0.0, 800.0)
        view.windowCoords = side + (0.0, 800.0)
        view.viewportCoords = (0.13, 0.82, 0.10, 0.97)
    SetView2D(view)

    window = SaveWindowAttributes()
    window.outputToCurrentDirectory, window.outputDirectory = 0, os.path.join(OUTPUT, "figures")
    window.fileName, window.family, window.format = f"{name}_{variable}", 0, window.PNG
    window.width, window.height = (1100 if duct else 1500), 1500
    window.resConstraint, window.screenCapture = window.NoConstraint, 0
    SetSaveWindowAttributes(window)
    print("saved", SaveWindow())


MESH, METHODS = {"duct": ("T2r", ("SW", "TH_uncorrected")),
                 "chamber": ("5_2", ("SW", "TH", "TH_uncorrected"))}[PROBLEM]
for method in METHODS:
    draw(f"{MESH}_{method}", "cell_error", 1.0e-4, 1.0, "inferno")
if PROBLEM == "chamber":
    draw(f"{MESH}_TH", "scale_change", 1.0e-4, 1.0, "viridis")
sys.exit(0)
