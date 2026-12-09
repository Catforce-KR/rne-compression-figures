"""Render the three report sections from the original CalculiX result fields."""

from pathlib import Path
import argparse

import numpy as np
from paraview import simple as pv, servermanager
from vtk.util.numpy_support import vtk_to_numpy

ROOT = Path(__file__).resolve().parent
RESOLUTION = (1820, 760)
RANGE_MPA = (0.0, 100.0)
PLANES = [
    ("diagonal", "01A_Diagonal_Compression", 1, -3.5),
    ("bridge", "04_H_Bridge_Compression", 0, 16.9),
    ("revi", "07_RevI_Lengthwise_Compression", 2, 10.4),
]


def threshold_parts(source, low, high):
    filtered = pv.Threshold(Input=source)
    filtered.Scalars = ["CELLS", "PartID"]
    filtered.ThresholdMethod = "Between"
    filtered.LowerThreshold = low
    filtered.UpperThreshold = high
    return filtered


def section(proxy, normal_axis, depth):
    cut = pv.Slice(Input=proxy)
    cut.SliceType = "Plane"
    origin = [0.0] * 3
    normal = [0.0] * 3
    origin[normal_axis] = depth
    normal[normal_axis] = 1.0
    cut.SliceType.Origin = origin
    cut.SliceType.Normal = normal
    cut.SliceOffsetValues = [0.0]
    cut.UpdatePipeline()
    return cut


def outline(cut, view):
    edges = pv.FeatureEdges(Input=cut)
    edges.BoundaryEdges = 1
    edges.FeatureEdges = 0
    edges.NonManifoldEdges = 0
    edges.ManifoldEdges = 0
    rep = pv.Show(edges, view)
    rep.SetScalarColoring(None, 0)
    rep.DiffuseColor = [.21, .23, .26]
    rep.AmbientColor = [.21, .23, .26]
    rep.LineWidth = 1.25
    return edges


def fit_camera(view, cut, normal_axis):
    bounds = np.asarray(cut.GetDataInformation().GetBounds()).reshape(3, 2)
    horizontal_axis = 1 if normal_axis == 0 else 0
    vertical_axis = 1 if normal_axis == 2 else 2
    span_x = np.ptp(bounds[horizontal_axis])
    span_y = np.ptp(bounds[vertical_axis])
    aspect = RESOLUTION[0] / RESOLUTION[1]
    parallel = max(span_y * .59, span_x / (aspect * .70 * 2))
    focal = bounds.mean(axis=1)
    focal[horizontal_axis] += .14 * parallel * aspect
    eye = focal.copy()
    eye[normal_axis] += -90.0 if normal_axis == 1 else 90.0
    up = [0.0] * 3
    up[vertical_axis] = 1.0
    view.CameraFocalPoint = focal.tolist()
    view.CameraPosition = eye.tolist()
    view.CameraViewUp = up
    view.CameraParallelProjection = 1
    view.CameraParallelScale = parallel


def export(model, name, normal_axis, depth, cases_dir, output_dir):
    fields = cases_dir / model / "fields.vtu"
    if not fields.is_file():
        raise FileNotFoundError(f"Missing result field: {fields}. See README.md.")
    original = pv.XMLUnstructuredGridReader(FileName=[str(fields)])
    active = original if model == "diagonal" else threshold_parts(original, 0, 1)
    cut = section(active, normal_axis, depth)
    magnitude = pv.Calculator(Input=cut)
    magnitude.Function = "abs(AxialStress)"
    magnitude.ResultArrayName = "AxialStressMagnitude"
    magnitude.UpdatePipeline()
    reduced = servermanager.Fetch(magnitude)
    arr = reduced.GetPointData().GetArray("AxialStressMagnitude")
    assert arr is not None and arr.GetNumberOfTuples()
    values = vtk_to_numpy(arr)
    assert np.isfinite(values).all() and values.max() > 0
    print(name, "MPa p5, p50, p95, max", np.round(np.percentile(values, [5, 50, 95, 100]), 3).tolist(), flush=True)

    view = pv.CreateView("RenderView")
    view.InteractionMode = "2D"
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.Background = [1., 1., 1.]
    view.BackgroundColorMode = "Single Color"
    view.UseFXAA = 1
    if model != "diagonal":
        context = section(threshold_parts(original, 2, 8), normal_axis, depth)
        if context.GetDataInformation().GetNumberOfCells() > 0:
            context_rep = pv.Show(context, view)
            context_rep.SetScalarColoring(None, 0)
            context_rep.DiffuseColor = [.81, .83, .86]
            context_rep.AmbientColor = [.81, .83, .86]
            context_rep.Ambient = 1
            context_rep.Diffuse = 0
            outline(context, view)

    rep = pv.Show(magnitude, view)
    rep.Ambient = 1
    rep.Diffuse = 0
    pv.ColorBy(rep, ("POINTS", "AxialStressMagnitude"), separate=True)
    lut = pv.GetColorTransferFunction("AxialStressMagnitude", rep, separate=True)
    lut.ApplyPreset("Turbo", True)
    lut.RescaleTransferFunction(*RANGE_MPA)
    lut.AutomaticRescaleRangeMode = "Never"
    outline(cut, view)
    rep.SetScalarBarVisibility(view, True)
    bar = pv.GetScalarBar(lut, view)
    bar.Title = "Axial normal stress magnitude"
    bar.ComponentTitle = "(MPa)"
    bar.TitleFontSize = 18
    bar.LabelFontSize = 17
    bar.TitleColor = [.13, .16, .21]
    bar.LabelColor = [.13, .16, .21]
    bar.WindowLocation = "Any Location"
    bar.Position = [.825, .26]
    bar.ScalarBarLength = .54
    bar.ScalarBarThickness = 19
    bar.AutomaticLabelFormat = 0
    bar.LabelFormat = "%.0f"
    bar.RangeLabelFormat = "%.0f"
    bar.UseCustomLabels = 1
    bar.CustomLabels = [0, 25, 50, 75, 100]
    view.ViewSize = list(RESOLUTION)
    fit_camera(view, cut, normal_axis)
    pv.Render(view)
    pv.SaveScreenshot(str(output_dir / (name + ".png")), view, ImageResolution=list(RESOLUTION))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases-dir", type=Path, default=ROOT / "cases")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "figures")
    args = parser.parse_args()

    pv._DisableFirstRenderCameraReset()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    for row in PLANES:
        export(*row, args.cases_dir.resolve(), output_dir)
