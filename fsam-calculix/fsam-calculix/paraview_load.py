"""
Load a result series and the moving tool in ParaView.

Run from ParaView: View > Python Shell > Run Script, or
  pvpython paraview_load.py paraview_thermal_L4
"""
import sys
from paraview.simple import (ColorBy, GetActiveViewOrCreate, GetAnimationScene, GetColorTransferFunction,
                             Hide, PVDReader, Reflect, Render, Show)

folder = sys.argv[1] if len(sys.argv) > 1 else "paraview_thermal_L4"   # or paraview_thermomech_L3
field = "Temperature_C" if "thermal" in folder else "S11_longitudinal_MPa"
rng = (25.0, 480.0) if field == "Temperature_C" else (-180.0, 180.0)

res = PVDReader(FileName=folder + "/series.pvd")
tool = PVDReader(FileName=folder + "/tool/tool.pvd")
full = Reflect(Input=res)
full.Plane = "Y Min"                       # mirror the half model about the weld centreline

view = GetActiveViewOrCreate("RenderView")
d = Show(full, view)
ColorBy(d, ("POINTS", field))
lut = GetColorTransferFunction(field)
lut.ApplyPreset("Inferno (matplotlib)" if field == "Temperature_C" else "Cool to Warm", True)
lut.RescaleTransferFunction(*rng)
d.SetScalarBarVisibility(view, True)
t = Show(tool, view)
ColorBy(t, None)
t.DiffuseColor = [0.55, 0.57, 0.60]
Hide(res, view)
GetAnimationScene().UpdateAnimationUsingDataTimeSteps()
view.ResetCamera()
Render()
