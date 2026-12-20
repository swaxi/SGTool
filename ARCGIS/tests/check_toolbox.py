# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Checks of the ArcGIS Pro toolbox (SGTool.pyt): every tool builds its parameters, and
some are run.

Run it with ArcGIS Pro's own Python (it needs arcpy-era GDAL, numpy, scipy and tkinter):

    "C:\\Program Files\\ArcGIS\\Pro\\bin\\Python\\envs\\arcgispro-py3\\python.exe" ARCGIS\\tests\\check_toolbox.py

It builds small synthetic grids in a temporary folder, drives the code, prints PASS / FAIL per
check and a total, and exits with status 1 if anything failed. It needs arcpy (so ArcGIS Pro's Python), but not a running copy of ArcGIS Pro.
"""
import os, sys, tempfile, importlib.machinery, importlib.util, shutil
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = tempfile.mkdtemp(prefix="sgtool_arc_toolbox_")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
from osgeo import gdal, osr

results = []


def check(n, c, d=""):
    results.append((n, bool(c)))
    print(("PASS  " if c else "FAIL  ") + n + (f"   [{d}]" if d and not c else ""), flush=True)


rng = np.random.default_rng(2)
arr = (rng.normal(0, 5, (120, 120)) + np.repeat(rng.normal(0, 20, 30), 4)[:, None]).astype("float32")
src = os.path.join(DATA, "t.tif")
ds = gdal.GetDriverByName("GTiff").Create(src, 120, 120, 1, gdal.GDT_Float32)
ds.SetGeoTransform([500000, 100, 0, 6900000, 0, -100])
s = osr.SpatialReference()
s.ImportFromEPSG(28350)
ds.SetProjection(s.ExportToWkt())
b = ds.GetRasterBand(1)
b.SetNoDataValue(-9999.0)
b.WriteArray(arr)
ds = None

loader = importlib.machinery.SourceFileLoader("sgt_pyt", os.path.join(REPO, "ARCGIS", "SGTool.pyt"))
spec = importlib.util.spec_from_loader("sgt_pyt", loader)
mod = importlib.util.module_from_spec(spec)
loader.exec_module(mod)
tb = mod.Toolbox()
check("toolbox lists the new line-noise tool", mod.RemoveLineNoise in tb.tools)
broken = []
for cls_ in tb.tools:
    try:
        cls_().getParameterInfo()
    except Exception as e_:
        broken.append((cls_.__name__, str(e_)[:60]))
check("every toolbox tool builds its parameter list (%d tools)" % len(tb.tools), not broken, broken)


class Msg:
    def __init__(self):
        self.lines = []

    def addMessage(self, m):
        self.lines.append(m)

    addWarningMessage = addErrorMessage = addMessage


def run(tool_cls, values):
    tool = tool_cls()
    params = tool.getParameterInfo()
    for p in params:
        if p.name in values:
            p.value = values[p.name]
    msgs = Msg()
    tool.execute(params, msgs)
    return msgs


from calcs import sgt_metadata as sm

out1 = os.path.join(DATA, "t_noise.tif")
m = run(mod.RemoveLineNoise, {"in_raster": src, "out_raster": out1, "azimuth": 90.0,
                              "line_spacing_min": 400.0, "scale": 1.0, "wedge": 40.0})
check("line-noise tool wrote its output", os.path.exists(out1), m.lines)
root = sm.read_sgt_metadata(out1)
pr = {p.get("name"): p.text for p in root.iter("parameter")} if root is not None else {}
check("line-noise tool records replayable settings",
      root is not None and root.findtext("operation") == "Directional Cosine/Butterworth line-noise removal"
      and pr.get("WEDGE") in ("40.0", "40") and pr.get("AZIMUTH") in ("90.0", "90"), pr)
out2 = os.path.join(DATA, "t_mean.tif")
run(mod.MeanFilter, {"in_raster": src, "out_raster": out2})
r2 = sm.read_sgt_metadata(out2)
check("any toolbox tool now records provenance",
      r2 is not None and r2.findtext("operation") == mod.MeanFilter.label,
      None if r2 is None else r2.findtext("operation"))
check("the source is recorded",
      r2 is not None and os.path.basename(r2.findtext("sources/source/path") or "") == "t.tif")
yy, xx = np.mgrid[0:120, 0:120]
dem = os.path.join(DATA, "dem.tif")
z = (np.minimum(np.abs(xx - 60) * 6.0, 120.0) + 0.05 * yy).astype("float32")
ds = gdal.GetDriverByName("GTiff").Create(dem, 120, 120, 1, gdal.GDT_Float32)
ds.SetGeoTransform([500000, 25, 0, 6900000, 0, -25]); s2 = osr.SpatialReference(); s2.ImportFromEPSG(28350); ds.SetProjection(s2.ExportToWkt())
b = ds.GetRasterBand(1); b.SetNoDataValue(-9999.0); b.WriteArray(z); ds = None
outm = os.path.join(DATA, "dem_MRVBF.tif")
m = run(mod.MRVBFTool, {"in_raster": dem, "out_raster": outm})
check("the MRVBF tool writes MRVBF, MRRTF, slope and the RGB composite",
      all(os.path.exists(os.path.join(DATA, n)) for n in ("dem_MRVBF.tif", "dem_MRRTF.tif", "dem_slope.tif", "dem_MRVBF_RGB.tif")), m.lines)
check("it is listed in the toolbox", mod.MRVBFTool in tb.tools)
sys.stdout.flush()
from osgeo import ogr
shp = os.path.join(DATA, "bsp.shp")
dsv = ogr.GetDriverByName("ESRI Shapefile").CreateDataSource(shp)
sr_ = osr.SpatialReference(); sr_.ImportFromEPSG(28350)
lay = dsv.CreateLayer("bsp", sr_, ogr.wkbPoint); lay.CreateField(ogr.FieldDefn("num", ogr.OFTReal))
rg = np.random.default_rng(11)
for x, y in zip(500000 + rg.uniform(0, 2000, 400), 6890000 + rg.uniform(0, 2000, 400)):
    f = ogr.Feature(lay.GetLayerDefn()); g = ogr.Geometry(ogr.wkbPoint); g.AddPoint(float(x), float(y))
    f.SetGeometry(g); f.SetField("num", 0.02 * (x - 500000) + 0.01 * (y - 6890000)); lay.CreateFeature(f)
dsv = None
outb = os.path.join(DATA, "bsp_num_bspline.tif")
mm = run(mod.MultilevelBSplineGridding, {"in_points": shp, "z_field": "num", "cell_size": 50.0, "out_raster": outb})
rb_ = sm.read_sgt_metadata(outb)
check("the B-spline gridding tool writes a grid with provenance",
      os.path.exists(outb) and rb_ is not None and rb_.findtext("operation") == "Multilevel B-spline gridding", mm.lines)
dd = gdal.Open(outb); aa = dd.GetRasterBand(1).ReadAsArray().astype(float); gg = dd.GetGeoTransform(); dd = None
cx_ = gg[0] + (np.arange(aa.shape[1]) + 0.5) * gg[1]; cy_ = gg[3] + (np.arange(aa.shape[0]) + 0.5) * gg[5]
XX, YY = np.meshgrid(cx_, cy_); inner = (XX > 500300) & (XX < 501700) & (YY > 6890300) & (YY < 6891700)
check("the toolbox gridding follows the plane too", float(np.nanmax(np.abs((aa - (0.02 * (XX - 500000) + 0.01 * (YY - 6890000)))[inner]))) < 1.0)
check("it is listed in the toolbox", mod.MultilevelBSplineGridding in tb.tools)
outa = os.path.join(DATA, "bsp_auto_bspline.tif")
ma = run(mod.MultilevelBSplineGridding, {"in_points": shp, "z_field": "num", "cell_size": 9999.0, "max_levels": 2,
                                         "auto": True, "out_raster": outa})
from calcs.mba_suggest import suggest_mba_parameters as _suggest
_ds = ogr.Open(shp); _l = _ds.GetLayer(0)
_pts = np.array([(f.GetGeometryRef().GetX(), f.GetGeometryRef().GetY()) for f in _l]); _ds = None
_want = _suggest(_pts[:, 0], _pts[:, 1])
ra = sm.read_sgt_metadata(outa)
pa = {p_.get("name"): p_.text for p_ in ra.iter("parameter")} if ra is not None else {}
check("Auto in the B-spline tool ignores the cell size and levels given",
      os.path.exists(outa) and abs(float(pa.get("cell_size", 0)) - _want["cell_size"]) < 1e-9
      and pa.get("max_levels") == str(_want["max_levels"]), (pa, _want["cell_size"], _want["max_levels"], ma.lines))
# ---- the Cancel button of the geoprocessing pane stops the tools (arcpy.env.isCancelled is polled)
from calcs.sgt_cancel import OperationCancelled
_real_check = mod._check_cancel


def cancel_after(n):
    state = {"calls": 0}

    def f(fraction=None):
        state["calls"] += 1
        if state["calls"] > n:
            raise OperationCancelled()
    f.state = state
    return f


try:
    outc = os.path.join(DATA, "cancel_mean.tif")
    mod._check_cancel = cancel_after(0)
    mc = run(mod.MeanFilter, {"in_raster": src, "out_raster": outc})
    check("a cancelled filter writes nothing and says so",
          not os.path.exists(outc) and any("Cancelled" in l for l in mc.lines), mc.lines)

    # cancelled after the calculation, just before the result is saved: still nothing is written
    outc2 = os.path.join(DATA, "cancel_mean2.tif")
    mod._check_cancel = cancel_after(1)   # let _read through, stop at _write
    mc = run(mod.MeanFilter, {"in_raster": src, "out_raster": outc2})
    check("a result finished after Cancel is thrown away, not saved",
          not os.path.exists(outc2) and any("Cancelled" in l for l in mc.lines), mc.lines)

    outc3 = os.path.join(DATA, "cancel_bs.tif")
    mod._check_cancel = cancel_after(2)   # stops inside the gridding levels
    mc = run(mod.MultilevelBSplineGridding, {"in_points": shp, "z_field": "num", "cell_size": 50.0,
                                              "out_raster": outc3})
    check("B-spline gridding stops between levels when cancelled",
          not os.path.exists(outc3) and any("Cancelled" in l for l in mc.lines), mc.lines)

    outc4 = os.path.join(DATA, "cancel_mrvbf.tif")
    fn = cancel_after(3)
    mod._check_cancel = fn
    mc = run(mod.MRVBFTool, {"in_raster": dem, "out_raster": outc4})
    check("MRVBF stops part-way when cancelled (after %d polls)" % fn.state["calls"],
          not os.path.exists(outc4) and any("Cancelled" in l for l in mc.lines), mc.lines)
finally:
    mod._check_cancel = _real_check

# without a cancel the same tools still run (the poll is quiet outside a cancelled tool)
outc5 = os.path.join(DATA, "not_cancelled.tif")
mc = run(mod.MeanFilter, {"in_raster": src, "out_raster": outc5})
check("an uncancelled tool is not disturbed by the polling", os.path.exists(outc5))

# the calculation code reports progress and can be stopped from its callback
from calcs.mrvbf import mrvbf as _mrvbf
_dem = np.random.default_rng(4).normal(0, 1, (80, 90)).cumsum(0).cumsum(1)
_seen = []
_mrvbf(_dem, 25.0, callback=_seen.append)
check("mrvbf reports progress between 0 and 1, rising", len(_seen) >= 4 and all(0 <= f <= 1 for f in _seen)
      and _seen == sorted(_seen), _seen)


def _stop_at_once(fraction=None):
    raise OperationCancelled()


try:
    _mrvbf(_dem, 25.0, callback=_stop_at_once)
    check("mrvbf stops when its callback raises", False)
except OperationCancelled:
    check("mrvbf stops when its callback raises", True)

def _band1(path):
    """Band 1 of a raster, or None (the dataset kept open while the band is read)."""
    if not os.path.exists(path):
        return None
    ds_ = gdal.Open(path)
    return ds_.GetRasterBand(1).ReadAsArray().astype(float)


# ---- edge detectors, domain detection and the multiband tools
for cls_name, values, suffix in (
        ("NSTDFilter", {"window_size": 5}, "_NSTD"),
        ("NAVEdge", {"window_size": 7, "anisotropy_scale": 2.0}, "_NAV"),
        ("KuwaharaFilter", {"window_size": 5}, "_Kuw"),
        ("SNNFilter", {"window_size": 3}, "_SNN")):
    out_ = os.path.join(DATA, "t" + suffix + ".tif")
    m_ = run(getattr(mod, cls_name), dict(values, in_raster=src, out_raster=out_))
    a_ = _band1(out_)
    check(f"the {cls_name} tool writes a grid", a_ is not None and np.isfinite(a_).any(), m_.lines)

# the generalized Kuwahara: a different, smooth result, as the shared calculation gives
out_g = os.path.join(DATA, "t_Kuw_gen.tif")
m_ = run(mod.KuwaharaFilter, dict(in_raster=src, out_raster=out_g, window_size=9, generalized=True))
a_g = _band1(out_g)
from calcs.EdgeFilters import kuwahara as _kuw
_src = _band1(src); _src[_src == -9999.0] = np.nan
want = _kuw(_src, 9, generalized=True)
check("the Kuwahara tool's generalized option gives the generalized filter",
      a_g is not None and np.allclose(a_g, want, equal_nan=True, rtol=1e-4, atol=1e-3)
      and not np.allclose(want, _kuw(_src, 9), equal_nan=True), m_.lines)

rad = os.path.join(DATA, "kthu.tif")
rgr = np.random.default_rng(5)
kk = 1.5 + rgr.random((60, 80)); tt = 10 + 4 * kk + rgr.random((60, 80)); uu = 2 + 0.2 * tt
kk[20:30, 20:30] *= 2
ds = gdal.GetDriverByName("GTiff").Create(rad, 80, 60, 3, gdal.GDT_Float32)
ds.SetGeoTransform([500000, 100, 0, 6900000, 0, -100]); ds.SetProjection(s.ExportToWkt())
for i, a in enumerate((kk, tt, uu)):
    ds.GetRasterBand(i + 1).WriteArray(a.astype("float32"))
ds = None
bands = {"k_raster": rad, "k_band": 1, "u_raster": rad, "u_band": 3, "th_raster": rad, "th_band": 2}
outk = os.path.join(DATA, "kthu_Kd.tif")
m = run(mod.ThoriumNormalisedDeviation, dict(bands, out_raster=outk, element="Kd",
                                             background="Ratio of means"))
kd = _band1(outk)
check("the Kd tool finds the potassic block", kd is not None and kd[20:30, 20:30].mean() > 0.5, m.lines)
rk = sm.read_sgt_metadata(outk)
check("... and names the K grid as its source",
      rk is not None and os.path.basename(rk.findtext("sources/source/path") or "") == "kthu.tif")
for cls_name, extra, name in (("EfimovFParameter", {}, "kthu_Efimov.tif"),
                              ("TernaryGradient", {"scaling": "CLR"}, "kthu_TernGrad.tif")):
    out_ = os.path.join(DATA, name)
    m_ = run(getattr(mod, cls_name), dict(bands, out_raster=out_, **extra))
    check(f"the {cls_name} tool writes a grid", os.path.exists(out_), m_.lines)
outc = os.path.join(DATA, "kthu_ILR.tif")
m = run(mod.LogRatioTransform, {"in_raster": rad, "out_raster": outc, "transform": "ILR"})
dc = gdal.Open(outc) if os.path.exists(outc) else None
check("the log-ratio tool writes an ILR grid of 2 bands", dc is not None and dc.RasterCount == 2, m.lines)
dc = None
for cls_, cat in ((mod.NSTDFilter, "Edge Detectors"), (mod.KuwaharaFilter, "Domain Detection"),
                  (mod.EfimovFParameter, "Multiband"), (mod.PCAAnalysis, "Multiband"),
                  (mod.MRVBFTool, "Landform"), (mod.EulerDeconvolution, "FFT Filters")):
    check(f"{cls_.__name__} is in the {cat} toolset", cls_.category == cat and cls_ in tb.tools,
          cls_.category)

# variable continuation: a constant 600 m observation height draped onto the DEM above + 80 m
outv = os.path.join(DATA, "t_VC.tif")
m = run(mod.VariableContinuation, {"in_raster": src, "out_raster": outv,
                                   "obs_surface": "Baro (constant height)", "obs_value": 600.0,
                                   "out_surface": "Drape (DEM + clearance)", "out_grid": dem,
                                   "out_value": 80.0})
check("the variable continuation tool writes its output", os.path.exists(outv), m.lines)
rv = sm.read_sgt_metadata(outv)
pv_ = {p.get("name"): p.text for p in rv.iter("parameter")} if rv is not None else {}
check("... and records its surfaces", rv is not None
      and rv.findtext("operation") == "Variable continuation (Taylor series)"
      and pv_.get("output") == "dem.tif + 80 m" and pv_.get("observed") == "600 m", pv_)
m = run(mod.VariableContinuation, {"in_raster": src, "out_raster": os.path.join(DATA, "t_VC2.tif"),
                                   "obs_surface": "Drape (DEM + clearance)", "obs_grid": dem,
                                   "obs_value": 80.0, "out_surface": "Height", "out_value": 50.0})  # an old label, still understood
check("... and warns when the output height is below the topography",
      any("below the topography" in line for line in m.lines), m.lines)
check("VariableContinuation is in the FFT Filters toolset",
      mod.VariableContinuation.category == "FFT Filters" and mod.VariableContinuation in tb.tools)

# Remove IGRF: a TMI grid (the test grid plus the IGRF) gives the grid back
from calcs.igrf.igrf_field import grid_igrf
from calcs.Radiometrics import north_up_frame
gt_, cols_, rows_, _w = north_up_frame(src)
_i, _d, F_ = grid_igrf(gt_, (rows_, cols_), "EPSG:28350", 2020.5)
tmi = os.path.join(DATA, "t_tmi.tif")
ds = gdal.GetDriverByName("GTiff").Create(tmi, cols_, rows_, 1, gdal.GDT_Float32)
ds.SetGeoTransform(gt_); s3 = osr.SpatialReference(); s3.ImportFromEPSG(28350); ds.SetProjection(s3.ExportToWkt())
ds.GetRasterBand(1).SetNoDataValue(-9999.0); ds.GetRasterBand(1).WriteArray((arr + F_).astype("float32")); ds = None
outr = os.path.join(DATA, "t_tmi_RMI.tif")
m = run(mod.RemoveIGRF, {"in_raster": tmi, "out_raster": outr, "year": 2020.5})
check("the Remove IGRF tool writes the residual and the IGRF beside it",
      os.path.exists(outr) and os.path.exists(os.path.join(DATA, "t_tmi_RMI_IGRF.tif")), m.lines)
if os.path.exists(outr):
    res_ = gdal.Open(outr).ReadAsArray().astype(float)
    check("... the residual is the grid without its IGRF", np.nanmax(np.abs(res_ - arr)) < 0.05,
          np.nanmax(np.abs(res_ - arr)))
    check("... with its provenance", sm.read_sgt_metadata(outr).findtext("operation") == "Remove IGRF (TMI - IGRF)")
check("... and no anomaly warning for a TMI grid", not any("already has the IGRF" in l for l in m.lines), m.lines)
m = run(mod.RemoveIGRF, {"in_raster": src, "out_raster": os.path.join(DATA, "t_RMI.tif"), "year": 2020.5})
check("... but a warning for an anomaly grid", any("already has the IGRF" in l for l in m.lines), m.lines)

# Form Lines: both methods, and the settings of the other one greyed out
from osgeo import ogr
check("FormLines is in the Edge Detectors toolset",
      mod.FormLines.category == "Edge Detectors" and mod.FormLines in tb.tools)
yy_, xx_ = np.mgrid[0:120, 0:120]
str_ = os.path.join(DATA, "stripes.tif")
ds = gdal.GetDriverByName("GTiff").CreateCopy(str_, gdal.Open(src))
ds.GetRasterBand(1).WriteArray(np.cos(2 * np.pi * (xx_ + 0.3 * yy_) / 10.0).astype("float32")); ds = None
for method_, polarity_ in (("Crest following", False), ("Phase (crests + troughs)", True)):
    shp_ = os.path.join(DATA, f"lines_{int(polarity_)}.shp")
    m = run(mod.FormLines, {"in_raster": str_, "out_shapefile": shp_, "method": method_, "phase_wavelength": 10.0})
    ds = ogr.Open(shp_)
    n_ = ds.GetLayer().GetFeatureCount() if ds else 0
    has_ = ds is not None and ds.GetLayer().FindFieldIndex("polarity", 1) >= 0
    ds = None
    check(f"the Form Lines tool writes a shapefile ({method_})", n_ >= 5 and has_ == polarity_, (n_, m.lines))

# the memory check: a disk cache with a warning, or a clear error
import arcpy
import calcs.fftutil as FU
_free, _est = FU.available_memory, FU.fft_memory_estimate
e_ = _est(120, 120, (60, 60))
a_out = os.path.join(DATA, "thg_mem.tif"); b_out = os.path.join(DATA, "thg_disk.tif")
m = run(mod.TotalHorizontalGradient, {"in_raster": src, "out_raster": a_out})
from calcs.sgt_metadata import read_sgt_metadata, sgt_metadata_xml_text
text_ = sgt_metadata_xml_text(read_sgt_metadata(a_out))
check("the FFT buffer is recorded as a percentage", "fft_buffer" in text_ and "50%" in text_ and "buffer_size" not in text_, text_)
try:
    run(mod.TotalHorizontalGradient, {"in_raster": src, "out_raster": os.path.join(DATA, "no0.tif"), "buffer_size": 1000}); why = ""
except arcpy.ExecuteError as e:
    why = str(e)
check("an FFT buffer in pixels, as before 0.4.11, is refused", "percentage" in why and "pixels" in why, why)
FU.fft_memory_estimate = lambda *a: dict(_est(*a), disk_ram=_est(*a)["ram"] / 4)
FU.available_memory = lambda: e_["ram"] / 2 + 8 * 14400
try:
    m = run(mod.TotalHorizontalGradient, {"in_raster": src, "out_raster": b_out})
    check("short of memory: the tool uses a disk cache, says so, and gives the same result",
          any("disk cache" in line for line in m.lines) and np.allclose(
              gdal.Open(a_out).ReadAsArray(), gdal.Open(b_out).ReadAsArray(), atol=1e-5), m.lines)
    FU.available_memory = lambda: 1000
    try:
        run(mod.TotalHorizontalGradient, {"in_raster": src, "out_raster": os.path.join(DATA, "no.tif")}); why = ""
    except arcpy.ExecuteError as e:
        why = str(e)
    check("too big even for that: an error, and nothing written",
          "even with a disk cache" in why and not os.path.exists(os.path.join(DATA, "no.tif")), why)
    m = run(mod.RemoveRegional, {"in_raster": src, "out_raster": os.path.join(DATA, "rr.tif")})
    check("a tool that does no FFT is not stopped", os.path.exists(os.path.join(DATA, "rr.tif")))
finally:
    FU.available_memory, FU.fft_memory_estimate = _free, _est

print(f"\n{sum(1 for _, ok in results if ok)}/{len(results)} PYT checks passed", flush=True)
os._exit(0 if all(ok for _, ok in results) else 1)
