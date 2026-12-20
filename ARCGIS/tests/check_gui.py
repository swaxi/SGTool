# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Checks of the ArcGIS Pro GUI (SGTool_GUI.py), with the real tkinter main loop.

Run it with ArcGIS Pro's own Python (it needs arcpy-era GDAL, numpy, scipy and tkinter):

    "C:\\Program Files\\ArcGIS\\Pro\\bin\\Python\\envs\\arcgispro-py3\\python.exe" ARCGIS\\tests\\check_gui.py

It builds small synthetic grids in a temporary folder, drives the code, prints PASS / FAIL per
check and a total, and exits with status 1 if anything failed. The preview window checks open real (briefly visible) windows.
"""
import os, sys, tempfile, time, shutil, traceback, threading, datetime
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = tempfile.mkdtemp(prefix="sgtool_arc_gui_")
sys.path.insert(0, os.path.join(REPO, "ARCGIS"))
sys.path.insert(0, REPO)

from osgeo import gdal, osr

results = []


def check(name, cond, detail=""):
    results.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{detail}]" if detail and not cond else ""), flush=True)


def make_tif(name, size=100, origin=(500000, 6900000), cell=100.0, seed=1):
    path = os.path.join(DATA, name)
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:size, 0:size]
    arr = (100 * np.exp(-(((xx - 30) ** 2 + (yy - 40) ** 2) / 150.0)) + 0.2 * xx
           + rng.normal(0, 2, (size, size))).astype("float32")
    ds = gdal.GetDriverByName("GTiff").Create(path, size, size, 1, gdal.GDT_Float32)
    ds.SetGeoTransform([origin[0], cell, 0, origin[1], 0, -cell])
    srs = osr.SpatialReference(); srs.ImportFromEPSG(28350)
    ds.SetProjection(srs.ExportToWkt())
    b = ds.GetRasterBand(1); b.SetNoDataValue(-9999.0); b.WriteArray(arr)
    ds = None
    return path


def run_loop(cond, timeout):
    """Run the real Tk main loop (needed for callbacks from job threads) until cond()."""
    end = time.time() + timeout
    def tick():
        if cond() or time.time() > end:
            app.quit()
        else:
            app.after(50, tick)
    app.after(50, tick)
    app.mainloop()


def pump(sec=0.2):
    end = time.time() + sec
    while time.time() < end:
        app.update()
        time.sleep(0.01)


import SGTool_GUI as G
import arcgis_utils as au
read_points_ogr_ = au.read_points_ogr
app = G.SGToolApp()
app.withdraw()
pump(0.5)

src = make_tif("arcsrc.tif")
app.v_input.set(src)
pump(0.2)

# ---- grid information row
info = app.v_grid_info.get()
check("version and grid info shown", "Version" in info and "Units: m" in info and "CRS: EPSG:28350" in info
      and "Pixels: 100 x 100" in info and "Pixel size: 100 m" in info, info)

# ---- build every tab (they are built lazily)
for i in range(len(app._tab_specs)):
    app.nb.select(i)
    app.update()
check("all tabs build", len(app._tab_built) == len(app._tab_specs), app._tab_built)
check("Wedge entry exists with default 45", app.v_dc_wedge.get() == "45")

# ---- FFT filters: outputs carry provenance in replayable form
app.v_deriv.set(True); app.v_deriv_dir.set("z") if hasattr(app, "v_deriv_dir") else None
app.v_rtp.set(True); app.v_rtp_type.set("Pole"); app.v_inc.set("-60"); app.v_dec.set("0")
app.v_dirclean.set(True); app.v_dc_az.set("0"); app.v_dc_wl.set("500"); app.v_dc_wl_max.set(""); app.v_dc_wedge.set("40")
app._compute_output_path()
preview = app.v_output_preview.get()
app._do_apply_fft(src)
pump(0.3)
written = sorted(f for f in os.listdir(DATA) if f.startswith("arcsrc_") and f.endswith(".tif"))
check("outputs use the QGIS naming convention",
      {"arcsrc_RTP.tif", "arcsrc_DirC.tif", "arcsrc_d1z.tif"} <= set(written), written)
check("the Output (auto) line shows exactly the names written",
      all(name in preview for name in ("arcsrc_RTP.tif", "arcsrc_DirC.tif", "arcsrc_d1z.tif")), preview)
from calcs import sgt_metadata as sm
outs = sorted(f for f in os.listdir(DATA) if f.startswith("arcsrc_") and f.endswith(".tif"))
check("FFT filters wrote their outputs", {"arcsrc_RTP.tif", "arcsrc_DirC.tif"} <= set(outs) and any("dz" in o or "d" in o for o in outs), outs)

def params(path):
    return {p.get("name"): p.text for p in sm.read_sgt_metadata(path).iter("parameter")}

root = sm.read_sgt_metadata(os.path.join(DATA, "arcsrc_RTP.tif"))
check("provenance is embedded in the GeoTIFF", root is not None and root.findtext("operation") == "Reduction to pole",
      None if root is None else root.findtext("operation"))
check("RTP parameters recorded under the replay's names",
      params(os.path.join(DATA, "arcsrc_RTP.tif")).get("INCLINATION") in ("-60.0", "-60"), params(os.path.join(DATA, "arcsrc_RTP.tif")))
pd = params(os.path.join(DATA, "arcsrc_DirC.tif"))
check("line-noise settings include the wedge", pd.get("WEDGE") in ("40.0", "40") and pd.get("AZIMUTH") in ("0.0", "0"), pd)
check("no sidecar beside a GeoTIFF", not os.path.exists(os.path.join(DATA, "arcsrc_RTP.tif.sgt.xml")))

# ---- Conv filters
app.v_mean.set(True); app.v_mean_n.set("5")
app.v_ss_std.set(True); app.v_ss_win.set("5")
app._do_apply_conv_stats(src)
pump(0.3)
r = sm.read_sgt_metadata(os.path.join(DATA, "arcsrc_Mn.tif"))
check("mean filter provenance", r is not None and r.findtext("operation") == "Mean filter")
check("windowed statistic provenance",
      params(os.path.join(DATA, "arcsrc_SS_StdDev.tif")).get("STATISTIC") == "std")

# ---- metadata viewer helpers (no windows opened in the test)
app.v_input.set(os.path.join(DATA, "arcsrc_RTP.tif"))
found = app._selected_metadata()
check("selected grid's metadata is found", found is not None and found[0].endswith("arcsrc_RTP.tif"))
txt = sm.format_sgt_metadata_text(found[1])
check("history text lists the step", "Reduction to pole" in txt and "INCLINATION" in txt)
app._save_metadata_xml()
check("Save as XML writes <grid>.sgt.xml", os.path.exists(os.path.join(DATA, "arcsrc_RTP.tif.sgt.xml")))

# ---- build a chain: RTP -> derivative, then replay it on another grid
chain1 = os.path.join(DATA, "arcsrc_RTP.tif")
import sgt_workflow as wf
from calcs.workflow import history_steps
import arcgis_utils as au
op, rec = au.step_record("derivative", DIRECTION="z", POWER=1.0)
chain2 = os.path.join(DATA, "arcsrc_RTP_dz.tif")
shutil.copy(chain1, chain2)
au.write_provenance(chain2, chain1, op, rec)
# (a real derivative result is not needed for the history test)
origin, steps = history_steps(sm.read_sgt_metadata(chain2))
plan = wf.plan_steps(steps)
check("an ArcGIS-made history can be replayed", len(plan) == 2 and all(p["replayable"] for p in plan)
      and plan[0]["operation"] == "Reduction to pole" and plan[1]["operation"] == "Derivative", [p["operation"] for p in plan])

target = make_tif("arctarget.tif", size=80, origin=(620000, 6800000), seed=5)
tinfo = au.raster_header_info(target)
check("target header info", tinfo and tinfo["authid"] == "EPSG:28350" and tinfo["width"] == 80, tinfo)
check("IGRF can be calculated for the target (no pyproj needed)", wf.check_igrf_possible(tinfo) is None)

# the replay window: drive it as the user would, without showing it
app.v_input.set(chain2)
win = G.ReplayWindow(app, "arcsrc_RTP_dz.tif", plan)
win.withdraw()
win.v_target.set(target)
win.v_date.set("2021-03-01")
win._on_click  # exists
# untick Save for the first step, as a user would by clicking
win.save[0] = False
items = [dict(p, save=win.save[i]) for i, p in enumerate(plan) if win.apply[i]]
class T:
    @staticmethod
    def check(percent=None): app._check_cancel()
res = wf.run_replay(target, items, tinfo, when=datetime.date(2021, 3, 1), task=T())
names = [os.path.basename(p) for p in res["outputs"]]
check("replay on the target: the unsaved step is deleted, the last kept",
      names == ["arctarget_RTP_d1z.tif"] and not os.path.exists(os.path.join(DATA, "arctarget_RTP.tif")), names)
fin = res["final"]
steps_t = history_steps(sm.read_sgt_metadata(fin))[1]
check("the replayed grid has the full history", [s["operation"] for s in steps_t] == ["Reduction to pole", "Derivative"],
      [s["operation"] for s in steps_t])
first = [p.text for p in sm.read_sgt_metadata(fin).iter("parameter") if p.get("name") == "INCLINATION"]
check("RTP got a new inclination from IGRF", first and abs(float(first[0]) - (-60)) > 0.5, first)
win.destroy()

# ---- the replay window works end to end through the app (threaded, with Cancel available)
app.v_input.set(chain2)
win2 = G.ReplayWindow(app, "arcsrc_RTP_dz.tif", plan)
win2.withdraw()
win2.v_target.set(target)
win2.v_date.set("2021-03-01")
win2._apply()          # closes the window and starts the job
run_loop(lambda: app._active_token is None and "Applied" in app.v_status.get(), 90)
run_loop(lambda: False, 0.3)
check("replay through the window finished", app._active_token is None and "Applied 2 steps" in app.v_status.get(), app.v_status.get())
check("results are queued for ArcGIS Pro", os.path.exists(app._pending_file) and
      "arctarget_RTP_d1z.tif" in open(app._pending_file).read())

# ---- cancel ends a job at once; the abandoned work saves nothing
state = {}
def slow():
    time.sleep(1.5)            # an uninterruptible calculation
    app._check_cancel()        # the next checkpoint
    state["wrote"] = True
app._run_in_thread(slow)
run_loop(lambda: False, 0.2)
t0 = time.time()
check("Cancel is enabled while a job runs", str(app._cancel_btn["state"]) == "normal")
app._cancel_job()
check("cancelling frees the GUI at once", app._active_token is None and str(app._cancel_btn["state"]) == "disabled"
      and app.v_status.get() == "Cancelled." and time.time() - t0 < 0.5)
run_loop(lambda: False, 2.0)
check("the abandoned job stops at its checkpoint without saving", "wrote" not in state)
check("no error dialog from a cancelled job", "Error" not in app.v_status.get())

# ---- threshold writes provenance too
app.v_thresh_cond.set("above"); app.v_thresh_above.set("50"); app.v_thresh_below.set("-9e9")
out_t = os.path.join(DATA, "arcsrc_thresh.tif")
# ArcGIS Pro's Python has no shapely, so the threshold must not need it. Wherever
# shapely is installed (e.g. a QGIS-like test environment), its import is blocked
# while the threshold runs, so the check means the same on every system.
import importlib.abc, importlib.util


class _NoShapely(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        if name == "shapely" or name.startswith("shapely."):
            raise ModuleNotFoundError(f"No module named {name!r} (blocked for this check)", name=name)
        return None


_hidden = {k: sys.modules.pop(k) for k in list(sys.modules) if k == "shapely" or k.startswith("shapely.")}
_blocker = _NoShapely()
sys.meta_path.insert(0, _blocker)
try:
    app._do_threshold(src, out_t)
    _thresh_error = None
except Exception as e_:
    _thresh_error = e_
finally:
    sys.meta_path.remove(_blocker)
    sys.modules.update(_hidden)
check("Threshold to NaN runs without shapely"
      + (" (installed here, blocked for this check)" if importlib.util.find_spec("shapely") else ""),
      _thresh_error is None, repr(_thresh_error))
check("threshold provenance", sm.read_sgt_metadata(out_t) is not None and
      sm.read_sgt_metadata(out_t).findtext("operation") == "Threshold to NaN")

# ---- MRVBF / MRRTF / slope
def make_dem(name, epsg=28350, size=120, cell=25.0):
    path = os.path.join(DATA, name)
    yy, xx = np.mgrid[0:size, 0:size]
    # a flat-floored valley (|x-60| <= 8), walls rising 6 m per 25 m cell, then a plateau
    z = (np.clip((np.abs(xx - 60) - 8) * 6.0, 0.0, 120.0) + 0.02 * yy
         + np.random.default_rng(7).normal(0, 0.05, (size, size))).astype("float32")
    ds = gdal.GetDriverByName("GTiff").Create(path, size, size, 1, gdal.GDT_Float32)
    ds.SetGeoTransform([500000 if epsg == 28350 else 115.0, cell if epsg == 28350 else 0.001, 0,
                        6900000 if epsg == 28350 else -31.0, 0, -(cell if epsg == 28350 else 0.001)])
    srs = osr.SpatialReference(); srs.ImportFromEPSG(epsg); ds.SetProjection(srs.ExportToWkt())
    b = ds.GetRasterBand(1); b.SetNoDataValue(-9999.0); b.WriteArray(z); ds = None
    return path

dem = make_dem("dem.tif")
app.v_input.set(dem)
app.v_mrvbf.set(True)
app._compute_output_path()
prev = app.v_output_preview.get()
check("the Output (auto) line lists the four MRVBF results",
      "_MRVBF" in prev and "_MRRTF" in prev and "_slope" in prev, prev)
app._do_apply_conv_stats(dem)
pump(0.3)
names = {n: os.path.join(DATA, n) for n in ("dem_MRVBF.tif", "dem_MRRTF.tif", "dem_slope.tif", "dem_MRVBF_RGB.tif")}
check("MRVBF, MRRTF, slope and the RGB composite are written", all(os.path.exists(v) for v in names.values()),
      [n for n, v in names.items() if not os.path.exists(v)])
ds = gdal.Open(names["dem_MRVBF_RGB.tif"])
check("the composite has three bands", ds is not None and ds.RasterCount == 3)
ds = None
def band(path, i=1):
    d_ = gdal.Open(path); a = d_.GetRasterBand(i).ReadAsArray().astype(float)
    nd = d_.GetRasterBand(i).GetNoDataValue(); d_ = None
    if nd is not None: a[a == nd] = np.nan
    return a
v = band(names["dem_MRVBF.tif"]); sl = band(names["dem_slope.tif"])
rf = band(names["dem_MRRTF.tif"])
floor_v, plateau_v = np.nanmean(v[:, 54:66]), np.nanmean(v[:, 100:118])
check("MRVBF is higher on the valley floor than on the plateau",
      np.nanmax(v) > 1.0 and floor_v > plateau_v, (np.nanmax(v), floor_v, plateau_v))
check("MRRTF is higher on the plateau than on the valley floor",
      np.nanmean(rf[:, 100:118]) > np.nanmean(rf[:, 54:66]), (np.nanmean(rf[:, 100:118]), np.nanmean(rf[:, 54:66])))
check("slope is in degrees: about 13.5 on the walls (6 m per 25 m cell), near 0 on the floor",
      12.5 < np.nanmedian(sl[:, 70:80]) < 14.5 and np.nanmedian(sl[:, 54:66]) < 2.0,
      (np.nanmedian(sl[:, 70:80]), np.nanmedian(sl[:, 54:66])))
r = sm.read_sgt_metadata(names["dem_MRVBF.tif"])
check("MRVBF provenance records its settings",
      r is not None and r.findtext("operation") == "Multiresolution valley bottom flatness"
      and {p.get("name") for p in r.iter("parameter")} >= {"t_slope", "max_res"})
geo = make_dem("dem_geo.tif", epsg=4326)
check("a geographic DEM is detected (MRVBF is refused for it)", au.raster_header_info(geo)["geographic"])


def make_points(name, with_sentinels=False):
    """Points on a plane z = 0.02*(x-500000) + 0.01*(y-6890000); the value is stored as text
    (as the SGTool importer writes it) in 'val' and as a number in 'num'."""
    from osgeo import ogr
    path = os.path.join(DATA, name)
    drv = ogr.GetDriverByName("ESRI Shapefile")
    ds = drv.CreateDataSource(path)
    srs = osr.SpatialReference(); srs.ImportFromEPSG(28350)
    layer = ds.CreateLayer("pts", srs, ogr.wkbPoint)
    layer.CreateField(ogr.FieldDefn("val", ogr.OFTString))
    layer.CreateField(ogr.FieldDefn("num", ogr.OFTReal))
    rng = np.random.default_rng(11)
    n = 400
    xs = 500000 + rng.uniform(0, 2000, n); ys = 6890000 + rng.uniform(0, 2000, n)
    zs = 0.02 * (xs - 500000) + 0.01 * (ys - 6890000)
    if with_sentinels:
        zs[:8] = -99999.0
    for x, y, z in zip(xs, ys, zs):
        f = ogr.Feature(layer.GetLayerDefn()); g = ogr.Geometry(ogr.wkbPoint); g.AddPoint(float(x), float(y))
        f.SetGeometry(g); f.SetField("val", str(z)); f.SetField("num", float(z)); layer.CreateFeature(f)
    ds = None
    return path


def plane_error(tif):
    d_ = gdal.Open(tif); a = d_.GetRasterBand(1).ReadAsArray().astype(float); nd = d_.GetRasterBand(1).GetNoDataValue()
    gt = d_.GetGeoTransform(); d_ = None
    if nd is not None: a[a == nd] = np.nan
    rows, cols = a.shape
    xs = gt[0] + (np.arange(cols) + 0.5) * gt[1]; ys = gt[3] + (np.arange(rows) + 0.5) * gt[5]
    X, Y = np.meshgrid(xs, ys)
    truth = 0.02 * (X - 500000) + 0.01 * (Y - 6890000)
    inner = (X > 500300) & (X < 501700) & (Y > 6890300) & (Y < 6891700)
    return float(np.nanmax(np.abs((a - truth)[inner]))), a, gt

# ---- multilevel B-spline gridding
pts = make_points("bs_pts.shp")
app._set_bspline_points(pts)
check("point fields are listed after choosing the file", "val" in app._bs_field_combo["values"] and "num" in app._bs_field_combo["values"],
      app._bs_field_combo["values"])
app._do_bspline(pts, "val", 50.0, 1e-4, 11, None)    # text field, as the importer writes it
pump(0.3)
out_bs = os.path.join(DATA, "bs_pts_val_bspline.tif")
check("gridding writes <points>_<field>_bspline.tif (QGIS naming)", os.path.exists(out_bs))
err, arr_bs, gt_bs = plane_error(out_bs)
check("the gridded surface follows the plane away from the edges", err < 1.0, err)
check("cells are the requested size and the CRS is kept",
      abs(gt_bs[1] - 50.0) < 1e-9 and "EPSG:28350" == au.raster_header_info(out_bs)["authid"], gt_bs)
rb = sm.read_sgt_metadata(out_bs)
pbs = {p_.get("name"): p_.text for p_ in rb.iter("parameter")} if rb is not None else {}
check("provenance records the gridding settings",
      rb is not None and rb.findtext("operation") == "Multilevel B-spline gridding"
      and pbs.get("data_field") == "val" and pbs.get("points_used") == "400" and pbs.get("max_levels") == "11", pbs)
pts2 = make_points("bs_sent.shp", with_sentinels=True)
app._do_bspline(pts2, "num", 50.0, 1e-4, 11, -90000.0)
err2, _a, _g = plane_error(os.path.join(DATA, "bs_sent_num_bspline.tif"))
check("points below the ignore value are dropped before gridding", err2 < 1.0, err2)
pbs2 = {p_.get("name"): p_.text for p_ in sm.read_sgt_metadata(os.path.join(DATA, "bs_sent_num_bspline.tif")).iter("parameter")}
check("the ignore value and the points used are recorded",
      pbs2.get("points_used") == "392" and pbs2.get("ignore_values_below") in ("-90000.0", "-90000"), pbs2)
# ---- Auto cell size and Max levels: flight lines 400 m apart with a point every 10 m
from osgeo import ogr
lines_path = os.path.join(DATA, "bs_lines.shp")
dsl = ogr.GetDriverByName("ESRI Shapefile").CreateDataSource(lines_path)
srsl = osr.SpatialReference(); srsl.ImportFromEPSG(28350)
ll = dsl.CreateLayer("pts", srsl, ogr.wkbPoint); ll.CreateField(ogr.FieldDefn("val", ogr.OFTReal))
for y_ in range(6888000, 6892000, 400):
    for x_ in range(500000, 504000, 10):
        f_ = ogr.Feature(ll.GetLayerDefn()); g_ = ogr.Geometry(ogr.wkbPoint); g_.AddPoint(float(x_), float(y_))
        f_.SetGeometry(g_); f_.SetField("val", 1.0); ll.CreateFeature(f_)
dsl = None
app.v_bs_cell.set("300.0"); app.v_bs_levels.set("11"); app.v_bs_auto.set(False)
app._set_bspline_points(lines_path)
app.v_bs_auto.set(True)
app._bs_auto_toggled()
run_loop(lambda: app.v_bs_levels.get() != "11", 30)
check("Auto chooses a cell size of a quarter of the line spacing (100 m)",
      abs(float(app.v_bs_cell.get()) - 100.0) <= 2.0, app.v_bs_cell.get())
check("Auto chooses Max levels for it (2 + log2(4000 / 100) -> 7)", app.v_bs_levels.get() == "7", app.v_bs_levels.get())
check("Auto explains itself", "line data" in app.v_bs_auto_info.get(), app.v_bs_auto_info.get())
check("Auto stays ticked after it sets the values", app.v_bs_auto.get())
app.v_bs_cell.set("250.0")
check("typing a cell size switches Auto off and keeps the value",
      not app.v_bs_auto.get() and app.v_bs_cell.get() == "250.0")
app.v_bs_cell.set("300.0"); app.v_bs_levels.set("11")

refused = False
try:
    au.grid_points_to_file([0, 1], [0, 1], [1, 2], os.path.join(DATA, "x.tif"), None, "z", 1.0)
except ValueError:
    refused = True
check("fewer than 3 points is refused with a clear error", refused)
ran_cancelled = {}
def slow_cb(fraction=None):
    raise G.OperationCancelled()
try:
    au.grid_points_to_file(*read_points_ogr_(pts, "num")[:3], os.path.join(DATA, "c.tif"), pts, "num", 50.0, callback=slow_cb)
except G.OperationCancelled:
    ran_cancelled["yes"] = True
check("a cancel raised from the gridder's progress callback stops it", ran_cancelled.get("yes") and not os.path.exists(os.path.join(DATA, "c.tif")))

# ---- external preview
import math
from sgt_preview_window import block_mean, stretch_to_grey
for v in (app.v_rtp, app.v_deriv, app.v_mean, app.v_dirclean, app.v_regrem):
    v.set(False)
pv = make_tif("prevsrc.tif", size=100, cell=100.0, seed=3)
app.v_input.set(pv)
app.nb.select(0); app.update()

# the calculation: a whole grid of <= 1000 cells is the full-resolution result Apply would write
app.v_deriv.set(True); app.v_deriv_dir.set("z"); app.v_deriv_pow.set("1")
res = app._compute_preview(0, pv, (0, 0, 100, 100))
app._do_apply_fft(pv)                      # what Apply writes
pump(0.3)
written = band(os.path.join(DATA, "prevsrc_d1z.tif"))
check("whole-grid preview equals the filter Apply writes", np.allclose(res["filtered"], written, equal_nan=True, atol=1e-6),
      float(np.nanmax(np.abs(res["filtered"] - written))))
check("the preview reports the operation and the cell count", "Derivative" in res["text"] and "100 x 100" in res["text"], res["text"])
app.v_deriv.set(False)

# only what is in view is calculated, from the full-resolution cells
app.v_deriv.set(True)
res = app._compute_preview(0, pv, (20.0, 30.0, 70.0, 80.0))
from calcs.GeophysicalProcessor import GeophysicalProcessor
arr_pv = au.raster_to_numpy(pv)[0]
crop = arr_pv[30:80, 20:70]
buf_ = (25, 25)   # the GUI's FFT buffer: 50% of the 50-cell crop
expect = GeophysicalProcessor(100.0, 100.0, buf_).compute_derivative(crop, direction="z", order=1.0, buffer_size=buf_)
check("view preview covers the view box", res["box"] == (20, 30, 70, 80) and res["filtered"].shape == (50, 50), (res["box"], res["filtered"].shape))
check("view preview is the filter of that crop at full detail", np.allclose(res["filtered"], expect, equal_nan=True, atol=1e-6))
check("the original crop is returned for the toggle", np.allclose(res["original"], crop, equal_nan=True))
app.v_deriv.set(False)

# big grids are block-averaged for the preview
big_pv = make_tif("prevbig.tif", size=1400, cell=50.0, seed=4)
app.v_mean.set(True); app.v_mean_n.set("3")
res = app._compute_preview(1, big_pv, None)
check("a 1400-cell grid is reduced 2 x for the whole-grid preview",
      res["filtered"].shape == (700, 700) and res["box"] == (0, 0, 1400, 1400) and "block-averaged 2" in res["text"],
      (res["filtered"].shape, res["text"]))
check("block_mean averages blocks and ignores no data",
      np.allclose(block_mean(np.array([[1.0, 3.0], [np.nan, 5.0]]), 2), [[3.0]]))
app.v_mean.set(False)

# sun shading is stretched min to max, the rest by standard deviation
app.nb.select(1); app.update()
app.v_sun.set(True)
res = app._compute_preview(1, pv, (0, 0, 100, 100))
check("sun shading is not stretched by standard deviation", res["std_clip"] is False)
app.v_sun.set(False)
rgb = stretch_to_grey(np.array([[0.0, 1.0], [np.nan, 0.5]]), std_clip=False)
check("the grey stretch maps min to 0, max to 255 and no data to light grey",
      rgb[0, 0, 0] == 0 and rgb[0, 1, 0] == 255 and rgb[1, 0, 0] == 217, rgb[:, :, 0].tolist())

# the window, the controls and following between tabs (needs the real main loop)
app.nb.select(0); app.update()
app.v_input.set(pv)
app.v_preview.set(True)
run_loop(lambda: app._preview_win is not None, 5)
win = app._preview_win
check("ticking Preview opens the preview window", win is not None and win.winfo_exists())
check("the Apply buttons read Apply Preview", all(b.cget("text") == "Apply Preview" for b in app._apply_btns.values()),
      [b.cget("text") for b in app._apply_btns.values()])
app.v_deriv.set(True)
app.v_rtp.set(True)
check("ticking a second filter unticks the first", app.v_rtp.get() and not app.v_deriv.get())
app.v_rtp.set(False)
app.v_deriv.set(True)
run_loop(lambda: win._result is not None, 40)
check("the window shows the filtered grid", win._result is not None and win._result["box"] == (0, 0, 100, 100) and "Derivative" in win.v_status.get(),
      win.v_status.get())
check("the window knows the grid size", (win.rows, win.cols) == (100, 100))
win.zoom(2.0, 100, 100)
check("zooming in narrows the view", win.view_box()[2] - win.view_box()[0] < 100, win.view_box())
view_before = win.view_box()
run_loop(lambda: win._result is not None and win._result["box"] != (0, 0, 100, 100), 40)
check("after zooming the filter is recalculated for the view",
      win._result["box"][2] - win._result["box"][0] < 100, win._result["box"])
win.zoom(0.1, 10, 10)
check("zooming out cannot go past the whole grid by much", win.cpp <= max(100 / win._canvas_size()[0], 100 / win._canvas_size()[1]) * 1.5 + 1e-9)
win.reset_view()
check("double-click / reset shows the whole grid", win.view_box() == (0.0, 0.0, 100.0, 100.0), win.view_box())

# following between tabs: the preview is kept until a filter is ticked on another tab
app.nb.select(1); app.update()
check("changing to Conv + Stats keeps the FFT filter ticked and previewed, and Conv + Stats waits",
      app.v_deriv.get() and app.v_preview.get() and app._preview_tab == 0 and app._preview_waiting == 1,
      (app.v_deriv.get(), app._preview_tab, app._preview_waiting))
check("on the waiting tab Apply to Window is available",
      str(app._window_btns[1].cget("state")) == "normal", app._window_btns[1].cget("state"))
app.nb.select(3); app.update()
check("tabs without a preview keep it too",
      app.v_preview.get() and app._preview_tab == 0 and app._preview_waiting is None and app._preview_win is not None)
app.nb.select(0); app.update()
check("back on the FFT tab the preview carries on",
      app._preview_tab == 0 and app._preview_waiting is None and app.v_deriv.get() and app.v_preview.get())
app.nb.select(1); app.update()
app.v_mean.set(True)
check("ticking a filter on the waiting tab moves the preview there (the FFT filter is unticked)",
      app._preview_tab == 1 and app.v_mean.get() and not app.v_deriv.get() and app._preview_waiting is None)
app.v_mean.set(False)
app.nb.select(0); app.update()
check("with nothing ticked on the previewed tab, the preview follows the tab shown", app._preview_tab == 0)

# Apply Preview: saves the previewed filter at full resolution and ends the preview
app.v_thg.set(True)
app._apply_fft()
check("Apply Preview closes the preview but keeps the filter ticked for the run",
      not app.v_preview.get() and app._preview_win is None)
run_loop(lambda: app._active_token is None and os.path.exists(os.path.join(DATA, "prevsrc_THG.tif")), 60)
run_loop(lambda: False, 0.3)
check("Apply Preview wrote the full-resolution result", os.path.exists(os.path.join(DATA, "prevsrc_THG.tif")))
check("the filter is unticked afterwards and the buttons read Apply again",
      not app.v_thg.get() and app._apply_btns[0].cget("text") == "Apply FFT Processing", app._apply_btns[0].cget("text"))

# Apply on a waiting tab runs the previewed filter of the other tab
app.nb.select(0); app.update()
app.v_preview.set(True); run_loop(lambda: app._preview_win is not None, 5)
app.v_ta.set(True)
app.nb.select(1); app.update()
check("the waiting tab's button reads Apply Preview", app._apply_btns[1].cget("text") == "Apply Preview")
app._apply_conv_stats()
check("Apply on the waiting tab ends the preview", not app.v_preview.get())
run_loop(lambda: app._active_token is None and os.path.exists(os.path.join(DATA, "prevsrc_TA.tif")), 60)
run_loop(lambda: False, 0.3)
check("... and saved the previewed FFT filter (tilt angle) at full resolution",
      os.path.exists(os.path.join(DATA, "prevsrc_TA.tif")))
app.nb.select(0); app.update()

# closing the window ends the preview and unticks the filters
app.v_preview.set(True); run_loop(lambda: app._preview_win is not None, 5)
app.v_agc.set(True)
app._preview_closed()
check("closing the preview window ends the preview and unticks the filters",
      not app.v_preview.get() and app._preview_win is None and not app.v_agc.get())

# ---- the preview starts where the ArcGIS Pro map is looking
import json, tempfile
# a private temp folder, so a real map-view file from a Pro session is never touched
_real_tmp = tempfile.tempdir
tempfile.tempdir = DATA
view_file = os.path.join(DATA, "sgtool_view.json")
if os.path.exists(view_file):
    os.remove(view_file)

# prevsrc.tif: 100 x 100 cells of 100 m from (500000, 6900000); cells (20,30)-(70,80)
view_same = {"extent": [502000.0, 6892000.0, 507000.0, 6897000.0], "epsg": 28350, "wkt": ""}
box = au.map_view_to_cells(view_same, pv)
check("a map view in the grid's own CRS becomes a box of cells", box is not None and
      all(abs(a - b) < 1e-6 for a, b in zip(box, (20, 30, 70, 80))), box)
srs_g = osr.SpatialReference(); srs_g.ImportFromEPSG(28350)
srs_ll = osr.SpatialReference(); srs_ll.ImportFromEPSG(4326)
for r_ in (srs_g, srs_ll):
    r_.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
to_ll = osr.CoordinateTransformation(srs_g, srs_ll)
ll_corners = [to_ll.TransformPoint(x, y)[:2] for x, y in ((502000, 6892000), (507000, 6897000))]
view_ll = {"extent": [ll_corners[0][0], ll_corners[0][1], ll_corners[1][0], ll_corners[1][1]], "epsg": 4326, "wkt": ""}
box_ll = au.map_view_to_cells(view_ll, pv)
check("a map in another CRS (lat/long) is transformed to the grid's cells",
      box_ll is not None and all(abs(a - b) < 1.5 for a, b in zip(box_ll, (20, 30, 70, 80))), box_ll)
srs_wkt = srs_g.ExportToWkt()
box_wkt = au.map_view_to_cells({"extent": [502000.0, 6892000.0, 507000.0, 6897000.0], "epsg": 0, "wkt": srs_wkt}, pv)
check("a map CRS given as text works too", box_wkt is not None and abs(box_wkt[0] - 20) < 1e-6, box_wkt)
partly = au.map_view_to_cells({"extent": [499000.0, 6890000.0, 503000.0, 6901000.0], "epsg": 28350, "wkt": ""}, pv)
check("a map view half off the grid is clipped to the grid", partly is not None and partly[0] == 0.0 and partly[1] == 0.0, partly)
check("a map view that misses the grid gives nothing",
      au.map_view_to_cells({"extent": [600000.0, 6000000.0, 601000.0, 6001000.0], "epsg": 28350, "wkt": ""}, pv) is None)

# the preview window opens on that view
with open(view_file, "w") as f:
    json.dump(view_same, f)
app.v_input.set(pv)
app.nb.select(0); app.update()
app.v_deriv.set(True)
app.v_preview.set(True)
run_loop(lambda: app._preview_win is not None and app._preview_win._result is not None, 60)
win = app._preview_win
vx0, vy0, vx1, vy1 = win._visible()
check("the preview opens centred on the map view",
      abs((vx0 + vx1) / 2 - 45) < 1.0 and abs((vy0 + vy1) / 2 - 55) < 1.0, ((vx0 + vx1) / 2, (vy0 + vy1) / 2))
check("and the whole map extent is visible", vx0 <= 20 + 1e-6 and vx1 >= 70 - 1e-6 and vy0 <= 30 + 1e-6 and vy1 >= 80 - 1e-6,
      (vx0, vy0, vx1, vy1))
check("the filter was calculated for that part of the grid, not the whole grid",
      win._result["box"][2] - win._result["box"][0] < 100 and win._result["box"][0] <= 20 + 1.5, win._result["box"])
win.reset_view()
check("double-click shows the whole grid again", np.allclose(win.view_box(), (0.0, 0.0, 100.0, 100.0), atol=0.01), win.view_box())
app._preview_match_map()
vx0, vy0, vx1, vy1 = win._visible()
check("the Match map view button goes back to the map's extent",
      abs((vx0 + vx1) / 2 - 45) < 1.0 and abs((vy0 + vy1) / 2 - 55) < 1.0, ((vx0 + vx1) / 2, (vy0 + vy1) / 2))
os.remove(view_file)
win.reset_view()
app._preview_match_map()
check("without a map view the button says why and leaves the view alone",
      "No ArcGIS Pro map view" in win.v_status.get() and np.allclose(win.view_box(), (0.0, 0.0, 100.0, 100.0), atol=0.01), win.v_status.get())
app.v_preview.set(False)
tempfile.tempdir = _real_tmp

# ---- Threshold to NaN preview, and the shape of the preview
for v in (app.v_deriv, app.v_rtp, app.v_mean, app.v_thresh_en):
    v.set(False)
app.nb.select(5); app.update()
app.v_input.set(pv)
app.v_thresh_cond.set("above"); app.v_thresh_above.set("40"); app.v_thresh_below.set("-9e9")
app.v_thresh_en.set(True)
res = app._compute_preview(5, pv, (0, 0, 100, 100))
check("the threshold preview marks the values above the threshold as no data",
      "Threshold to NaN" in res["text"] and np.array_equal(np.isnan(res["filtered"]), res["original"] > 40)
      and np.isnan(res["filtered"]).any(), res["text"])
out_thr = os.path.join(DATA, "prevsrc_Clean.tif")
if os.path.exists(out_thr):
    os.remove(out_thr)
app._do_threshold(pv, out_thr)
pump(0.3)
check("the threshold preview matches what Apply writes",
      np.array_equal(np.isnan(res["filtered"]), np.isnan(band(out_thr))))
app.v_thresh_en.set(False)

# following onto the Utils tab, and Apply Preview there
app.nb.select(0); app.update()
app.v_preview.set(True)
run_loop(lambda: app._preview_win is not None, 5)
app.nb.select(5); app.update()
check("Preview follows onto the Utils tab", app.v_preview.get() and app._preview_tab == 5
      and app._apply_btns[5].cget("text") == "Apply Preview", app._apply_btns[5].cget("text"))
app.v_thresh_en.set(True)
win = app._preview_win
run_loop(lambda: win._result is not None and "Threshold" in win.v_status.get(), 40)
check("the window shows the threshold", win._result is not None and "Threshold" in win.v_status.get(), win.v_status.get())
if os.path.exists(out_thr):
    os.remove(out_thr)
app._apply_threshold()
run_loop(lambda: app._active_token is None and os.path.exists(out_thr), 60)
run_loop(lambda: not app.v_thresh_en.get(), 5)
check("Apply Preview on the Utils tab writes the result, unticks the threshold and ends the preview",
      os.path.exists(out_thr) and not app.v_thresh_en.get() and not app.v_preview.get() and app._preview_win is None)
check("the button reads Apply Threshold again", app._apply_btns[5].cget("text") == "Apply Threshold \u2192 NaN", app._apply_btns[5].cget("text"))

# the preview window takes the shape of the ArcGIS Pro map canvas
_real_tmp = tempfile.tempdir
tempfile.tempdir = DATA
view_file = os.path.join(DATA, "sgtool_view.json")
wide = {"extent": [502000.0, 6893000.0, 507000.0, 6896000.0], "epsg": 28350, "wkt": ""}   # 5000 x 3000 m
with open(view_file, "w") as f:
    json.dump(wide, f)
app.nb.select(0); app.update()
app.v_input.set(pv)
app.v_deriv.set(True)
app.v_preview.set(True)
run_loop(lambda: app._preview_win is not None and app._preview_win._result is not None, 60)
win = app._preview_win
run_loop(lambda: False, 0.6)      # let the window manager resize the window
cw_, ch_ = win.canvas.winfo_width(), win.canvas.winfo_height()
check("the preview canvas has the map canvas's shape (5:3)", abs(cw_ / ch_ - 5 / 3) < 0.06, (cw_, ch_, cw_ / ch_))
vx0, vy0, vx1, vy1 = win._visible()
check("and shows exactly the map's extent (cells 20-70 by 40-70)",
      abs(vx0 - 20) < 1.5 and abs(vx1 - 70) < 1.5 and abs(vy0 - 40) < 1.5 and abs(vy1 - 70) < 1.5, (vx0, vy0, vx1, vy1))
tall = {"extent": [503000.0, 6892000.0, 505000.0, 6896000.0], "epsg": 28350, "wkt": ""}  # 2000 x 4000 m, 1:2
with open(view_file, "w") as f:
    json.dump(tall, f)
app._preview_match_map()
run_loop(lambda: False, 0.6)      # let the window manager resize the window
cw_, ch_ = win.canvas.winfo_width(), win.canvas.winfo_height()
vx0, vy0, vx1, vy1 = win._visible()
check("the tall map is also fitted exactly (cells 30-50 by 40-80)", abs(vx0 - 30) < 2.0 and abs(vx1 - 50) < 2.0 and abs(vy0 - 40) < 2.0 and abs(vy1 - 80) < 2.0, (vx0, vy0, vx1, vy1))
check("Match map view reshapes the window for a tall map (1:2)", abs(cw_ / ch_ - 0.5) < 0.04, (cw_, ch_, cw_ / ch_))
os.remove(view_file)
app.v_preview.set(False)

# cells that are not square are drawn true
ns = os.path.join(DATA, "prevnonsq.tif")
ds = gdal.GetDriverByName("GTiff").Create(ns, 80, 40, 1, gdal.GDT_Float32)
ds.SetGeoTransform([500000, 100, 0, 6900000, 0, -50])
srs_ = osr.SpatialReference(); srs_.ImportFromEPSG(28350); ds.SetProjection(srs_.ExportToWkt())
b_ = ds.GetRasterBand(1); b_.SetNoDataValue(-9999.0); b_.WriteArray(np.random.default_rng(2).normal(0, 1, (40, 80)).astype("float32")); ds = None
app.v_input.set(ns)
app.v_deriv.set(True)
app.v_preview.set(True)
run_loop(lambda: app._preview_win is not None and app._preview_win._result is not None, 60)
win = app._preview_win
check("the window knows the cells are twice as wide as high", abs(win.ratio - 0.5) < 1e-9, win.ratio)
cw_, ch_ = win._canvas_size()
shown_w = 80 / win.cpp; shown_h = 40 * win.ratio / win.cpp
check("the whole grid is drawn in its true proportions (8000 m by 2000 m = 4:1)", abs(shown_w / shown_h - 4.0) < 0.01, shown_w / shown_h)
check("fits the canvas", shown_w <= cw_ + 1 and shown_h <= ch_ + 1)
app.v_preview.set(False)
tempfile.tempdir = _real_tmp

# ---- the Help tab shows the QGIS help text, with working links
htxt = app._help_text
shown = htxt.get("1.0", "end")
check("the help text is the QGIS plugin's (waxi4, Noddy, code repository, Euler credit)",
      all(w in shown for w in ("WAXI/Agate", "Atlas of Structural Geophysics", "Code Repository", "Reliable Euler method")))
link_tags = [t for t in htxt.tag_names() if t.startswith("link") and t != "link"]
check("it has clickable links", len(link_tags) >= 10, len(link_tags))
opened = []
_open = G.webbrowser.open
G.webbrowser.open = lambda url: opened.append(url)
try:
    app.nb.select(app.nb.index("end") - 1)  # the Help tab is the last one
    pump(0.5)
    first = link_tags[0]
    box = htxt.bbox(htxt.tag_ranges(first)[0])
    if box:
        htxt.event_generate("<Motion>", x=box[0] + 2, y=box[1] + 2)
        htxt.event_generate("<Button-1>", x=box[0] + 2, y=box[1] + 2)
        pump(0.3)
finally:
    G.webbrowser.open = _open
check("clicking a link opens its address in the browser", opened[:1] == ["https://waxi4.org"], (box, opened))
tab_h = htxt.master.winfo_height() - htxt.master.winfo_children()[0].winfo_height()
check("the help text box fills its tab (no separate outer scroll area)",
      tab_h > 100 and htxt.winfo_height() >= tab_h - 20 and not hasattr(htxt.master, "_canvas"),
      (htxt.winfo_height(), tab_h))

# ---- new filters, the Multiband tab, collapsible groups and Replace existing layer
check("tabs in the new order",
      [app.nb.tab(i, "text") for i in range(app.nb.index("end"))] ==
      ["FFT Filters+", "Conv + Stats", "Multiband", "Grid + Wavelets", "Petrophys", "Utils", "Help"],
      [app.nb.tab(i, "text") for i in range(app.nb.index("end"))])

# edge detectors (Conv + Stats tab), drawn without smoothing
app.nb.select(1); app.update()
app.v_input.set(pv)
for name in ("v_nstd", "v_nav"):
    getattr(app, name).set(True)
    res = app._compute_preview(1, pv, (0, 0, 100, 100))
    check(f"{name[2:]} previews, unsmoothed",
          np.isfinite(res["filtered"]).any() and res["smooth"] is False and res["mode"] == "grey",
          res["text"])
    getattr(app, name).set(False)
from calcs.EdgeFilters import nstd as _nstd, nav_edge as _nav
app.v_nav.set(True); app.v_nav_win.set("7"); app.v_nav_cof.set("2")
app._do_apply_conv_stats(pv)
pump(0.3)
out_nav = os.path.join(DATA, "prevsrc_NAV.tif")
check("NAV-Edge Apply writes <grid>_NAV.tif matching the calculation",
      os.path.exists(out_nav) and np.allclose(band(out_nav), _nav(band(pv), 7, 2.0), equal_nan=True, atol=1e-5))
from calcs.sgt_metadata import read_sgt_metadata
meta = read_sgt_metadata(out_nav)
check("its provenance is the shared table's (replayable)",
      meta is not None and "NAV-Edge" in str(meta.findtext(".//operation") or ""))

# domain detection (Conv + Stats) and the local anisotropy preview
app.nb.select(1); app.update()
for name in ("v_snn", "v_kuw"):
    getattr(app, name).set(True)
    res = app._compute_preview(1, pv, (0, 0, 100, 100))
    check(f"{name[2:]} previews", np.isfinite(res["filtered"]).any() and res["mode"] == "grey", res["text"])
    getattr(app, name).set(False)
app.v_ss_aniso.set(True)
res = app._compute_preview(1, pv, (0, 0, 100, 100))
f = res["filtered"]
check("local anisotropy previews the orientation, in cyclic colours, unsmoothed",
      res["mode"] == "cyclic" and res["smooth"] is False and np.nanmin(f) >= 0 and np.nanmax(f) <= 180,
      res["text"])
app.v_ss_aniso.set(False)
from sgt_preview_window import cyclic_colours, stretch_to_rgb
cc = cyclic_colours(np.array([[0.0, 90.0], [180.0, np.nan]]))
check("the colour wheel is cyclic (0 and 180 degrees the same colour)",
      np.array_equal(cc[0, 0], cc[1, 0]) and not np.array_equal(cc[0, 0], cc[0, 1]))

# a 3-band K / Th / U grid with no band names (as many radiometric grids are)
rad3 = os.path.join(DATA, "kthu.tif")
rng3 = np.random.default_rng(7)
kk = 1.5 + rng3.random((60, 80)); tt = 10 + 4 * kk + rng3.random((60, 80)); uu = 2 + 0.2 * tt
kk[20:30, 20:30] *= 2   # potassic alteration
ds = gdal.GetDriverByName("GTiff").Create(rad3, 80, 60, 3, gdal.GDT_Float32)
ds.SetGeoTransform([500000, 100, 0, 6900000, 0, -100])
srs = osr.SpatialReference(); srs.ImportFromEPSG(28350); ds.SetProjection(srs.ExportToWkt())
for i, a in enumerate((kk, tt, uu)):
    b_ = ds.GetRasterBand(i + 1); b_.SetNoDataValue(-9999.0); b_.WriteArray(a.astype("float32"))
ds = None
app.nb.select(2); app.update()
app.v_input.set(rad3); app.update()
check("a 3-band input fills K, eTh and eU (bands 1, 2, 3)",
      [app._rad_sources()[i][1] for i in range(3)] == [1, 3, 2])   # sources are K, eU, eTh
for name, suffix in (("v_efimov", "_Efimov"), ("v_kd", "_Kd"), ("v_ud", "_Ud"),
                     ("v_terngrad", "_TernGrad"), ("v_logratio", "_CLR")):
    getattr(app, name).set(True)
    res = app._compute_preview(2, rad3, (0, 0, 80, 60))
    check(f"{suffix[1:]} previews on the Multiband tab", np.isfinite(res["filtered"]).any(), res["text"])
    getattr(app, name).set(False)
app.v_pca.set(True)
try:
    import sklearn  # noqa: F401  (installed by the toolbox's Set Up Python Environment)
    res = app._compute_preview(2, rad3, (0, 0, 80, 60))
    check("PCA previews components 1-3 as an RGB image",
          res["mode"] == "rgb" and res["filtered"].shape == (3, 60, 80), res["text"])
    check("the RGB stretch gives an 8-bit image", stretch_to_rgb(res["filtered"]).shape == (60, 80, 3))
except ImportError:
    try:
        app._compute_preview(2, rad3, (0, 0, 80, 60)); msg = ""
    except RuntimeError as e:
        msg = str(e)
    check("without scikit-learn the PCA preview says how to get it", "Set Up Python Environment" in msg, msg)
app.v_pca.set(False)
app.v_kd.set(True); app.v_logratio.set(True); app.v_logratio_type.set("ILR")
app._do_apply_multi(rad3)
pump(0.3)
kd_out, ilr_out = os.path.join(DATA, "kthu_Kd.tif"), os.path.join(DATA, "kthu_ILR.tif")
kd_arr = band(kd_out) if os.path.exists(kd_out) else None
check("Apply Multiband writes Kd, high over the potassic block",
      kd_arr is not None and np.nanmean(kd_arr[20:30, 20:30]) > 0.5 > abs(np.nanmedian(kd_arr)),
      None if kd_arr is None else (np.nanmean(kd_arr[20:30, 20:30]), np.nanmedian(kd_arr)))
ilr_ds = gdal.Open(ilr_out) if os.path.exists(ilr_out) else None
check("... and the ILR as a 2-band grid", ilr_ds is not None and ilr_ds.RasterCount == 2)
ilr_ds = None
app.v_rad_U_band.set("Band 1")
app.v_rad_Th_band.set("Band 2"); app.v_rad_K_band.set("Band 1")
try:
    app._rad_sources(); same = None
    from calcs.Radiometrics import north_up_frame, read_stack
    gt_, c_, r_, w_ = north_up_frame(rad3)
    read_stack(app._rad_sources(), gt_, c_, r_, w_)
except ValueError as e:
    same = str(e)
check("K and eU on the same band is refused", same is not None and "same band" in same, same)

# Replace existing layer: off keeps the earlier result and numbers the new one
app.v_input.set(pv)
app.v_replace.set(False)
app.v_nstd.set(True)
app._do_apply_conv_stats(pv); pump(0.3)
app.v_nstd.set(True)
app._do_apply_conv_stats(pv); pump(0.3)
check("Replace existing layer off: a second run is saved as _NSTD_1",
      os.path.exists(os.path.join(DATA, "prevsrc_NSTD.tif"))
      and os.path.exists(os.path.join(DATA, "prevsrc_NSTD_1.tif")))
app.v_replace.set(True)
app.v_nstd.set(True)
app._do_apply_conv_stats(pv); pump(0.3)
check("Replace existing layer on: no _NSTD_2", not os.path.exists(os.path.join(DATA, "prevsrc_NSTD_2.tif")))
check("Replace existing layer is remembered", G._load_settings().get("replace_existing") is True)

# collapsible groups
sec = next(w for w in app._tab_frames[1].inner.winfo_children()
           if isinstance(w, G.CollapsibleSection) and w._text == "Edge Detectors")
rows_before = [c for c in sec.winfo_children() if c.winfo_manager()]
sec.toggle(); app.update()
folded = [c for c in sec.winfo_children() if c.winfo_manager() and c is not getattr(sec, "_stub", None)]
sec.toggle(); app.update()
rows_after = [c for c in sec.winfo_children() if c.winfo_manager()]
check("a group folds away and opens again with all its rows",
      len(rows_before) >= 2 and not folded and rows_after == rows_before,
      (len(rows_before), len(folded), len(rows_after)))
check("its folded state is remembered (open again)", G._load_settings()["sections"]["Edge Detectors"] is True)

# ---- variable continuation
dem_path = os.path.join(DATA, "vc_dem.tif")
yy, xx = np.mgrid[0:50, 0:50]
dem = (200 + 150 * np.sin(xx / 8.0) * np.cos(yy / 6.0)).astype("float32")  # 50 x 50 cells of 200 m
ds = gdal.GetDriverByName("GTiff").Create(dem_path, 50, 50, 1, gdal.GDT_Float32)
ds.SetGeoTransform([500000, 200.0, 0, 6900000, 0, -200.0])
srs = osr.SpatialReference(); srs.ImportFromEPSG(28350); ds.SetProjection(srs.ExportToWkt())
ds.GetRasterBand(1).WriteArray(dem); ds = None
app.nb.select(0); app.update()
app.v_input.set(pv)
app.v_cont.set(True); app.v_cont_dir.set("variable"); app.update()
check("variable continuation shows the surfaces and hides the single height",
      app._vc_frame.winfo_manager() == "pack" and not app._cont_h_entry.winfo_manager())
app.v_vc_obs_mode.set("Baro (constant height)"); app.v_vc_obs_value.set("600")
app.v_vc_out_mode.set("Drape (DEM + clearance)"); app.v_vc_out_grid.set(dem_path); app.v_vc_out_value.set("80")
before = set(os.listdir(DATA))
app._do_apply_fft(pv); pump(0.3)
new = sorted(f for f in set(os.listdir(DATA)) - before if "_VC" in f and f.endswith(".tif"))
check("variable continuation writes a _VC grid", len(new) == 1, new)
if new:
    vc = band(os.path.join(DATA, new[0]))
    src = band(pv)
    check("... with data wherever the input has data", np.isfinite(vc[np.isfinite(src)]).all())
    root = sm.read_sgt_metadata(os.path.join(DATA, new[0]))
    check("... and its provenance", root is not None
          and root.findtext("operation") == "Variable continuation (Taylor series)"
          and params(os.path.join(DATA, new[0])).get("output") == "vc_dem.tif + 80 m",
          None if root is None else (root.findtext("operation"), params(os.path.join(DATA, new[0]))))
app.v_cont.set(True)  # Apply unticks it when it finishes
res = app._compute_preview(0, pv, (10, 10, 60, 60))
check("the preview runs variable continuation on its window",
      res["filtered"].shape == (50, 50) and np.isfinite(res["filtered"]).any(), res.get("text"))
warns = []
_showwarning = G.messagebox.showwarning
G.messagebox.showwarning = lambda title, msg, **k: warns.append(msg)
app.v_vc_obs_mode.set("Drape (DEM + clearance)"); app.v_vc_obs_grid.set(dem_path); app.v_vc_obs_value.set("80")
app.v_vc_out_mode.set("Baro (constant height)"); app.v_vc_out_value.set("100")  # below the hills
app.v_cont.set(True)
app._do_apply_fft(pv); pump(0.5)
G.messagebox.showwarning = _showwarning
check("an output height below the topography gives a warning",
      any("below the topography" in w for w in warns), warns)
app.v_cont.set(True); app.v_cont_dir.set("up"); app.update()
check("... and the surfaces hide again", not app._vc_frame.winfo_manager()
      and app._cont_h_entry.winfo_manager() == "pack")

# ---- Remove IGRF: the IGRF at every cell, saved, and subtracted (only the residual added)
from calcs.igrf.igrf_field import calc_igrf, grid_igrf, _to_lonlat
# a TMI grid: the anomaly grid prevsrc.tif plus the IGRF
ds = gdal.Open(pv); anom_ = ds.GetRasterBand(1).ReadAsArray().astype(float); gt_ = ds.GetGeoTransform(); ds = None
_inc, _dec, F_true = grid_igrf(gt_, anom_.shape, "EPSG:28350", 2020.5)
tmi_src = os.path.join(DATA, "tmi.tif")
ds = gdal.GetDriverByName("GTiff").Create(tmi_src, anom_.shape[1], anom_.shape[0], 1, gdal.GDT_Float32)
ds.SetGeoTransform(gt_); s_ = osr.SpatialReference(); s_.ImportFromEPSG(28350); ds.SetProjection(s_.ExportToWkt())
ds.GetRasterBand(1).SetNoDataValue(-9999.0); ds.GetRasterBand(1).WriteArray((anom_ + F_true).astype("float32")); ds = None
queued, warns = [], []
_rec, _sw = app._record_pending, G.messagebox.showwarning
app._record_pending = lambda path: (queued.append(os.path.basename(path)), _rec(path))
G.messagebox.showwarning = lambda title, msg, **k: warns.append(msg)
app.nb.select(0); app.update()
for _n in app.PREVIEW_FILTERS[0]:  # nothing else ticked from the checks above
    if app._filter_var(_n) is not None:
        app._filter_var(_n).set(False)
app.v_input.set(tmi_src); app.v_igrf_year.set("2020.5")
check("Remove IGRF is a tickbox on the FFT tab, run by Apply", app._filter_var("v_remigrf") is not None
      and "v_remigrf" in app.PREVIEW_FILTERS[0] and "v_remigrf" in app.PREVIEW_NOT_POSSIBLE)
app.v_remigrf.set(True)
app._do_apply_fft(tmi_src); pump(0.5)
igrf_tif, rmi_tif = os.path.join(DATA, "tmi_IGRF.tif"), os.path.join(DATA, "tmi_RMI.tif")
check("Remove IGRF writes the IGRF grid and the residual", os.path.exists(igrf_tif) and os.path.exists(rmi_tif))
if os.path.exists(igrf_tif) and os.path.exists(rmi_tif):
    F_, rmi_, tmi_ = band(igrf_tif), band(rmi_tif), band(tmi_src)
    check("... the residual is the grid minus the IGRF", np.allclose(rmi_, tmi_ - F_, atol=1e-2, equal_nan=True))
    check("... which gives the anomaly back (to float32 precision)",
          np.nanmax(np.abs(rmi_ - anom_)) < 0.05, np.nanmax(np.abs(rmi_ - anom_)))
    lon_, lat_ = _to_lonlat("EPSG:28350").transform(gt_[0] + gt_[1] / 2, gt_[3] + gt_[5] / 2)  # top-left cell centre
    check("... the IGRF is the field at each cell", abs(F_[0, 0] - calc_igrf(2020.5, 0.0, lat_, lon_)[2]) < 0.05,
          (F_[0, 0], calc_igrf(2020.5, 0.0, lat_, lon_)[2]))
    root_ = sm.read_sgt_metadata(rmi_tif)
    check("... with its provenance", root_ is not None and root_.findtext("operation") == "Remove IGRF (TMI - IGRF)")
check("... only the residual is added to the map", queued == ["tmi_RMI.tif"], queued)
check("... and there is no anomaly warning for a TMI grid", not warns, warns)
app.v_input.set(pv); app.v_remigrf.set(True)
app._do_apply_fft(pv); pump(0.5)  # an anomaly grid: the IGRF is already removed
check("Remove IGRF warns on a grid that already has the IGRF removed",
      any("already has the IGRF removed" in w for w in warns), warns)
app._record_pending, G.messagebox.showwarning = _rec, _sw
app.v_remigrf.set(False)
check("Ctrl+click on Remove IGRF is linked to its section", G.REFERENCE_BY_VARIABLE.get("v_remigrf") == "Remove IGRF")

# ---- Ctrl+click: the filter's section of the reference
import webbrowser
opened = []
_wb_open = webbrowser.open
webbrowser.open = lambda url, *a, **k: opened.append(url)
names = {str(v): a for a, v in vars(app).items() if isinstance(v, G.tk.Variable)}
def find_check(attr):
    stack = [app]
    while stack:
        w = stack.pop(); stack.extend(w.winfo_children())
        if isinstance(w, G.tk.Checkbutton) and names.get(str(w.cget("variable"))) == attr:
            return w
cb = find_check("v_ta")
app.nb.select(0); app.update()
app.v_ta.set(False); app.update()
_really = G.SGToolApp._ctrl_really_down
G.SGToolApp._ctrl_really_down = staticmethod(lambda: True)  # as if Ctrl is held
cb.event_generate("<Control-Button-1>", x=5, y=5); cb.event_generate("<Control-ButtonRelease-1>", x=5, y=5)
app.update()
check("Ctrl+click on Tilt Angle opens its section of the reference",
      bool(opened) and opened[-1].endswith("docs/reference.md#tilt-angle-"), opened)
check("... without ticking it", not app.v_ta.get())
app.v_cont_dir.set("variable")
find_check("v_cont").event_generate("<Control-Button-1>", x=5, y=5); app.update()
check("Ctrl+click on Continuation with direction variable opens Variable continuation",
      bool(opened) and opened[-1].endswith("#variable-continuation-"), opened[-1:])
app.v_cont_dir.set("up"); app.v_cont.set(False)
# Tk on Windows can keep believing Ctrl is held after it was released in the
# browser a Ctrl+click opened: such a click must act as an ordinary one
G.SGToolApp._ctrl_really_down = staticmethod(lambda: False)
opened.clear(); app.v_ta.set(False); app.update()
cb.event_generate("<Enter>", x=5, y=5)
cb.event_generate("<ButtonPress-1>", x=5, y=5, state=4)
cb.event_generate("<ButtonRelease-1>", x=5, y=5, state=4)
app.update()
check("a click Tk wrongly marks as Ctrl+click ticks the box", app.v_ta.get())
check("... and opens no reference", not opened, opened)
app.v_ta.set(False)
G.SGToolApp._ctrl_really_down = _really
from sgt_reference import HINT
check("its tooltip ends with the hint", cb._sgt_tip.text.endswith(HINT), cb._sgt_tip.text[-60:])
webbrowser.open = _wb_open

# ---- Form Lines (Conv + Stats tab), both methods
import arcgis_formlines as FL
from osgeo import ogr
stripes = os.path.join(DATA, "stripes.tif")
yy, xx = np.mgrid[0:90, 0:120]
wave = np.cos(2 * np.pi * (xx + 0.3 * yy) / 10.0).astype("float32")


def make_grid(path, data, x0=500000.0, y0=6900000.0, cell=100.0, epsg=28350, nodata=None):
    ds = gdal.GetDriverByName("GTiff").Create(path, data.shape[1], data.shape[0], 1, gdal.GDT_Float32)
    ds.SetGeoTransform([x0, cell, 0, y0, 0, -cell])
    ref = osr.SpatialReference(); ref.ImportFromEPSG(epsg); ds.SetProjection(ref.ExportToWkt())
    if nodata is not None:
        ds.GetRasterBand(1).SetNoDataValue(nodata)
    ds.GetRasterBand(1).WriteArray(data); ds = None


make_grid(stripes, wave)
app.nb.select(1); app.update()
app.v_input.set(stripes)
app._do_form_lines(stripes, *app._form_line_settings()); pump(0.3)
shp = os.path.join(DATA, "stripes_formlines.shp")
ds = ogr.Open(shp)
lay = ds.GetLayer() if ds else None
strikes = [f.GetField("strike") for f in lay] if lay else []
check("form lines are traced and saved as a shapefile with their strike",
      len(strikes) >= 5 and abs(np.median(strikes) - (180 - np.degrees(np.arctan(0.3)))) < 5
      or abs(np.median(strikes or [999]) - np.degrees(np.arctan(0.3))) < 5, strikes[:5])
check("... in the grid's coordinate system", lay is not None and "50" in lay.GetSpatialRef().GetName(),
      lay and lay.GetSpatialRef().GetName())
if lay:
    lay.ResetReading()
    first_ = lay.GetNextFeature()  # (kept: it owns the geometry)
    g0 = first_.GetGeometryRef()
    col = (np.array([g0.GetX(i) for i in range(g0.GetPointCount())]) - 500000) / 100 - 0.5
    row = (6900000 - np.array([g0.GetY(i) for i in range(g0.GetPointCount())])) / 100 - 0.5
    on_crest = np.cos(2 * np.pi * (col + 0.3 * row) / 10.0)
    check("... and lies on a crest of the grid", on_crest.min() > 0.8, on_crest.min())
ds = lay = first_ = g0 = None
with open(app._pending_file) as f:
    check("... and waits to be added to the map", shp in json.load(f))
app._do_form_lines(stripes, *app._form_line_settings())
check("a second run is numbered, not overwritten", os.path.exists(os.path.join(DATA, "stripes_formlines_1.shp")))
app.v_fl_method.set(FL.METHODS[1])
app._fl_vars[FL.METHODS[1]]["wavelength"].set("10"); app.update()
phase_, set_ = app._form_line_settings()
check("the phase method has its own settings", phase_ and set_["wavelength"] == 10 and "seed" not in set_, set_)
app._do_form_lines(stripes, phase_, set_); pump(0.3)
ds = ogr.Open(os.path.join(DATA, "stripes_phaseformlines.shp"))
kinds = {f.GetField("polarity") for f in ds.GetLayer()} if ds else set()
ds = None
check("the phase method saves crest and trough lines", kinds == {"crest", "trough"}, kinds)
app.v_fl_method.set(FL.METHODS[0])
app._fl_vars[FL.METHODS[0]]["stop"].set("0.95")
try:
    app._form_line_settings(); why = ""
except ValueError as e:
    why = str(e)
check("Stop larger than Seed is refused", "Stop must not be larger" in why, why)
app._fl_vars[FL.METHODS[0]]["stop"].set("0.55")

# ---- clip to a polygon file, in another coordinate system
poly = os.path.join(DATA, "clip_area.shp")
ll = osr.SpatialReference(); ll.ImportFromEPSG(4326); ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
mga = osr.SpatialReference(); mga.ImportFromEPSG(28350); mga.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
tri = ogr.CreateGeometryFromWkt("POLYGON((502030 6898970,506030 6898970,502030 6894970,502030 6898970))")
tri.Transform(osr.CoordinateTransformation(mga, ll))
ds = ogr.GetDriverByName("ESRI Shapefile").CreateDataSource(poly)
lay = ds.CreateLayer("clip_area", ll, ogr.wkbPolygon)
ft = ogr.Feature(lay.GetLayerDefn()); ft.SetGeometry(tri); lay.CreateFeature(ft)
ft = lay = ds = None
app._do_clip_to_polygon(stripes, poly); pump(0.3)
clipped = os.path.join(DATA, "stripes_clip.tif")
ds = gdal.Open(clipped)
check("Clip to Polygon writes <grid>_clip.tif", ds is not None)
if ds is not None:
    gt = ds.GetGeoTransform(); cut = ds.ReadAsArray(); nd = ds.GetRasterBand(1).GetNoDataValue(); ds = None
    check("... cut on the grid's cell edges to the polygon's extent",
          gt[0] == 502000 and gt[3] == 6899000 and cut.shape == (41, 41), (gt, cut.shape))
    check("... values unchanged inside, no data outside",
          nd == -9999 and cut[-1, -1] == -9999
          and np.array_equal(cut[cut != nd], wave[10:51, 20:61][cut != nd])
          and 0.4 < (cut != nd).mean() < 0.6, (nd, (cut != nd).mean()))
far = os.path.join(DATA, "far.tif")
make_grid(far, wave, x0=700000.0)
try:
    au.clip_grid_to_polygon(far, poly, os.path.join(DATA, "far_clip.tif")); why = ""
except ValueError as e:
    why = str(e)
check("a polygon off the grid is refused and leaves no file",
      "do not overlap" in why and not os.path.exists(os.path.join(DATA, "far_clip.tif")), why)

# ---- ER Mapper projections
def make_ers(name, projection, datum):
    wave.tofile(os.path.join(DATA, name))
    path = os.path.join(DATA, name + ".ers")
    with open(path, "w") as f:
        f.write(f"""DatasetHeader Begin
\tVersion\t= "6.0"
\tDataSetType\t= ERStorage
\tDataType\t= Raster
\tByteOrder\t= LSBFirst
\tCoordinateSpace Begin
\t\tDatum\t= "{datum}"
\t\tProjection\t= "{projection}"
\t\tCoordinateType\t= EN
\t\tUnits\t= "METERS"
\t\tRotation\t= 0:0:0.0
\tCoordinateSpace End
\tRasterInfo Begin
\t\tCellType\t= IEEE4ByteReal
\t\tNullCellValue\t= -9999
\t\tCellInfo Begin
\t\t\tXdimension\t= 100
\t\t\tYdimension\t= 100
\t\tCellInfo End
\t\tNrOfLines\t= 90
\t\tNrOfCellsPerLine\t= 120
\t\tRegistrationCoord Begin
\t\t\tEastings\t= 500000
\t\t\tNorthings\t= 1500000
\t\tRegistrationCoord End
\t\tNrOfBands\t= 1
\tRasterInfo End
DatasetHeader End
""")
    return path


ers = make_ers("mga", "MGA55", "GDA94")
check("an ER Mapper MGA55 grid is EPSG:28355", au.raster_header_info(ers)["authid"] == "EPSG:28355",
      au.raster_header_info(ers)["authid"])
a_, nd_, lx_, ly_, cx_, cy_, sr_ = au.raster_to_numpy(ers)
out_ers = os.path.join(DATA, "mga_out.tif")
au.numpy_to_raster(a_, out_ers, lx_, ly_, cx_, cy_, sr_, nd_)
ref = au.raster_header_info(out_ers)
check("... and so are the grids made from it", ref["authid"] == "EPSG:28355" and ref["crs_name"].startswith("GDA94"), ref)
adi = make_ers("adindan", "NUTM29", "ADINDAN")
inf = au.raster_header_info(adi)
check("NUTM29 on Adindan, which has no EPSG code, gets the West African datum shift",
      not inf["authid"] and "Burkina" in inf["wkt"], (inf["authid"], inf["wkt"][:150]))
shim, crs_ = au.worms_reference(adi)
check("worms take a grid without an EPSG code", shim.crs().authid() == inf["wkt"] == crs_)

# ---- the FFT buffer: a percentage, shown in cells for the selected grid
app.v_input.set(stripes)
check("the FFT buffer is 50% each way and its size is shown", app.v_buf_cells.get() == "= 60 x 45 pixels each side",
      app.v_buf_cells.get())
app.v_buf.set("100")
check("... updated with the percentage", app.v_buf_cells.get() == "= 120 x 90 pixels each side", app.v_buf_cells.get())
app.v_buf.set("5000")
check("... and it says what it takes when it is not valid", "up to 200" in app.v_buf_cells.get(), app.v_buf_cells.get())
app.v_buf.set("50"); app.v_input.set(pv)
check("... and updated when another grid is selected", app.v_buf_cells.get() == "= 50 x 50 pixels each side",
      app.v_buf_cells.get())
check("FFT steps record it, others do not",
      au.with_fft_buffer(au.step_record("tilt_angle"), "50%")[1].get("fft_buffer") == "50%"
      and "fft_buffer" not in au.with_fft_buffer(au.step_record("mean_filter", SIZE=3), "50%")[1])
from calcs.sgt_metadata import read_sgt_metadata as _rm, sgt_metadata_xml_text as _xt
check("the grid Apply wrote has it in its history", "50%" in _xt(_rm(os.path.join(DATA, "prevsrc_d1z.tif"))))

# ---- the memory check of the FFT filters
import calcs.fftutil as FU
_free, _warn, _run = FU.available_memory, G.messagebox.showwarning, app._run_in_thread
warned, started = [], []
G.messagebox.showwarning = lambda t, m, **k: warned.append((t, m))
app._run_in_thread = lambda func, *args: started.append((func.__name__, args))
_prechecked_clips = lambda: [f for f in os.listdir(DATA) if f.startswith("stripes_clip")]
try:
    app.nb.select(0); app.update()
    app.v_input.set(stripes); app.v_deriv.set(True)
    est = FU.fft_memory_estimate(90, 120, (45, 60))
    kept = 8 * 90 * 120
    FU.available_memory = lambda: 10 * est["ram"] + kept
    app._apply_fft()
    check("enough memory: runs in memory", started[-1] == ("_do_apply_fft", (stripes, None)), started)
    real = FU.fft_memory_estimate
    FU.fft_memory_estimate = lambda *a: dict(real(*a), disk_ram=real(*a)["ram"] / 4)
    FU.available_memory = lambda: est["ram"] / 2 + kept
    app._apply_fft()
    check("not enough: uses a disk cache and the status says so",
          started[-1] == ("_do_apply_fft", (stripes, tempfile.gettempdir())) and not warned
          and "disk cache" in app.v_status.get(), (started[-1], warned, app.v_status.get()))
    n = len(started)
    FU.available_memory = lambda: 1000
    app._apply_fft()
    check("too big even for that: a message, and nothing runs",
          len(started) == n and len(warned) == 1 and "even with a disk cache" in warned[0][1], warned)
    app.v_deriv.set(False); app.v_remigrf.set(True)
    app._apply_fft()
    check("a calculation that is not an FFT filter is not checked", len(started) == n + 1)
    app.v_remigrf.set(False)
    app.nb.select(1); app.v_nstd.set(True)
    app._apply_conv_stats()
    check("NSTD on Conv + Stats is checked too", len(started) == n + 1 and len(warned) == 2, (n, len(warned)))
    app.v_nstd.set(False)
    # Apply to Window: the check comes before the clip
    app.nb.select(0); app.v_deriv.set(True)
    _target, _start = app._window_clip_target, app._preview_tab
    app._window_clip_target = lambda in_r: (os.path.join(DATA, "stripes_clip_01.tif"), 0, 0, 60, 60)
    app._preview_tab = 0
    app.v_preview.set(True); app._preview_tab = 0
    app._apply_to_window(0)
    check("Apply to Window: too big leaves no clip behind",
          len(warned) == 3 and _prechecked_clips() == ["stripes_clip.tif"], (len(warned), _prechecked_clips()))
    e60 = real(60, 60, (30, 30))
    FU.available_memory = lambda: e60["ram"] / 2 + 8 * 3600
    app.v_preview.set(True); app._preview_tab = 0
    app._apply_to_window(0)
    check("... and one that fits on disk runs on the clip with the disk cache, checked once",
          "stripes_clip_01.tif" in _prechecked_clips() and started[-1][0] == "_do_apply_fft"
          and started[-1][1][1] == tempfile.gettempdir() and len(warned) == 3 and app._fft_prechecked is None,
          (started[-1], len(warned)))
    app._window_clip_target = _target
    app.v_preview.set(False); app.v_deriv.set(False)
finally:
    FU.available_memory, G.messagebox.showwarning, app._run_in_thread = _free, _warn, _run
    FU.fft_memory_estimate = real
    app._status_note = ""
app.v_deriv.set(True)
_rep = app.v_replace.get()
app._do_apply_fft(stripes, None); in_mem = band(os.path.join(DATA, "stripes_d1z.tif"))
app.v_deriv.set(True)
app._do_apply_fft(stripes, DATA); on_disk = band(os.path.join(DATA, "stripes_d1z.tif"))
check("the disk cache gives the same result", np.allclose(in_mem, on_disk, atol=1e-6, equal_nan=True))
app.update()

passed = sum(1 for _, ok in results if ok)
print(f"\n{passed}/{len(results)} ARC checks passed", flush=True)
if any(not ok for _, ok in results):
    print("FAILED:", [n for n, ok in results if not ok])
os._exit(0 if all(ok for _, ok in results) else 1)
