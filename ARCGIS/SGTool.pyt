# -*- coding: utf-8 -*-
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
SGTool.pyt  –  ArcGIS Pro Python Toolbox
Full-feature geophysical processing toolbox mirroring the SGTool QGIS plugin.

Toolsets (categories) follow the QGIS dock's tabs and groups:
  • FFT Filters, Gradient Filters   (FFT Filters+ tab)
  • Convolution + Statistics, Edge Detectors, Domain Detection, Landform   (Conv + Stats tab)
  • Multiband   (Multiband tab)
  • Petrophysics, Grid + Wavelets, Utils
"""

import logging
import arcpy
import os
import sys
import numpy as np

# ---------------------------------------------------------------------------
# Bootstrap path so calcs/ package is importable
# ---------------------------------------------------------------------------
_HERE    = os.path.dirname(os.path.abspath(__file__))
_SGTOOL  = os.path.dirname(_HERE)
for _p in (_SGTOOL, os.path.join(_SGTOOL, "calcs"),
           os.path.join(_SGTOOL, "calcs", "worms")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# Import utility helpers from sibling module
sys.path.insert(0, _HERE)
from calcs.sgt_cancel import OperationCancelled
from calcs.fftutil import DEFAULT_BUFFER_PERCENT, low_latitude_buffer, percent_buffer
from arcgis_utils import (
    raster_to_numpy, numpy_to_raster, run_raster_tool, make_processor, NODATA,
    write_provenance, step_record, write_mrvbf_outputs, MRVBF_DEFAULTS,
    grid_points_to_file, fft_memory_plan, disk_cache_shortage, with_fft_buffer,
)


# ============================================================================
# Toolbox class
# ============================================================================
class Toolbox:
    def __init__(self):
        self.label   = "SGTool – Geophysical Processing"
        self.alias   = "sgtool"
        self.tools   = [
            # ---- Launch GUI ----
            LaunchGUI,
            LoadSGToolOutputs,
            SetUpPythonEnvironment,
            # ---- FFT Filters ----
            ReductionToPoleEquator,
            UpwardContinuation,
            DownwardContinuation,
            VariableContinuation,
            RemoveIGRF,
            VerticalIntegration,
            BandPassFilter,
            HighPassFilter,
            LowPassFilter,
            AutomaticGainControl,
            RemoveRegional,
            DirectionalButterworthFilter,
            RemoveLineNoise,
            EulerDeconvolution,
            # ---- Gradient Filters ----
            ComputeDerivative,
            TotalHorizontalGradient,
            TiltAngle,
            AnalyticSignal,
            # ---- Convolution + Statistics ----
            MeanFilter,
            MedianFilter,
            GaussianFilter,
            DirectionalConvFilter,
            SunShading,
            SpatialStatistics,
            # ---- Edge Detectors ----
            NSTDFilter,
            NAVEdge,
            FormLines,
            # ---- Domain Detection ----
            SNNFilter,
            KuwaharaFilter,
            # ---- Landform ----
            MRVBFTool,
            # ---- Multiband ----
            EfimovFParameter,
            ThoriumNormalisedDeviation,
            TernaryGradient,
            LogRatioTransform,
            PCAAnalysis,
            ICAAnalysis,
            # ---- Petrophysics ----
            ApparentSusceptibility,
            ApparentDensity,
            # ---- Grid + Wavelets ----
            IDWGridding,
            SplineGridding,
            MultilevelBSplineGridding,
            BSDWorms,
            WTMMAnalysis,
            # ---- Utils ----
            ThresholdToNaN,
            CreateBoundaryPolygon,
            ClipAllLayersToPolygon,
            NormaliseGrids,
            ConvertRGBToGrayscale,
        ]


# ============================================================================
# Adding GUI results to the map
# ============================================================================
def _add_output_to_map(m, path):
    """Add a result to map m, as QGIS loads it: a local anisotropy magnitude grid is
    added unticked (so the orientation shows first), and an orientation grid gets a
    full colour wheel at 50% transparency over the layers below."""
    added = m.addDataFromPath(path)
    name = os.path.splitext(os.path.basename(path))[0]
    try:
        if "_SS_AnisoMag" in name:
            added.visible = False
        elif "_SS_AnisoOrient" in name:
            proj = arcpy.mp.ArcGISProject("CURRENT")
            ramps = (proj.listColorRamps("Spectrum-Full Bright")
                     or proj.listColorRamps("Spectrum By Wavelength-Full Bright")
                     or proj.listColorRamps("*Spectrum*"))
            sym = added.symbology
            if ramps and hasattr(sym, "updateColorizer"):
                sym.updateColorizer("RasterStretchColorizer")
                sym.colorizer.colorRamp = ramps[0]
                added.symbology = sym
            added.transparency = 50
    except Exception:
        logging.getLogger(__name__).debug("Ignored exception", exc_info=True)
    return added


# ============================================================================
# Base helper
# ============================================================================
def _check_cancel(fraction=None):
    """Stop the running tool if Cancel was pressed in the Geoprocessing pane (the tools poll
    this between steps and inside long calculations; it is also the progress callback the
    shared calculation code calls)."""
    try:
        cancelled = bool(arcpy.env.isCancelled)
    except Exception:
        cancelled = False
    if cancelled:
        raise OperationCancelled()


class _RasterTool:
    """Base class providing common raster-in / raster-out execute pattern."""

    canRunInBackground = False

    def __init_subclass__(cls, **kwargs):
        """Wrap each tool's execute() so the settings it was run with are known when
        the output is written, and recorded as its provenance (see _write)."""
        super().__init_subclass__(**kwargs)
        original = cls.__dict__.get("execute")
        if original is None:
            return

        def execute(self, parameters, messages, _original=original):
            try:
                settings = {p.name: p.valueAsText for p in parameters
                            if p.direction == "Input" and p.valueAsText is not None}
            except Exception:
                settings = {}
            self._prov_source = settings.pop("in_raster", None)
            self._prov_settings = settings
            self._messages = messages
            try:
                return _original(self, parameters, messages)
            except OperationCancelled:
                messages.addWarningMessage("Cancelled: the calculation was stopped and no "
                                           "output was written.")
                return None

        execute.__doc__ = original.__doc__
        cls.execute = execute

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        pass

    def updateMessages(self, parameters):
        pass

    def _read(self, input_path):
        """Return (arr, nodata, ll_x, ll_y, cx, cy, sr)."""
        _check_cancel()
        return raster_to_numpy(str(input_path))

    def _write(self, arr, output_path, ll_x, ll_y, cx, cy, sr, nodata=NODATA):
        _check_cancel()  # a result calculated after Cancel is thrown away, not saved
        numpy_to_raster(arr, str(output_path), ll_x, ll_y, cx, cy, sr, nodata)
        # how this output was made (the tool and its settings), inside the GeoTIFF
        write_provenance(str(output_path), getattr(self, "_prov_source", None),
                         getattr(self, "label", type(self).__name__),
                         getattr(self, "_prov_settings", {}))

    def _step(self, spec_id, **values):
        """step_record with the FFT buffer used."""
        return with_fft_buffer(step_record(spec_id, **values),
                               getattr(self, "_fft_buffer_text", ""))

    uses_fft = True  # False: a tool with a buffer that does no Fourier transform

    def _proc(self, cx, cy, buf):
        """The GeophysicalProcessor for a grid. For an FFT tool (one that called _buffer) this
        first compares the memory it needs with what is free: if it does not fit, the large
        arrays are kept on disk, and if even that would not do the tool stops with an error."""
        proc = make_processor(cx, cy, buf)
        proc.cancel_check = _check_cancel
        shape = getattr(self, "_fft_shape", None)
        if not (shape and self.uses_fft):
            return proc
        name = os.path.basename(str(getattr(self, "_prov_source", None) or "the grid"))
        if getattr(self, "_low_latitude", False):
            buf = low_latitude_buffer(buf)
        plan, text = fft_memory_plan(name, *shape, buf)
        if plan == "too_big":
            raise arcpy.ExecuteError(text)
        if plan == "disk":
            import tempfile

            folder = tempfile.gettempdir()
            why = disk_cache_shortage(folder, *shape, buf)
            if why and arcpy.env.scratchFolder:
                folder = arcpy.env.scratchFolder
                why = disk_cache_shortage(folder, *shape, buf)
            if why:
                raise arcpy.ExecuteError(
                    f"Not enough free memory for this filter, and not enough disk space. {why} "
                    "Set the Scratch Workspace environment to a folder on a drive with more space.")
            proc.disk_cache = folder
            self._messages.addWarningMessage(f"{text[0].upper()}{text[1:]}: {folder}")
        return proc

    def _buffer(self, value, arr):
        """The FFT buffer of a grid, (cells above and below, cells left and right), as in
        QGIS: value is a percentage of its length each way (0 or blank: 50)."""
        self._fft_shape = arr.shape  # for the memory check in _proc
        percent = float(value) if value else DEFAULT_BUFFER_PERCENT
        try:
            buf = percent_buffer(*arr.shape, percent)
        except ValueError as e:
            raise arcpy.ExecuteError(f"{e}. (Before version 0.4.11 it was a number of pixels.)")
        # in the provenance as the other versions record it
        settings = dict(getattr(self, "_prov_settings", {}))
        settings.pop("buffer_size", None)
        if self.uses_fft:
            settings["fft_buffer"] = self._fft_buffer_text = f"{percent:g}%"
        self._prov_settings = settings
        return buf

    @staticmethod
    def _param(name, label, dtype="GPRasterLayer",
                direction="Input", required=True, default=None):
        p = arcpy.Parameter(
            displayName=label,
            name=name,
            datatype=dtype,
            parameterType="Required" if required else "Optional",
            direction=direction,
        )
        if default is not None:
            p.value = default
        return p

    @staticmethod
    def _out(name, label, dtype="DERasterDataset"):
        return arcpy.Parameter(
            displayName=label,
            name=name,
            datatype=dtype,
            parameterType="Required",
            direction="Output",
        )


# ============================================================================
# ---- LAUNCH GUI ---------------------------------------------------------
# ============================================================================

class LaunchGUI:
    """Launch the SGTool full-featured tkinter GUI as a separate process."""
    category           = "Launch"
    label              = "Launch SGTool GUI"
    description        = ("Open the SGTool multi-tab graphical interface. "
                          "Runs as a separate window alongside ArcGIS Pro.")
    canRunInBackground = False

    def getParameterInfo(self):
        return []

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        pass

    def updateMessages(self, parameters):
        pass

    def execute(self, parameters, messages):
        import subprocess, json, tempfile, time  # nosec B404 - subprocess runs fixed programs (python, conda, pip), never user input

        gui_path = os.path.join(_HERE, "SGTool_GUI.py")
        if not os.path.exists(gui_path):
            arcpy.AddError(f"SGTool_GUI.py not found at: {gui_path}")
            return

        # sys.executable in ArcGIS Pro is ArcGISPro.exe, not python.exe.
        # Resolve the real interpreter from the active conda environment prefix.
        python_exe = os.path.join(sys.exec_prefix, "python.exe")
        if not os.path.exists(python_exe):
            python_exe = os.path.normpath(
                os.path.join(os.path.dirname(os.__file__), "..", "python.exe"))
        if not os.path.exists(python_exe):
            arcpy.AddError(
                f"Cannot locate python.exe. Tried: {python_exe}\n"
                "Run manually from the ArcGIS Pro Python window:\n"
                f"  import subprocess; subprocess.Popen([r'{python_exe}', r'{gui_path}'])"
            )
            return

        # Collect current raster layers and .aprx path (runs on GP thread — always works)
        info = {"aprx": "", "layers": {}}
        try:
            proj = arcpy.mp.ArcGISProject("CURRENT")
            info["aprx"] = proj.filePath or ""
            for m in proj.listMaps():
                for lyr in m.listLayers():
                    if lyr.isRasterLayer:
                        display = f"{lyr.name}  [{m.name}]"
                        info["layers"][display] = lyr.dataSource
        except Exception:
            logging.getLogger(__name__).debug("Ignored exception", exc_info=True)

        info_file    = os.path.join(tempfile.gettempdir(), "sgtool_info.json")
        pending_file = os.path.join(tempfile.gettempdir(), "sgtool_pending.json")
        refresh_req  = os.path.join(tempfile.gettempdir(), "sgtool_refresh_req.json")

        with open(info_file, "w") as f:
            json.dump(info, f)
        with open(pending_file, "w") as f:
            json.dump([], f)

        proc = subprocess.Popen([python_exe, gui_path, info_file],  # nosec B603 - fixed program and arguments built by this code, no shell
                                creationflags=subprocess.CREATE_NEW_CONSOLE)
        n = len(info["layers"])
        messages.addMessage(
            f"SGTool GUI launched via {python_exe}  "
            f"({n} raster layer(s) passed to dropdown)\n"
            "Outputs will be loaded into the map automatically as they are created.\n"
            "This tool will appear as 'running' until the SGTool GUI window is closed."
        )

        # Poll on the GP thread — arcpy.mp works here, no COM issues.
        seen  = set()
        cycle = 0
        view_file = os.path.join(tempfile.gettempdir(), "sgtool_view.json")
        last_view = None

        while proc.poll() is None:
            time.sleep(2)
            cycle += 1

            # --- The active map view's extent, for the GUI's preview window (kept in its own
            # file so it does not disturb the layer-list refresh below) ---
            try:
                av = arcpy.mp.ArcGISProject("CURRENT").activeView
                if av is not None and hasattr(av, "camera"):
                    ext = av.camera.getExtent()
                    sr = ext.spatialReference or av.map.spatialReference
                    view = {"extent": [ext.XMin, ext.YMin, ext.XMax, ext.YMax],
                            "epsg": int(sr.factoryCode or 0) if sr else 0,
                            "wkt": sr.exportToString() if sr else ""}
                    if view != last_view:
                        with open(view_file, "w") as f:
                            json.dump(view, f)
                        last_view = view
            except Exception:
                logging.getLogger(__name__).debug("Ignored exception", exc_info=True)

            # --- Layer refresh (on GUI request or every ~60 s) ---
            do_refresh = os.path.exists(refresh_req) or (cycle % 30 == 0)
            if do_refresh:
                try:
                    if os.path.exists(refresh_req):
                        os.remove(refresh_req)
                    proj   = arcpy.mp.ArcGISProject("CURRENT")
                    layers = {}
                    for m_obj in proj.listMaps():
                        for lyr in m_obj.listLayers():
                            if lyr.isRasterLayer:
                                display = f"{lyr.name}  [{m_obj.name}]"
                                layers[display] = lyr.dataSource
                    if layers:
                        try:
                            with open(info_file) as f:
                                cur = json.load(f)
                        except Exception:
                            cur = {}
                        cur["layers"] = layers
                        with open(info_file, "w") as f:
                            json.dump(cur, f)
                except Exception:
                    logging.getLogger(__name__).debug("Ignored exception", exc_info=True)

            # --- Auto-load new output rasters ---
            if os.path.exists(pending_file):
                try:
                    with open(pending_file) as f:
                        paths = json.load(f)
                    new_paths = [p for p in paths
                                 if p not in seen and os.path.exists(p)]
                    if new_paths:
                        proj = arcpy.mp.ArcGISProject("CURRENT")
                        maps = proj.listMaps()
                        if maps:
                            m = maps[0]
                            added_names = []
                            for p in new_paths:
                                try:
                                    _add_output_to_map(m, p)
                                    seen.add(p)
                                    added_names.append(
                                        os.path.splitext(os.path.basename(p))[0])
                                    messages.addMessage(
                                        f"Added to map: {os.path.basename(p)}")
                                except Exception:
                                    logging.getLogger(__name__).debug("Ignored exception", exc_info=True)
                            # Zoom the active map view to the first new layer
                            # so it appears in the canvas immediately.
                            try:
                                av = proj.activeView
                                if av and hasattr(av, 'camera') and added_names:
                                    for n in added_names:
                                        lyrs = m.listLayers(n)
                                        if lyrs:
                                            ext = lyrs[0].getExtent()
                                            av.camera.setExtent(ext)
                                            break
                            except Exception:
                                logging.getLogger(__name__).debug("Ignored exception", exc_info=True)
                            arcpy.RefreshActiveView()
                            arcpy.RefreshTOC()
                except Exception:
                    logging.getLogger(__name__).debug("Ignored exception", exc_info=True)

        messages.addMessage("SGTool GUI closed.")


# ============================================================================
# ---- ADD GUI OUTPUTS TO MAP ---------------------------------------------
# ============================================================================

class LoadSGToolOutputs:
    """Add rasters written by the SGTool GUI to the current ArcGIS Pro map."""
    category           = "Launch"
    label              = "Add SGTool Outputs to Map"
    description        = ("Loads rasters written by the SGTool GUI into the active map. "
                          "Run this after processing in the GUI to see results in ArcGIS Pro.")
    canRunInBackground = False

    def getParameterInfo(self):
        return []

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        pass

    def updateMessages(self, parameters):
        pass

    def execute(self, parameters, messages):
        import json, tempfile
        pending_file = os.path.join(tempfile.gettempdir(), "sgtool_pending.json")
        if not os.path.exists(pending_file):
            messages.addMessage("No pending SGTool outputs found.")
            return
        try:
            with open(pending_file) as f:
                paths = json.load(f)
        except Exception as e:
            arcpy.AddError(f"Could not read pending outputs file: {e}")
            return
        if not paths:
            messages.addMessage("No new outputs to add.")
            return

        proj = arcpy.mp.ArcGISProject("CURRENT")
        maps = proj.listMaps()
        if not maps:
            arcpy.AddError("No maps found in the current project.")
            return
        m = maps[0]

        added = 0
        for path in paths:
            if os.path.exists(path):
                try:
                    _add_output_to_map(m, path)
                    messages.addMessage(f"Added: {os.path.basename(path)}")
                    added += 1
                except Exception as e:
                    messages.addWarning(f"Could not add {path}: {e}")
            else:
                messages.addWarning(f"File not found (skipped): {path}")

        # Clear the queue
        with open(pending_file, "w") as f:
            json.dump([], f)

        messages.addMessage(f"Added {added} layer(s) to map '{m.name}'.")


# ============================================================================
# ---- FFT FILTERS --------------------------------------------------------
# ============================================================================

class ReductionToPoleEquator(_RasterTool):
    category    = "FFT Filters"
    label       = "Reduction to Pole / Equator"
    description = ("Transform a magnetic grid to the pole (RTP) or equator (RTE) "
                   "using the specified geomagnetic field parameters.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",   "Input Raster")
        out_r = self._out  ("out_raster",   "Output Raster")

        rtp   = arcpy.Parameter(name="rtp_rte", displayName="Transform Type", datatype="GPString",
                         parameterType="Required", direction="Input")
        rtp.filter.type = "ValueList"
        rtp.filter.list = ["Pole", "Pole (low latitude)", "Equator"]
        rtp.value = "Pole"

        inc   = self._param("inclination",  "Inclination (°)",  "GPDouble", default=-60.0)
        dec   = self._param("declination",  "Declination (°)",  "GPDouble", default=0.0)
        buf   = self._param("buffer_size",  "FFT Buffer (% of grid length)", "GPDouble", required=False, default=50)
        iters = self._param("iterations", "Low-latitude: iterations (0 = automatic)", "GPLong",
                            required=False, default=0)
        strp  = self._param("stripe_width", "Low-latitude: stripe suppression (°, 0 = off)",
                            "GPDouble", required=False, default=10.0)
        return [in_r, out_r, rtp, inc, dec, buf, iters, strp]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        mode  = parameters[2].valueAsText
        self._low_latitude = mode == "Pole (low latitude)"
        inc   = float(parameters[3].value)
        dec   = float(parameters[4].value)
        buf   = parameters[5].value
        iters = max(int(parameters[6].value or 0), 0)
        strp  = max(float(parameters[7].value), 0.0) if parameters[7].value is not None else 10.0
        if inc == 0 and dec == 0:
            messages.addErrorMessage("You need to define Inc and Dec first!")
            return

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc = self._proc(cx, cy, buf)
        if mode == "Pole":
            result = proc.reduction_to_pole(arr, inc, dec, buffer_size=buf)
        elif mode == "Pole (low latitude)":
            result, m = proc.reduction_to_pole_low_latitude(
                arr, inc, dec, iterations=iters, stripe_width=strp, buffer_size=buf)
            how = "chosen automatically" if not iters else "set"
            messages.addMessage(f"Low-latitude RTP (Hao et al. 2018): {m} iterations ({how})")
        else:
            result = proc.reduction_to_equator(arr, inc, dec, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"RTP/RTE ({mode}) complete → {out_r}")


class UpwardContinuation(_RasterTool):
    category    = "FFT Filters"
    label       = "Upward Continuation"
    description = "Continue a potential-field grid upward by the specified height."

    def getParameterInfo(self):
        return [
            self._param("in_raster",  "Input Raster"),
            self._out ("out_raster",  "Output Raster"),
            self._param("height",     "Continuation Height (map units)", "GPDouble", default=1000.0),
            self._param("buffer_size","FFT Buffer (% of grid length)", "GPDouble", required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        height = float(parameters[2].value)
        buf    = parameters[3].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.upward_continuation(arr, height, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Upward continuation by {height} units complete → {out_r}")


class DownwardContinuation(_RasterTool):
    category    = "FFT Filters"
    label       = "Downward Continuation"
    description = ("Continue a potential-field grid downward. "
                   "Use with caution – amplifies high-frequency noise.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",  "Input Raster"),
            self._out ("out_raster",  "Output Raster"),
            self._param("height",     "Continuation Height (map units)", "GPDouble", default=500.0),
            self._param("buffer_size","FFT Buffer (% of grid length)", "GPDouble", required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        height = float(parameters[2].value)
        buf    = parameters[3].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.downward_continuation(arr, height, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Downward continuation by {height} units complete → {out_r}")


class VariableContinuation(_RasterTool):
    category    = "FFT Filters"
    label       = "Variable Continuation"
    description = ("Continue a grid from the surface it was measured on to another surface, either "
                   "of them uneven: a constant height, a height grid, or a DEM plus a clearance "
                   "(Cordell & Grauch 1985). E.g. a draped survey to a constant height above sea "
                   "level, or a barometric survey to a constant clearance above the topography.")

    def getParameterInfo(self):
        from calcs.TaylorContinuation import SURFACE_LABELS

        params = [
            self._param("in_raster",  "Input Raster"),
            self._out ("out_raster",  "Output Raster"),
        ]
        for key, label in (("obs", "Observed"), ("out", "Output")):
            mode = self._param(f"{key}_surface", f"{label} Surface", "GPString",
                               default=SURFACE_LABELS[0])
            mode.filter.type = "ValueList"
            mode.filter.list = list(SURFACE_LABELS)
            params += [
                mode,
                self._param(f"{key}_grid", f"{label} Height Grid or DEM", required=False),
                self._param(f"{key}_value", f"{label} Height or Clearance (m)", "GPDouble",
                            default=100.0),
            ]
        params += [
            self._param("smoothing", "Smoothing Wavelength (m, 0 = automatic)", "GPDouble",
                        required=False, default=0.0),
            self._param("terms", "Taylor Series Terms", "GPLong", required=False, default=6),
        ]
        return params

    # parameters: 0 input, 1 output, 2-4 observed (surface, grid, value),
    # 5-7 output (surface, grid, value), 8 smoothing, 9 terms

    @staticmethod
    def _mode(parameter):
        """'height', 'grid' or 'clearance' for a surface parameter."""
        from calcs.TaylorContinuation import surface_mode, TaylorContinuationError

        try:
            return surface_mode(parameter.valueAsText or "height")
        except TaylorContinuationError:
            return "height"

    def updateParameters(self, parameters):
        for i in (2, 5):
            mode = self._mode(parameters[i])
            parameters[i + 1].enabled = mode != "height"  # a grid or a DEM
            parameters[i + 2].enabled = mode != "grid"  # a height or a clearance

    def updateMessages(self, parameters):
        for i in (2, 5):
            mode = self._mode(parameters[i])
            if mode != "height" and not parameters[i + 1].valueAsText:
                parameters[i + 1].setErrorMessage(
                    "Choose the " + ("height grid" if mode == "grid" else "DEM"))

    def execute(self, parameters, messages):
        from calcs import TaylorContinuation as T
        from calcs.Radiometrics import north_up_frame, read_band_on_frame

        in_r  = _describe_path(parameters[0].valueAsText)
        out_r = parameters[1].valueAsText
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        frame = north_up_frame(in_r)
        surfaces = []
        for i in (2, 5):
            mode = T.surface_mode(parameters[i].valueAsText or "height")
            grid_path = _describe_path(parameters[i + 1].valueAsText) if (
                mode != "height" and parameters[i + 1].valueAsText) else None
            value = float(parameters[i + 2].value or 0.0)
            grid = read_band_on_frame(grid_path, 1, *frame) if grid_path else None
            try:
                z, dem = T.surface_heights(mode, grid, value)
            except T.TaylorContinuationError as e:
                raise arcpy.ExecuteError(f"Variable continuation: {e}")
            if not np.isscalar(z) and z.shape != arr.shape:
                raise arcpy.ExecuteError("The height grid could not be matched to the input grid")
            surfaces.append((mode, z, dem, value, grid_path))
        (m_o, z_obs, dem_obs, v_o, p_o), (m_t, z_out, dem_out, v_t, p_t) = surfaces
        for w in T.check_surfaces((m_o, z_obs, dem_obs, v_o), (m_t, z_out, dem_out, v_t),
                                  np.isfinite(arr)):
            messages.addWarningMessage("Variable continuation: " + w)
        dx, dy = abs(cx), abs(cy)
        gt, _cols, rows, wkt = frame
        try:
            from osgeo import osr
            srs = osr.SpatialReference(); srs.ImportFromWkt(wkt)
            geographic = bool(srs.IsGeographic())
        except Exception:
            geographic = False
        if geographic:  # roughly to metres, as the QGIS plugin does
            mx, my = T.metres_per_degree(gt[3] + gt[5] * rows / 2.0)
            dx, dy = dx * mx, dy * my
            messages.addMessage("Cell size roughly converted to metres (geographic grid)")
        smoothing = float(parameters[8].value or 0.0)
        terms = min(max(int(parameters[9].value or 6), 1), 12)
        try:
            result, info = T.variable_continuation(arr, z_obs, z_out, dx, dy, order=terms,
                                                   smoothing=smoothing, cancel_check=_check_cancel)
        except T.TaylorContinuationError as e:
            raise arcpy.ExecuteError(f"Variable continuation: {e}")
        if info["iterations"]:
            messages.addMessage(f"Flattened in {info['iterations']} iterations, misfit "
                                f"{100 * info['relative_misfit']:.2f}% of the data")
        if info["smoothing"]:
            messages.addMessage(f"Downward continuation damped below {info['smoothing']:.0f} m")
        if info["diverged"]:
            messages.addWarningMessage("The flattening stopped improving: check that the observed "
                                       "heights match the data")
        _check_cancel()
        numpy_to_raster(result, str(out_r), ll_x, ll_y, cx, cy, sr, nodata)
        name = lambda p: os.path.basename(p) if p else ""
        write_provenance(str(out_r), in_r, "Variable continuation (Taylor series)", {
            "observed": T.surface_text(m_o, name(p_o), v_o),
            "output": T.surface_text(m_t, name(p_t), v_t),
            "smoothing": smoothing or "auto",
            "terms": terms,
        })
        messages.addMessage(f"Variable continuation complete → {out_r}")


class RemoveIGRF(_RasterTool):
    category    = "FFT Filters"
    label       = "Remove IGRF"
    description = ("Subtract the IGRF total field, calculated at every cell for the survey "
                   "date at sea level, from a total magnetic intensity grid: the residual "
                   "magnetic intensity (TMI - IGRF). The IGRF grid is saved beside the output "
                   "as <output>_IGRF.tif.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",  "Input TMI Raster"),
            self._out ("out_raster",  "Output Residual Raster (TMI - IGRF)"),
            self._param("year",       "Survey Date (decimal year)", "GPDouble", default=2025.0),
        ]

    def execute(self, parameters, messages):
        from arcgis_utils import get_noddy_mag_params, raster_header_info
        from calcs.igrf.igrf_field import grid_igrf, IGRF_GENERATION, looks_like_anomaly
        from calcs.Radiometrics import north_up_frame

        in_r  = _describe_path(parameters[0].valueAsText)
        out_r = parameters[1].valueAsText
        year  = float(parameters[2].value)
        if get_noddy_mag_params(in_r) is not None:
            raise arcpy.ExecuteError("This grid carries its own field in its metadata (a Noddy "
                                     "model), so it has no IGRF to remove")
        hdr = raster_header_info(in_r)
        gt, cols, rows, wkt = north_up_frame(in_r)
        crs = (hdr or {}).get("authid") or (hdr or {}).get("wkt") or wkt
        if not crs:
            raise arcpy.ExecuteError("The grid needs a coordinate system")
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        _inc, _dec, F = grid_igrf(gt, (rows, cols), crs, year, callback=_check_cancel)
        if F.shape != arr.shape:
            raise arcpy.ExecuteError("The IGRF grid could not be matched to the input grid")
        if looks_like_anomaly(arr, F):
            messages.addWarningMessage(
                f"The grid has a median of {np.nanmedian(arr):.0f} nT, far below the IGRF "
                f"({np.nanmean(F):.0f} nT), so it looks like an anomaly grid that already has "
                "the IGRF removed. The result was saved anyway.")
        base, ext = os.path.splitext(str(out_r))
        igrf_r = base + "_IGRF" + (ext or ".tif")
        params = {"date": f"{year:.3f} (decimal year)", "altitude_km": 0.0,
                  "model": "IGRF-" + IGRF_GENERATION}
        _check_cancel()
        # the IGRF grid: written beside the output, not added to the map
        numpy_to_raster(F, igrf_r, ll_x, ll_y, cx, cy, sr, nodata)
        write_provenance(igrf_r, in_r, "IGRF total field", params)
        _check_cancel()
        numpy_to_raster(arr - F, str(out_r), ll_x, ll_y, cx, cy, sr, nodata)
        write_provenance(str(out_r), in_r, "Remove IGRF (TMI - IGRF)", params)
        messages.addMessage(f"IGRF-{IGRF_GENERATION} for {year:.3f} at sea level: "
                            f"{np.nanmin(F):.0f} to {np.nanmax(F):.0f} nT over the grid")
        messages.addMessage(f"Remove IGRF complete → {out_r} (IGRF saved as {igrf_r})")


class VerticalIntegration(_RasterTool):
    category    = "FFT Filters"
    label       = "Vertical Integration (Pseudo-Gravity)"
    description = ("Integrate the vertical field to produce pseudo-gravity. "
                   "Converts magnetic anomaly to equivalent gravity.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",    "Input Raster"),
            self._out ("out_raster",    "Output Raster"),
            self._param("max_wn",       "Max Wavenumber (0 = auto)", "GPDouble",
                        required=False, default=0.0),
            self._param("min_wn",       "Min Wavenumber (stability floor)",
                        "GPDouble", required=False, default=1e-4),
            self._param("buffer_size",  "FFT Buffer (% of grid length)", "GPDouble",
                        required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        max_wn = float(parameters[2].value) if parameters[2].value else None
        if max_wn == 0.0:
            max_wn = None
        min_wn = float(parameters[3].value) if parameters[3].value else 1e-4
        buf    = parameters[4].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.vertical_integration(arr, max_wavenumber=max_wn,
                                           min_wavenumber=min_wn, buffer_size=buf,
                                           buffer_method="mirror")
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Vertical integration complete → {out_r}")


class BandPassFilter(_RasterTool):
    category    = "FFT Filters"
    label       = "Band-Pass Filter"
    description = ("Pass wavelengths between low_cut and high_cut, "
                   "with cosine roll-off at both ends.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("low_cut",     "Low-cut Wavelength (map units)",  "GPDouble", default=5000.0),
            self._param("high_cut",    "High-cut Wavelength (map units)", "GPDouble", default=50000.0),
            self._param("high_width",  "High-transition Width (0=step)",  "GPDouble", default=0.0),
            self._param("low_width",   "Low-transition Width  (0=step)",  "GPDouble", default=0.0),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",   required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        lc    = float(parameters[2].value)
        hc    = float(parameters[3].value)
        hw    = float(parameters[4].value)
        lw    = float(parameters[5].value)
        buf   = parameters[6].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.band_pass_filter(arr, lc, hc, hw, lw, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Band-pass filter ({lc}–{hc} m) complete → {out_r}")


class HighPassFilter(_RasterTool):
    category    = "FFT Filters"
    label       = "High-Pass Filter"
    description = "Pass wavelengths shorter than the cutoff wavelength."

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("cutoff",      "Cutoff Wavelength (map units)", "GPDouble", default=10000.0),
            self._param("width",       "Transition Width (0=step)",     "GPDouble", default=0.0),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble", required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        cutoff = float(parameters[2].value)
        width  = float(parameters[3].value)
        buf    = parameters[4].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.high_pass_filter(arr, cutoff, width, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"High-pass filter (cutoff={cutoff} m) complete → {out_r}")


class LowPassFilter(_RasterTool):
    category    = "FFT Filters"
    label       = "Low-Pass Filter"
    description = "Pass wavelengths longer than the cutoff wavelength (regional)."

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("cutoff",      "Cutoff Wavelength (map units)", "GPDouble", default=10000.0),
            self._param("width",       "Transition Width (0=step)",     "GPDouble", default=0.0),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble", required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        cutoff = float(parameters[2].value)
        width  = float(parameters[3].value)
        buf    = parameters[4].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.low_pass_filter(arr, cutoff, width, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Low-pass filter (cutoff={cutoff} m) complete → {out_r}")


class AutomaticGainControl(_RasterTool):
    category    = "FFT Filters"
    label       = "Automatic Gain Control (AGC)"
    description = ("Normalise amplitude using a sliding window. "
                   "Equalises near- and far-field sources.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("window_size", "Window Size (pixels, odd)", "GPLong", default=15),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        win    = int(parameters[2].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        proc   = self._proc(cx, cy, 10)
        result = proc.automatic_gain_control(arr, win)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"AGC (window={win}) complete → {out_r}")


class RemoveRegional(_RasterTool):
    category    = "FFT Filters"
    label       = "Remove Regional Trend"
    description = ("Fit a 1st- or 2nd-order polynomial surface to the valid cells "
                   "by least squares and subtract it.")

    uses_fft    = False  # a least-squares surface

    def getParameterInfo(self):
        in_r  = self._param("in_raster",  "Input Raster")
        out_r = self._out  ("out_raster",  "Output Raster")

        order = arcpy.Parameter(name="order", displayName="Polynomial Order", datatype="GPString",
                         parameterType="Required", direction="Input")
        order.filter.type = "ValueList"
        order.filter.list = ["1st Order", "2nd Order"]
        order.value = "1st Order"

        buf = self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",
                          required=False, default=50)
        return [in_r, out_r, order, buf]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        order = parameters[2].valueAsText
        buf   = parameters[3].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc  = self._proc(cx, cy, buf)
        # prepared as the QGIS dialog does; mask is True where there is no data
        data, nodata_value = proc.fix_extreme_values(arr.copy())
        data = data.astype(np.float32)
        mask = (data == nodata_value) | np.isnan(data)
        if "2nd" in order:
            result = proc.remove_2o_gradient(data, mask)
        else:
            result = proc.remove_gradient(data, mask)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Regional trend removal ({order}) complete → {out_r}")


class RemoveLineNoise(_RasterTool):
    category    = "FFT Filters"
    label       = "Remove Line Noise (Directional Cosine/Butterworth)"
    description = ("Removes line-parallel acquisition noise. A zero-centred noise estimate is "
                   "made from wavelengths between 2 x the smallest and 10 x the largest line "
                   "spacing, within a wedge about the line azimuth, multiplied by the scale "
                   "and subtracted from the grid.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",        "Input Raster"),
            self._out ("out_raster",        "Output Raster"),
            self._param("azimuth",          "Azimuth of the survey lines (° clockwise from North)",
                        "GPDouble", default=0.0),
            self._param("line_spacing_min", "Smallest line spacing (map units)",
                        "GPDouble", default=1000.0),
            self._param("line_spacing_max", "Largest line spacing (map units, blank = same as smallest)",
                        "GPDouble", required=False),
            self._param("scale",            "Scale applied to the noise estimate",
                        "GPDouble", default=1.0),
            self._param("wedge",            "Wedge half-width (°)",
                        "GPDouble", default=45.0),
            self._param("buffer_size",      "FFT Buffer (% of grid length)", "GPDouble",
                        required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        az     = float(parameters[2].value)
        smin   = float(parameters[3].value)
        smax   = float(parameters[4].value) if parameters[4].value else 0.0
        scale  = float(parameters[5].value)
        wedge  = float(parameters[6].value)
        buf    = parameters[7].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.line_noise_removal(
            arr, az, smin, smax or None, scale=scale, buffer_size=buf,
            direction_width=wedge)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        # record it in the form the "apply the same steps to another grid" replay reads
        write_provenance(str(out_r), in_r, *self._step(
            "directional_line_noise", AZIMUTH=az, LINE_SPACING_MIN=smin,
            LINE_SPACING_MAX=max(smax, smin), SCALE=scale, WEDGE=wedge,
            OUTPUT_TYPE="Corrected grid"))
        messages.addMessage(f"Line noise removed (azimuth {az}°, spacing {smin}-{max(smax, smin)}, "
                            f"wedge {wedge}°) → {out_r}")


class DirectionalButterworthFilter(_RasterTool):
    category    = "FFT Filters"
    label       = "Directional Butterworth Band-Pass Filter"
    description = ("Remove or enhance a specific wavelength band within a "
                   "defined azimuth corridor. Useful for suppressing linear "
                   "acquisition noise.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",      "Input Raster"),
            self._out ("out_raster",      "Output Raster"),
            self._param("low_cut",        "Short-wavelength Cut (map units)", "GPDouble", default=2000.0),
            self._param("high_cut",       "Long-wavelength Cut (map units)",  "GPDouble", default=20000.0),
            self._param("direction",      "Azimuth Direction (°, N=0)",       "GPDouble", default=0.0),
            self._param("direction_width","Direction Width (°)",              "GPDouble", default=30.0),
            self._param("order",          "Butterworth Order",                "GPLong",   default=4),
            self._param("buffer_size",    "FFT Buffer (% of grid length)", "GPDouble",    required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        lc    = float(parameters[2].value)
        hc    = float(parameters[3].value)
        dirn  = float(parameters[4].value)
        dw    = float(parameters[5].value)
        ordr  = int(parameters[6].value)
        buf   = parameters[7].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.directional_butterworth_band_pass(
            arr, lc, hc, dirn, dw, order=ordr, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Directional Butterworth ({dirn}°, {lc}–{hc} m) complete → {out_r}")


# ============================================================================
# ---- GRADIENT FILTERS ---------------------------------------------------
# ============================================================================

class ComputeDerivative(_RasterTool):
    category    = "Gradient Filters"
    label       = "Compute Derivative"
    description = "Compute x, y or z (vertical) derivative of a potential-field grid."

    def getParameterInfo(self):
        in_r  = self._param("in_raster",  "Input Raster")
        out_r = self._out  ("out_raster",  "Output Raster")

        dirn = arcpy.Parameter(name="direction", displayName="Derivative Direction", datatype="GPString",
                         parameterType="Required", direction="Input")
        dirn.filter.type = "ValueList"
        dirn.filter.list = ["x", "y", "z"]
        dirn.value = "z"

        order = self._param("order",       "Order (power)", "GPDouble", default=1.0)
        buf   = self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",
                            required=False, default=50)
        return [in_r, out_r, dirn, order, buf]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        dirn  = parameters[2].valueAsText
        order = float(parameters[3].value)
        buf   = parameters[4].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.compute_derivative(arr, direction=dirn, order=order, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Derivative ({dirn}, order={order}) complete → {out_r}")


class TotalHorizontalGradient(_RasterTool):
    category    = "Gradient Filters"
    label       = "Total Horizontal Gradient (THG)"
    description = ("Compute the total horizontal gradient magnitude. "
                   "Peaks over vertical contacts.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",
                        required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        buf   = parameters[2].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.total_hz_grad(arr, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Total Horizontal Gradient complete → {out_r}")


class TiltAngle(_RasterTool):
    category    = "Gradient Filters"
    label       = "Tilt Angle"
    description = ("Compute the tilt angle (arctan(dz/THG)). "
                   "Result in degrees. Useful for edge detection.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",
                        required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        buf   = parameters[2].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result_rad = proc.tilt_angle(arr, buffer_size=buf)
        result     = np.degrees(result_rad)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Tilt angle (degrees) complete → {out_r}")


class NSTDFilter(_RasterTool):
    category    = "Edge Detectors"
    label       = "Normalised Standard Deviation (NSTD)"
    description = ("Edge detector of Cooper & Cowan (2008): the windowed standard deviation of "
                   "the vertical derivative divided by the sum of those of the x, y and z "
                   "derivatives. Edges are the maxima.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("window_size", "Window Size (pixels, odd)", "GPLong", default=5),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",
                        required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value) | 1
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(parameters[3].value, arr)
        from calcs.EdgeFilters import nstd
        fx, fy, fz = self._proc(cx, cy, buf).compute_derivatives(arr, "xyz", buffer_size=buf)
        self._write(nstd(fx, fy, fz, n), out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"NSTD (window={n}) complete → {out_r}")


class NAVEdge(_RasterTool):
    category    = "Edge Detectors"
    label       = "NAV-Edge (Normalised Anisotropy Variance)"
    description = ("Edge detector of Zhang et al. (2014): a normalised, Gaussian-weighted "
                   "variance in a moving window, stretched along strike by the anisotropy "
                   "scale. Positive over sources, negative outside: edges are the zero crossings.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("window_size", "Window Size M (pixels, odd)", "GPLong", default=7),
            self._param("anisotropy_scale", "Anisotropy Scale (1 = isotropic)", "GPDouble",
                        default=2.0),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value) | 1
        cof   = max(1.0, float(parameters[3].value))
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.EdgeFilters import nav_edge
        result = nav_edge(arr, n, cof, callback=_check_cancel)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"NAV-Edge (window={n}, anisotropy scale={cof:g}) complete → {out_r}")


class FormLines(_RasterTool):
    category    = "Edge Detectors"
    label       = "Form Lines"
    description = ("Trace the layering in a grid as smooth polylines, along its crests or (phase "
                   "method) its crests and troughs, and save them as a shapefile with the strike, "
                   "straightness and confidence of each line.")

    def getParameterInfo(self):
        import arcgis_formlines as FL

        method = self._param("method", "Method", "GPString", default=FL.METHODS[0])
        method.filter.type = "ValueList"
        method.filter.list = list(FL.METHODS)
        params = [self._param("in_raster", "Input Raster"),
                  self._out("out_shapefile", "Output Form Lines", "DEShapeFile"),
                  method,
                  self._param(*FL.MIN_LENGTH[:2], "GPDouble", default=FL.MIN_LENGTH[2])]
        for prefix, category, settings in (("crest_", FL.METHODS[0], FL.CREST_SETTINGS),
                                           ("phase_", FL.METHODS[1], FL.PHASE_SETTINGS)):
            for name, label, default, _help in settings:
                p = self._param(prefix + name, label, "GPDouble", required=False, default=default)
                p.category = category
                params.append(p)
        keep = self._param("phase_keep_gated", "Keep gated lines", "GPBoolean", required=False,
                           default=False)
        keep.category = FL.METHODS[1]
        return params + [keep]

    def updateParameters(self, parameters):
        import arcgis_formlines as FL

        phase = parameters[2].valueAsText == FL.METHODS[1]
        for p in parameters[4:]:  # the other method's settings are greyed out
            p.enabled = p.name.startswith("phase_") == phase

    def _settings(self, parameters):
        """(phase method?, settings); a blank setting takes its default."""
        import arcgis_formlines as FL

        phase = parameters[2].valueAsText == FL.METHODS[1]
        values = {p.name: p.value for p in parameters}
        settings = {}
        for name, _label, default, _help in (FL.PHASE_SETTINGS if phase else FL.CREST_SETTINGS):
            value = values[("phase_" if phase else "crest_") + name]
            settings[name] = float(default if value is None else value)
        value = values[FL.MIN_LENGTH[0]]
        settings[FL.MIN_LENGTH[0]] = float(FL.MIN_LENGTH[2] if value is None else value)
        if phase:
            settings["keep_gated"] = bool(values["phase_keep_gated"])
        return phase, settings

    def updateMessages(self, parameters):
        import arcgis_formlines as FL

        try:
            FL.check_settings(self._settings(parameters)[1])
        except ValueError as e:
            parameters[2].setErrorMessage(str(e))

    def execute(self, parameters, messages):
        import arcgis_formlines as FL

        in_r  = _describe_path(parameters[0].valueAsText)
        out   = parameters[1].valueAsText
        phase, settings = self._settings(parameters)
        try:
            path, crests, troughs = FL.run(in_r, phase, settings, out, callback=_check_cancel)
        except ValueError as e:
            raise arcpy.ExecuteError(str(e))
        if path is None:
            raise arcpy.ExecuteError("No form lines found: try lower Seed / Stop or Noise gate values")
        from arcgis_utils import raster_header_info
        if (raster_header_info(in_r) or {}).get("geographic"):
            messages.addWarningMessage("The raster is in geographic coordinates, so the lengths are in "
                                       "degrees: reproject it for lengths in metres.")
        found = f"{crests} crest and {troughs} trough lines" if phase else f"{crests} form lines"
        messages.addMessage(f"{found} → {out}")


class AnalyticSignal(_RasterTool):
    category    = "Gradient Filters"
    label       = "Analytic Signal"
    description = ("Compute the analytic signal amplitude: "
                   "sqrt(dx² + dy² + dz²). Always positive.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble",
                        required=False, default=50),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        buf   = parameters[2].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        proc   = self._proc(cx, cy, buf)
        result = proc.analytic_signal(arr, buffer_size=buf)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Analytic signal complete → {out_r}")


# ============================================================================
# ---- CONVOLUTION + STATISTICS -------------------------------------------
# ============================================================================

class MeanFilter(_RasterTool):
    category    = "Convolution + Statistics"
    label       = "Mean Filter"
    description = "Apply a moving average (boxcar) filter. NaN-aware."

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("kernel_size", "Kernel Size (pixels, odd)", "GPLong", default=3),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.ConvolutionFilter import ConvolutionFilter
        result = ConvolutionFilter(arr).mean_filter(n)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Mean filter (kernel={n}) complete → {out_r}")


class MedianFilter(_RasterTool):
    category    = "Convolution + Statistics"
    label       = "Median Filter"
    description = "Apply a moving median filter. Robust to spike noise."

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("kernel_size", "Kernel Size (pixels, odd)", "GPLong", default=3),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.ConvolutionFilter import ConvolutionFilter
        result = ConvolutionFilter(arr).median_filter(n, callback=_check_cancel)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Median filter (kernel={n}) complete → {out_r}")


class KuwaharaFilter(_RasterTool):
    category    = "Domain Detection"
    label       = "Kuwahara Filter"
    description = ("Edge-preserving smoother: each cell takes the mean of the least-variance "
                   "of the four overlapping quadrants of its window. Flattens the inside of "
                   "domains while keeping steps sharp. Generalized (Papari et al. 2007): a "
                   "circular, Gaussian-weighted window of 8 overlapping sectors whose means are "
                   "blended by how uniform each is, without the classic filter's square patches "
                   "in large windows.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("window_size", "Window Size (pixels, odd)", "GPLong", default=5),
            self._param("generalized", "Generalized Kuwahara (smooth sectors)", "GPBoolean",
                        required=False, default=False),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value) | 1
        gen   = bool(parameters[3].value) if len(parameters) > 3 else False
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.EdgeFilters import kuwahara
        self._write(kuwahara(arr, n, callback=_check_cancel, generalized=gen),
                    out_r, ll_x, ll_y, cx, cy, sr, nodata)
        kind = "Generalized Kuwahara" if gen else "Kuwahara"
        messages.addMessage(f"{kind} filter (window={n}) complete → {out_r}")


class SNNFilter(_RasterTool):
    category    = "Domain Detection"
    label       = "Symmetric Nearest Neighbour Filter"
    description = ("Edge-preserving smoother: of each pair of cells symmetric about the centre "
                   "of the window, the one closer to the centre value is kept, and the kept "
                   "values are averaged. Removes spikes and line noise without widening dykes.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",   "Input Raster"),
            self._out ("out_raster",   "Output Raster"),
            self._param("window_size", "Window Size (pixels, odd)", "GPLong", default=3),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value) | 1
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.EdgeFilters import snn
        self._write(snn(arr, n, callback=_check_cancel), out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Symmetric nearest neighbour (window={n}) complete → {out_r}")


class GaussianFilter(_RasterTool):
    category    = "Convolution + Statistics"
    label       = "Gaussian Filter"
    description = "Smooth the grid with a Gaussian kernel."

    def getParameterInfo(self):
        return [
            self._param("in_raster", "Input Raster"),
            self._out ("out_raster", "Output Raster"),
            self._param("sigma",     "Sigma (pixels)", "GPDouble", default=1.0),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        sigma = float(parameters[2].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.ConvolutionFilter import ConvolutionFilter
        result = ConvolutionFilter(arr).gaussian_filter(sigma)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Gaussian filter (σ={sigma}) complete → {out_r}")


class DirectionalConvFilter(_RasterTool):
    category    = "Convolution + Statistics"
    label       = "Directional Enhancement Filter"
    description = "Enhance features in a chosen compass direction."

    def getParameterInfo(self):
        in_r  = self._param("in_raster",   "Input Raster")
        out_r = self._out  ("out_raster",   "Output Raster")

        dirn = arcpy.Parameter(name="direction", displayName="Enhancement Direction", datatype="GPString",
                         parameterType="Required", direction="Input")
        dirn.filter.type = "ValueList"
        dirn.filter.list = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"]
        dirn.value = "N"

        n = self._param("kernel_size", "Kernel Size (pixels, odd)",
                        "GPLong", default=3)
        return [in_r, out_r, dirn, n]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        dirn  = parameters[2].valueAsText
        n     = int(parameters[3].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.ConvolutionFilter import ConvolutionFilter
        result = ConvolutionFilter(arr).directional_filter(dirn, n)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Directional filter ({dirn}, n={n}) complete → {out_r}")


class SunShading(_RasterTool):
    category    = "Convolution + Statistics"
    label       = "Sun Shading (Hillshade)"
    description = "Compute an illuminated relief image from a potential-field or DEM grid."

    def getParameterInfo(self):
        in_r  = self._param("in_raster",  "Input Raster")
        out_r = self._out  ("out_raster",  "Output Raster")

        method = arcpy.Parameter(name="method", displayName="Method", datatype="GPString",
                         parameterType="Required", direction="Input")
        method.filter.type = "ValueList"
        method.filter.list = ["Simple", "GRASS-style"]
        method.value = "Simple"

        alt   = self._param("altitude",  "Sun Altitude (°)",  "GPDouble", default=45.0)
        azim  = self._param("azimuth",   "Sun Azimuth (°)",   "GPDouble", default=315.0)
        zscl  = self._param("z_scale",   "Z Scale Factor",    "GPDouble", required=False, default=1.0)
        return [in_r, out_r, method, alt, azim, zscl]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        method = parameters[2].valueAsText
        alt    = float(parameters[3].value)
        azim   = float(parameters[4].value)
        zscl   = float(parameters[5].value) if parameters[5].value else 1.0

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.ConvolutionFilter import ConvolutionFilter
        cf = ConvolutionFilter(arr)
        if method == "Simple":
            # as the QGIS dialog: the simple filter takes 180 - azimuth
            result = cf.sun_shading_filter(arr, sun_alt=alt, sun_az=180 - azim)
        else:
            result = cf.sun_shading_filter_grass(
                arr, resolution_ns=cy, resolution_ew=cx, altitude=alt, azimuth=azim,
                scale=1.0, zscale=zscl)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Sun shading ({method}, alt={alt}°, az={azim}°) complete → {out_r}")


class SpatialStatistics(_RasterTool):
    category    = "Convolution + Statistics"
    label       = "Windowed Spatial Statistics"
    description = ("Compute a windowed statistic at each grid cell. "
                   "Options: variance, std, skewness, kurtosis, min, max, mean, median.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",    "Input Raster")
        out_r = self._out  ("out_raster",    "Output Raster")

        stat = arcpy.Parameter(name="stat_type", displayName="Statistic Type", datatype="GPString",
                         parameterType="Required", direction="Input")
        stat.filter.type = "ValueList"
        stat.filter.list = ["variance", "std", "skewness", "kurtosis",
                            "min", "max", "mean", "median"]
        stat.value = "variance"

        win = self._param("window_size", "Window Size (pixels, odd)",
                          "GPLong", default=5)
        return [in_r, out_r, stat, win]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        stat  = parameters[2].valueAsText
        win   = int(parameters[3].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.SpatialStats import SpatialStats
        result = SpatialStats(arr).calculate_windowed_stats(win, stat, callback=_check_cancel)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Spatial {stat} (window={win}) complete → {out_r}")


class MRVBFTool(_RasterTool):
    category    = "Landform"
    label       = "MRVBF / MRRTF / Slope"
    description = ("Multiresolution Valley Bottom Flatness (MRVBF) and Ridge Top Flatness (MRRTF) "
                   "after Gallant & Dowling (2003), from a projected DEM with cell size in metres. "
                   "Writes the MRVBF grid to the output raster, and beside it <output>_MRRTF, "
                   "<output>_slope and a 3-band <output>_RGB composite (R=MRRTF, G=MRVBF, B=slope).")

    def getParameterInfo(self):
        d = MRVBF_DEFAULTS
        return [
            self._param("in_raster",  "Input DEM"),
            self._out ("out_raster",  "Output MRVBF Raster"),
            self._param("t_slope",    "Slope threshold (percent, finest resolution)", "GPDouble", default=d["t_slope"]),
            self._param("t_pctl_v",   "Percentile lowness threshold",  "GPDouble", default=d["t_pctl_v"]),
            self._param("t_pctl_r",   "Percentile upness threshold",   "GPDouble", default=d["t_pctl_r"]),
            self._param("p_slope",    "Slope shape parameter",         "GPDouble", default=d["p_slope"]),
            self._param("p_pctl",     "Percentile shape parameter",    "GPDouble", default=d["p_pctl"]),
            self._param("max_res",    "Maximum resolution (% of grid diagonal)", "GPDouble", default=d["max_res"]),
        ]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = str(parameters[1].valueAsText)
        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from arcgis_utils import raster_header_info
        hdr = raster_header_info(in_r)
        if hdr and hdr["geographic"]:
            raise ValueError("MRVBF needs a projected raster with cell sizes in metres. "
                             "Reproject the grid to a projected CRS and try again.")
        base, ext = os.path.splitext(out_r)
        ext = ext or ".tif"
        # the MRVBF grid goes to the chosen output; the others are named from it
        base_for_others = base[:-6] if base.endswith("_MRVBF") else base
        paths = write_mrvbf_outputs(
            in_r, base_for_others, ext, arr, ll_x, ll_y, cx, cy, sr, nodata,
            t_slope=float(parameters[2].value), t_pctl_v=float(parameters[3].value),
            t_pctl_r=float(parameters[4].value), p_slope=float(parameters[5].value),
            p_pctl=float(parameters[6].value), max_res=float(parameters[7].value),
            callback=_check_cancel)
        if os.path.abspath(paths[0]) != os.path.abspath(out_r):
            import shutil
            shutil.copyfile(paths[0], out_r)
            os.remove(paths[0])
        messages.addMessage("MRVBF / MRRTF / slope complete → " + ", ".join([out_r] + paths[1:]))


class _RadiometricTool(_RasterTool):
    """K, eU and eTh as three (raster, band) pairs: bands of one multiband grid or separate
    grids, resampled onto the K grid, which the result is written on."""

    category = "Multiband"
    kind = None  # a key of calcs.Radiometrics.RADIOMETRIC_OPERATIONS

    def _inputs(self):
        out = []
        # default bands follow the ternary order K, Th, U
        for key, label, band in (("k", "K", 1), ("u", "eU", 3), ("th", "eTh", 2)):
            out.append(self._param(f"{key}_raster", f"{label} Raster"))
            out.append(self._param(f"{key}_band", f"{label} Band", "GPLong", default=band))
        return out

    def _extra(self):
        return []

    def getParameterInfo(self):
        return (self._inputs()[:1] + [self._out("out_raster", "Output Raster")]
                + self._inputs()[1:] + self._extra())

    # parameters: 0 K raster, 1 output, 2 K band, 3 eU raster, 4 eU band,
    # 5 eTh raster, 6 eTh band, 7+ the tool's own options (_extra)
    OPTIONS = 7

    def _stack(self, parameters):
        from calcs import Radiometrics as R
        sources = [(_describe_path(parameters[r].valueAsText), int(parameters[b].value or 1))
                   for r, b in ((0, 2), (3, 4), (5, 6))]
        gt, cols, rows, wkt = R.north_up_frame(sources[0][0])
        return sources, R.read_stack(sources, gt, cols, rows, wkt), (gt, cols, rows, wkt)

    def execute(self, parameters, messages):
        from calcs import Radiometrics as R
        out_r = parameters[1].valueAsText
        sources, stack, (gt, cols, rows, wkt) = self._stack(parameters)
        self._prov_source = sources[0][0]  # the provenance names the K grid as the source
        _check_cancel()
        options = self._options(parameters)
        result = R.compute_radiometric(self.kind, stack, options.get("background", "ratio"),
                                       options.get("scaling", "zscore"),
                                       dx=abs(gt[1]), dy=abs(gt[5]))
        ll_x, ll_y = gt[0], gt[3] + rows * gt[5]
        self._write(result, out_r, ll_x, ll_y, abs(gt[1]), abs(gt[5]), wkt)
        messages.addMessage(f"{self.label} complete → {out_r}")

    def _options(self, parameters):
        return {}


def _describe_path(value):
    """The file behind a raster layer or path given to a tool."""
    try:
        return arcpy.Describe(value).catalogPath
    except Exception:
        return value


class EfimovFParameter(_RadiometricTool):
    label       = "Efimov F-Parameter (K x eU / eTh)"
    description = ("Efimov F-parameter F = K x eU / eTh: high where K and U are enriched relative "
                   "to Th, as in potassic and uraniferous alteration. Cells where K, eU or eTh "
                   "is <= 0 are left blank.")
    kind = "efimov"


class ThoriumNormalisedDeviation(_RadiometricTool):
    label       = "Kd / Ud (Thorium-Normalised Deviation)"
    description = ("Kd = (K - Ks) / Ks or Ud = (eU - Us) / Us, with Ks / Us predicted from eTh over "
                   "the whole grid (Saunders et al.): positive where there is more K or U than "
                   "the thorium predicts. Cells where the predicted value is below 10% of the "
                   "mean are left blank.")

    def _extra(self):
        element = arcpy.Parameter(name="element", displayName="Element", datatype="GPString",
                                  parameterType="Required", direction="Input")
        element.filter.type = "ValueList"
        element.filter.list = ["Kd", "Ud"]
        element.value = "Kd"
        background = arcpy.Parameter(name="background", displayName="Background predicted from eTh by",
                                     datatype="GPString", parameterType="Required", direction="Input")
        background.filter.type = "ValueList"
        background.filter.list = ["Ratio of means", "Linear regression"]
        background.value = "Ratio of means"
        return [element, background]

    def _options(self, parameters):
        self.kind = "kd" if parameters[self.OPTIONS].valueAsText == "Kd" else "ud"
        return {"background": "regression"
                if parameters[self.OPTIONS + 1].valueAsText.startswith("Linear") else "ratio"}


class TernaryGradient(_RadiometricTool):
    label       = "Ternary Gradient (Vector Sobel)"
    description = ("Multichannel (Di Zenzo) Sobel gradient of K, eU and eTh together: high where any "
                   "radioelement changes, even if the total count does not.")
    kind = "ternary_gradient"

    def _extra(self):
        scaling = arcpy.Parameter(name="scaling", displayName="Band scaling", datatype="GPString",
                                  parameterType="Required", direction="Input")
        scaling.filter.type = "ValueList"
        scaling.filter.list = ["Z-score", "CLR"]
        scaling.value = "Z-score"
        return [scaling]

    def _options(self, parameters):
        return {"scaling": "clr" if parameters[self.OPTIONS].valueAsText == "CLR" else "zscore"}


class LogRatioTransform(_RasterTool):
    category    = "Multiband"
    label       = "Log-Ratio Transform (CLR / ILR)"
    description = ("Centred (CLR) or isometric (ILR) log-ratio of every band of a multiband grid of "
                   "compositional data such as K, eU, eTh, so that high-count units do not dominate "
                   "a later PCA or ICA. Output is a multi-band GeoTIFF.")

    def getParameterInfo(self):
        in_r  = arcpy.Parameter(name="in_raster", displayName="Input Multi-band Raster",
                                datatype="GPRasterLayer", parameterType="Required", direction="Input")
        out_r = arcpy.Parameter(name="out_raster", displayName="Output Multi-band Raster",
                                datatype="DERasterDataset", parameterType="Required", direction="Output")
        kind  = arcpy.Parameter(name="transform", displayName="Transform", datatype="GPString",
                                parameterType="Required", direction="Input")
        kind.filter.type = "ValueList"
        kind.filter.list = ["CLR", "ILR"]
        kind.value = "CLR"
        return [in_r, out_r, kind]

    def execute(self, parameters, messages):
        from calcs import Radiometrics as R
        in_r  = _describe_path(parameters[0].valueAsText)
        out_r = str(parameters[1].valueAsText)
        kind  = parameters[2].valueAsText
        names = R.band_names(in_r)
        if len(names) < 2:
            raise ValueError("The log-ratio transform needs a multi-band raster")
        gt, cols, rows, wkt = R.north_up_frame(in_r)
        stack = R.read_stack([(in_r, b) for b in range(1, len(names) + 1)], gt, cols, rows, wkt)
        _check_cancel()
        out, replaced = R.log_ratio(kind, stack)
        names = [n or f"Band {i + 1}" for i, n in enumerate(names)]
        R.write_multiband(out_r, out, gt, wkt, R.log_ratio_band_names(kind, names))
        write_provenance(out_r, in_r, R.LOG_RATIO_OPERATIONS[kind][0],
                         {"type": kind, "bands": ", ".join(names)})
        if replaced:
            messages.addMessage(f"{replaced} values <= 0 replaced by half the smallest "
                                "positive value of their band")
        messages.addMessage(f"{kind} complete → {out_r}")


class PCAAnalysis(_RasterTool):
    category    = "Multiband"
    label       = "Principal Component Analysis (PCA)"
    description = ("Perform PCA on a multi-band raster. "
                   "Requires scikit-learn. Output is a multi-band GeoTIFF.")

    canRunInBackground = False

    def getParameterInfo(self):
        in_r  = arcpy.Parameter(name="in_raster", displayName="Input Multi-band Raster", datatype="GPRasterLayer",
                         parameterType="Required", direction="Input")
        out_r = arcpy.Parameter(name="out_raster", displayName="Output Multi-band Raster", datatype="DERasterDataset",
                         parameterType="Required", direction="Output")
        n     = self._param("n_components", "Number of Components (0=all)",
                            "GPLong", required=False, default=0)
        return [in_r, out_r, n]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value) if parameters[2].value else 0

        from calcs.PCAICA import PCAICA
        dummy = np.zeros((2, 2))
        pcaica = PCAICA(dummy)
        pcaica.pca_with_nans(in_r, out_r, n_components=n if n > 0 else None)
        messages.addMessage(f"PCA complete → {out_r}")


class ICAAnalysis(_RasterTool):
    category    = "Multiband"
    label       = "Independent Component Analysis (ICA)"
    description = ("Perform ICA on a multi-band raster. "
                   "Requires scikit-learn. Output is a multi-band GeoTIFF.")

    canRunInBackground = False

    def getParameterInfo(self):
        in_r  = arcpy.Parameter(name="in_raster", displayName="Input Multi-band Raster", datatype="GPRasterLayer",
                         parameterType="Required", direction="Input")
        out_r = arcpy.Parameter(name="out_raster", displayName="Output Multi-band Raster", datatype="DERasterDataset",
                         parameterType="Required", direction="Output")
        n     = self._param("n_components", "Number of Components (0=all)",
                            "GPLong", required=False, default=0)
        return [in_r, out_r, n]

    def execute(self, parameters, messages):
        in_r  = parameters[0].valueAsText
        out_r = parameters[1].valueAsText
        n     = int(parameters[2].value) if parameters[2].value else 0

        from calcs.PCAICA import PCAICA
        dummy = np.zeros((2, 2))
        pcaica = PCAICA(dummy)
        pcaica.ica_with_nans(in_r, out_r, n_components=n if n > 0 else None)
        messages.addMessage(f"ICA complete → {out_r}")


class EulerDeconvolution(_RasterTool):
    category    = "FFT Filters"
    label       = "Euler Deconvolution"
    description = ("Estimate source depths from a potential-field grid using "
                   "the Euler deconvolution method. Outputs source location CSV.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",   "Input Raster")
        out_csv = arcpy.Parameter(name="out_csv", displayName="Output CSV", datatype="DEFile",
                         parameterType="Required", direction="Output")

        si = arcpy.Parameter(name="si", displayName="Structural Index (SI)", datatype="GPDouble",
                         parameterType="Required", direction="Input")
        si.filter.type = "ValueList"
        si.filter.list = [0.0, 1.0, 2.0, 3.0]
        si.value = 1.0

        win   = self._param("window_size", "Window Size (pixels, odd)", "GPLong",   default=5)
        filt  = self._param("threshold",   "Fraction of Solutions Kept (0–1)",
                            "GPDouble", default=0.1)
        return [in_r, out_csv, si, win, filt]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_c  = parameters[1].valueAsText
        SI     = float(parameters[2].value)
        win    = int(parameters[3].value)
        filt   = float(parameters[4].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        rows, cols = arr.shape

        from calcs.euler.euler_python import euler_deconv_grid
        from calcs.text_io import write_rows
        extent = (ll_x, ll_y, ll_x + cols * cx, ll_y + rows * cy)

        _check_cancel()
        # the same calculation as the QGIS dialog; arr is north-up
        results = euler_deconv_grid(
            arr, extent, SI, win, filt, callback=_check_cancel
        )
        if results is not None and len(results) > 0:
            # results: (n_keep, 5) columns [X, Y, Depth, BaseLevel, StdDfDz];
            # Z is written as elevation (negative below the surface) so the
            # solutions plot beneath the ground in 3D viewers
            results = results[:, :5].copy()
            results[:, 2] = -results[:, 2]
            with open(out_c, "w") as f:
                f.write("X,Y,Z,BaseLevel,StdDfDz\n")
                write_rows(f, results, "%s")  # the same text csv.writer wrote
            messages.addMessage(
                f"Euler deconvolution (SI={SI}) → {len(results)} estimates → {out_c}")
        else:
            messages.addWarning("Euler deconvolution produced no results.")


# ============================================================================
# ---- GRID + WAVELETS ----------------------------------------------------
# ============================================================================

class IDWGridding(_RasterTool):
    category    = "Grid + Wavelets"
    label       = "IDW Gridding (from points)"
    description = ("Interpolate scattered point data to a raster using "
                   "Inverse Distance Weighting (ArcGIS Spatial Analyst).")

    def getParameterInfo(self):
        pts   = arcpy.Parameter(name="in_points", displayName="Input Points Feature Class", datatype="GPFeatureLayer",
                         parameterType="Required", direction="Input")
        field = arcpy.Parameter(name="z_field", displayName="Z-Value Field", datatype="Field",
                         parameterType="Required", direction="Input")
        field.parameterDependencies = ["in_points"]

        cell  = self._param("cell_size",  "Output Cell Size (map units)",
                            "GPDouble", default=100.0)
        power = self._param("power",      "IDW Power", "GPDouble",
                            required=False, default=2.0)
        out_r = self._out  ("out_raster", "Output Raster")
        return [pts, field, cell, power, out_r]

    def execute(self, parameters, messages):
        pts   = parameters[0].valueAsText
        field = parameters[1].valueAsText
        cell  = float(parameters[2].value)
        power = float(parameters[3].value) if parameters[3].value else 2.0
        out_r = parameters[4].valueAsText

        arcpy.CheckOutExtension("Spatial")
        from arcpy.sa import Idw
        result = Idw(pts, field, cell, power)
        result.save(out_r)
        arcpy.CheckInExtension("Spatial")
        messages.addMessage(f"IDW gridding complete → {out_r}")


class SplineGridding(_RasterTool):
    category    = "Grid + Wavelets"
    label       = "Spline Gridding (from points)"
    description = ("Interpolate scattered point data to a raster using "
                   "tension spline (ArcGIS Spatial Analyst).")

    def getParameterInfo(self):
        pts   = arcpy.Parameter(name="in_points", displayName="Input Points Feature Class", datatype="GPFeatureLayer",
                         parameterType="Required", direction="Input")
        field = arcpy.Parameter(name="z_field", displayName="Z-Value Field", datatype="Field",
                         parameterType="Required", direction="Input")
        field.parameterDependencies = ["in_points"]

        cell  = self._param("cell_size",  "Output Cell Size (map units)",
                            "GPDouble", default=100.0)
        sptype = arcpy.Parameter(name="spline_type", displayName="Spline Type", datatype="GPString",
                         parameterType="Optional", direction="Input")
        sptype.filter.type = "ValueList"
        sptype.filter.list = ["REGULARIZED", "TENSION"]
        sptype.value = "REGULARIZED"

        out_r = self._out("out_raster", "Output Raster")
        return [pts, field, cell, sptype, out_r]

    def execute(self, parameters, messages):
        pts    = parameters[0].valueAsText
        field  = parameters[1].valueAsText
        cell   = float(parameters[2].value)
        sptype = parameters[3].valueAsText or "REGULARIZED"
        out_r  = parameters[4].valueAsText

        arcpy.CheckOutExtension("Spatial")
        from arcpy.sa import Spline
        result = Spline(pts, field, cell, sptype)
        result.save(out_r)
        arcpy.CheckInExtension("Spatial")
        messages.addMessage(f"Spline gridding complete → {out_r}")


class MultilevelBSplineGridding(_RasterTool):
    category    = "Grid + Wavelets"
    label       = "Multilevel B-Spline Gridding (from points)"
    description = ("Grid scattered points with the multilevel B-spline method (a native "
                   "translation of SAGA's grid_spline tool, as in the SGTool QGIS plugin). "
                   "Does not need the Spatial Analyst extension.")

    def getParameterInfo(self):
        pts   = arcpy.Parameter(name="in_points", displayName="Input Points Feature Class", datatype="GPFeatureLayer",
                         parameterType="Required", direction="Input")
        field = arcpy.Parameter(name="z_field", displayName="Value Field", datatype="Field",
                         parameterType="Required", direction="Input")
        field.parameterDependencies = ["in_points"]
        return [
            pts, field,
            self._param("cell_size",    "Output Cell Size (map units)", "GPDouble", default=100.0),
            self._param("epsilon",      "Threshold Error",              "GPDouble", default=0.0001),
            self._param("max_levels",   "Maximum Number of Levels",     "GPLong",   default=11),
            self._param("auto",         "Choose the cell size and number of levels from the "
                                        "point spacing (ignores the two settings above)",
                        "GPBoolean", required=False, default=False),
            self._param("ignore_below", "Ignore points with a value below (blank = use all)",
                        "GPDouble", required=False),
            self._out("out_raster",     "Output Raster"),
        ]

    def execute(self, parameters, messages):
        pts    = parameters[0].valueAsText
        field  = parameters[1].valueAsText
        cell   = float(parameters[2].value)
        eps    = float(parameters[3].value)
        levels = int(parameters[4].value)
        auto   = bool(parameters[5].value)
        ignore = float(parameters[6].value) if parameters[6].value not in (None, "") else None
        out_r  = str(parameters[7].valueAsText)

        desc = arcpy.Describe(pts)
        xs, ys, zs = [], [], []
        with arcpy.da.SearchCursor(pts, ["SHAPE@XY", field]) as cursor:
            for xy, value in cursor:
                if xy is None or value is None:
                    continue
                try:
                    zs.append(float(value))
                except (TypeError, ValueError):
                    continue
                xs.append(xy[0])
                ys.append(xy[1])
        if auto:
            from calcs.mba_suggest import describe, suggest_mba_parameters
            suggestion = suggest_mba_parameters(
                np.array(xs), np.array(ys),
                geographic=getattr(desc.spatialReference, "type", "") == "Geographic")
            cell, levels = suggestion["cell_size"], suggestion["max_levels"]
            messages.addMessage(f"Automatic settings: cell size {cell:g}, {levels} levels. "
                                + describe(suggestion))
        source = getattr(desc, "catalogPath", pts)
        n = grid_points_to_file(xs, ys, zs, out_r, source, field, cell, epsilon=eps,
                                level_max=levels, ignore_below=ignore,
                                spatial_ref=desc.spatialReference, callback=_check_cancel)
        messages.addMessage(f"Multilevel B-spline gridding of {n} points complete → {out_r}")


class BSDWorms(_RasterTool):
    category    = "Grid + Wavelets"
    label       = "BSD Worms (Multi-scale Edge Extraction)"
    description = ("Multi-scale edges: upward continue the grid to a series of levels "
                   "and find the edges (horizontal gradient maxima) at each. Writes a "
                   "CSV of points and optionally a 3D polyline shapefile.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",   "Input Raster")
        out_d = arcpy.Parameter(name="out_dir", displayName="Output Directory", datatype="DEFolder",
                         parameterType="Required", direction="Output")
        levels = self._param("num_levels", "Number of Continuation Levels",
                             "GPLong",   default=10)
        base   = self._param("base_level", "Base Continuation Level (map units)",
                             "GPDouble", default=1000.0)
        delta  = self._param("delta",      "Level Increment (map units)",
                             "GPDouble", default=1000.0)
        shp    = arcpy.Parameter(name="save_shp", displayName="Also Save Shapefiles", datatype="GPBoolean",
                         parameterType="Optional", direction="Input")
        shp.value = False
        return [in_r, out_d, levels, base, delta, shp]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_d  = parameters[1].valueAsText
        levels = int(parameters[2].value)
        base   = float(parameters[3].value)
        delta  = float(parameters[4].value)
        shp    = bool(parameters[5].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        proc = self._proc(cx, cy, 10)

        from arcgis_utils import worms_reference
        layer, crs = worms_reference(in_r)  # extent and coordinate system, as a QGIS layer gives

        os.makedirs(out_d, exist_ok=True)
        proc.bsdwormer(arr, layer, in_r,
                       levels, base, delta, shp, crs, callback=_check_cancel,
                       out_dir=out_d)
        messages.addMessage(f"BSD Worms ({levels} levels) complete → {out_d}")


class WTMMAnalysis(_RasterTool):
    category    = "Grid + Wavelets"
    label       = "Wavelet Transform Modulus Maxima (WTMM)"
    description = ("Detect multi-scale edge positions using the WTMM method "
                   "on a 2-D grid.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",     "Input Raster")
        out_r = self._out  ("out_raster",     "Output Modulus Raster")
        scales= self._param("num_scales",     "Number of Scales",    "GPLong",   default=5)
        thresh= self._param("threshold_rel",  "Relative Threshold",  "GPDouble", default=0.2)
        mindist=self._param("min_distance",   "Min Distance (pixels)","GPLong",  default=5)
        return [in_r, out_r, scales, thresh, mindist]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        scales = int(parameters[2].value)
        thresh = float(parameters[3].value)
        mdist  = int(parameters[4].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.WTMM import WTMM
        wtmm   = WTMM()
        res    = wtmm.wtmm_2d(
            arr, num_scales=scales,
            threshold_rel=thresh, min_distance=mdist)
        # wtmm_2d returns a dict; extract the modulus maxima grid
        if isinstance(res, dict):
            modulus = res.get("modulus", arr)
        else:
            modulus = arr if res is None else res
        self._write(modulus, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"WTMM analysis complete → {out_r}")


# ============================================================================
# ---- UTILS --------------------------------------------------------------
# ============================================================================

# ============================================================================
# ---- PETROPHYSICS ---------------------------------------------------------
# ============================================================================

class _ApparentTool(_RasterTool):
    """Shared by the apparent susceptibility and density tools: settings named as in
    the shared filter table (sgt_filters), so outputs can be replayed on other grids."""
    category = "Petrophysics"

    @staticmethod
    def _value(param, default):
        return float(param.value) if param.value is not None else default

    @staticmethod
    def _cutoff(cut, cx, cy):
        """High-cut wavelength: 0 = 4 x the cell size, negative = none."""
        if not cut:
            return 4 * max(cx, cy)
        return None if cut < 0 else cut

    @staticmethod
    def _require_projected(sr, what):
        geographic = False
        try:
            if isinstance(sr, str):
                from osgeo import osr
                srs = osr.SpatialReference()
                srs.ImportFromWkt(sr)
                geographic = bool(srs.IsGeographic())
            elif sr is not None:
                geographic = sr.type == "Geographic"
        except Exception:
            geographic = False
        if geographic:
            raise arcpy.ExecuteError(
                f"{what} needs a raster in a projected (metre-based) coordinate system")

    def _write_step(self, result, in_r, out_r, ll_x, ll_y, cx, cy, sr, nodata, spec_id, values):
        _check_cancel()
        numpy_to_raster(result, str(out_r), ll_x, ll_y, cx, cy, sr, nodata)
        write_provenance(str(out_r), in_r, *self._step(spec_id, **values))


class ApparentSusceptibility(_ApparentTool):
    label       = "Apparent Susceptibility"
    description = ("Apparent susceptibility (SI) from a magnetic anomaly grid (nT, IGRF removed) "
                   "that has been reduced to the pole (or the equator, approximately), for a layer "
                   "of vertical prisms magnetised by induction in the ambient field. The grid's "
                   "absolute level is not used: the result is a variation about the background "
                   "susceptibility. Leave the field strength blank to take it from the IGRF at the "
                   "centre of the raster in the year given.")

    def getParameterInfo(self):
        return [
            self._param("in_raster",  "Input RTP/RTE Raster (nT)"),
            self._out ("out_raster",  "Output Raster"),
            self._param("field",      "Field Strength (nT, blank = IGRF)", "GPDouble", required=False),
            self._param("year",       "Survey Year (for the IGRF)", "GPDouble", required=False,
                        default=2025.0),
            self._param("depth",      "Depth to Top of Layer (m)", "GPDouble", required=False,
                        default=0.0),
            self._param("thickness",  "Layer Thickness (m, 0 = infinite)", "GPDouble",
                        required=False, default=0.0),
            self._param("background", "Background Susceptibility (SI)", "GPDouble",
                        required=False, default=0.001),
            self._param("high_cut",   "High-cut Wavelength (m, 0 = 4 x cell size, -1 = none)",
                        "GPDouble", required=False, default=0.0),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble", required=False,
                        default=50),
        ]

    def execute(self, parameters, messages):
        from arcgis_utils import calc_igrf, raster_center_latlon, get_noddy_mag_params

        in_r, out_r = parameters[0].valueAsText, parameters[1].valueAsText
        field = self._value(parameters[2], 0.0)
        if field <= 0:
            noddy = get_noddy_mag_params(in_r)
            if noddy is not None:
                field = noddy[2]
            else:
                centre = raster_center_latlon(in_r)
                res = (calc_igrf(centre[0], centre[1], 0.0, self._value(parameters[3], 2025.0))
                       if centre else None)
                if res is None:
                    raise arcpy.ExecuteError("Could not work out the IGRF field strength: "
                                             "check the raster's coordinate system, or enter it")
                field = res[2]
            messages.addMessage(f"Field strength {field:.0f} nT (IGRF)")
        values = dict(FIELD=field, DEPTH=self._value(parameters[4], 0.0),
                      THICKNESS=self._value(parameters[5], 0.0),
                      BACKGROUND=self._value(parameters[6], 0.001),
                      HIGH_CUT=self._value(parameters[7], 0.0))
        buf = parameters[8].value

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        self._require_projected(sr, "Apparent susceptibility")
        result = self._proc(cx, cy, buf).apparent_susceptibility(
            arr, field, depth=values["DEPTH"], thickness=values["THICKNESS"] or None,
            background=values["BACKGROUND"],
            cutoff_wavelength=self._cutoff(values["HIGH_CUT"], cx, cy), buffer_size=buf)
        self._write_step(result, in_r, out_r, ll_x, ll_y, cx, cy, sr, nodata,
                         "apparent_susceptibility", values)
        messages.addMessage(f"Apparent susceptibility complete → {out_r}")


class ApparentDensity(_ApparentTool):
    label       = "Apparent Density"
    description = ("Apparent density (g/cc) from a Bouguer gravity grid (mGal or um/s2), for a "
                   "layer of vertical prisms. The grid's absolute level (datum, regional) is not "
                   "used: the result is a variation about the background density.")

    def getParameterInfo(self):
        units = self._param("units", "Gravity Grid Units", "GPString", required=False,
                            default="mGal")
        units.filter.type = "ValueList"
        units.filter.list = ["mGal", "um/s2 (gu)"]
        return [
            self._param("in_raster",  "Input Bouguer Gravity Raster"),
            self._out ("out_raster",  "Output Raster"),
            units,
            self._param("depth",      "Depth to Top of Layer (m)", "GPDouble", required=False,
                        default=0.0),
            self._param("thickness",  "Layer Thickness (m)", "GPDouble", required=False,
                        default=5000.0),
            self._param("background", "Background Density (g/cc)", "GPDouble", required=False,
                        default=2.67),
            self._param("high_cut",   "High-cut Wavelength (m, 0 = 4 x cell size, -1 = none)",
                        "GPDouble", required=False, default=0.0),
            self._param("buffer_size", "FFT Buffer (% of grid length)", "GPDouble", required=False,
                        default=50),
        ]

    def execute(self, parameters, messages):
        in_r, out_r = parameters[0].valueAsText, parameters[1].valueAsText
        values = dict(UNITS=parameters[2].valueAsText or "mGal",
                      DEPTH=self._value(parameters[3], 0.0),
                      THICKNESS=self._value(parameters[4], 5000.0),
                      BACKGROUND=self._value(parameters[5], 2.67),
                      HIGH_CUT=self._value(parameters[6], 0.0))
        if values["THICKNESS"] <= 0:
            raise arcpy.ExecuteError("The layer thickness must be greater than 0")
        buf = parameters[7].value
        to_mgal = 0.1 if values["UNITS"].startswith("um") else 1.0  # 1 mGal = 10 um/s2

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        buf = self._buffer(buf, arr)
        self._require_projected(sr, "Apparent density")
        result = self._proc(cx, cy, buf).apparent_density(
            arr * to_mgal, depth=values["DEPTH"], thickness=values["THICKNESS"],
            background=values["BACKGROUND"],
            cutoff_wavelength=self._cutoff(values["HIGH_CUT"], cx, cy), buffer_size=buf)
        self._write_step(result, in_r, out_r, ll_x, ll_y, cx, cy, sr, nodata,
                         "apparent_density", values)
        messages.addMessage(f"Apparent density complete → {out_r}")


class ThresholdToNaN(_RasterTool):
    category    = "Utils"
    label       = "Threshold to NaN"
    description = ("Replace values above, below, or between thresholds with NaN "
                   "(output nodata). Useful to mask outliers or noisy borders.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",  "Input Raster")
        out_r = self._out  ("out_raster",  "Output Raster")

        cond = arcpy.Parameter(name="condition", displayName="Condition", datatype="GPString",
                         parameterType="Required", direction="Input")
        cond.filter.type = "ValueList"
        cond.filter.list = ["above", "below", "between"]
        cond.value = "above"

        above = self._param("above_value", "Above Threshold Value", "GPDouble", default=1e10)
        below = self._param("below_value", "Below Threshold Value", "GPDouble", default=-1e10)
        return [in_r, out_r, cond, above, below]

    def execute(self, parameters, messages):
        in_r   = parameters[0].valueAsText
        out_r  = parameters[1].valueAsText
        cond   = parameters[2].valueAsText
        above  = float(parameters[3].value)
        below  = float(parameters[4].value)

        arr, nodata, ll_x, ll_y, cx, cy, sr = self._read(in_r)
        from calcs.SG_Util import SG_Util
        result = SG_Util(arr).Threshold2Nan(arr, cond, above, below)
        self._write(result, out_r, ll_x, ll_y, cx, cy, sr, nodata)
        messages.addMessage(f"Threshold to NaN ({cond}) complete → {out_r}")


class CreateBoundaryPolygon(_RasterTool):
    category    = "Utils"
    label       = "Create Data Boundary Polygon"
    description = ("Trace the boundary between data and NoData regions "
                   "and save as a polygon shapefile.")

    def getParameterInfo(self):
        in_r  = self._param("in_raster",  "Input Raster")
        out_shp = arcpy.Parameter(name="out_shapefile", displayName="Output Shapefile", datatype="DEShapefile",
                         parameterType="Required", direction="Output")
        return [in_r, out_shp]

    def execute(self, parameters, messages):
        in_r    = parameters[0].valueAsText
        out_shp = parameters[1].valueAsText

        from calcs.SG_Util import SG_Util
        dummy  = np.zeros((2, 2))
        sg     = SG_Util(dummy)
        result = sg.create_data_boundary_lines(in_r, out_shp)
        messages.addMessage(f"Boundary polygon created → {result or out_shp}")


class ClipAllLayersToPolygon(_RasterTool):
    category    = "Utils"
    label       = "Clip All Layers to Polygon (Current Project)"
    description = ("Clip every layer of a map in the open project to a polygon layer (or its selected "
                   "polygons). The clipped vector layers go into one file geodatabase, the clipped grids "
                   "are GeoTIFFs and each layer's symbology is saved as a .lyrx file, all in the output "
                   "folder, together with a copy of the project (.aprx) that uses the clipped layers, "
                   "named <layer>_clip. Run it from inside ArcGIS Pro with the project open.")

    def getParameterInfo(self):
        poly = arcpy.Parameter(name="in_polygon", displayName="Clip Polygon Layer", datatype="GPFeatureLayer",
                               parameterType="Required", direction="Input")
        poly.filter.list = ["Polygon"]
        folder = arcpy.Parameter(name="out_folder", displayName="Output Folder", datatype="DEFolder",
                                 parameterType="Required", direction="Input")
        map_name = arcpy.Parameter(name="map_name", displayName="Map (blank = the active map)",
                                   datatype="GPString", parameterType="Optional", direction="Input")
        return [poly, folder, map_name]

    def execute(self, parameters, messages):
        from arcgis_clip import ClipJob
        polygon = parameters[0].valueAsText
        out_folder = parameters[1].valueAsText
        map_name = parameters[2].valueAsText
        aprx = arcpy.mp.ArcGISProject("CURRENT")
        job = ClipJob(aprx, polygon, out_folder, map_name=map_name, messages=messages,
                      check_cancel=lambda *args: _check_cancel())
        job.run()
        for name, why in job.kept + job.skipped:
            messages.addMessage(f"{name}: {why}")
        for name, problem in job.errors:
            messages.addWarningMessage(f"{name}: {problem}")
        messages.addMessage("Clip all layers: " + job.summary())


class NormaliseGrids(_RasterTool):
    category    = "Utils"
    label       = "Normalise Grids (Batch)"
    description = ("Normalise all GeoTIFFs in a folder for merging: remove a 1st- or "
                   "2nd-order regional, scale to the standard deviation of the "
                   "alphabetically first grid, and remove the mean.")

    def getParameterInfo(self):
        in_d  = arcpy.Parameter(name="in_dir", displayName="Input Directory", datatype="DEFolder",
                         parameterType="Required", direction="Input")
        out_d = arcpy.Parameter(name="out_dir", displayName="Output Directory", datatype="DEFolder",
                         parameterType="Required", direction="Output")

        order = arcpy.Parameter(name="order", displayName="Polynomial Order", datatype="GPString",
                         parameterType="Required", direction="Input")
        order.filter.type = "ValueList"
        order.filter.list = ["1st Order", "2nd Order"]
        order.value = "1st Order"

        return [in_d, out_d, order]

    def execute(self, parameters, messages):
        in_d   = parameters[0].valueAsText
        out_d  = parameters[1].valueAsText
        order  = 1 if "1st" in parameters[2].valueAsText else 2

        os.makedirs(out_d, exist_ok=True)
        proc = make_processor(1.0, 1.0, 10)
        proc.normalise_geotiffs(in_d, out_d, order, callback=_check_cancel)
        messages.addMessage(f"Grid normalisation complete → {out_d}")


class ConvertRGBToGrayscale(_RasterTool):
    category    = "Utils"
    label       = "Convert RGB Grid to Grayscale"
    description = ("Convert an RGB colour-coded raster to grayscale values using "
                   "a CSS colour list or user-defined RGB triplets.")

    def getParameterInfo(self):
        in_r   = arcpy.Parameter(name="in_raster", displayName="Input RGB Raster", datatype="GPRasterLayer",
                         parameterType="Required", direction="Input")
        out_r  = self._out("out_raster", "Output Grayscale Raster")
        colours = arcpy.Parameter(name="colour_list", displayName="Colour List (CSS names or R,G,B triplets, one per line)", datatype="GPString",
                         parameterType="Required", direction="Input")
        colours.multiValue = False
        min_v  = self._param("min_value", "Output Minimum Value", "GPDouble", default=0.0)
        max_v  = self._param("max_value", "Output Maximum Value", "GPDouble", default=1000.0)
        return [in_r, out_r, colours, min_v, max_v]

    def execute(self, parameters, messages):
        in_r     = parameters[0].valueAsText
        out_r    = parameters[1].valueAsText
        col_str  = parameters[2].valueAsText
        min_v    = float(parameters[3].value)
        max_v    = float(parameters[4].value)

        from osgeo import gdal
        ds     = gdal.Open(in_r, gdal.GA_ReadOnly)
        if ds is None:
            arcpy.AddError(f"Cannot open: {in_r}")
            return

        bands  = [ds.GetRasterBand(i + 1).ReadAsArray().astype(np.float32)
                  for i in range(min(ds.RasterCount, 3))]
        gt     = ds.GetGeoTransform()
        proj   = ds.GetProjection()
        ds     = None

        if len(bands) < 3:
            arcpy.AddError("Input raster must have at least 3 bands (R, G, B).")
            return

        R, G, B = bands[0], bands[1], bands[2]

        # Parse colour list
        lut = []
        for line in col_str.strip().splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                import matplotlib.colors as mcolors
                rgba = mcolors.to_rgba(line)
                lut.append((int(rgba[0] * 255),
                             int(rgba[1] * 255),
                             int(rgba[2] * 255)))
            except (ValueError, KeyError):
                parts = [p.strip() for p in line.split(",")]
                if len(parts) == 3:
                    try:
                        lut.append(tuple(int(p) for p in parts))
                    except ValueError:
                        pass

        if not lut:
            arcpy.AddError("No valid colours parsed from colour list.")
            return

        # Map each pixel to nearest LUT colour and assign normalised value
        n      = len(lut)
        lut_a  = np.array(lut, dtype=np.float32)
        rows, cols = R.shape
        result = np.full((rows, cols), np.nan, dtype=np.float32)

        for idx, (lr, lg, lb) in enumerate(lut):
            dist = np.sqrt((R - lr) ** 2 + (G - lg) ** 2 + (B - lb) ** 2)
            if idx == 0:
                best_dist = dist
                best_idx  = np.zeros_like(R, dtype=np.int32)
            else:
                better = dist < best_dist
                best_dist[better] = dist[better]
                best_idx[better]  = idx

        result = min_v + (best_idx.astype(np.float32) / max(n - 1, 1)) * (max_v - min_v)

        # Write output
        driver = gdal.GetDriverByName("GTiff")
        out_ds = driver.Create(out_r, cols, rows, 1, gdal.GDT_Float32)
        out_ds.SetGeoTransform(gt)
        if proj:
            out_ds.SetProjection(proj)
        band = out_ds.GetRasterBand(1)
        band.WriteArray(result)
        band.SetNoDataValue(NODATA)
        out_ds.FlushCache()
        out_ds = None
        messages.addMessage(f"RGB→Grayscale conversion complete → {out_r}")


class SetUpPythonEnvironment:
    """Run setup_arcgispro_env.py (in this folder): clone arcgispro-py3 and add the packages
    SGTool, Tomofast-x and GeoSubSampler need. The same tool is in all three toolboxes."""

    def __init__(self):
        self.label = "Set Up Python Environment"
        self.description = ("Clone the default ArcGIS Pro Python environment (arcgispro-py3), install "
                            "the packages SGTool, Tomofast-x and GeoSubSampler need, and make the clone "
                            "the active environment. Takes about 10 minutes and needs an internet "
                            "connection. Restart ArcGIS Pro when it has finished.")
        self.canRunInBackground = True
        self.category = "Setup"

    def getParameterInfo(self):
        name = arcpy.Parameter(displayName="Environment name", name="env_name",
                               datatype="GPString", parameterType="Required", direction="Input")
        name.value = "arcgispro-py3-geotools"
        activate = arcpy.Parameter(displayName="Make it the active ArcGIS Pro environment",
                                   name="activate", datatype="GPBoolean",
                                   parameterType="Optional", direction="Input")
        activate.value = True
        recreate = arcpy.Parameter(displayName="Delete the environment first if it already exists",
                                   name="recreate", datatype="GPBoolean",
                                   parameterType="Optional", direction="Input")
        recreate.value = False
        return [name, activate, recreate]

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        pass

    def updateMessages(self, parameters):
        pass

    def execute(self, parameters, messages):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "setup_arcgispro_env", os.path.join(_HERE, "setup_arcgispro_env.py"))
        env_setup = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(env_setup)
        try:
            missing = env_setup.setup(parameters[0].valueAsText, bool(parameters[1].value),
                                      bool(parameters[2].value), log=messages.addMessage)
        except env_setup.SetupError as exc:
            messages.addErrorMessage(str(exc))
            raise arcpy.ExecuteError
        if missing:
            messages.addWarningMessage("Still missing: " + ", ".join(missing))
