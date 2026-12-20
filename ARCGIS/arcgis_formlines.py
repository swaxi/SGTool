# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Form lines for SGTool in ArcGIS Pro: trace them on a grid (calcs/FormLines.py and
calcs/PhaseFormLines.py, as the QGIS plugin does) and save them as a polyline
shapefile with the same names, fields and provenance. Used by the GUI and the toolbox.
"""

import os
import struct

import numpy as np

METHODS = ("Crest following", "Phase (crests + troughs)")

# (parameter, label, default, help), in the order QGIS shows them
CREST_SETTINGS = (
    ("seed", "Seed", 0.85,
     "Crest strength (0-1, rank within the grid) needed to START a line.\n"
     "Lower it to start lines on fainter crests."),
    ("stop", "Stop", 0.55,
     "Crest strength (0-1) below which a line is weak; it ends after Gap\n"
     "cells of weak crest. Lower it to follow fading features further."),
    ("gap", "Gap (cells)", 6.0,
     "Longest weak stretch (cells) a line may bridge, e.g. under cover or\n"
     "where a unit is demagnetised. Bridged parts are counted in gap_frac."),
    ("gain_window", "Local gain (cells)", 0.0,
     "Local gain window (Gaussian sigma, cells; 0 = off). Divides crest\n"
     "strength by its local RMS, like an AGC, so faint crests in quiet\n"
     "domains are traced as readily as strong ones. Try 25-50 cells."),
    ("orient_sigma", "Trend scale (cells)", 5.0,
     "Scale (cells) over which the trend is averaged. Larger = longer,\n"
     "smoother lines, but tight fold hinges are rounded off."),
    ("smooth", "Smoothing (cells)", 1.0,
     "Spline smoothing: rms deviation (cells) allowed from the traced path.\n"
     "0 = follow the trace exactly; larger = straighter lines."),
    ("ridge_sigma", "Crest scale (cells)", 1.5,
     "Gaussian scale (cells) of the crest detector. Raise it for noisy\n"
     "grids or broad features."),
    ("spacing", "Spacing (cells)", 2.5,
     "Minimum separation (cells) between lines; a line stops when it\n"
     "comes this close to one already traced."),
    ("max_turn", "Max turn (deg/cell)", 12.0,
     "Sharpest turn allowed, degrees per cell; the line stops at a sharper\n"
     "bend (e.g. a crossing feature)."),
)
PHASE_SETTINGS = (
    ("wavelength", "Wavelength (cells)", 6.0,
     "Crest-to-crest spacing of the layering, in cells (band-pass centre)."),
    ("along", "Along strike (cells)", 16.0,
     "Gaussian length (sigma, cells) of the smoothing along the local\n"
     "trend, which joins beads on one layer; 0 = off."),
    ("gap", "Phase gap (cells)", 30.0,
     "Longest gap (cells) bridged between line ends of the same polarity.\n"
     "A bridge is only made where the phase stays on that polarity's side."),
    ("link_angle", "Link angle (deg)", 35.0,
     "Both line ends must point within this angle of the bridge."),
    ("gate_min", "Noise gate", 0.25,
     "False-layering gate. Smoothing along strike makes stripes even in\n"
     "pure noise; lines where the grid itself has little trend coherence\n"
     "(mean below this value) are dropped. Lines below 0.35 are flagged\n"
     "'possible noise'. 0 = off."),
)
MIN_LENGTH = ("min_length", "Min length (cells)", 15.0, "Shortest line kept, in cells.")

# the range each setting may take, as the QGIS dialog's boxes allow
_LIMITS = {
    "seed": (0.05, 1), "stop": (0, 1), "gap": (0, 500), "gain_window": (0, 500),
    "orient_sigma": (1, 100), "smooth": (0, 20), "ridge_sigma": (0.5, 20), "spacing": (0.5, 50),
    "min_length": (2, 10000), "max_turn": (1, 90), "wavelength": (2, 200), "along": (0, 200),
    "link_angle": (5, 90), "gate_min": (0, 1),
}


def check_settings(settings):
    """Raises ValueError, saying why, if the settings cannot be used."""
    labels = {s[0]: s[1] for s in CREST_SETTINGS + PHASE_SETTINGS + (MIN_LENGTH,)}
    labels["gap"] = "Gap (cells)"
    for name, value in settings.items():
        lo_hi = _LIMITS.get(name)
        if lo_hi and not lo_hi[0] <= value <= lo_hi[1]:
            raise ValueError(f"Form lines: {labels[name]} must be between {lo_hi[0]:g} and {lo_hi[1]:g}")
    if settings.get("stop", 0) > settings.get("seed", 1):
        raise ValueError("Form lines: Stop must not be larger than Seed")


def output_path(grid_path, phase):
    """<grid>_formlines.shp or <grid>_phaseformlines.shp, then _1, _2 ...: never an existing file."""
    stem = os.path.splitext(grid_path)[0] + ("_phaseformlines" if phase else "_formlines")
    path, n = stem + ".shp", 1
    while os.path.exists(path):
        path, n = f"{stem}_{n}.shp", n + 1
    return path


def _line_wkb(xs, ys):
    """WKB of a LineString."""
    xy = np.column_stack([xs, ys]).astype("<f8")
    return struct.pack("<BII", 1, 2, len(xy)) + xy.tobytes()


def trace(grid, phase, settings, callback=None):
    """[(polarity, line), ...]: the lines traced on a grid (row 0 = north, NaN = no data)."""
    check_settings(settings)
    if phase:
        from calcs.PhaseFormLines import phase_form_lines

        found = phase_form_lines(grid, callback=callback, **settings)
        return [("crest", ln) for ln in found["crests"]] + [("trough", ln) for ln in found["troughs"]]
    from calcs.FormLines import form_lines

    return [("crest", ln) for ln in form_lines(grid, callback=callback, **settings)]


def save(lines, path, phase, settings, source, ll_x, ll_y, cx, cy, rows, wkt, geographic):
    """Write traced lines to a shapefile, with the fields the QGIS plugin gives them."""
    from arcgis_utils import write_provenance
    from calcs.FormLines import line_shape
    from calcs.raster_io import write_vector

    names = (["id", "polarity", "length", "len_cells", "mean_r", "coherence", "gate", "flag",
              "gap_frac", "strike", "straight"] if phase else
             ["id", "length", "len_cells", "mean_r", "coherence", "gap_frac", "confidence",
              "strike", "straight"])
    cell = (cx + cy) / 2.0
    top = ll_y + rows * cy
    wkb, fields = [], {n: [] for n in names}
    for i, (polarity, ln) in enumerate(lines):
        xs = ll_x + (np.asarray(ln["cols"]) + 0.5) * cx
        ys = top - (np.asarray(ln["rows"]) + 0.5) * cy
        # strike and straightness in map units (longitudes scaled by cos(latitude))
        kx = np.cos(np.radians(np.mean(ys))) if geographic else 1.0
        strike, straight = line_shape(xs * kx, ys)
        co = float(ln["coherence"])
        row = {
            "id": i + 1, "polarity": polarity,
            "length": round(float(ln["length"]) * cell, 2), "len_cells": round(float(ln["length"]), 1),
            "mean_r": round(float(ln["mean_r"]), 3), "coherence": round(co, 3),
            "gap_frac": round(float(ln["gap_frac"]), 3),
            "confidence": "high" if co >= 0.6 else ("medium" if co >= 0.4 else "low"),
            "strike": round(float(strike), 1), "straight": round(float(straight), 3),
        }
        if phase:
            row["gate"], row["flag"] = round(float(ln["gate"]), 3), ln["flag"]
        for n in names:
            fields[n].append(row[n])
        wkb.append(_line_wkb(xs, ys))
    write_vector(path, wkb, "LineString", fields, wkt)
    write_provenance(
        path, source,
        "Phase form lines (local phase of the along-strike smoothed grid; crests and troughs)"
        if phase else "Form lines (orientation-guided crest following, spline-smoothed)",
        dict(settings, method="phase") if phase else dict(settings),
    )


def run(grid_path, phase, settings, out_path=None, callback=None):
    """Trace form lines on a raster file and save them. Returns (path, crest lines, trough
    lines); the path is None, and nothing is written, if no line was found."""
    from arcgis_utils import raster_header_info, raster_to_numpy

    arr, _nodata, ll_x, ll_y, cx, cy, _sr = raster_to_numpy(grid_path)
    lines = trace(arr, phase, settings, callback)
    crests = sum(1 for polarity, _ln in lines if polarity == "crest")
    if not lines:
        return None, 0, 0
    if callback is not None:
        callback(1.0)  # a last chance to cancel before anything is written
    info = raster_header_info(grid_path) or {}
    path = out_path or output_path(grid_path, phase)
    save(lines, path, phase, settings, grid_path, ll_x, ll_y, cx, cy, arr.shape[0],
         info.get("wkt", ""), info.get("geographic", False))
    return path, crests, len(lines) - crests
