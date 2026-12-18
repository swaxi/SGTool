# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Smooth form lines by orientation-guided ridge following (no QGIS dependency).

    form_lines(grid, ...)  ->  list of dicts, one per traced line

Instead of skeletonising every pixel ridge, lines follow the local trend of the
layering and are fitted with a smoothing spline, so they show the longer trend
of a feature rather than each pixel wiggle.

1. Crest strength R = -(most negative Hessian eigenvalue) of the Gaussian-
   smoothed grid (scale ``ridge_sigma`` cells), optionally divided by its local
   RMS over ``gain_window`` cells (an AGC, so faint crests in quiet domains can
   compete with strong ones), then rank-normalised to 0-1.
2. Trend from the structure tensor of the gradient, averaged over
   ``orient_sigma`` cells and interpolated as a tensor (so the 180 degree
   ambiguity of a trend never flips the direction of travel); coherence =
   (l1 - l2) / (l1 + l2).
3. Seeds: crest cells (maxima of R across strike) with R >= ``seed``,
   strongest first. From each seed the line steps ``step`` cells along the
   trend both ways, nudged part-way to the crest maximum across strike.
   It stops when it turns more than ``max_turn`` degrees per cell, leaves the
   grid, comes within ``spacing`` cells of another line, or stays below R =
   ``stop`` for more than ``gap`` cells (shorter weak stretches are bridged and
   counted in gap_frac; a weak tail is trimmed).
4. Each line is fitted with a smoothing spline (rms deviation ``smooth``
   cells); lines shorter than ``min_length`` cells are dropped.

To follow fainter features: lower ``seed`` and ``stop``, raise ``gap``, and
set ``gain_window`` (e.g. 25-50 cells). For longer, smoother trends raise
``orient_sigma`` and ``smooth``.

Input: north-up 2D float array (row 0 = north), NaN for no data. Output
coordinates are in fractional cells (col, row) of cell centres; convert with
x = xmin + (col + 0.5) * dx, y = ymax - (row + 0.5) * dy.
"""

import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import splev, splprep


def _check(callback, fraction):
    if callback is not None:
        callback(fraction)


def _bilinear(img, r, c):
    """Bilinear sample of img at fractional (row, col), clamped to the grid."""
    nr, nc = img.shape
    r = min(max(r, 0.0), nr - 1.000001)
    c = min(max(c, 0.0), nc - 1.000001)
    r0, c0 = int(r), int(c)
    fr, fc = r - r0, c - c0
    return ((1 - fr) * ((1 - fc) * img[r0, c0] + fc * img[r0, c0 + 1])
            + fr * ((1 - fc) * img[r0 + 1, c0] + fc * img[r0 + 1, c0 + 1]))


def crest_strength(grid, ridge_sigma=1.5, gain_window=0.0):
    """Rank-normalised crest strength (0-1) and the valid mask."""
    valid = np.isfinite(grid)
    a = np.where(valid, grid, np.nanmean(grid) if valid.any() else 0.0).astype(float)
    fyy = ndi.gaussian_filter(a, ridge_sigma, order=(2, 0))
    fxx = ndi.gaussian_filter(a, ridge_sigma, order=(0, 2))
    fxy = ndi.gaussian_filter(a, ridge_sigma, order=(1, 1))
    lmin = (fxx + fyy) / 2 - np.sqrt(((fxx - fyy) / 2) ** 2 + fxy ** 2)
    r0 = np.maximum(-lmin, 0.0)
    if gain_window and gain_window > 0:
        rms = np.sqrt(ndi.gaussian_filter(r0 ** 2, gain_window))
        r0 = r0 / (rms + 1e-12 * (rms.max() + 1e-30))
    R = np.zeros_like(r0)
    m = valid & (r0 > 0)
    if m.any():
        R[m] = (np.argsort(np.argsort(r0[m])) + 1.0) / m.sum()
    # crest normal (eigenvector of the most negative eigenvalue), for seed NMS
    theta = 0.5 * np.arctan2(2 * fxy, fxx - fyy)  # direction of the larger eigenvalue
    nrm = theta + np.pi / 2                       # direction of the smaller (crest normal)
    return R, valid, a, nrm


def line_shape(x, y):
    """Mean strike and straightness of a polyline in map coordinates (y up).

    mean_strike: length-weighted axial mean of the segment azimuths (doubled
    angles, so opposite directions agree), in degrees clockwise from north,
    0-180. straightness: chord length / path length (1 = straight, lower
    values mean a curved or folded line). For a strongly curved line (e.g. a
    fold closure, straightness below about 0.7) the segments point in many
    directions and the mean strike is poorly defined. Returns (nan, nan) for
    a line with no length.
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    ddx, ddy = np.diff(x), np.diff(y)
    seg = np.hypot(ddx, ddy)
    path = float(seg.sum()) if len(seg) else 0.0
    if path <= 0:
        return float("nan"), float("nan")
    az2 = 2.0 * np.arctan2(ddx, ddy)
    strike = 0.5 * np.degrees(np.arctan2(np.sum(seg * np.sin(az2)), np.sum(seg * np.cos(az2))))
    chord = float(np.hypot(x[-1] - x[0], y[-1] - y[0]))
    return float(round(strike, 6) % 180.0), min(chord / path, 1.0)


def form_lines(grid, ridge_sigma=1.5, orient_sigma=5.0, seed=0.85, stop=0.55,
               gap=6.0, spacing=2.5, step=0.5, max_turn=12.0, smooth=1.0,
               min_length=15.0, gain_window=0.0, callback=None):
    """Trace smooth form lines; see the module docstring for the method.

    Returns a list of dicts: ``cols``, ``rows`` (arrays, fractional cells),
    ``length`` (cells), ``mean_r``, ``coherence``, ``gap_frac``,
    ``mean_strike`` (degrees from north, 0-180, assuming square cells with
    row 0 at the top) and ``straightness`` (chord / path length); see
    ``line_shape``.
    """
    _check(callback, 0.0)
    R, valid, a, nrm = crest_strength(grid, ridge_sigma, gain_window)
    f = ndi.gaussian_filter(a, ridge_sigma)
    gy, gx = np.gradient(f)
    Jxx = ndi.gaussian_filter(gx * gx, orient_sigma)
    Jyy = ndi.gaussian_filter(gy * gy, orient_sigma)
    Jxy = ndi.gaussian_filter(gx * gy, orient_sigma)
    inside = ndi.binary_erosion(valid, iterations=3)
    _check(callback, 0.1)

    # seeds: crest maxima across strike (non-maximum suppression along the normal)
    nr, nc = R.shape
    dc = np.rint(np.cos(nrm)).astype(int)
    dr = np.rint(np.sin(nrm)).astype(int)
    rr, cc = np.mgrid[0:nr, 0:nc]
    r1 = np.clip(rr + dr, 0, nr - 1); c1 = np.clip(cc + dc, 0, nc - 1)
    r2 = np.clip(rr - dr, 0, nr - 1); c2 = np.clip(cc - dc, 0, nc - 1)
    crest = (R >= R[r1, c1]) & (R >= R[r2, c2])
    sr, sc = np.nonzero(crest & (R >= seed) & inside)
    order = np.argsort(-R[sr, sc])

    def tangent(r, c):
        xx, yy, xy = _bilinear(Jxx, r, c), _bilinear(Jyy, r, c), _bilinear(Jxy, r, c)
        d = np.sqrt(((xx - yy) / 2) ** 2 + xy ** 2)
        th = 0.5 * np.arctan2(2 * xy, xx - yy)
        t = np.array([np.cos(th + np.pi / 2), np.sin(th + np.pi / 2)])  # (dcol, drow)
        return t, (2 * d) / (xx + yy + 1e-30)

    occ = np.zeros(R.shape, bool)
    offs = np.arange(-1.5, 1.51, 0.25)
    turn_max = np.radians(max_turn) * step
    own_window = int(4 * spacing / step) + 1

    def trace(r, c, d, avoid=None):
        # Stops on finished lines (occ), on cells in `avoid` (the forward half of the same line, for the backward
        # trace) and on its own path older than own_window steps: without the last two a closed crest was circled
        # until the step limit.
        pts, coh, weakflags, own = [], [], [], []
        seen = {}
        weak = 0.0
        for _ in range(20000):
            t, co = tangent(r, c)
            if t @ d < 0:
                t = -t
            if abs(np.arctan2(d[0] * t[1] - d[1] * t[0], d @ t)) > turn_max:
                break
            d = t
            c2_, r2_ = c + step * d[0], r + step * d[1]
            n = np.array([-d[1], d[0]])
            prof = [_bilinear(R, r2_ + o * n[1], c2_ + o * n[0]) for o in offs]
            o = offs[int(np.argmax(prof))] * 0.5
            c2_, r2_ = c2_ + o * n[0], r2_ + o * n[1]
            ri, ci = int(round(r2_)), int(round(c2_))
            if not (0 <= ri < nr and 0 <= ci < nc) or not inside[ri, ci]:
                break
            if occ[ri, ci] and (ri, ci) not in own[-own_window:]:
                break
            if avoid is not None and (ri, ci) in avoid:
                break
            if (ri, ci) in seen and seen[(ri, ci)] < len(own) - own_window:
                break                                   # the trace has closed on itself
            weak = weak + step if _bilinear(R, r2_, c2_) < stop else 0.0
            if weak > gap:
                break
            r, c = r2_, c2_
            pts.append((r, c)); coh.append(co); weakflags.append(weak > 0); own.append((ri, ci))
            seen.setdefault((ri, ci), len(own) - 1)
        k = len(pts)
        while k and weakflags[k - 1]:
            k -= 1
        return pts[:k], coh[:k], weakflags[:k]

    rad = int(np.ceil(spacing))
    yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
    disk = np.hypot(yy, xx) <= spacing
    lines = []
    n_seeds = max(len(order), 1)
    for k, i in enumerate(order):
        if k % 200 == 0:
            _check(callback, 0.1 + 0.85 * k / n_seeds)
        if occ[sr[i], sc[i]]:
            continue
        r0, c0 = float(sr[i]), float(sc[i])
        t, _ = tangent(r0, c0)
        fw = trace(r0, c0, t)
        bw = trace(r0, c0, -t, avoid={(int(round(a)), int(round(b))) for a, b in fw[0][own_window:]})
        pts = bw[0][::-1] + [(r0, c0)] + fw[0]
        coh = bw[1][::-1] + [1.0] + fw[1]
        gp = bw[2][::-1] + [False] + fw[2]
        P = np.array(pts)
        L = float(np.sum(np.hypot(*np.diff(P, axis=0).T))) if len(P) > 1 else 0.0
        m = np.zeros(R.shape, bool)
        m[np.clip(np.rint(P[:, 0]).astype(int), 0, nr - 1), np.clip(np.rint(P[:, 1]).astype(int), 0, nc - 1)] = True
        occ |= ndi.binary_dilation(m, disk)
        if L < min_length or len(P) < 6:
            continue
        try:
            tck, _ = splprep([P[:, 1], P[:, 0]], s=len(P) * smooth ** 2)
            ccs, rrs = splev(np.linspace(0, 1, max(int(L), 4)), tck)
        except Exception:
            ccs, rrs = P[:, 1], P[:, 0]
        strike, straight = line_shape(ccs, -np.asarray(rrs))
        lines.append({
            "mean_strike": strike, "straightness": straight,
            "cols": np.asarray(ccs), "rows": np.asarray(rrs), "length": L,
            "mean_r": float(np.mean([_bilinear(R, p[0], p[1]) for p in pts[::4]])),
            "coherence": float(np.mean(coh)), "gap_frac": float(np.mean(gp)),
        })
    _check(callback, 1.0)
    return lines
