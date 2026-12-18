# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Phase form lines: crests and troughs from one local-phase field (no QGIS dependency).

    phase_form_lines(grid, ...)  ->  {"crests": [line, ...], "troughs": [line, ...]}

An alternative to ``FormLines.form_lines``. Crests and troughs come from the same
local-phase image, separated by the flank band, so a crest line can never cross a
trough line. The phase does not depend on amplitude, so beaded or fading layers stay
continuous.

1. Trend. Structure tensor of the gradient (``orient_sigma`` cells) and, for rows
   of beads, of the band-pass envelope (``envelope_sigma`` cells). ``orient``:
   "grad" (gradient only), "env" (envelope only) or "mix" (a smooth per-pixel
   blend weighted to the more coherent of the two; default).
2. Steered smoothing along strike. A bank of ``n_angles`` anisotropic Gaussians
   (``along`` x ``across`` cells, FFT) interpolated per pixel at the local trend:
   the 2D form of stacking along strike. ``along`` = 0 turns it off.
3. Monogenic signal (Felsberg & Sommer 2001) at wavelength ``wavelength`` cells
   (log-Gabor band-pass + Riesz transforms). Local phase: 0 on crests, 180 deg in
   troughs, 90 deg on the flanks (contacts).
4. Crest band (phase < ``phase_band``) and trough band (> 180 - ``phase_band``),
   where the amplitude relative to its surroundings is >= ``amp_min`` and the trend
   coherence is >= ``coh_min``. The band centre lines are thinned to one-pixel
   skeletons (Guo & Hall 1989 thinning).
5. Skeletons are broken at junctions. Pieces of the same polarity are joined
   across gaps of up to ``gap`` cells when both end directions lie within
   ``link_angle`` deg of the bridge and the phase along the bridge stays on that
   polarity's side.
6. Lines are smoothed (moving average, ``smooth`` cells). A line is dropped if it is
   shorter than ``min_length`` cells or if its mean relative amplitude is below
   ``line_amp_min``.

False-layering gate. Steering makes stripes even in isotropic noise. ``gate`` is
how strongly the grid itself, before steering, has one trend: the maximum of the
gradient tensor coherence (``gate_sigma`` cells) and the envelope coherence. Lines
whose mean gate is below ``gate_min`` are dropped, or kept and flagged "below gate"
with ``keep_gated``. Lines below ``gate_flag`` are flagged "possible noise".

Defaults are those tested on Noddy synthetic models with petrophysical noise and on
two real magnetic surveys (layer spacing of about 6 cells in 1VD-AGC grids).
Set ``wavelength`` to the crest-to-crest spacing of the layering in cells.

Input: north-up 2D float array (row 0 = north), NaN for no data. Coordinates are
fractional cells (col, row) of cell centres, as in ``FormLines``.
"""

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

_NB = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def _check(callback, fraction):
    if callback is not None:
        callback(fraction)


def _thin_luts():
    """Deletion tables of Guo & Hall (1989) two-subiteration thinning, built from
    the rules as in scikit-image's ``morphology.thin`` (BSD-3-Clause)."""
    def bits(n):
        return [bool(n >> i & 1) for i in range(9)]

    def g12(b):
        g1 = sum(1 for i in (0, 2, 4, 6) if not b[i] and (b[i + 1] or b[(i + 2) % 8])) == 1
        n1 = sum(1 for k in (1, 3, 5, 7) if b[k] or b[k - 1])
        n2 = sum(1 for k in (1, 3, 5, 7) if b[k] or b[(k + 1) % 8])
        return g1 and min(n1, n2) in (2, 3)

    l1 = np.array([g12(b) and not ((b[1] or b[2] or not b[7]) and b[0]) for b in map(bits, range(256))])
    l2 = np.array([g12(b) and not ((b[5] or b[6] or not b[3]) and b[4]) for b in map(bits, range(256))])
    return l1, l2


_LUTS = _thin_luts()
_THIN_MASK = np.array([[8, 4, 2], [16, 0, 1], [32, 64, 128]], dtype=np.uint8)


def thin(mask):
    """Thin a boolean image to one-pixel lines (Guo & Hall 1989; numpy only).
    Keeps 8-connectivity, including two-pixel-thick diagonal bands."""
    skel = np.asarray(mask, bool).astype(np.uint8)
    n_old, n_new = -1, int(skel.sum())
    while n_old != n_new:
        n_old = n_new
        for lut in _LUTS:
            N = ndi.correlate(skel, _THIN_MASK, mode="constant")
            skel[np.take(lut, N) & (skel == 1)] = 0
        n_new = int(skel.sum())
    return skel.astype(bool)


def _padded_fft(x, p):
    xp = np.pad(x, p, mode="reflect")
    return np.fft.fft2(xp), xp.shape


def _freqs(shape):
    return np.fft.fftfreq(shape[0])[:, None], np.fft.fftfreq(shape[1])[None, :]


def _monogenic(F, shp, lam, bw, p, ny, nx):
    kr, kc = _freqs(shp)
    rho = np.hypot(kr, kc); rho[0, 0] = 1.0
    G = np.exp(-(np.log(rho * lam)) ** 2 / (2 * np.log(bw) ** 2)); G[0, 0] = 0.0
    FG = F * G
    f = np.real(np.fft.ifft2(FG))[p:p + ny, p:p + nx]
    q1 = np.real(np.fft.ifft2(FG * (-1j * kc / rho)))[p:p + ny, p:p + nx]
    q2 = np.real(np.fft.ifft2(FG * (-1j * kr / rho)))[p:p + ny, p:p + nx]
    return f, q1, q2


def _coherence(Jcc, Jrr, Jcr):
    return np.sqrt((Jcc - Jrr) ** 2 + 4 * Jcr ** 2) / (Jcc + Jrr + 1e-12)


def _pieces(sk, minseg):
    """Break a skeleton at junctions; return ordered (row, col) pixel paths."""
    k = ndi.convolve(sk.astype(int), np.ones((3, 3), int), mode="constant") - 1
    jn = sk & (k >= 3)
    s2 = sk & ~ndi.binary_dilation(jn, np.ones((3, 3), bool))
    lab, n = ndi.label(s2, np.ones((3, 3), int))
    paths = []
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        rr, cc = np.nonzero(lab[sl] == i)
        if len(rr) < minseg:
            continue
        pts = set(zip((rr + sl[0].start).tolist(), (cc + sl[1].start).tolist()))
        nbr = {q: [(q[0] + dr, q[1] + dc) for dr, dc in _NB if (q[0] + dr, q[1] + dc) in pts] for q in pts}
        ends = [q for q, v in nbr.items() if len(v) <= 1]
        cur = ends[0] if ends else next(iter(pts))
        path, seen = [cur], {cur}
        while True:
            nxt = [v for v in nbr[cur] if v not in seen]
            if not nxt:
                break
            nxt.sort(key=lambda v: abs(v[0] - cur[0]) + abs(v[1] - cur[1]))
            cur = nxt[0]; seen.add(cur); path.append(cur)
        if len(path) >= minseg:
            paths.append(np.array(path, float))
    return paths


def _end_dir(P, at_start, k=6):
    Q = P[:k] if at_start else P[-k:][::-1]
    d = Q[0] - Q[-1]; n = np.hypot(*d)
    return d / n if n > 0 else np.array([0.0, 0.0])


def _link(paths, crest, phi, gap, link_angle):
    """Join ends of the same polarity across gaps where the phase stays on that side."""
    if not paths:
        return [], []
    ny, nx = phi.shape
    E = []
    for i, P in enumerate(paths):
        E.append((i, True, P[0], _end_dir(P, True)))
        E.append((i, False, P[-1], _end_dir(P, False)))
    tree = cKDTree(np.array([e[2] for e in E]))
    cosl = np.cos(np.radians(link_angle))
    cand = []
    for u, v in tree.query_pairs(gap):
        if E[u][0] == E[v][0]:
            continue
        d = E[v][2] - E[u][2]; L = np.hypot(*d)
        if L < 1e-9:
            c1 = c2 = 1.0
        else:
            dn = d / L; c1 = float(np.dot(E[u][3], dn)); c2 = float(np.dot(E[v][3], -dn))
        if c1 < cosl or c2 < cosl:
            continue
        ns = max(int(np.ceil(L * 2)), 2)
        rr = np.clip(np.round(np.linspace(E[u][2][0], E[v][2][0], ns)).astype(int), 0, ny - 1)
        cc = np.clip(np.round(np.linspace(E[u][2][1], E[v][2][1], ns)).astype(int), 0, nx - 1)
        ph = phi[rr, cc]
        if (crest and np.any(ph >= 90.0)) or ((not crest) and np.any(ph <= 90.0)):
            continue
        cand.append((L * (2.0 - c1 - c2 + 0.05), u, v, L))
    cand.sort()
    partner = {}
    for s, u, v, L in cand:
        if u in partner or v in partner:
            continue
        partner[u] = (v, L); partner[v] = (u, L)
    used, chains, gaps = set(), [], []
    for i in range(len(paths)):
        if i in used:
            continue
        cur, frm_start, guard = i, True, 0
        while True:
            e = 2 * cur + (0 if frm_start else 1)
            if e not in partner or guard > len(paths):
                break
            o = partner[e][0]; nxt = E[o][0]
            if nxt in used or nxt == i:
                break
            cur = nxt; frm_start = not E[o][1]; guard += 1
        seq, gl, c, entry_start = [], 0.0, cur, frm_start
        while c is not None and c not in used:
            used.add(c)
            seq.append(paths[c] if entry_start else paths[c][::-1])
            e = 2 * c + (1 if entry_start else 0)
            if e in partner:
                o, L = partner[e]; nx_ = E[o][0]
                if nx_ in used:
                    break
                gl += L; c = nx_; entry_start = E[o][1]
            else:
                c = None
        chains.append(np.vstack(seq)); gaps.append(gl)
    return chains, gaps


def _smooth_line(P, w):
    w = int(w)
    if w < 2 or len(P) < w + 2:
        return P
    k = np.ones(w) / w
    Q = np.c_[np.convolve(np.pad(P[:, 0], w // 2, mode="edge"), k, "valid"),
              np.convolve(np.pad(P[:, 1], w // 2, mode="edge"), k, "valid")][:len(P)]
    Q[0], Q[-1] = P[0], P[-1]
    return Q


def phase_form_lines(grid, wavelength=6.0, bandwidth=0.55, orient="mix", orient_sigma=5.0,
                     envelope_sigma=25.0, along=16.0, across=0.7, n_angles=16, phase_band=45.0,
                     amp_min=0.1, amp_window=4.0, coh_min=0.05, gap=30.0, link_angle=35.0,
                     min_piece=4, smooth=5, min_length=25.0, line_amp_min=0.5,
                     gate_min=0.25, gate_sigma=10.0, gate_flag=0.35, keep_gated=False,
                     return_rasters=False, callback=None):
    """Trace crest and trough form lines from the local phase; see the module docstring.

    Returns ``{"crests": [...], "troughs": [...]}`` (and ``"rasters"`` with
    ``return_rasters``: phase_deg, amp_rel, steered, coherence, gate). Each line is a
    dict: ``cols``, ``rows`` (fractional cells), ``length`` (cells), ``mean_r``
    (mean relative amplitude), ``coherence``, ``gate``, ``flag`` ("", "possible
    noise" or "below gate") and ``gap_frac`` (bridged fraction of the length).
    """
    _check(callback, 0.0)
    a = np.asarray(grid, float)
    valid = np.isfinite(a)
    if not valid.any():
        raise ValueError("grid has no valid cells")
    a = np.where(valid, a, np.nanmean(a))
    ny, nx = a.shape
    lam = float(wavelength)

    # 1. trend
    gr = ndi.gaussian_filter(a, 1.0, order=(1, 0)); gc = ndi.gaussian_filter(a, 1.0, order=(0, 1))
    Jcc = ndi.gaussian_filter(gc * gc, orient_sigma); Jrr = ndi.gaussian_filter(gr * gr, orient_sigma)
    Jcr = ndi.gaussian_filter(gc * gr, orient_sigma)
    alpha_s = np.mod(0.5 * np.arctan2(2 * Jcr, Jcc - Jrr) + np.pi / 2, np.pi)
    coh = _coherence(Jcc, Jrr, Jcr)
    gate = _coherence(ndi.gaussian_filter(gc * gc, gate_sigma), ndi.gaussian_filter(gr * gr, gate_sigma),
                      ndi.gaussian_filter(gc * gr, gate_sigma))
    if orient != "grad" or gate_min > 0 or gate_flag > 0:
        pe = int(4 * lam) + 8
        Fe, she = _padded_fft(a, pe)
        fe, q1e, q2e = _monogenic(Fe, she, lam, bandwidth, pe, ny, nx)
        env = ndi.gaussian_filter(np.sqrt(fe ** 2 + q1e ** 2 + q2e ** 2), lam / 2)
        er = ndi.gaussian_filter(env, 1.0, order=(1, 0)); ec = ndi.gaussian_filter(env, 1.0, order=(0, 1))
        Ecc = ndi.gaussian_filter(ec * ec, envelope_sigma); Err = ndi.gaussian_filter(er * er, envelope_sigma)
        Ecr = ndi.gaussian_filter(ec * er, envelope_sigma)
        as_e = np.mod(0.5 * np.arctan2(2 * Ecr, Ecc - Err) + np.pi / 2, np.pi)
        coh_e = _coherence(Ecc, Err, Ecr)
        gate = np.maximum(gate, coh_e)
        if orient == "env":
            alpha_s, coh = as_e, coh_e
        elif orient == "mix":
            w = ndi.gaussian_filter(1.0 / (1.0 + np.exp(-(coh_e - coh) / 0.1)), envelope_sigma / 2)
            z = w * coh_e * np.exp(2j * as_e) + (1 - w) * coh * np.exp(2j * alpha_s)
            z = ndi.gaussian_filter(z.real, 2.0) + 1j * ndi.gaussian_filter(z.imag, 2.0)
            alpha_s = np.mod(np.angle(z) / 2, np.pi)
            coh = np.maximum(coh, coh_e) * np.clip(np.abs(z) / (w * coh_e + (1 - w) * coh + 1e-12), 0, 1)
    _check(callback, 0.15)

    # 2. steered smoothing along strike
    p = int(max(3 * along, 4 * lam)) + 8
    if along > 0:
        F, shp = _padded_fft(a, p)
        kr, kc = _freqs(shp); kr = 2 * np.pi * kr; kc = 2 * np.pi * kc
        t = alpha_s / (np.pi / n_angles)
        j0 = np.floor(t).astype(int) % n_angles; wt = t - np.floor(t); j1 = (j0 + 1) % n_angles
        st = np.zeros_like(a)
        for j in range(n_angles):
            be = j * np.pi / n_angles
            ka = kc * np.cos(be) + kr * np.sin(be); kx = -kc * np.sin(be) + kr * np.cos(be)
            o = np.real(np.fft.ifft2(F * np.exp(-0.5 * ((along * ka) ** 2 + (across * kx) ** 2))))[p:p + ny, p:p + nx]
            st += np.where(j0 == j, (1 - wt) * o, 0.0) + np.where(j1 == j, wt * o, 0.0)
            _check(callback, 0.15 + 0.35 * (j + 1) / n_angles)
    else:
        st = a.copy()

    # 3. monogenic signal
    F, shp = _padded_fft(st, p)
    f, q1, q2 = _monogenic(F, shp, lam, bandwidth, p, ny, nx)
    q = np.hypot(q1, q2); amp = np.sqrt(f ** 2 + q ** 2)
    phi = np.degrees(np.arctan2(q, f))
    arel = amp / (ndi.gaussian_filter(amp, amp_window * lam) + 1e-12)
    ok = valid & (arel >= amp_min) & (coh >= coh_min)
    _check(callback, 0.6)

    # 4-6. bands, skeletons, linking, line tests
    out = {}
    for k, (name, band) in enumerate((("crests", phi < phase_band), ("troughs", phi > 180.0 - phase_band))):
        band = band & ok
        lab, n = ndi.label(band)                                    # 4-connected, as before thinning
        if n:
            sizes = np.bincount(lab.ravel()); keep = sizes >= 8; keep[0] = False
            band = keep[lab]
        chains, gaps = _link(_pieces(thin(band), min_piece), name == "crests", phi, gap, link_angle)
        lines = []
        for P, gl in zip(chains, gaps):
            L = float(np.sum(np.hypot(*np.diff(P, axis=0).T)))
            if L < min_length:
                continue
            ri = np.clip(np.round(P[:, 0]).astype(int), 0, ny - 1); ci = np.clip(np.round(P[:, 1]).astype(int), 0, nx - 1)
            mr = float(np.mean(arel[ri, ci]))
            if line_amp_min > 0 and mr < line_amp_min:
                continue
            mg = float(np.mean(gate[ri, ci]))
            flag = ""
            if mg < gate_min:
                if not keep_gated:
                    continue
                flag = "below gate"
            elif mg < gate_flag:
                flag = "possible noise"
            Q = _smooth_line(P, smooth)
            lines.append({"cols": Q[:, 1], "rows": Q[:, 0], "length": L, "mean_r": mr,
                          "coherence": float(np.mean(coh[ri, ci])), "gate": mg, "flag": flag,
                          "gap_frac": float(min(gl / max(L, 1e-6), 1.0))})
        out[name] = lines
        _check(callback, 0.8 + 0.2 * (k + 1) / 2)
    if return_rasters:
        nan = np.nan
        out["rasters"] = {"phase_deg": np.where(valid, phi, nan), "amp_rel": np.where(valid, arel, nan),
                          "steered": np.where(valid, st, nan), "coherence": np.where(valid, coh, nan),
                          "gate": np.where(valid, gate, nan)}
    return out
