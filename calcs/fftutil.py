# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Fast Fourier filtering of real grids, shared by the FFT filters.

- Real transforms (rfft2 / irfft2): a real grid's spectrum is Hermitian, so only
  half of it is calculated, which halves the time and memory of the transforms.
- All cores: every transform is given workers=-1 (SciPy is single-threaded by
  default).
- Smooth sizes: fast_len() pads to a size whose only prime factors are 2, 3 and 5
  (scipy.fft.next_fast_len), where the transforms are quickest.

A filter is applied as the code using full complex transforms applied it: the
real part of ifft2(fft2(grid) * H). That real part equals the inverse transform
of the grid's spectrum times the Hermitian part of the filter,
(H(k) + conj(H(-k))) / 2, which is what is applied to the half spectrum here.
So the results are those of the full transforms (to rounding), also for filters
that are not Hermitian themselves (e.g. a fractional x or y derivative).
"""

import math
import os
import shutil
import tempfile

import numpy as np


def fast_len(n):
    """The smallest size >= n with no prime factors but 2, 3 and 5."""
    from scipy.fft import next_fast_len

    return next_fast_len(int(n), real=True)


def _hermitian_part(filter_function, k1, k0, k1_m, k0_m, hermitian, nyq_row, nyq_col):
    """The Hermitian part (H(k) + conj(H(-k))) / 2 of filter_function on the
    wavenumber grids k1, k0, whose mirror bins (-k) are at k1_m, k0_m.
    nyq_row / nyq_col: the index in these grids of the Nyquist row / column
    (None if not there), the only bins evaluated twice when hermitian."""
    # as numbers: a filter may be a mask (k <= cutoff), and True + True is True
    H = np.broadcast_to(np.asarray(filter_function(k1, k0)) + 0.0, k1.shape)
    if not hermitian:
        H_m = np.asarray(filter_function(k1_m, k0_m)) + 0.0
        return 0.5 * (H + np.conj(H_m)) if np.iscomplexobj(H_m) else 0.5 * (H + H_m)
    out = H.copy()
    lines = []
    if nyq_row is not None:
        lines.append((nyq_row, slice(None)))
    if nyq_col is not None:
        lines.append((slice(None), nyq_col))
    for idx in lines:
        H_m = np.asarray(filter_function(k1_m[idx], k0_m[idx])) + 0.0
        out[idx] = 0.5 * (H[idx] + np.conj(H_m))
    return out


def _wavenumbers(n0, n1, d0, d1, flip0):
    """(k0, k1, k0_m, k1_m): the 1-D wavenumbers of the half spectrum's rows
    and columns, and those of their mirror bins, as RealSpectrum describes."""
    from scipy.fft import fftfreq

    h = n1 // 2 + 1
    k0 = fftfreq(n0, d0) * 2 * np.pi
    k1 = (fftfreq(n1, d1) * 2 * np.pi)[:h]
    # wavenumbers of the mirror bins (-k): the Nyquist bins mirror onto themselves
    k0_m = k0[(-np.arange(n0)) % n0]
    cols = np.arange(h)
    self_mirror = (cols == 0) | (2 * cols == n1)
    k1_m = np.where(self_mirror, k1, -k1)
    if flip0:
        k0, k0_m = -k0, -k0_m
    return k0, k1, k0_m, k1_m


class RealSpectrum:
    """The half spectrum of a real 2-D grid, to apply filters to.

    The wavenumbers are given to the filters as in the full-grid code:
    k0 along axis 0 (rows), k1 along axis 1 (columns), in radians per unit
    length, k0 negated if flip0 (so that it is positive north on a north-up
    grid), on the grid of the first nx // 2 + 1 columns of the full transform
    (the Nyquist column, for an even width, at its full-grid negative value).
    """

    def __init__(self, grid, d0, d1, flip0=False, workers=-1):
        from scipy.fft import rfft2

        grid = np.asarray(grid, dtype=float)
        self.shape = grid.shape
        self.workers = workers
        n0, n1 = self.shape
        self.F = rfft2(grid, workers=workers)
        k0, k1, k0_m, k1_m = _wavenumbers(n0, n1, d0, d1, flip0)
        # the filters get (axis-1 wavenumber, axis-0 wavenumber) grids
        self.k1, self.k0 = np.meshgrid(k1, k0)
        self.k1_m, self.k0_m = np.meshgrid(k1_m, k0_m)

    def response(self, filter_function, hermitian=False):
        """The Hermitian part of filter_function(k1, k0) on the half spectrum.

        hermitian: the filter is Hermitian as a function, H(-k) = conj(H(k))
        (true of any filter of a real kernel: continuation, reductions to the
        pole, low / high / band pass, integer-order derivatives...). Then it is
        its own Hermitian part except on the Nyquist row and column, whose bins
        mirror onto themselves, so only those are evaluated twice."""
        n0, n1 = self.shape
        return _hermitian_part(
            filter_function, self.k1, self.k0, self.k1_m, self.k0_m, hermitian,
            n0 // 2 if n0 % 2 == 0 else None,
            self.k1.shape[1] - 1 if n1 % 2 == 0 else None,
        )

    def apply(self, filter_function, hermitian=False, crop=None):
        """The real grid filtered by filter_function(k1, k0), full size, or
        only its part crop (a pair of slices with steps of 1, e.g. the grid
        inside its padding)."""
        from scipy.fft import irfft2

        out = irfft2(self.F * self.response(filter_function, hermitian), s=self.shape,
                     workers=self.workers)
        return out if crop is None else out[crop]

    def close(self):
        """Nothing to free (DiskSpectrum removes its files here)."""


class DiskSpectrum:
    """RealSpectrum, with the half spectrum in a temporary file instead of
    memory, for grids whose transforms would not fit in memory.

    The 2-D transform is done as 1-D transforms, along the rows then down the
    columns, a block at a time; a filter is applied to a block of columns at a
    time, its wavenumbers made for that block only. So memory holds the grid,
    the result (only the part asked for) and a few blocks (of about
    chunk_bytes each), and the grid only while it is transformed; the disk holds
    the spectrum and a working copy, 16 bytes a cell of the grid in all.
    Slower than RealSpectrum (the columns are read across the file), with the
    same results to rounding.

    folder: where the temporary folder goes (None: the system's temporary
    folder). check: called between blocks, e.g. to stop on Cancel.
    close() removes the files: call it when done (also on an error).
    """

    def __init__(self, grid, d0, d1, flip0=False, workers=-1, folder=None,
                 chunk_bytes=64 * 2**20, check=None):
        from scipy.fft import fft, rfft

        self.shape = n0, n1 = np.shape(grid)
        self.workers = workers
        self._check = check if check is not None else (lambda: None)
        self.h = h = n1 // 2 + 1
        self._rows = max(1, int(chunk_bytes // (16 * h)))
        self._cols = max(1, int(chunk_bytes // (16 * n0)))
        self.F = self._G = None
        self.dir = tempfile.mkdtemp(prefix="sgtool_fft_", dir=folder)
        try:
            self.F = np.memmap(os.path.join(self.dir, "spectrum.dat"),
                               dtype=np.complex128, mode="w+", shape=(n0, h))
            for r in range(0, n0, self._rows):
                self._check()
                block = np.asarray(grid[r:r + self._rows], dtype=float)
                self.F[r:r + self._rows] = rfft(block, axis=1, workers=workers)
            for c in range(0, h, self._cols):
                self._check()
                cs = slice(c, c + self._cols)
                self.F[:, cs] = fft(self.F[:, cs], axis=0, workers=workers)
        except BaseException:
            self.close()
            raise
        self.k0, self.k1, self.k0_m, self.k1_m = _wavenumbers(n0, n1, d0, d1, flip0)

    def apply(self, filter_function, hermitian=False, crop=None):
        """The real grid filtered by filter_function(k1, k0), full size, or
        only its part crop (a pair of slices with steps of 1): only the rows
        of crop are transformed back, and only crop is kept in memory."""
        from scipy.fft import ifft, irfft

        n0, n1 = self.shape
        h = self.h
        if self._G is None:
            self._G = np.memmap(os.path.join(self.dir, "work.dat"),
                                dtype=np.complex128, mode="w+", shape=(n0, h))
        G = self._G
        nyq_row = n0 // 2 if n0 % 2 == 0 else None
        for c in range(0, h, self._cols):
            self._check()
            cs = slice(c, min(c + self._cols, h))
            k1, k0 = np.meshgrid(self.k1[cs], self.k0)
            k1_m, k0_m = np.meshgrid(self.k1_m[cs], self.k0_m)
            nyq_col = h - 1 - c if n1 % 2 == 0 and c <= h - 1 < cs.stop else None
            H = _hermitian_part(filter_function, k1, k0, k1_m, k0_m, hermitian,
                                nyq_row, nyq_col)
            del k1, k0, k1_m, k0_m
            G[:, cs] = ifft(self.F[:, cs] * H, axis=0, workers=self.workers)
            del H
        rows, cols = crop if crop is not None else (slice(None), slice(None))
        r0, r1, _ = rows.indices(n0)
        cols = slice(*cols.indices(n1))
        out = np.empty((r1 - r0, len(range(n1)[cols])))
        for r in range(r0, r1, self._rows):
            self._check()
            r_end = min(r + self._rows, r1)
            block = irfft(G[r:r_end], n=n1, axis=1, workers=self.workers)
            out[r - r0:r_end - r0] = block[:, cols]
        return out

    def close(self):
        """Remove the temporary files."""
        self.F = self._G = None  # unmaps them (nothing else holds a view)
        if getattr(self, "dir", None):
            shutil.rmtree(self.dir, ignore_errors=True)
            self.dir = None

    def __del__(self):
        self.close()


# Memory and disk for the Fourier filters of GeophysicalProcessor (one grid
# through _apply_fourier_filters), in bytes, fitted to the peaks measured
# (tracemalloc) as so much a cell of the padded grid plus so much a cell of the
# source grid (its gap filling, plane fit and copies): in memory, 39 (analytic
# signal) to 58 (reduction to the pole) and 87 (low-latitude RTP) a padded
# cell; with DiskSpectrum 9, and the blocks; 36 to 59 a source cell, 68 to 85
# with DiskSpectrum.
FFT_RAM_PER_CELL = 80
DISK_RAM_PER_CELL = 12
SOURCE_RAM_PER_CELL = 85
DISK_PER_CELL = 16  # DiskSpectrum's two files
DISK_RAM_BLOCKS = 12 * 64 * 2**20  # DiskSpectrum's blocks while filtering


# the FFT buffer: how far a grid is padded before a Fourier transform. A
# percentage of the grid's length in each direction, on each side: at 50 the
# padded grid is twice as long each way, which is as accurate as more padding,
# and the taper to zero stays outside the data
DEFAULT_BUFFER_PERCENT = 50.0
MAX_BUFFER_PERCENT = 200.0
LEGACY_BUFFER_CELLS = 5000  # before 0.4.11: the shorter side, up to this many cells


def percent_buffer(rows, cols, percent=DEFAULT_BUFFER_PERCENT):
    """The FFT buffer of a rows x cols grid for a percentage of its length:
    (cells above and below, cells left and right)."""
    percent = float(percent)
    if not 0 < percent <= MAX_BUFFER_PERCENT:
        raise ValueError(
            f"The FFT buffer is a percentage of the grid's length, above 0 and up to "
            f"{MAX_BUFFER_PERCENT:g}, not {percent:g}")
    return int(math.ceil(rows * percent / 100.0)), int(math.ceil(cols * percent / 100.0))


def legacy_buffer(rows, cols):
    """The automatic FFT buffer before 0.4.11, in cells on every side: to repeat
    the steps of grids made then."""
    return min(rows, cols, LEGACY_BUFFER_CELLS)


def buffer_cells(buffer):
    """(cells above and below, cells left and right) of an FFT buffer given as
    that pair, or as one number of cells for every side."""
    if isinstance(buffer, (tuple, list)):
        return int(buffer[0]), int(buffer[1])
    return int(buffer), int(buffer)


LEGACY_BUFFER_TEXT = f"shorter side, up to {LEGACY_BUFFER_CELLS} cells"


def buffer_from_setting(setting, rows, cols):
    """(buffer, text for the provenance) of a setting: None or 0 (the default
    percentage), a percentage as text ("75%"), a number of cells for every side
    ("100 cells" or 100), or LEGACY_BUFFER_TEXT."""
    if setting is None or setting == "" or (not isinstance(setting, str) and setting == 0):
        setting = f"{DEFAULT_BUFFER_PERCENT:g}%"
    if isinstance(setting, str):
        text = setting.strip()
        if text == LEGACY_BUFFER_TEXT:
            return legacy_buffer(rows, cols), text
        if text.endswith("%"):
            percent = float(text[:-1])
            return percent_buffer(rows, cols, percent), f"{percent:g}%"
        setting = float(text.replace("cells", ""))
    if setting < 0:
        raise ValueError("The FFT buffer can't be negative")
    return int(setting), f"{int(setting)} cells"


def low_latitude_buffer(buffer):
    """The buffer low-latitude RTP uses: its operator spreads edge effects
    further than the other filters, so it has twice the percentage (a buffer in
    cells is used as it is)."""
    if isinstance(buffer, (tuple, list)):
        return 2 * int(buffer[0]), 2 * int(buffer[1])
    return buffer


def padded_shape(rows, cols, buffer):
    """The size a rows x cols grid is padded to by a buffer (see buffer_cells)
    (GeophysicalProcessor.optimize_grid_size)."""
    pad_rows, pad_cols = buffer_cells(buffer)
    return fast_len(rows + 2 * pad_rows), fast_len(cols + 2 * pad_cols)


def fft_memory_estimate(rows, cols, buffer):
    """What filtering a rows x cols grid with this buffer takes, in bytes:
    {"padded": (n0, n1), "ram": in memory, "disk_ram": memory with the disk
    cache (DiskSpectrum), "disk": the disk cache's files}."""
    n0, n1 = padded_shape(rows, cols, buffer)
    cells, source = n0 * n1, rows * cols
    ram = FFT_RAM_PER_CELL * cells + SOURCE_RAM_PER_CELL * source
    disk_ram = (DISK_RAM_PER_CELL * cells + SOURCE_RAM_PER_CELL * source
                + DISK_RAM_BLOCKS)
    return {
        "padded": (n0, n1),
        "ram": ram,
        "disk_ram": min(ram, disk_ram),  # a small grid doesn't fill the blocks
        "disk": DISK_PER_CELL * cells,
    }


def available_memory():
    """Physical memory free for use now, in bytes, or None if it is not known."""
    try:
        import psutil

        return int(psutil.virtual_memory().available)
    except Exception:
        pass
    if os.name == "nt":
        try:
            import ctypes

            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):
                return int(stat.ullAvailPhys)
        except Exception:
            return None
        return None
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return None
