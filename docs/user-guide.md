[← Back to the documentation](README.md)

# SGTool user guide

This guide takes you through SGTool step by step, one kind of processing at a time. Every step uses the same example grid, so you can follow along and compare your results with the figures. The [reference](reference.md) describes every control and setting in detail, with the equations and published methods and a before-and-after example for each filter.

The steps are written for the **QGIS** plugin. The ArcGIS Pro version has the same tabs in its own window, with a few differences listed in [ArcGIS Pro differences](reference.md#arcgis-pro).

**Contents**

- [I want to…](#i-want-to)

1. [The example data](#1-the-example-data)
2. [Getting started](#2-getting-started)
3. [Reduce magnetic data to the pole](#3-reduce-magnetic-data-to-the-pole)
4. [Enhance edges and structure (derivatives)](#4-enhance-edges-and-structure-derivatives)
5. [Separate shallow and deep sources (wavelength filters)](#5-separate-shallow-and-deep-sources-wavelength-filters)
6. [Clean up the data](#6-clean-up-the-data)
7. [Smooth, shade and measure texture](#7-smooth-shade-and-measure-texture)
8. [Estimate source depths (Euler deconvolution and worms)](#8-estimate-source-depths-euler-deconvolution-and-worms)
9. [Grid point and line data](#9-grid-point-and-line-data)
10. [Apparent susceptibility, density and Henkel plots](#10-apparent-susceptibility-density-and-henkel-plots)
11. [Combine several grids (radiometrics, log-ratios, PCA, ICA, normalising, colour images)](#11-combine-several-grids-radiometrics-log-ratios-pca-ica-normalising-colour-images-multiband-and-utils-tabs)
12. [Clip grids and projects](#12-clip-grids-and-projects-utils-tab)
13. [Keep track of your processing and repeat it](#13-keep-track-of-your-processing-and-repeat-it)
14. [Batch processing and scripts](#14-batch-processing-and-scripts)
15. [Troubleshooting](#15-troubleshooting)

---

## I want to…

A quick guide to which method to use for a task. The links go to the part of this guide that explains each method; the [reference](reference.md) has the full settings, equations and examples. Methods without a link are done with QGIS's own tools rather than an SGTool filter: layer styling and transparency for the colour and grey-scale images, and the Raster Calculator for band ratios such as K/Th. Tomofast-x inversion is done with the separate [tomofast_x_q QGIS plugin](https://plugins.qgis.org/plugins/tomofast_x_q) (code at [TOMOFAST/tomofast-x-q](https://github.com/TOMOFAST/tomofast-x-q)), not SGTool.

| Application | Methods | Data |
|---|---|---|
| **Analyse structure dips** | [Worms](#step-by-step-worms-grid--wavelets-tab); analyse [gradients](#4-enhance-edges-and-structure-derivatives); [Tomofast-x inversion](https://plugins.qgis.org/plugins/tomofast_x_q) | Grav/Mag |
| **Convert RGB image to monotonic grid** | [Convert RGB to LUT](#11-combine-several-grids-radiometrics-log-ratios-pca-ica-normalising-colour-images-multiband-and-utils-tabs) | Any |
| **Create outline polygon of grid** | [Create Clipping Polygon](#12-clip-grids-and-projects-utils-tab) | Any |
| **Discriminate lithologies** | [Analytic Signal](#other-gradient-filters-fft-filters-tab) (Grav/Mag); RGB of radiometrics, [Ternary Gradient](#step-by-step-radiometric-ratios-multiband-tab) for their boundaries, [PCA of the log-ratios](#step-by-step-log-ratios-and-pca-multiband-tab) (Rad) | Grav/Mag/Rad |
| **Enhance local contrast** | Use grey-scale images; [High Pass Filter](#other-ways-to-separate-wavelengths-fft-filters-tab) | Any |
| **Find the edges of sources** | [NSTD; NAV-Edge](#edge-detectors-conv--stats-tab) | Grav/Mag |
| **Harmonise multiple datasets** | [Normalise Grids](#11-combine-several-grids-radiometrics-log-ratios-pca-ica-normalising-colour-images-multiband-and-utils-tabs) | Grav/Mag |
| **Highlight alteration** | [Analytic Signal](#other-gradient-filters-fft-filters-tab) in colour, semi-transparent over [Tilt Angle](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab) or [Vertical Derivative](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab) + [Automatic Gain Control](#automatic-gain-control-fft-filters-tab) (Grav/Mag); [Efimov F-parameter; Kd; Ud](#step-by-step-radiometric-ratios-multiband-tab) (Rad) | Grav/Mag/Rad |
| **Highlight deep structures** | [Upward Continuation](#other-ways-to-separate-wavelengths-fft-filters-tab); [Low Pass Filter](#other-ways-to-separate-wavelengths-fft-filters-tab) | Grav/Mag |
| **Locate surface expression of structures** | [Tilt Angle](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab); [Vertical Derivative](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab); [Vertical Derivative](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab) + [Automatic Gain Control](#automatic-gain-control-fft-filters-tab); [High Pass Filter](#other-ways-to-separate-wavelengths-fft-filters-tab) | Grav/Mag |
| **Multiband contrast enhancement** | [PCA; ICA](#step-by-step-log-ratios-and-pca-multiband-tab), after a log-ratio transform for compositional data such as radiometrics; band ratios | Any |
| **Noise reduction** | [Gaussian](#step-by-step-smoothing-conv--stats-tab) (Grav/Mag); [Median](#step-by-step-smoothing-conv--stats-tab) (Rad); [Symmetric Nearest Neighbour](#simplify-a-grid-into-domains-conv--stats-tab) (spikes and line noise, keeps dykes); [Low Pass](#other-ways-to-separate-wavelengths-fft-filters-tab) | Any |
| **Reduce line noise** | [Direction Cosine/Butterworth Filter](#remove-flight-line-noise-fft-filters-tab) | Any |
| **Regolith discrimination** | Thresholded K/Th; RGB KThU semi-transparent over a [shaded](#step-by-step-sun-shading-conv--stats-tab) digital terrain model (Rad); [MRRTF / MRVBF / Slope](#terrain-analysis-mrvbf-conv--stats-tab) semi-transparent over a [shaded](#step-by-step-sun-shading-conv--stats-tab) digital terrain model (DTM) | Rad/DTM |
| **Remove non-data values** | [Threshold to NaN](#hide-unwanted-values-threshold-to-nan-utils-tab) | Any |
| **Remove regional** | [Remove Regional](#other-ways-to-separate-wavelengths-fft-filters-tab) | Grav/Mag |
| **Show absolute value variation in images** | Use colour images | Any |
| **Simplify a grid into domains** | [Kuwahara; Symmetric Nearest Neighbour](#simplify-a-grid-into-domains-conv--stats-tab) | Any |
| **Trace layering as form lines** | [Form Lines](#step-by-step-form-lines-conv--stats-tab) of the [Tilt Angle](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab); filter and style them by confidence, strike and straightness | Grav/Mag |

---

## 1. The example data

The examples use an aeromagnetic total magnetic intensity (TMI) grid of part of Mauritania, courtesy of the Mauritanian Government (OMRG) and the USGS. The **Help** tab of the plugin links to it, and it can be downloaded directly from <https://tectonique.net/sgtools_data/ogrm_usgs_mag_tmi.tif>.

| Property | Value |
|---|---|
| File | `ogrm_usgs_mag_tmi.tif` (GeoTIFF, 32-bit float) |
| Size | 924 x 629 cells, about 162 x 110 km |
| Cell size | 175 m |
| Coordinate system | WGS 84 / UTM zone 29N (EPSG:32629) |
| Centre | 10.42° W, 23.82° N |
| Values | -1410 to 5005 nT |

![The example grid](images/examples/example_grid.png)

The dashed box marks the 38 x 56 km area that the zoomed examples show. Filters that act over a few cells, such as the convolution filters and window statistics, are easier to judge at that scale.

**Magnetic field at the example grid.** Pressing **Centroid IGRF** with the dialog's default survey date (1 January 2000) gives an inclination of 29.0°, a declination of -5.4° and a field strength of 36,621 nT at the centre of the grid. The examples were made with the values SGTool gave before its IGRF calculation was corrected in 0.4.5 (29.2°, -5.4°, 36,751 nT), which look the same. With your own data, set the date the survey was flown.

**How the example figures were made.** Each figure shows the input on the left and the result on the right, at the same scale. Every result was calculated with SGTool's own code (`calcs/filter_table.py`, the same code the dialog, the Processing algorithms and the ArcGIS Pro version call) on the example grid, with the settings given in the figure title. Grids such as TMI and RTP are drawn with a histogram-equalised colour scale, and derivatives and other zero-centred results with a blue-white-red scale centred on zero.

---

## 2. Getting started

### 2.1 Install and open the plugin

1. Install **Structural Geophysics Tool** from the QGIS Plugin Manager (**Plugins > Manage and Install Plugins**). Full instructions, including ArcGIS Pro, are in [Installation](installation.md).
2. If QGIS warns that a Python package is missing, install the **qpip** plugin and let it add the package. Only some tools need extra packages: **matplotlib** for the radial power spectrum and the Petrophys plots, and **scikit-learn** for worms, PCA and ICA.
3. Click the SGTool icon on the toolbar. The SGTool panel opens docked beside the map.

### 2.2 The SGTool panel

The panel has seven tabs:

| Tab | What it is for |
|---|---|
| **FFT Filters+** | Reduction to the pole or equator, continuation, vertical integration, line-noise removal, regional removal, band/high/low pass, AGC, derivatives, tilt angle, analytic signal, radial power spectrum, Euler deconvolution |
| **Conv + Stats** | Mean, median, Gaussian and directional filters, sun shading, window statistics, local anisotropy, edge detectors (NSTD, NAV-Edge), form lines, edge-preserving smoothers (SNN, Kuwahara), MRVBF |
| **Multiband** | Radiometric ratios (Efimov F-parameter, Kd, Ud, ternary gradient), log-ratio transforms, PCA, ICA |
| **Grid + Wavelets** | Importing point and line data, IDW and B-spline gridding, worms |
| **Petrophys** | Apparent susceptibility and density grids, Henkel plots and histograms |
| **Utils** | Provenance metadata and replay, Threshold to NaN, clipping, normalising grids, converting colour images to grey scale |
| **Help** | **Replace existing layer**, and links to the example data, Noddy models, the code and the help file |

![The FFT Filters+ tab](images/ui/tab_fft_filters.png)

The line at the bottom of each tab shows the plugin version and, once a grid is selected, its units, coordinate system, size in cells and cell size.

Each group of filters can be folded away by clicking its title (▾ / ▸), which helps on smaller screens. All groups start open, and QGIS remembers which ones you folded.

### 2.3 Load the example grid [FFT Filters+ Tab]

1. Download `ogrm_usgs_mag_tmi.tif` (see [The example data](#1-the-example-data)).
2. On the **FFT Filters+** tab, click **...** beside **Load Grid** and choose the file. The plugin reads GeoTIFF (`.tif`), Geosoft (`.grd`), ER Mapper (`.ers`) and Noddy (`.grv`, `.mag`) grids. You can also load the grid with QGIS's own **Layer > Add Layer > Add Raster Layer**, which reads any format QGIS supports.
3. Check that **Select Grid** shows `ogrm_usgs_mag_tmi`. The line at the bottom of the tab should read *Units: m, CRS: EPSG:32629, Pixels: 924 x 629, Pixel size: 175.076 m*.

The grid shown in **Select Grid** is the one every filter on that tab is applied to.

### 2.4 How processing works

Every filter follows the same pattern:

1. Choose the grid in **Select Grid**.
2. Tick the filter and set its parameters.
3. Press **Apply Processing**.

The result is saved as a GeoTIFF **next to the input grid**, named after it with a suffix for the processing step, and added to the project. For example, `ogrm_usgs_mag_tmi.tif` reduced to the pole becomes `ogrm_usgs_mag_tmi_RTP.tif`. If you apply the same filter to the same grid again, the new result replaces the earlier one; to keep every run instead (as `_1`, `_2` and so on), untick **Replace existing layer** at the top of the **Help** tab. The suffixes are listed in the [reference](reference.md#output-names).

Things worth knowing:

- **One step at a time.** If you tick several filters, each one is applied to the selected grid separately, and each gives its own output. The filters are unticked once the results are saved. To chain steps (for example RTP, then the vertical derivative of the RTP), apply the first step, select its result in **Select Grid** and then apply the next step.
- **Dot points.** Filters marked with a **●** should be applied to magnetic data that have been reduced to the pole or equator (or to gravity data).
- **Lengths.** Wavelengths, heights and line spacings are in the grid's units: metres for a projected grid, degrees for a latitude/longitude grid (except continuation heights, which are always in metres). Reproject latitude/longitude grids to a metre-based system before processing where you can. Some tools (vertical integration, Euler deconvolution, the petrophysics grids) require it.
- **Background calculation.** Calculations run in the background, so QGIS stays usable. **Cancel** stops a running calculation, and nothing is saved. See [Background Calculations](reference.md#background-calculations).
- **Preview.** Tick **Preview** to see one filter on the area shown in the map, updated as you change its settings, without saving anything. The button then reads **Apply Preview**, which saves the previewed filter at full resolution. **Apply to Window** clips the grid to the map window first, then applies the filter to the clip. See [Live Preview](reference.md#live-preview).
- **FFT Buffer (% of grid length)**, at the bottom of the FFT Filters+ tab, sets how much padding is added on each side of a grid before an FFT filter, to reduce edge effects. The default, 50%, doubles the grid's length in each direction, so the padded grid has four times as many cells. The size in pixels is shown beside it and changes when you select another grid. A larger buffer needs more memory.
- **Not enough memory.** Before an FFT filter runs, SGTool checks whether it will fit in the memory that is free. If it won't, it uses a disk cache instead, which is slower, and a message says so. If the grid is too big even for that, a message says so and nothing is run. See [Memory and the disk cache](reference.md#memory-and-the-disk-cache).
- **History.** Every result records how it was made (see [section 13](#13-keep-track-of-your-processing-and-repeat-it)).

---

## 3. Reduce magnetic data to the pole

A magnetic anomaly is offset from its source and has positive and negative lobes, unless the field is vertical. Reduction to the pole (RTP) recalculates the data as if they had been measured at the magnetic pole, so that, for induced magnetisation, anomalies sit over their sources. Most of the other magnetic tools work best on RTP data, so this is usually the first step.

SGTool has four options in the **RTE/P** list:

| Option | Use it when |
|---|---|
| **RTP** | The magnetic inclination is steeper than about 20° (most of the world) |
| **Low-lat. RTP** | The inclination is shallower than about 20°; a stable RTP for low magnetic latitudes |
| **Diff. RTP** | The survey is large enough (several degrees) for the field direction to change across it |
| **RTE** | Reduction to the equator, an alternative at low latitudes |

### Step by step: RTP of the example grid [FFT Filters+ Tab]

1. On **FFT Filters+**, select `ogrm_usgs_mag_tmi` in **Select Grid**.
2. Tick **RTE/P** and choose **RTP** in the list.
3. Set the survey date in the date box, then press **Centroid IGRF**. SGTool calculates the field at the centre of the grid from the IGRF model and fills in **Inc**, **Dec** and **Int**. For the example with the default date (1 Jan 2000) these are 29.0, -5.4 and 36621.
   - You can type the values instead, if you know them from the survey report.
   - For a grid made by Noddy, the values are read from the file.
4. Press **Apply Processing**. The result is `ogrm_usgs_mag_tmi_RTP.tif`.

![RTP settings](images/ui/step_rtp.png)

![TMI and its RTP](images/examples/rtp.png)

**Check the result.** In the RTP, the dipolar anomalies of the TMI (for example the circular intrusions in the north) become single positive or negative anomalies over their sources. The north-south streaks in the south of the RTP come from the low inclination: RTP amplifies anything that runs along the declination. If such streaks spoil the result, try the low-latitude RTP.

### Variations [FFT Filters+ Tab]

- **Low-latitude RTP.** Choose **Low-lat. RTP** in the list. Two more settings appear. Leave **Iterations** blank to choose the number automatically. **Stripe suppression (°)** fades out the operator within that angle of the direction perpendicular to the declination: 10° (the default) helps at any low inclination, 10 to 20° suits data within a few degrees of the equator. The output is `_RTP_LL`.

  ![Low-latitude RTP settings](images/ui/step_rtp_lowlat.png)

  ![Low-latitude RTP](images/examples/rtp_ll.png)

- **Differential RTP.** Choose **Diff. RTP** and press **Apply Processing**. SGTool works out the field at the four corners and centre of the grid for the date shown, so you don't enter Inc and Dec. Outputs: `_DRTP`, plus the inclination and declination it used, `_DRTP_inc` and `_DRTP_dec` (saved but not loaded). The example grid spans only about 1.6° by 1°, so the result is almost the same as the ordinary RTP.

- **Reduction to the equator.** Choose **RTE**. The output is `_RTE`. Anomalies become negative and elongated east-west over their sources, which takes some getting used to.

- **Pseudogravity.** Select the RTP grid, tick **Vertical Integration** and apply. The result (`_VI`) is proportional to the gravity anomaly that would be produced if density were proportional to magnetisation, which makes magnetic and gravity grids easier to compare.

---

## 4. Enhance edges and structure (derivatives)

Derivatives sharpen anomalies and show the edges of magnetic or dense bodies, faults, dykes and contacts. Apply them to the RTP grid.

### Step by step: vertical derivative and tilt angle [FFT Filters+ Tab]

1. Select `ogrm_usgs_mag_tmi_RTP` in **Select Grid**.
2. Tick **Derivative**, set **Direction** to **z** and **Power** to **1**.
3. Tick **Tilt Angle** as well.
4. Press **Apply Processing**. Two grids are saved: `ogrm_usgs_mag_tmi_RTP_d1z.tif` (first vertical derivative, 1VD) and `ogrm_usgs_mag_tmi_RTP_TA.tif` (tilt angle).

![Derivative and tilt settings](images/ui/step_derivatives.png)

![RTP and its vertical derivative](images/examples/derivative_1vd.png)

![Tilt angle](images/examples/tilt.png)

**Reading the results.**

- The **1VD** emphasises near-surface sources: dykes and faults stand out as thin lines. It also amplifies noise.
- The **tilt angle** (-90° to 90°) balances strong and weak anomalies, so faint shallow features show as clearly as strong ones. The 0° contour lies roughly over the edges of vertical-sided sources.

### Other gradient filters [FFT Filters+ Tab]

| Filter | Output | What it shows |
|---|---|---|
| **Derivative**, direction x or y | `_d1x`, `_d1y` | Gradient in one horizontal direction; picks out edges perpendicular to it |
| **Derivative**, power less than 1 (e.g. 0.5) | `_d0.5z` | A gentler enhancement between the RTP and the 1VD, with less noise |
| **Total Horizontal Gradient** | `_THG` | Maxima over the edges of sources (on RTP or gravity data) |
| **Analytic Signal** | `_AS` | Maxima over the sources, almost independent of the field direction, so it can be applied to TMI at low latitudes |

![Analytic signal](images/examples/analytic_signal.png)

**Tip.** Tick **Preview** to try a power or direction and see the effect before saving.

### Edge detectors [Conv + Stats Tab]

The **Edge Detectors** group, on the Conv + Stats tab, maps the edges of sources with balanced, dimensionless filters, so weak anomalies show as clearly as strong ones. Apply them to the RTP (or a gravity grid).

| Filter | Output | What it shows |
|---|---|---|
| **Normalised Standard Deviation (NSTD)** | `_NSTD` | Maxima over the edges (0 to 1). A larger **Window** gives smoother, broader edges |
| **NAV-Edge** | `_NAV` | Positive over sources and negative outside them: **the edges are the zero crossings**. Robust to noise; raise **Aniso scale** (1 = isotropic) to separate close parallel sources |

![NAV-Edge of the RTP, zoomed](images/examples/nav_edge_zoom.png)

Both show fine, cell-scale texture: zoomed out over a whole grid they can look grey on screen, so zoom in, or use a larger window, to see the edges.

### Step by step: form lines [Conv + Stats Tab]

**Form Lines** traces the magnetic layering as smooth polylines (form lines) and saves them as a shapefile you can edit, filter and style like any other vector layer. Use them as a first draft of the layering, foliation and fold traces in an interpretation.

1. Make the tilt angle of the RTP: on the FFT Filters+ tab, select `ogrm_usgs_mag_tmi_RTP`, tick **Tilt Angle** and press **Apply Processing** (see [vertical derivative and tilt angle](#step-by-step-vertical-derivative-and-tilt-angle-fft-filters-tab)). The tilt angle is the best input because it is balanced: the crests of weak layers are traced as readily as strong ones.
2. On the Conv + Stats tab, select the result, `ogrm_usgs_mag_tmi_RTP_TA`, in **Select Grid**.
3. Under **Form lines**, leave the settings at their defaults for a first run and press **Calculate Form Lines**. It runs in the background (about 30 s for the example grid) and adds `ogrm_usgs_mag_tmi_RTP_TA_formlines.shp` to the project.
4. Look at the lines over the tilt angle. If faint layering is missed, lower **Seed** and **Stop**, raise **Gap**, or set **Local gain** to 25–50 cells. If the lines are too wiggly, raise **Trend scale** or **Smoothing**; if they cut across tight fold hinges, lower **Trend scale**. Each run is saved as a new file (`_formlines_1`, …), so you can compare settings.

![Form lines of the tilt angle, zoomed](images/examples/form_lines_zoom.png)

**What the attributes mean.** Open the layer's attribute table to see one row per line:

| Field | What it tells you |
|---|---|
| `length`, `len_cells` | Length along the line, in map units and in cells |
| `mean_r` | How strong a crest the line follows (0–1) |
| `coherence` → `confidence` | How consistently parallel the layering is around the line: `high` (≥ 0.6), `medium` or `low` (< 0.4). Start by showing only the high and medium lines |
| `gap_frac` | The fraction of the line bridged across weak stretches (0 = continuous crest) |
| `strike` | The mean trend of the line, in degrees clockwise from north, 0–180 (0 and 180 are both N–S) |
| `straight` | Straightness: the distance between the ends divided by the length along the line. Near 1 for straight lines (dykes, faults, straight limbs), lower for curved ones (fold closures, layers wrapped around intrusions) |

**Tips.**

- To colour the lines by trend, use *Graduated* styling on `strike` with a cyclic colour ramp (one that starts and ends with the same colour), because 0° and 180° are the same trend.
- To pick out one set of lines, filter the layer, for example `"strike" > 110 AND "strike" < 150 AND "confidence" != 'low'`.
- Read `strike` together with `straight`: for a strongly curved line (`straight` below about 0.7) the segments point in many directions and the mean strike says little about it.

![Form lines coloured by strike and by straightness](images/examples/form_lines_attributes.png)

The [reference](reference.md#form-lines) explains every setting, how the lines are traced and how each attribute is calculated.

---

## 5. Separate shallow and deep sources (wavelength filters)

Deep sources produce only long-wavelength (broad) anomalies, while shallow sources produce both short and long wavelengths. Filtering by wavelength therefore separates near-surface and deeper features, approximately.

### Step by step: choose the cutoffs from the power spectrum [FFT Filters+ Tab]

1. Select the grid (here the TMI, or the RTP) and press **Radial Power Spectrum** on the FFT Filters+ tab. A window shows the grid and its radially averaged power spectrum.
2. Look for changes of slope in the curve of ln(power) against wavenumber. Each straight segment corresponds roughly to a group of sources at one depth, and the breaks between segments suggest cutoff wavelengths.

![Radial power spectrum](images/examples/power_spectrum.png)

The wavenumber axis is in radians per cell, so a wavenumber *k* corresponds to a wavelength of 2π/*k* cells. For example, at the example's 175 m cells, *k* = 0.5 is a wavelength of about 2.2 km.

### Step by step: band pass [FFT Filters+ Tab]

1. Select `ogrm_usgs_mag_tmi_RTP`.
2. Tick **Band Pass**. Enter **Low** = 20000, **High** = 2000 and **Width** = 1000 (all in metres). **Low** is the *longest* wavelength kept and **High** the *shortest*, so Low is the larger number.
3. Press **Apply Processing**. The result is `_BP`.

![Band pass settings](images/ui/step_bandpass.png)

![Band pass](images/examples/band_pass.png)

As a rough guide, a source at depth *z* has most of its signal at wavelengths of 3 to 6 times *z*. A band pass from 2000 to 20000 m therefore favours sources from roughly 300 m to 7 km deep. This is only a guide: potential-field data cannot be split exactly into depth slices. See [What the cutoff values mean](reference.md#what-the-cutoff-values-mean).

### Other ways to separate wavelengths [FFT Filters+ Tab]

| Filter | Settings | Result |
|---|---|---|
| **High/Low Pass**, Accept **High** | Cutoff 10000, Width 2000 | Keeps wavelengths shorter than 10 km (residual, `_HP`) |
| **High/Low Pass**, Accept **Low** | Cutoff 10000, Width 2000 | Keeps wavelengths longer than 10 km (regional, `_LP`) |
| **Continuation**, **up** | Height 2000 m | The field 2000 m higher up: shallow sources fade, deeper ones remain (`_UC`) |
| **Continuation**, **down** | Height 100 m | The field 100 m lower down: sharper, but noise grows very quickly (`_DC`) |
| **Remove Regional** | 1st or 2nd order fit | Subtracts a fitted plane or quadratic surface (`_RR`) |

![Upward continuation](images/examples/continuation_up.png)

**Transition width.** A sharp cutoff (width 0) causes ringing, ripples around strong anomalies. A width of about a fifth to a half of the cutoff keeps ringing low.

**Tip.** Long-wavelength filters need to see a large area. When previewing them, zoom out so the whole grid is visible: a zoomed-in preview only contains the wavelengths that fit in the view.

---

## 6. Clean up the data

### Remove flight-line noise [FFT Filters+ Tab]

Levelling errors between flight lines show as stripes parallel to the lines, especially in derivatives. The **Direction Cos/Butterw.** filter estimates that noise and subtracts it.

The example grid has little line noise, so for this example, synthetic north-south line noise (a random level error on lines 700 m apart) was added to it. The figure shows both grids as 1VD, where stripes are easiest to see.

1. Select the grid with the line noise.
2. Tick **Direction Cos/Butterw.**
3. Set **Azimuth** to the direction of the flight lines, in degrees clockwise from north (0 for north-south lines, 90 for east-west).
4. Set **Line Spacing min** to the line spacing (700 m here). If the survey has several line spacings, also set **max**.
5. Leave **Scale** at 1. A narrower **Wedge** (here 10°) takes out less of the geology that runs parallel to the lines; the default is 45°.
6. Press **Apply Processing**. The result is `_DirC`.

![Line-noise removal](images/examples/line_noise.png)

**Check what was removed.** In QGIS Processing, the *Remove line noise* algorithm can output the noise estimate itself instead of the corrected grid (**Output: Noise estimate**, giving `_DirC_noise`). It should look like stripes, not geology. If geological features parallel to the lines show up in it, narrow the wedge or reduce the scale.

![Noise estimate](images/examples/line_noise_estimate.png)

### Hide unwanted values (Threshold to NaN) [Utils Tab]

Reprojected or merged grids often have a border of zeros or a spike of bad values. **Threshold to NaN** on the **Utils** tab turns them into no-data:

1. On **Utils**, select the grid.
2. Tick the **Threshold to NaN** box and choose **Above**, **Below** or **Between**.
3. Enter the value(s) and press **Apply Processing**. The result is `_Clean`.

![Threshold to NaN above 1000](images/examples/threshold_to_nan.png)

### Smooth noisy grids [Conv + Stats Tab]

A **Median** filter (Conv + Stats tab) removes spikes while keeping edges. **Mean** and **Gaussian** filters smooth everything. **Symmetric Nearest Neighbour** (Domain Detection group) removes spikes and flight-line striping without widening narrow dykes. See [section 7](#7-smooth-shade-and-measure-texture).

---

## 7. Smooth, shade and measure texture

These filters are on the **Conv + Stats** tab, which has its own **Select Grid**.

![The Conv + Stats tab](images/ui/tab_conv_stats.png)

### Step by step: smoothing [Conv + Stats Tab]

1. On **Conv + Stats**, select the grid.
2. Tick **Mean**, **Median** or **Gaussian**. Set the **Filter size** (an odd number of cells) or **Sigma** (in cells).
3. Press **Apply Processing**. Results: `_Mn`, `_Md`, `_Gs`.

![Median filter](images/examples/median.png)

### Step by step: sun shading [Conv + Stats Tab]

Sun shading lights the grid as if it were a landscape, which shows subtle trends very clearly.

1. Select the grid (an RTP or a DEM).
2. Tick **Sun Shading**. Set the sun's **Azimuth** (the direction it shines from, degrees clockwise from north) and **Zenith** (its height above the horizon). Features perpendicular to the azimuth are enhanced most, so try several azimuths.
3. Keep **relief** ticked for the softer GRASS-style shading.
4. Press **Apply Processing**. The result is `_Sh`.

![Sun shading](images/examples/sun_shading.png)

**Tip.** Display the shaded grid in grey, then put the coloured RTP above it with a *Multiply* or *Overlay* blending mode (in the layer's Symbology properties) to get a coloured, shaded image.

### Simplify a grid into domains [Conv + Stats Tab]

The **Domain Detection** group has two edge-preserving smoothers. They flatten the noise inside uniform areas but keep the steps between them sharp, so the result reads like a map of domains.

1. Select the grid (here the RTP).
2. Tick **Kuwahara** (window 5 by default) or **Symmetric Nearest Neighbour (SNN)** (window 3), and set its **Window**.
3. Press **Apply Processing**. The results are `_Kuw` and `_SNN`.

![Kuwahara, 9 x 9](images/examples/kuwahara.png)

Kuwahara gives the strongest, terraced simplification; SNN is gentler and is best for removing spikes and line noise while keeping narrow features. With a large Kuwahara window, tick **generalized**: the classic filter then breaks the grid into square patches, which the generalized one avoids.

### Step by step: window statistics and anisotropy [Conv + Stats Tab]

Window statistics map the texture of a grid: for example, the standard deviation of the 1VD in a moving window is high where the magnetic rocks are strongly layered or faulted.

1. Select the grid (here the RTP 1VD).
2. Set **Window size for all filters** (an odd number of cells; 5 by default, which suits skewness and kurtosis; 9 in the examples).
3. Tick one or more of **Min**, **Max**, **Variance**, **Standard Deviation**, **Skewness**, **Kurtosis**.
4. Press **Apply Processing**. Each statistic is saved separately (`_SS_StdDev` and so on).

![Standard deviation in a 9-cell window](images/examples/stats_stddev.png)

**Local Anisotropy** measures how linear the grid is around each cell. It gives two grids: `_SS_AnisoMag` (0 = no preferred direction, 1 = strongly linear), added unticked, and `_SS_AnisoOrient` (the strike of the linear features, 0 to 180°), shown in cyclic colours over the grid. Its preview shows the orientation in the same colours. Leave **Orientation from** at *Gradient (edges)* for a grid of field values; choose *Curvature (lines)* for a grid whose features are thin lines, such as a NAV-Edge, NSTD or vertical-derivative grid, so the strike stays steady along each line.

![Anisotropy orientation](images/examples/anisotropy_orientation.png)

Standard deviation, variance, skewness and kurtosis are slow on large grids and large windows. Try them on a small window or a clip first.

### Automatic gain control [FFT Filters+ Tab]

**Automatic Gain Control** (FFT Filters+ tab) divides the grid by its local amplitude, so weak anomalies in quiet areas show as clearly as strong ones. It is useful for structural mapping, but the values no longer mean anything physically.

![AGC](images/examples/agc.png)

### Terrain analysis (MRVBF) [Conv + Stats Tab]

For a digital elevation model, **MRVBF / MRRTF / Slope** (Landform group) maps flat valley bottoms (MRVBF) and flat ridge tops (MRRTF) at several scales. It writes `_MRVBF`, `_MRRTF` and `_slope` grids and a three-band composite. The DEM must be in a metre-based projection. The default settings come from Gallant and Dowling (2003); see the [reference](reference.md#mrvbf--mrrtf--slope).

---

## 8. Estimate source depths (Euler deconvolution and worms)

### Step by step: Euler deconvolution [FFT Filters+ Tab]

Euler deconvolution estimates the position and depth of sources from the gradients of the field in moving windows.

1. On **FFT Filters+**, select the RTP grid. The grid must be in a metre-based projection.
2. Tick **Euler Deconvolution** (near the bottom of the tab).
3. Set **Window (odd)**, the window size in cells (5 by default). Larger windows see deeper sources.
4. Set **Threshold**, the fraction of solutions kept (0.1 keeps the best 10%).
5. Tick **Stats** to also save statistics of the solutions in grid windows.
6. Press **Apply Processing**.

![Euler settings](images/ui/step_euler.png)

SGTool solves for four structural indices (SI): 0 (contact), 1 (dyke or sill edge), 2 (pipe) and 3 (sphere). The solutions for each are saved next to the grid as `<grid>_estimates_SI_0.txt` to `_SI_3.txt`. The columns are the northing (`y_source`), easting (`x_source`), elevation (`z_source`, negative below the surface so the points sit underground in 3D views), base level and the standard deviation of the vertical derivative in the window. Load them with **Layer > Add Layer > Add Delimited Text Layer**, with `x_source` as X and `y_source` as Y, and colour the points by `z_source`.

![Euler solutions, SI 1](images/examples/euler.png)

Choose the SI that suits the geology: for example, SI 1 along the dykes of the example grid. Solutions that scatter widely in depth along one feature are less reliable.

### Step by step: worms [Grid + Wavelets Tab]

Worms trace the edges of sources at a series of upward-continuation heights. An edge that persists to a height *h* comes from a source roughly *h*/2 deep.

1. On **Grid + Wavelets**, choose the grid in the **Select Grid** box above **BSDWorms**.
2. Set **# Levels** (the number of heights), **Base Level** (the first height, in metres) and **Increment** (the step between heights).
3. Tick **Also save to shapefile** to get 3D polylines as well as points.
4. Press **Calculate Worms**. The points are saved as a CSV next to the grid, with the height of each level, ready for 3D viewing.

Worms need the scikit-learn and networkx packages.

---

## 9. Grid point and line data

![The Grid + Wavelets tab](images/ui/tab_grid_wavelets.png)

### Step by step: import points [Grid + Wavelets Tab]

1. On **Grid + Wavelets**, click **...** beside **Point/Line data** and choose a CSV, ASEG-GDF2 `.dat` or `.xyz` file.
2. Choose the coordinate system of the data.
3. Choose the columns holding the x (or longitude) and y (or latitude) coordinates in **long_x** and **lat_y**.
4. For XYZ line data, tick **Load Tie Lines from XYZ files** to load the tie lines too.
5. Press **Import Data**. The points are added to the project as a point layer.

### Step by step: multilevel B-spline gridding [Grid + Wavelets Tab]

1. In **Gridding**, choose the point layer in **Select points layer** and the value to grid in **Select Data Field**.
2. Either tick **Auto**, so SGTool chooses the **Cell Size** and **Max Levels** from the spacing of the points, or enter them yourself. For flight-line data, a cell of about a quarter of the line spacing is usual.
3. If the data use a dummy value for missing readings, tick **Ignore values <** and enter it.
4. Press **BSpline Gridding**. The grid is saved as `<points>_<field>_bspline.tif`.

How Auto chooses the settings is explained in [Choosing the B-spline settings](reference.md#choosing-the-b-spline-settings-auto).

**IDW Gridding** opens QGIS's GRASS `v.surf.idw` tool instead.

---

## 10. Apparent susceptibility, density and Henkel plots

The **Petrophys** tab estimates rock properties from the grids and compares them with measured samples. [Petrophysics](reference.md#petrophys-tab) explains the method and every setting.

![The Petrophys tab](images/ui/tab_petrophys.png)

### Step by step: apparent susceptibility of the example grid [Petrophys Tab]

1. Make the RTP grid first ([section 3](#3-reduce-magnetic-data-to-the-pole)).
2. On **Petrophys**, select `ogrm_usgs_mag_tmi_RTP` in **Select Grid**.
3. Tick **Apparent Susceptibility**.
4. Set the date and press **IGRF** to fill in the **Field (nT)**, the total strength of the Earth's field (36621 nT for the example).
5. Set **Depth to top**: 0 puts the top of the magnetic layer at the sensor. For airborne data, use the terrain clearance.
6. Press **Apply Processing**. The result is `_AppSus`, in SI units, as a variation about the **Background** (0.001 SI).
![Apparent susceptibility](images/examples/apparent_susceptibility.png)

### Step by step: apparent density [Petrophys Tab]

1. Select a Bouguer gravity grid in **Select Grid**.
2. Tick **Apparent Density** and set **Grid units** to mGal or µm/s².
3. Set the layer **Thickness** (5000 m by default) and press **Apply Processing**. The result is `_AppDens`, in g/cc.

### Step by step: Henkel plots and histograms [Petrophys Tab]

1. In **Apparent Henkel Plot / Histogram**, choose the apparent susceptibility grid and the apparent density grid, and press **Plot Apparent**. The plot is a heat map of density against log susceptibility.
2. To compare geological units, choose a geology polygon layer in **Polygons** and its unit field in **Category field**, and press **Plot per Category**.
3. Leave one of the two grids blank to plot a histogram of the other.
4. Tick **PNG** and/or **PDF** under **Save Plots** to also save each plot.

The example has no gravity grid, so this is the histogram of its apparent susceptibility:

![Histogram of apparent susceptibility](images/examples/appsus_histogram.png)

The apparent susceptibility includes negative values, so the log axis is shifted to start just above the minimum, and its label says so.   
   
5. If a geology vector layer is available, the results can be divided into histograms or apparent Henkel plots for a selected **Category Field**, which can be grouped according to distribution similarity.
![Apparent susceptibility by group](images/examples/app_petro.png)


### Measured samples [Petrophys Tab]

In **Measured Petrophysics**, choose a point layer of samples and the fields to plot as **X** and **Y**, with a multiplier for unit conversion and a **Log** tick box for each, and press **Plot Samples**. With density as X and susceptibility as Y (log), the plot is a Henkel plot of the samples, which can be compared with the apparent one.

---

## 11. Combine several grids (radiometrics, log-ratios, PCA, ICA, normalising, colour images) [Multiband and Utils Tabs]

The **Multiband** tab works on several bands or grids at once. The examples use `bf_rgb_kthu_clip.tif`, an airborne gamma-ray spectrometry grid of part of Burkina Faso (courtesy of BUMIGEB) with three bands: K (%), eTh (ppm) and eU (ppm), in that order, and a no-data background.

![The Multiband tab](images/ui/tab_multiband.png)

### Step by step: radiometric ratios [Multiband Tab]

1. On the **Multiband** tab, select the radiometric grid in **Select Grid**. A grid with three or more bands fills the **K**, **eTh** and **eU** rows of the **Radiometrics** group, matching band names where it can and taking bands 1, 2 and 3 (the usual ternary order K, eTh, eU) otherwise.
2. **Check the bands.** The example grid's bands are K, eTh, eU, which matches the defaults; a grid in another order needs its bands set by hand. K, eTh and eU can also come from three separate grids: choose each grid in its row (they are resampled onto the grid selected at the top of the tab).
3. Tick one or more of:
   - **Efimov F-parameter** (`_Efimov`): K x eU / eTh, high where potassium and uranium are enriched relative to thorium, as in potassic and uraniferous alteration.
   - **Kd** and **Ud** (`_Kd`, `_Ud`): how much more (positive) or less (negative) K or eU there is than the thorium predicts for the rock type. **Background** chooses how the prediction is made: **Ratio of means** (the usual form) or **Linear regression**.
   - **Ternary Gradient** (`_TernGrad`): the boundaries where any of the three radioelements changes, even where the total count does not. **Scaling**: **Z-score** weighs the three equally; **CLR** follows changes in their ratios only.
4. Press **Apply Processing**. Tick **Preview** first to try them on the area in the map.

![Kd, ratio of means](images/examples/kd.png)

### Step by step: log-ratios and PCA [Multiband Tab]

Radioelement concentrations are compositional data: positive, skewed, and not independent of one another, so a PCA of the raw values is dominated by the high-count units. Transform them first.

1. Select the multiband grid at the top of the tab.
2. Tick **Log-ratio transform**, choose **CLR** (one band per input band) or **ILR** (one band fewer) and press **Apply Processing**. The result is a multiband grid, `_CLR` or `_ILR`. Values of 0 or less, such as negative eU, are replaced by half the smallest positive value of their band, and a message says how many.
3. Select the `_CLR` grid at the top of the tab, tick **Principal Component Analysis** and/or **Independent Component Analysis**, set the number of components (0 = all) and press **Apply Processing**. The results are `_PCA` and `_ICA`, one band per component. Both need scikit-learn. No-data cells (such as the example's background) are left out of the calculation.
4. Display the first three components as a red / green / blue image (layer Symbology: Multiband color). The **Preview** of PCA and ICA shows exactly that, calculated from the cells in view.

![PCA of the CLR, components 1 to 3 as red, green and blue](images/examples/pca_clr.png)

### Other ways to combine grids [Utils Tab]

- **Normalise Grids** (Utils tab) adjusts a folder of grids to have the same mean and standard deviation, after removing a 1st or 2nd order trend, so that they merge with fewer steps between them. Choose the **Input Directory** and **Output Directory** and press **Normalise Grids**.
- **Convert LUT to Grayscale** (Utils tab) turns a coloured image of a grid (for example a scanned map) back into a single-band grid, if you know its colour table. Choose the RGB grid, enter the colours from lowest to highest (CSS colour names or RGB triplets selected from image using the Pick RGB Button), set the **Min** and **Max** of the values and press **Convert Grid**.

---

## 12. Clip grids and projects [Utils Tab]

![The Utils tab](images/ui/tab_utils.png)

- **Clip Layer** (Utils tab, **Clip Current Layer**) clips the selected grid to the area shown in the map, or to a polygon layer chosen in **Clip polygon**, and saves it as `<name>_clip.tif`. Clipping to the map window is the quickest way to try slow filters on a small area.
- **Create polygon based on grid** (Utils tab) outlines the area of the grid that has data, for example to clip worms or Euler solutions to the grid.
- **Clip all Layers** (**Clip all Layers in Project**) clips every layer of the project to the map window, or to a polygon layer chosen in **Clip polygon**, and saves them with a copy of the project, `<project>_clip.qgz`, in a folder you choose.

---

## 13. Keep track of your processing and repeat it

Every grid SGTool saves records how it was made: the date, SGTool version, the source grid (and that grid's own history) and the settings.

### Step by step: read a grid's history [Utils Tab]

1. On **Utils**, select a grid made by SGTool, for example `ogrm_usgs_mag_tmi_RTP_d1z`.
2. Press **Read metadata of selected grid**. A window shows each step, newest first, with its settings.
3. Press **Save as XML** to save the history as `<grid file>.sgt.xml`.

### Step by step: apply the same steps to another grid [Utils Tab]

1. Select a grid whose history you want to repeat, for example `ogrm_usgs_mag_tmi_RTP_d1z`.
2. Press **Apply the same steps to another grid...**.
3. Tick the steps to repeat (**Apply**) and which intermediate results to keep (**Save**).
4. Choose the grid to apply them to, set the survey date (RTP, RTE and differential RTP recalculate the field for the new grid's location), and press **Apply steps**.

See [Provenance metadata and replaying a processing history](reference.md#sgtool-metadata-provenance).

---

## 14. Batch processing and scripts

All the filters are also QGIS **Processing** algorithms, in the **SGTool** group of the Processing Toolbox. They can be run on many grids at once from the batch-processing dialog, chained in the graphical modeler, or called from Python:

```python
processing.run(
    "sgtool:reduction_to_pole",
    {"INPUT": "ogrm_usgs_mag_tmi.tif", "INCLINATION": 29.2, "DECLINATION": -5.4},
)
processing.run(
    "sgtool:derivative",
    {"INPUT": "ogrm_usgs_mag_tmi_RTP.tif", "DIRECTION": 0, "POWER": 1},
)
```

Left empty, the output is named and placed as the dialog would. See [Processing Algorithms](reference.md#qgis-processing-algorithms).

In **ArcGIS Pro** the same filters are geoprocessing tools in the `SGTool.pyt` toolbox. See [ArcGIS Pro differences](reference.md#arcgis-pro).

---

## 15. Troubleshooting

| Problem | What to do |
|---|---|
| "The following Python packages are required but not installed" | Install the **qpip** plugin and let it install them (see [Installation](installation.md)). |
| "You need to specify lengths in degrees" or "needs a projected coordinate system" | The grid is in latitude/longitude. Reproject it to a metre-based system (**Raster > Projections > Warp**) and process the copy. |
| RTP has strong stripes along the declination | The inclination is low. Use **Low-lat. RTP** or **RTE**. |
| RTP looks wrong everywhere | Check Inc and Dec: press **Centroid IGRF** with the right survey date, and check the grid's CRS. |
| A message says an ER Mapper projection was set for a layer | The `.ers` grid names its projection the ER Mapper way (e.g. `NUTM29`), which QGIS reads without an EPSG code. SGTool has given the layer the equivalent CRS (e.g. EPSG:32629, or *Adindan / UTM zone 29N* for datum ADINDAN), and the grids made from it get that CRS. The `.ers` file is not changed. See [Supported inputs](reference.md#supported-inputs). |
| Downward continuation is full of noise | It amplifies short wavelengths very fast. Use a smaller height, or low-pass the grid first. |
| Edge effects (ringing or bands along the grid edges) | Normal for FFT filters near edges. Process a larger area and clip the result afterwards. |
| A filter is slow | Try it on a clip first (**Clip Layer** on the Utils tab), or use **Preview**. Skewness and kurtosis are slow on large windows. |
| The file can't be overwritten | Close it in any other program. On Windows, QGIS plugins sometimes fail to write to drives other than C:. |
| Nothing happens when pressing Apply | Check that a filter is ticked on the tab you are on, and that **Select Grid** shows a grid. Error messages appear in the QGIS message bar, with details in the Python console. |
