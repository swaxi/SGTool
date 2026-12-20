[← Back to the README](../README.md)   

# Changelog   

The changelog is also in `metadata.txt`, which QGIS shows in the Plugin Manager.   

## 0.4.11
      * [New Feature] Form Lines: a second method, **Phase (crests + troughs)**, traces crest and trough lines from one local-phase image (monogenic signal after smoothing along strike), so crest and trough lines never cross and beaded or fading layers stay continuous; a noise gate drops lines where the grid itself has no trend (smoothing along strike makes stripes even in noise). Saved as `<grid>_phaseformlines.shp` with polarity, gate and flag fields
      * [Bug Fix] Form Lines (crest following): a line that came back onto its own path in noisy grids could circle for hundreds of km; it now stops there, and the backward trace avoids the forward one. Clean grids give the same lines as before
      * [New Feature] pysgtool: `Grid.form_lines(method="crest" | "phase")` returns the lines as `Features`
      * [New Feature] Form Lines (Edge Detectors): traces smooth polylines along the crests of a grid (trend-following, spline-smoothed) to a shapefile, with settings to follow fainter features (Seed, Stop, Gap, Local gain); each line gets a mean strike and a straightness (chord / path length)
      * [GUI Modification] Edge Detectors (with Form Lines) moved from the FFT Filters+ tab to the Conv + Stats tab, below Spatial Statistics, which now sits above Domain Detection
      * [New Feature] ER Mapper grids with a projection such as NUTM29 / WGS84 (read by QGIS without an EPSG code) get the EPSG equivalent (EPSG:32629) when loaded or selected in SGTool, with a message; a UTM zone on a datum EPSG has no code for (NUTM29 / ADINDAN) gets a custom CRS (Clarke 1880, towgs84 -118,-14,218). The .ers file is unchanged and processed grids get the CRS
      * [Bug Fix] Grids with a CRS that has no EPSG code (a custom CRS) can now be processed: outputs, worms and the IGRF calculations use its definition instead of failing
      * [New Feature] FFT filters: the memory a run needs is checked before it starts; if the grid and its buffer need more than is free, a disk cache is used (slower, but uses much less memory), with a message; if even that would not fit, a message says so and nothing is run
      * [New Feature] FFT buffer: now a percentage of the grid's length in each direction (default 50%) instead of a maximum in pixels, so it suits long and very large grids too and uses less memory on most grids; results differ slightly from earlier versions near the grid edges. Also in Processing, pysgtool and ArcGIS Pro, where the toolbox's buffer_size is now a percentage
      * [GUI Modification] FFT Buffer (% of grid length): the size in pixels for the selected grid is shown beside it
      * [New Feature] Replay: the FFT buffer is recorded in each grid's history and repeated; older histories replay with the rule of their time, with the same results as before
      * [New Feature] ArcGIS Pro (GUI and toolbox): Form Lines (both methods), and the memory check of the FFT filters with its disk cache
      * [New Feature] ArcGIS Pro GUI: Clip to Polygon clips the input grid to the polygons in a file
      * [New Feature] ArcGIS Pro: ER Mapper projections (NUTM29, MGA55 ...) are identified as in QGIS
      * [Bug Fix] ArcGIS Pro: worms and Apply same steps work on grids whose coordinate system has no EPSG code
      * [GUI Modification] ArcGIS Pro GUI: Edge Detectors moved to the Conv + Stats tab, as in QGIS

## 0.4.10
      * [Bug Fix] BSD worms failed with a ValueError since the 0.4.9 code reorganisation (also pysgtool's worm_points); worms are again identical to 0.4.8

## 0.4.9
      * [New Feature] pysgtool: SGTool's calculations as a Python package installed with pip, run without QGIS or ArcGIS (see docs/pysgtool.md)
      * [Bug Fix] FFT filters: the regional plane removed before filtering is now fitted to convergence, so results no longer vary slightly with the numpy version (values change slightly from 0.4.8)

## 0.4.8
      * [GUI Modification] Remove IGRF is a tickbox beneath RTE/P, run by Apply Processing like the other filters, instead of a button (also in the ArcGIS Pro GUI)
      * [Bug Fix] ArcGIS Pro GUI: it could freeze for good when Python's garbage collector ran on a worker thread and freed a Tk object; collection now runs on Tk's own thread

## 0.4.7
      * [Bug Fix] QGIS could crash on macOS (segmentation fault in an event filter): the question-mark cursor shown while Ctrl is held over SGTool watched every event in QGIS through the application; it now watches only the SGTool panel
      * [New Feature] Kuwahara: new generalized option (Papari et al. 2007), smooth circular sectors instead of four square quadrants, so large windows no longer break the grid into square patches (also in Processing, replay and the ArcGIS Pro GUI and toolbox)

## 0.4.6
      * [GUI Modification] ArcGIS Pro GUI: Sun Shading's relief option is on by default and stays as set after a run, as in QGIS
      * [Bug Fix] ArcGIS Pro GUI: after a Ctrl+click opened the reference, every later click could open it too (Ctrl had been released in the browser), so nothing could be used; clicks now work as usual

## 0.4.5
      * [New Feature] Remove IGRF (FFT Filters+ tab, beside IGRF, now called Centroid IGRF; also in the ArcGIS Pro GUI and as an ArcGIS Pro toolbox tool): the IGRF total field for the survey date, calculated at every cell at sea level, is subtracted from the grid (saves _IGRF, loads _RMI)
      * [Performance] Radial power spectrum: much faster on large grids (seconds instead of many minutes; same spectrum), also in the ArcGIS Pro GUI
      * [GUI Modification] Radial power spectrum runs in the background and can be stopped with Cancel
      * [GUI Modification] Differential RTP: the IGRF inclination and declination are calculated at every cell rather than interpolated from the corners and centre (also in the ArcGIS Pro GUI and the replay)
      * [GUI Modification] Ctrl+click help covers every control and group title (also disabled buttons), and the cursor shows a question mark while Ctrl is held (also in the ArcGIS Pro GUI)
      * [Bug Fix] IGRF: the field was evaluated on a sphere of the Earth's mean radius instead of at the surface, so the total intensity was out by up to a few hundred nT and the inclination by up to ~0.3 degrees; it now agrees with the independent ppigrf package to 0.1 nT. The IGRF button now uses sea level (it asked for 100 km, which the old code ignored)

## 0.4.4
      * [New Feature] Continuation: new variable direction, continuing between uneven surfaces (constant height, height grid or DEM + clearance; Cordell & Grauch 1985)
      * [New Feature] Local anisotropy: Orientation from Curvature (lines) gives a steadier strike along thin lines such as NAV-Edge or NSTD lineaments
      * [New Feature] Ctrl+click (Cmd+click on macOS) on a filter opens its section of the reference on GitHub
      * [New Feature] ArcGIS Pro: variable continuation, Ctrl+click help and the preview kept across tabs
      * [Performance] FFT filters, low-latitude RTP, Euler deconvolution and power spectra are 1.5-4x faster on large grids (real FFTs on all cores), with the same results
      * [GUI Modification] Live preview: changing tab keeps the previewed filter and its image; ticking a filter on the new tab moves the preview there
      * [GUI Modification] Multiband tab: the radiometric rows are in ternary order K, eTh, eU, as are the default bands of a 3-band grid
      * [GUI Modification] Spatial Statistics: the window size starts at 5
      * [Bug Fix] FFT filters remove a robust regional plane before filtering, not the median, so regional gradients no longer give edge artefacts
      * [Bug Fix] Convolution filters keep the grid's outline at null areas
      * [Bug Fix] Live preview: the map could go dark when a filter was unticked

## 0.4.3
      * [New Feature] Edge Detectors on the FFT Filters+ tab (renamed from FFT Filters): normalised standard deviation (NSTD, Cooper & Cowan 2008) and NAV-Edge (Zhang et al. 2014), whose edges are its zero crossings
      * [New Feature] Domain Detection group on the Conv + Stats tab: symmetric nearest neighbour (SNN) and Kuwahara edge-preserving smoothers
      * [New Feature] [Multiband tab](reference.md#multiband-tab): Efimov F-parameter, Kd / Ud (thorium-normalised K and U) and ternary gradient from K, eU and eTh (bands of one grid or separate grids), a CLR / ILR log-ratio transform to run before PCA / ICA, and PCA and ICA (moved from Conv + Stats); example radiometric data courtesy of BUMIGEB
      * [New Feature] The new filters are also QGIS Processing algorithms and ArcGIS Pro toolbox tools, and NSTD, NAV-Edge, SNN and Kuwahara steps can be replayed on another grid
      * [Bug Fix] PCA and ICA now leave out no-data cells (e.g. a -999999 background), which before were treated as data and biased the components: re-run earlier PCA / ICA results of grids with a no-data background
      * [New Feature] Preview: PCA and ICA show components 1-3 as a temporary RGB image; local anisotropy shows the orientation in the result's colours; NSTD, NAV-Edge and the orientation are drawn without smoothing
      * [GUI Modification] Layout: Euler deconvolution moves to the FFT Filters+ tab, MRVBF to a Landform group, and every group can be folded away with a click on its title (remembered between sessions)
      * [GUI Modification] Local anisotropy: the magnitude grid is loaded unticked, so the orientation shows first
      * [Bug Fix] Local anisotropy: a re-run's orientation grid is now styled itself (before, the older one was)
      * [New Feature] Help tab: new Replace existing layer setting (on by default), so running a filter again on the same grid replaces the earlier result; untick it to keep each run as _1, _2 ... (before, single-grid filters always made a new name and PCA / ICA always replaced)
      * [New Feature] ArcGIS Pro: all of the above in the GUI (same tabs, folding groups, previews in the preview window, Replace existing layer) and toolbox (new Edge Detectors, Domain Detection, Landform and Multiband toolsets); the anisotropy magnitude is added to the map unticked and the orientation coloured

## 0.4.2
      * Output names no longer contain the settings (grid_UC.tif, not grid_UC_500.tif; derivatives keep grid_d1z.tif); the settings are in the provenance metadata, and in the dialog a name already in use gets _1, _2 ...
      * The metadata viewer also shows the history of a GeoSubSampler vector result selected in the layer panel; steps made by GeoSubSampler are shown but cannot be replayed
      * ArcGIS Pro: the Set Up Python Environment tool now requires shapely 2.0 or newer and installs or upgrades it; before, an older shapely was accepted and only failed later

## 0.4.1
      * Lat/long grids whose CRS QGIS does not flag as geographic (e.g. ER Mapper .ers) are treated as geographic, fixing relief shading and other cell-size steps
      * Preview runs one calculation at a time and Cancel stops FFT filters part-way, so quick panning or edits no longer slow it down
      * Preview: the second preview mode (Subsampled grid in QGIS, Whole grid (reduced) in ArcGIS Pro) is removed. Preview always calculates what is in view, at full resolution up to 1000 cells on the longest side and block-averaged beyond, so zoom out to see the whole grid; bilinear resampling zoomed out as well as zoomed in
      * Fix: reloading the plugin no longer adds a second toolbar icon; ArcGIS Pro: replaying a processing history works again
      * New Apply to Window button (QGIS and ArcGIS Pro): clips the previewed grid to the map window, then applies the previewed filter to the clip

## 0.4.0
      * New Petrophys tab: apparent susceptibility and density grids by Fourier-domain layer inversion, also as Processing algorithms ([Petrophys tab](reference.md#petrophys-tab))
      * Petrophys plots: Henkel plots and histograms of apparent grids and measured samples, per polygon category, with similar categories grouped A, B, C ...
      * New low-latitude RTP (Hao et al. 2018) with automatic iterations and stripe suppression
      * Fix the RTE operator (RTE results will differ); RTE and low-latitude RTP use mirror padding; RTP/RTE warn again when Inc and Dec are both 0
      * ArcGIS Pro: Petrophys tab, apparent susceptibility and density tools and low-latitude RTP; toolbox RTP and RTE now use the FFT buffer; results now match QGIS (Euler, worms, vertical integration, remove regional, line noise, differential RTP, sun shading, toolbox FFT buffer)
      * Clip All Layers: clips to the current map window by default; fixed on macOS, and grids are clipped on their own cell edges
      * The processed grid stays selected after processing, instead of the new result
      * Fix unloading the plugin (dock left in the QGIS window, error when Processing was already unloaded)
      * Chain Length and Streamline Length hidden until they work well
      * macOS: compact dock (smaller font, Fusion style)
      * Docs: primary references for every function, and equations corrected to match the code
      * Euler deconvolution: fix one solution per file plotting far from the rest; about 30x faster, with faster file writing and window statistics
      * Faster median filter, window statistics, variable RTP, tilt angle, analytic signal, horizontal gradient and worms, with the same results
      * Preview is calculated in the background: QGIS stays responsive and Cancel stops it
      * Worms shapefile: 3D PolylineZ with the worm level as Z, built much faster, and Cancel stops it

## 0.3.9
      * Utils: new Clip to Window button (QGIS and ArcGIS Pro) clips the selected grid to the map view
      * Faster on large grids: preview cropped to the map view, IGRF reads only the grid centre, faster NaN filling and multithreaded FFT
      * Grids are read in the background task, so QGIS stays responsive and Cancel works while a large grid loads
      * Security and Qt6 compatibility fixes for the plugin repository checks

## 0.3.8 and earlier
      * Utils tab: new Clip All Layers tool (QGIS dialog, and the ArcGIS Pro toolbox tool Clip All Layers to Polygon): clips every layer of the project to a chosen polygon layer (or its selected polygons), saving each as <name>_clip with its .qml style in a chosen folder, plus a copy of the project (.qgz) with the same groups, order, visibility and styles that loads the clipped layers   
      * BSDWorms is now also a Processing algorithm (Wavelets group): same worms as the dialog, with the points CSV, padded grid and optional polyline shapefile written beside the input and their provenance recorded   
      * Multilevel B-spline gridding: new Auto option (QGIS dialog, Processing algorithm, ArcGIS Pro GUI and toolbox) that chooses the cell size and Max Levels from the spacing of the points; B-spline gridding and MRVBF / MRRTF are several times faster with identical results, and MRVBF works through the grid in bands so a 46-million-cell DEM needs about 3 GB instead of 9.5 GB   
      * Apply the same steps to another grid now repeats local anisotropy, anisotropy chain length and streamline length steps (also new Processing algorithms), and styles the orientation grid; fix the replay dialog failing on histories with steps that cannot be repeated   
      * retain std df/dz for Euler solutions
      * ArcGIS Pro: add a live Preview (FFT Filters, Conv + Stats and Utils/Threshold tabs) in its own window with zoom and pan, opening on the ArcGIS Pro map's extent, following you between tabs, and Apply Preview to save the result at full resolution; fix an error in the power-spectrum error message   
      * ArcGIS Pro: add Multilevel B-Spline gridding (Grid + Wavelets tab and toolbox tool, no Spatial Analyst licence needed); fix the toolbox tools that could not open in current ArcGIS Pro (their parameters were passed to arcpy in the wrong order)   
      * ArcGIS Pro: add MRVBF / MRRTF / slope (Conv + Stats tab and toolbox tool, with the 3-band RGB composite) and remove the DTM curvature classifier (GUI and toolbox) that it supersedes   
      * ArcGIS Pro outputs now use the QGIS file-naming convention (grid_RTP.tif, grid_DirC.tif, grid_d1z.tif ...); the QGIS tilt angle is now saved in degrees (-90 to 90), as in ArcGIS Pro   
      * ArcGIS Pro: grid information (units, CRS, pixels, pixel size) and version in the top bar, Wedge setting and a Remove Line Noise tool, provenance metadata embedded in every output with Read metadata / Save as XML buttons, Apply same steps to another grid (with IGRF recalculated for RTP, RTE and differential RTP), and a Cancel button   
      * Preview: the Keep button is replaced by Apply Preview (the Apply Processing button is renamed Apply Preview while previewing and saves the previewed filter at full resolution); Preview follows you between the FFT Filters, Conv + Stats and Utils tabs, unticking the filters of the tab you leave; the preview layer is always the top layer in the QGIS Layers panel   
      * The layer selected in the QGIS Layers panel and the SGTool Select Grid dropdowns now follow each other   
      * Units, CRS, pixel counts and pixel size of the selected grid, and the version, are shown at the bottom of the first four tabs (cleared when no grids remain)   
      * Cancelling a calculation (task manager X or Cancel) ends the task at once; the dock can be made much narrower and scrolls sideways   
      * Line-noise filter: new Wedge width setting; fix the filter removing too little noise (the opposite spectral lobe was not being filtered); Scale now defaults to 1   
      * Add Apply the same steps to another grid (Utils tab): repeats the processing steps recorded in a grid's history on another grid, recalculating inclination and declination from IGRF for RTP, RTE and differential RTP. Also a Processing algorithm   
      * Improved and debugged Direction Cosine/Butterworth filter: min/max line spacing inputs define the noise band, noise estimate is zero-centred before scaling and subtraction
      * Add live Preview (FFT Filters, Conv + Stats and Utils tabs): one temporary layer that updates as parameters change, for the current map extent or a subsampled grid, with Apply Preview to save the full resolution result
      * Add provenance metadata: how each saved file was made (creation time, source file(s) and their XML, operation and parameters, chained through successive steps) is embedded in saved GeoTIFFs, or in a filename.sgt.xml sidecar for files that cannot carry it
      * Add Read metadata and Save as XML buttons to the Utils tab to show a grid's processing history in a new window or save it as filename.sgt.xml
      * Calculations now run as cancellable QGIS background tasks (Apply Processing, Apply Preview, B-spline gridding, worms, normalise, RGB to grey, grd conversion), with Cancel buttons on each tab
      * Filters exposed as QGIS Processing algorithms (SGTool group) for the modeler, batch processing and scripting
      * Apply Processing moved to a fixed bar at the top of the tabs, next to the Preview controls
      * Fix repeated entries in menus and duplicated signal connections when the plugin is reopened
      * Fix first recalculation failing to overwrite an existing output grid on Windows
      * ArcGIS Pro: Euler CSV includes std df/dz, Euler toolbox tool repaired, directional filter updated to match QGIS
      * Generalise XYZ importer for new variations
      0.3.7
      * Add native python Multilevel BSpline code converted from SAGA
      * Add native python MRVBF/MRRTF/Slope RGB code converted from SAGA
      * Remove DTM Curvature but keep code for now
      * Remove WTMM from GUI but keep code for now
      * Fix clash with modern python for worms calcs
      0.3.6
      * Variable RTP code thanks to Gordon Cooper   
      * Add windowed spatial anisotropy calcs   
      * Add chain length calculations for linear features  
      * Add RGB picker tool to convert LUT picture to grayscale   
      0.3.5   
      * Redo GUI so it removes need for .ui file and is now scrollable
      * redo RTE code following suggestion from google AI   
      * Almost complete ARCGIS Pro version now available with full GUI   
      * Translations of GUI for French, Spanish, Portuguese (Portugal and Brazil) and Mandarin
      0.3.4
      * Fix bug with inclination declination signs for RTE_P now that images always north  
      * Check for commas as decimal separators and replace with decimal points     
      0.3.3
      * change to single decimal versions
      * Don't add mean back for THG calcs
      * Replace raster copy code so it works for negative and positive delta z on linux/macos
      * Add networkx, shapely and geopandas  as requirement so linux is happy
      0.3.01   
      * Fix median removal and resoration for FFT filters   
      0.3.00   
      * Add Spatial stats and convolutions to ArcGIS Pro toolbox
      * Move ArcGIS Pro files to their own directory    
      * Update IGRF to allow up to 2030    
      * Move Euler and IGRF to calcs directory   
      * Compatibility with both QGIS4/QT6 and QGIS3/QT5   
      * Add RGB triplets as LUT definition for RGB to greyscale convertor   

   
Full changelog <a href="https://raw.githubusercontent.com/swaxi/SGTool/refs/heads/main/metadata.txt">Metadata</a>   
