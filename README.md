# Structural Geophysics Tool v0.4.11
 [![Mentioned in Awesome mineral exploration](https://awesome.re/mentioned-badge.svg)](https://github.com/XploraHub/awesome-mineral-exploration)   
 Simple Potential Field and other Geophysical Grid Calcs to assist WAXI/Agate Structural Geophysics Course    
 https://waxi4.org   and  https://agate-project.org    
    
 This plugin is available directly within **QGIS** using the Plugin Manager, however the latest **ArcGIS Pro** version or QGIS version with all new bugs will always be at this site.   

**[User guide](docs/user-guide.md) | [Reference](docs/reference.md)** | **Ctrl-click (Cmd-click on MacOS) on a GUI element in plugin to open online Reference guide**
    
<img src="docs/images/examples/sgtool.gif">    

*Example outputs viewed in Geoscience Analyst based on Airborne Magnetics of part of the Reguibat Inlier, Mauritania (Data courtesy of ANARPAM). Magnetic grid filtered with Tilt Angle and Local Anisotropy Orientation, Euler Deconvolution (exaggerated Z) points below grid and Wavelet Transform polylines above grid.*   

# Installation

- **QGIS**: install **Structural Geophysics Tool** from the QGIS Plugin Manager, or install the zip from the green **<> Code** button of this page. If QGIS warns that a Python package such as scikit-learn is missing, install the **qpip** plugin and let it add it.
- **ArcGIS Pro**: download this repository, clone the Pro Python environment, add a few packages and add the toolbox `ARCGIS/SGTool.pyt`. The toolbox's **Setup > Set Up Python Environment** tool does the clone and the packages for you: add the toolbox, run that tool (about 10 minutes), then restart ArcGIS Pro. It creates and activates a new environment called `arcgispro-py3-geotools` and does not change `arcgispro-py3` or any other existing environment; restart ArcGIS Pro afterwards to use it. The same tool is in the tomofast_x_q and GeoSubSampler toolboxes, and one run covers all three.

Full steps for both, including the packages and which tools need them, are in [docs/installation.md](docs/installation.md).

# Documentation

SGTool works in both **QGIS** and **ArcGIS Pro**: the calculations are shared, and the two interfaces differ in a few places.

- [User guide](docs/user-guide.md): step-by-step guides to each kind of processing, worked on an example magnetic grid
- [Reference](docs/reference.md): every tab, control and filter, with screenshots, defaults, output names, equations, published references and before/after examples. It also covers the live preview, background calculations, provenance metadata and replay, the QGIS Processing algorithms and the differences in ArcGIS Pro
- [Installation](docs/installation.md): QGIS and ArcGIS Pro, and the extra Python packages some tools need
- [pysgtool](docs/pysgtool.md): the calculations as a Python package, without QGIS or ArcGIS
- [Changelog](docs/changelog.md) (also in `metadata.txt`)

# Inputs   
- QGIS version supports data geotiff, grd, ers and Noddy (grv & mag) grid formats plus any grid format already supported by QGIS. ArcGIS Pro version supports grd plus any raster format supported by ArcGIS Pro.
- Supports csv, dat, xyz plus any point format already supported by QGIS
- Existing Noddy mag and grav files can be found at the Atlas of Structural Geophysics: https://tectonique.net/asg/
- New Noddy models can be calculated using the Windows version at https://tectonique.net/noddy/OpenNoddy_installer.exe or a python wrapper at https://github.com/cgre-aachen/pynoddy
   

# How To   
1) Load a raster image from file
- If a GRD grid (Oasis Montaj) is selected, the plugin will attempt to load CRS from the associated xml file, if this is not possible a CRS of EPSG:4326 is assumed. In any case the grid is saved as geotiff.
2) Whatever layer is shown in the layer selector will be the one processed by whatever combination of filters are selected by check boxes. Scratch/temporary grids (e.g. "memory" outputs from other processing tools) can be processed directly, since QGIS/ArcGIS still backs them with a readable file even though they aren't permanently saved.
- All processed files will be saved as geotiffs, and will be saved in the same directory as the original file, and will have a suffix added describing the processing step.
- If a RTP or RTE calculation is performed, it is possible to define the magnetic field manually or the IGRF mag field parameters can be assigned based on the centroid of grid, plus survey date, or embedded geotiff metadata if the source of the tif was a Noddy grid file..
- If the same filter is run again on the same grid the earlier result is replaced (untick **Replace existing layer** on the Help tab to keep each run as _1, _2 ...), although QGIS plugins don't always like saving to disks other than C: on Windows, and can't overwrite a file if the grid is open in another program.
- Length units are defined by grid properties except for Up/Down Continuation (so Lat/Long wavelengths should be defined in degrees!)
3) If multiple processing steps are required, first apply one process, select the result and then apply subsequent steps.

# Classical grav/mag filters
- **Grav/Mag filters** (FFT Filters+ tab): RTP/RTE, Continuation, gradients, dEuler deconvolution, wavelet transforms, frequency filters...   
- **Multiband** tab: Efimov F-parameter, Kd / Ud (thorium-normalised K and U) and ternary gradient from K, eU and eTh, CLR / ILR log-ratio transforms, and PCA / ICA, with live preview (PCA and ICA as an RGB of components 1 to 3)

See the [Multiband tab](docs/reference.md#multiband-tab) and [Edge Detectors](docs/reference.md#edge-detectors) in the reference.   

# Edge detection, domains and radiometrics
- **Edge detectors** (FFT Filters+ tab): normalised standard deviation (NSTD) and NAV-Edge, balanced edge detectors for gravity and RTP magnetic grids
- **Form lines** (FFT Filters+ tab): traces the layering of a grid (best the tilt angle of the RTP) as smooth polylines saved to a shapefile, with confidence, mean strike and straightness for each line
- **Domain detection** (Conv + Stats tab): symmetric nearest neighbour and Kuwahara edge-preserving smoothers, which flatten noise inside domains while keeping the steps between them   

# Petrophysics
The **Petrophys** tab (QGIS and ArcGIS Pro) estimates rock properties from potential field grids and compares them with measured samples:
- **Apparent susceptibility** from an RTP magnetic anomaly grid (field strength from the IGRF) and **apparent density** from a Bouguer gravity grid (mGal or µm/s²), each as a new grid, with live preview
- **Henkel plots** (density against log susceptibility) of the two apparent grids as a heat map, for the whole area or one panel per unit of a geology polygon layer
- **Measured petrophysics**: any two properties of a point layer of samples plotted against each other, with optional log axes and up to 64 category symbols
- **Histograms** when only one grid or property is chosen, with the median, mean and standard deviation
- Plots can be saved as PNG and/or PDF

See the [Petrophys tab](docs/reference.md#petrophys-tab) in the reference for the formulas and the settings, and the [user guide](docs/user-guide.md#10-apparent-susceptibility-density-and-henkel-plots) for the workflow.

# Alternatives   
There are several excellent Open Source or at least free alternatives to this plugin if you want to do things this plugin can't:   
- Fatiando Harmonica https://www.fatiando.org/harmonica/
- GravMagSuite https://github.com/fcastro25/GravMagSuite
- GSSH https://cires1.colorado.edu/people/jones.craig/GSSH/index.html
- UBC Toolkit https://toolkit.geosci.xyz/content/Demos/SyntheticFilters.html
- gravmag https://github.com/birocoles/gravmag
- Fourpot https://sites.google.com/view/markkussoftware/gravity-and-magnetic-software/fourpot
- GridMerge https://www.gridmerge.com.au/home
- GammaSpec https://www.gammaspec.com.au/ 
- TerraWorkBench https://github.com/jordan-zav/TerraWorkBench

# Licence
SGTool is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 2 of the License, or (at your option) any later version (see [LICENSE](LICENSE)). Some files keep their own licences, which are compatible with it: the Euler deconvolution and BSDWorms code (BSD), the IGRF code (MIT, from pyIGRF) and the Geosoft grid reader (BSD, from Harmonica).

# Code development
- Calcs ChatGPT, Claude and Mark Jessell
- Plugin construction - Mark Jessell using QGIS Plugin Builder Plugin https://g-sherman.github.io/Qgis-Plugin-Builder/    
- IGRF calculation -  using pyIGRF https://github.com/ciaranbe/pyIGRF
- GRD Loader & Radially averaged power spectrum Fatiando a Terra crew & Mark Jessell https://www.fatiando.org/
- Example geophysics data in image above courtesy of Mauritania Govt. and USGS https://anarpam.mr/en/     
- Worming of grids uses Frank Horowitz's bsdwormer  https://bitbucket.org/fghorow/bsdwormer/
- Wavelet Transform base code - https://github.com/PyWavelets/pywt 
- Multilevel BSpline Gridding and MRVBF converted to python from SAGA code -https://saga-gis.sourceforge.io/
- Euler Deconvolution uses Felipe F. Melo and Valéria C.F. Barbosa's Reliable Euler method https://github.com/ffigura/Euler-deconvolution-python   
- Variable RTP modified from code kindly supplied by Gordon Cooper, Uni Witwatersrand, see Cooper & Cowan, Computers & Geosciences 31 (2005) 989–999   https://doi.org/10.1016/j.cageo.2005.02.005
- Low-latitude RTP (Taylor series iterative method) from Hao et al., Journal of Applied Geophysics 159 (2018) 127–134   https://doi.org/10.1016/j.jappgeo.2018.08.004
- NSTD from Cooper & Cowan, Geophysics 73 (2008) H1–H4 https://doi.org/10.1190/1.2837309; NAV-Edge from Zhang, Ravat, Marangoni & Hu, Geophysics 79 (2014) J43–J53 https://doi.org/10.1190/geo2013-0218.1
- Example radiometric data in the documentation courtesy of BUMIGEB (Bureau des Mines et de la Géologie du Burkina)



