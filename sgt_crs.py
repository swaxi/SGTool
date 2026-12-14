# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
"""
Whether a QGIS coordinate reference system is in degrees.

QgsCoordinateReferenceSystem.isGeographic() is False for some lat/long grids
QGIS reads without an EPSG code (for example an ER Mapper .ers grid with
Projection "GEODETIC" and CoordinateType LATLONG), although their map units
are degrees. Treated as projected, their cell sizes in degrees would be used as
metres (relief shading, continuation heights, wavelength checks ...).
"""

from qgis.core import Qgis


def _degrees_unit():
    try:
        return Qgis.DistanceUnit.Degrees  # QGIS 3.30+
    except AttributeError:
        from qgis.core import QgsUnitTypes

        return QgsUnitTypes.DistanceDegrees


def crs_id(crs):
    """A QGIS CRS as text other code can use: 'EPSG:nnnn' when it has an EPSG
    code, else its WKT (e.g. a custom CRS such as Adindan / UTM zone 29N);
    '' if it is not valid."""
    if not crs.isValid():
        return ""
    authid = crs.authid()
    if authid.upper().startswith("EPSG:"):
        return authid
    return crs.toWkt()


def is_geographic(crs):
    """True if crs is geographic or its map units are degrees."""
    if crs.isGeographic():
        return True
    try:
        return crs.isValid() and crs.mapUnits() == _degrees_unit()
    except Exception:
        return False


# ----------------------------------------------------------------------
# ER Mapper projection names (NUTM29, SUTM50, MGA55, AMG54, GEODETIC ...)
#
# GDAL reads these from an .ers header with the right projection
# parameters but with no EPSG code, so QGIS shows the CRS as "NUTM29" and
# SGTool can't identify it. ermapper_crs_fix() finds the EPSG equivalent.
# ----------------------------------------------------------------------
import re

# normalised datum name (upper case, letters and digits only) -> datum key;
# ER Mapper's names and the names GDAL gives the datums in WKT
_DATUM_ALIASES = {
    "WGS84": "WGS84", "WGS1984": "WGS84",
    "WGS72": "WGS72", "WGS72DOD": "WGS72", "WGS1972": "WGS72",
    "NAD27": "NAD27", "NORTHAMERICANDATUM1927": "NAD27",
    "NAD83": "NAD83", "NORTHAMERICANDATUM1983": "NAD83",
    "ED50": "ED50", "EUROPEAN1950": "ED50", "EUROPEANDATUM1950": "ED50",
    "ETRS89": "ETRS89", "EUROPEANTERRESTRIALREFERENCESYSTEM1989": "ETRS89",
    "GDA94": "GDA94", "GEOCENTRICDATUMOFAUSTRALIA1994": "GDA94",
    "GEOCENTRICDATUMOFAUSTRALIA": "GDA94",
    "GDA2020": "GDA2020", "GEOCENTRICDATUMOFAUSTRALIA2020": "GDA2020",
    "AGD66": "AGD66", "AUSTRALIANGEODETICDATUM1966": "AGD66",
    "AGD84": "AGD84", "AUSTRALIANGEODETICDATUM1984": "AGD84",
    "SAD69": "SAD69", "SOUTHAMERICANDATUM1969": "SAD69",
    "ARC1960": "ARC1960",
    "ADINDAN": "ADINDAN",
}

# datum -> (EPSG of zone 0 north, EPSG of zone 0 south, first zone, last zone)
# for its UTM zones (EPSG = base + zone); None where EPSG has no such series
_UTM_BASES = {
    "WGS84": (32600, 32700, 1, 60),
    "WGS72": (32200, 32300, 1, 60),
    "NAD27": (26700, None, 1, 22),
    "NAD83": (26900, None, 1, 23),
    "ED50": (23000, None, 28, 38),
    "ETRS89": (25800, None, 28, 38),
    "GDA94": (None, 28300, 46, 59),  # MGA zones are UTM zones on GDA94
    "GDA2020": (None, 7800, 46, 59),
    "SAD69": (29150, 29170, 17, 25),
    "ARC1960": (21060, 21000, 35, 37),
    "ADINDAN": (20100, None, 35, 38),
}

# datum -> EPSG of its geographic (lat/long) CRS, for Projection "GEODETIC"
_GEOGRAPHIC = {
    "WGS84": 4326, "WGS72": 4322, "NAD27": 4267, "NAD83": 4269, "ED50": 4230,
    "ETRS89": 4258, "GDA94": 4283, "GDA2020": 7844, "AGD66": 4202,
    "AGD84": 4203, "SAD69": 4618, "ARC1960": 4210, "ADINDAN": 4201,
}

# datums whose UTM zones in a region have no EPSG code: the PROJ ellipsoid and
# datum shift to WGS84 to use instead (Adindan: the parameters for West
# Africa, EPSG transformation 1101, Burkina Faso)
# (name, datum name, PROJ parameters). The datum must not be named just
# "Adindan": GDAL would then write EPSG's Adindan datum, with its default
# shift (-166,-15,204), to a GeoTIFF instead of the one given here.
_CUSTOM_DATUMS = {
    "ADINDAN": ("Adindan", "Adindan_Burkina_Faso",
                "+ellps=clrk80 +towgs84=-118,-14,218,0,0,0,0"),
}

_ERM_NAME = re.compile(r"^(?:[NS]UTM\d{1,2}|MGA\d{2}|AMG\d{2})$")


def _norm(text):
    return re.sub(r"[^A-Z0-9]", "", (text or "").upper())


def ermapper_epsg(projection, datum):
    """EPSG code for an ER Mapper projection and datum, e.g. ("NUTM29",
    "WGS84") -> 32629, ("MGA55", "GDA94") -> 28355, ("GEODETIC", "GDA94")
    -> 4283; None if the pair is not one SGTool knows."""
    proj = _norm(projection)
    key = _DATUM_ALIASES.get(_norm(datum))

    m = re.fullmatch(r"([NS])UTM(\d{1,2})", proj)
    if m and key in _UTM_BASES:
        zone = int(m.group(2))
        north, south, first, last = _UTM_BASES[key]
        base = north if m.group(1) == "N" else south
        if base is not None and first <= zone <= last:
            return base + zone
        return None

    m = re.fullmatch(r"MGA(\d{2})", proj)  # Map Grid of Australia
    if m and key in (None, "GDA94", "GDA2020") and 46 <= int(m.group(1)) <= 59:
        return (7800 if key == "GDA2020" else 28300) + int(m.group(1))

    m = re.fullmatch(r"AMG(\d{2})", proj)  # Australian Map Grid
    if m and key in (None, "AGD66", "AGD84") and 48 <= int(m.group(1)) <= 58:
        return (20300 if key == "AGD84" else 20200) + int(m.group(1))

    if proj in ("GEODETIC", "LATLONG", "GEOGRAPHIC") and key in _GEOGRAPHIC:
        return _GEOGRAPHIC[key]
    return None


def _ermapper_names(layer, srs):
    """(projection, datum) an ER Mapper CRS was read from: the header of an
    .ers grid, or else the name of a CRS that kept an ER Mapper projection
    name (e.g. a grid converted from an .ers file). (None, None) otherwise."""
    from osgeo import gdal

    path = layer.source().split("|")[0]
    try:
        ds = gdal.Open(path)
        ers = (ds.GetMetadata("ERS") or {}) if ds is not None else {}
        ds = None
    except Exception:
        ers = {}
    if ers.get("PROJ"):
        return ers["PROJ"], ers.get("DATUM")
    if srs is not None:
        name = srs.GetAttrValue("PROJCS") or ""
        if _ERM_NAME.match(_norm(name)):
            return name, srs.GetAttrValue("DATUM")
    return None, None


def _same_definition(a, b, rf_tolerance=1e-6):
    """True if two osr SpatialReferences have the same kind, ellipsoid and
    projection parameters: guards against a wrong guess of the EPSG code."""
    from osgeo import osr

    if bool(a.IsGeographic()) != bool(b.IsGeographic()):
        return False
    if abs(a.GetSemiMajor() - b.GetSemiMajor()) > 1e-3:
        return False
    if abs(a.GetInvFlattening() - b.GetInvFlattening()) > rf_tolerance:
        return False
    if a.IsProjected():
        for parm in (osr.SRS_PP_CENTRAL_MERIDIAN, osr.SRS_PP_LATITUDE_OF_ORIGIN,
                     osr.SRS_PP_SCALE_FACTOR, osr.SRS_PP_FALSE_EASTING,
                     osr.SRS_PP_FALSE_NORTHING):
            if abs(a.GetProjParm(parm, 0.0) - b.GetProjParm(parm, 0.0)) > 1e-6:
                return False
    return True


def custom_utm_crs(projection, datum):
    """(QgsCoordinateReferenceSystem, PROJ string) for an ER Mapper UTM zone
    on a datum in _CUSTOM_DATUMS (e.g. "NUTM29" on "ADINDAN"), which has no
    EPSG code; None for anything else."""
    from osgeo import osr
    from qgis.core import QgsCoordinateReferenceSystem

    m = re.fullmatch(r"([NS])UTM(\d{1,2})", _norm(projection))
    custom = _CUSTOM_DATUMS.get(_norm(datum))
    if not m or custom is None or not 1 <= int(m.group(2)) <= 60:
        return None
    name, datum_name, params = custom
    hemisphere, zone = m.group(1), int(m.group(2))
    proj4 = (f"+proj=utm +zone={zone}{' +south' if hemisphere == 'S' else ''} "
             f"{params} +units=m +no_defs")
    srs = osr.SpatialReference()
    if srs.ImportFromProj4(proj4) != 0:
        return None
    srs.SetProjCS(f"{name} / UTM zone {zone}{hemisphere}")  # shown in QGIS
    srs.SetAttrValue("PROJCS|GEOGCS", name)
    srs.SetAttrValue("PROJCS|GEOGCS|DATUM", datum_name)
    crs = QgsCoordinateReferenceSystem.fromWkt(srs.ExportToWkt())
    return (crs, proj4) if crs.isValid() else None


def ermapper_crs_fix(layer):
    """For a raster layer whose CRS is an ER Mapper projection QGIS read
    without an EPSG code (e.g. "NUTM29", WGS84), return
    (QgsCoordinateReferenceSystem, projection, datum, PROJ string or None):
    the EPSG equivalent, or for a UTM zone on a datum with no EPSG code for it
    (e.g. NUTM29 on ADINDAN) a custom CRS with that datum's ellipsoid and
    shift to WGS84 (the PROJ string). None if the layer already has an EPSG
    code or no equivalent is found. The grid file itself is not touched."""
    from osgeo import osr
    from qgis.core import QgsCoordinateReferenceSystem

    crs = layer.crs()
    if crs.isValid() and crs.authid().upper().startswith("EPSG:"):
        return None
    srs = None
    if crs.isValid():
        srs = osr.SpatialReference()
        if srs.ImportFromWkt(crs.toWkt()) != 0:
            srs = None
    projection, datum = _ermapper_names(layer, srs)
    if not projection:
        return None

    code = ermapper_epsg(projection, datum)
    if code is None:
        custom = custom_utm_crs(projection, datum)
        if custom is not None:
            new, proj4 = custom
            if srs is not None:
                target = osr.SpatialReference()
                target.ImportFromWkt(new.toWkt())
                # ER Mapper's Clarke 1880 differs from PROJ's clrk80 in the
                # 4th decimal of the inverse flattening
                if not _same_definition(srs, target, rf_tolerance=0.01):
                    return None
            return new, projection, datum, proj4
    if code is None and srs is not None:
        # a projection or datum not in the tables: the best EPSG match
        # GDAL finds for the definition it read
        try:
            matches = srs.FindMatches()
        except Exception:
            matches = []
        if matches and matches[0][1] >= 70 and matches[0][0].GetAuthorityName(None) == "EPSG":
            code = int(matches[0][0].GetAuthorityCode(None))
    if code is None:
        return None

    new = QgsCoordinateReferenceSystem(f"EPSG:{code}")
    if not new.isValid():
        return None
    if srs is not None:
        target = osr.SpatialReference()
        target.ImportFromEPSG(code)
        if not _same_definition(srs, target):
            return None
    return new, projection, datum, None
