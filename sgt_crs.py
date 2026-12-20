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
# ER Mapper projection names (NUTM29, SUTM50, MGA55, AMG54, GEODETIC ...):
# the names and codes are in calcs/ermapper_crs.py (no QGIS dependency)
# ----------------------------------------------------------------------
from .calcs.ermapper_crs import (
    custom_utm_wkt, ermapper_epsg, ermapper_names, same_definition,
)


def custom_utm_crs(projection, datum):
    """(QgsCoordinateReferenceSystem, PROJ string) for an ER Mapper UTM zone
    on a datum with no EPSG code for it (e.g. "NUTM29" on "ADINDAN"); None for
    anything else."""
    from qgis.core import QgsCoordinateReferenceSystem

    custom = custom_utm_wkt(projection, datum)
    if custom is None:
        return None
    crs = QgsCoordinateReferenceSystem.fromWkt(custom[0])
    return (crs, custom[1]) if crs.isValid() else None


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
    projection, datum = ermapper_names(layer.source().split("|")[0], srs)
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
                if not same_definition(srs, target, rf_tolerance=0.01):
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
        if not same_definition(srs, target):
            return None
    return new, projection, datum, None
