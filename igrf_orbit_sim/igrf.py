"""
igrf.py
=======
IGRF-14 geocentric dipole (degree-1) magnetic field model.

Provides:
  - interp_igrf()        — linear interpolation of Gauss coefficients
  - dipole_field()       — field vector in spherical, NED, and ECEF frames
  - geomag_pole_location() — latitude/longitude of the geomagnetic north pole
"""

import math
from .constants import IGRF14, R_IGRF


def interp_igrf(year: float) -> dict:
    """
    Linearly interpolate IGRF-14 degree-1 coefficients to a given year.

    Parameters
    ----------
    year : float
        Decimal year (e.g. 2024.5). Clamped to [1900, 2025].

    Returns
    -------
    dict
        {'g10': float, 'g11': float, 'h11': float}  in nT.
    """
    epochs = sorted(IGRF14)

    if year <= epochs[0]:
        return dict(IGRF14[epochs[0]])
    if year >= epochs[-1]:
        return dict(IGRF14[epochs[-1]])

    for i in range(len(epochs) - 1):
        y0, y1 = epochs[i], epochs[i + 1]
        if y0 <= year <= y1:
            t  = (year - y0) / (y1 - y0)
            a, b = IGRF14[y0], IGRF14[y1]
            return {k: a[k] + t * (b[k] - a[k]) for k in a}


def dipole_field(coeffs: dict, r_km: float, lat_deg: float, lon_deg: float) -> dict:
    """
    Evaluate the IGRF-14 dipole field at a given position.

    Parameters
    ----------
    coeffs : dict
        Gauss coefficients from interp_igrf() — {'g10', 'g11', 'h11'}.
    r_km : float
        Geocentric radius (km).
    lat_deg : float
        Geodetic latitude (degrees).
    lon_deg : float
        Longitude (degrees).

    Returns
    -------
    dict with keys:
        Br, Bth, Bphi   — spherical geocentric components (nT)
        Bn, Be, Bd      — NED components (nT)
        Bx, By, Bz      — ECEF components (nT)
        Bmag            — total intensity (nT)
        inc             — magnetic inclination (degrees, + downward)
        dec             — magnetic declination (degrees, + eastward)
    """
    g10, g11, h11 = coeffs['g10'], coeffs['g11'], coeffs['h11']

    r    = r_km / R_IGRF
    rr3  = r**-3
    th   = math.radians(90.0 - lat_deg)     # geocentric colatitude
    phi  = math.radians(lon_deg)

    sT, cT = math.sin(th), math.cos(th)
    sP, cP = math.sin(phi), math.cos(phi)

    # Spherical geocentric components
    Br     = -2 * rr3 * (g10*cT + (g11*cP + h11*sP)*sT)
    Btheta =      rr3 * (g10*sT - (g11*cP + h11*sP)*cT)
    Bphi   =      rr3 * (-g11*sP + h11*cP)

    # NED (North–East–Down)
    Bn = -Btheta
    Be =  Bphi
    Bd = -Br

    # ECEF
    Bx = sT*cP*Br + cT*cP*Btheta - sP*Bphi
    By = sT*sP*Br + cT*sP*Btheta + cP*Bphi
    Bz = cT*Br    - sT*Btheta

    Bmag = math.sqrt(Bn**2 + Be**2 + Bd**2)
    Bh   = math.sqrt(Bn**2 + Be**2)
    inc  = math.degrees(math.atan2(Bd, Bh))
    dec  = math.degrees(math.atan2(Be, Bn))

    return dict(
        Br=Br, Bth=Btheta, Bphi=Bphi,
        Bn=Bn, Be=Be, Bd=Bd,
        Bx=Bx, By=By, Bz=Bz,
        Bmag=Bmag, inc=inc, dec=dec,
    )


def geomag_pole_location(coeffs: dict) -> tuple:
    """
    Return the geodetic location of the geomagnetic north pole.

    Parameters
    ----------
    coeffs : dict
        Gauss coefficients from interp_igrf().

    Returns
    -------
    tuple[float, float]
        (latitude °N, longitude °E)
    """
    g10, g11, h11 = coeffs['g10'], coeffs['g11'], coeffs['h11']
    m   = math.sqrt(g10**2 + g11**2 + h11**2)
    lat = 90.0 - math.degrees(math.acos(-g10 / m))
    lon = math.degrees(math.atan2(h11, g11))
    return lat, lon
