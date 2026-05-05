"""
earth.py
========
Earth orientation and geodetic coordinate utilities.

  - GMST  : Greenwich Mean Sidereal Time (IAU 1982)
  - ECI ↔ ECEF frame rotation
  - ECEF → geodetic (Bowring iterative, WGS-84)
"""

import math
from .constants import R_E, OMEGA_E, WGS84_F, J2000_UNIX


def gmst_rad(t_unix: float) -> float:
    """
    Greenwich Mean Sidereal Time [radians] from a Unix timestamp.

    Uses the IAU 1982 polynomial — accurate to ~0.1 s over ±50 years
    from J2000.

    Parameters
    ----------
    t_unix : float
        UTC time as a Unix timestamp.

    Returns
    -------
    float
        GMST in radians, in [0, 2π).
    """
    d   = (t_unix - J2000_UNIX) / 86400.0      # days from J2000
    T   = d / 36525.0                           # Julian centuries
    th0 = 24110.54841 + 8640184.812866*T + 0.093104*T**2 - 6.2e-6*T**3
    fod = t_unix % 86400.0                      # seconds elapsed today
    angle = (th0 + fod * (OMEGA_E * 86400 / (2 * math.pi))) * math.pi / 43200.0
    return angle % (2 * math.pi)


def eci_to_ecef(x: float, y: float, z: float, theta: float):
    """
    Rotate an ECI position vector into ECEF by the GMST angle.

    Parameters
    ----------
    x, y, z : float
        ECI position components (km).
    theta : float
        GMST angle (radians).

    Returns
    -------
    tuple[float, float, float]
        ECEF position (km).
    """
    c, s = math.cos(theta), math.sin(theta)
    return c*x + s*y, -s*x + c*y, z


def ecef_to_geodetic(X: float, Y: float, Z: float):
    """
    Convert ECEF Cartesian coordinates to geodetic (WGS-84).

    Uses Bowring's iterative method, which converges in 3–4 iterations
    for typical satellite altitudes.

    Parameters
    ----------
    X, Y, Z : float
        ECEF position (km).

    Returns
    -------
    tuple[float, float, float]
        (latitude °, longitude °, altitude km)
    """
    a  = R_E
    f  = WGS84_F
    b  = a * (1 - f)
    e2 = 1 - (b / a)**2

    p   = math.sqrt(X**2 + Y**2)
    lon = math.atan2(Y, X)
    lat = math.atan2(Z, p * (1 - e2))      # initial estimate

    for _ in range(8):
        sl  = math.sin(lat)
        N   = a / math.sqrt(1 - e2 * sl**2)
        lat = math.atan2(Z + e2 * N * sl, p)

    sl  = math.sin(lat)
    cl  = math.cos(lat)
    N   = a / math.sqrt(1 - e2 * sl**2)
    alt = (p / cl - N) if abs(cl) > 1e-9 else abs(Z) / abs(sl) - N * (1 - e2)

    return math.degrees(lat), math.degrees(lon), alt
