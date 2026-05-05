"""
gravity.py
==========
Gravitational acceleration from EGM96 zonal harmonics J2–J6.

The potential is evaluated in ECI coordinates using geocentric latitude
(sin φ = z/r). Because zonal harmonics are axially symmetric, no ECEF
frame rotation is required.

Reference: Vallado (2013) eq. 8-36 / Montenbruck & Gill (2001) §3.2.
"""

import math
from .constants import GM, R_E, ZONAL_J


def gravity_eci(x: float, y: float, z: float):
    """
    Compute gravitational acceleration in ECI [km s⁻²].

    Includes the Keplerian (point-mass) term plus J2–J6 zonal
    perturbations expressed as Legendre polynomials in sin(geocentric lat).

    Parameters
    ----------
    x, y, z : float
        ECI position (km).

    Returns
    -------
    tuple[float, float, float]
        Acceleration (ax, ay, az) in km s⁻².
    """
    r2 = x**2 + y**2 + z**2
    r  = math.sqrt(r2)

    # ── Keplerian term ────────────────────────────────────────────────────────
    f0 = -GM / (r2 * r)
    ax, ay, az = f0*x, f0*y, f0*z

    # ── Zonal harmonics J2–J6 ─────────────────────────────────────────────────
    s  = z / r          # sin(geocentric latitude)
    s2 = s**2

    # Legendre polynomials P_n(sin φ)
    P = [0.0] * 7
    P[2] = 0.5  * (3*s2 - 1)
    P[3] = 0.5  * s * (5*s2 - 3)
    P[4] = 0.125 * (35*s2**2 - 30*s2 + 3)
    P[5] = 0.125 * s * (63*s2**2 - 70*s2 + 15)
    P[6] = (1/16.0) * (231*s2**3 - 315*s2**2 + 105*s2 - 5)

    # dP_n / d(sin φ)
    dP = [0.0] * 7
    dP[2] = 3*s
    dP[3] = 0.5  * (15*s2 - 3)
    dP[4] = 0.125 * (140*s2*s - 60*s)
    dP[5] = 0.125 * (315*s2**2 - 210*s2 + 15)
    dP[6] = (1/16.0) * (1386*s2**2*s - 1260*s2*s + 210*s)

    for n in range(2, 7):
        Jn  = ZONAL_J[n]
        rRn = (R_E / r) ** n
        fac = GM * Jn * rRn / r2

        # Equatorial (x, y) perturbation — same direction as projected position
        f_h = fac * (n + 1) * P[n]
        # Polar (z) perturbation — combines radial + latitudinal terms
        f_v = fac * ((n + 1) * P[n] * s - dP[n])

        ax -= f_h * x / r
        ay -= f_h * y / r
        az -= f_v / r

    return ax, ay, az
