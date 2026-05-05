"""
orbit.py
========
Keplerian orbit utilities.

  - solve_kepler()      — Newton iteration for the eccentric anomaly
  - elements_to_state() — classical orbital elements → ECI state vector
"""

import math
from .constants import GM


def solve_kepler(M: float, e: float, tol: float = 1e-12) -> float:
    """
    Solve Kepler's equation  M = E − e sin E  by Newton–Raphson iteration.

    Parameters
    ----------
    M : float
        Mean anomaly (radians).
    e : float
        Orbital eccentricity.
    tol : float
        Convergence tolerance on ΔE.

    Returns
    -------
    float
        Eccentric anomaly E (radians).
    """
    E = M
    for _ in range(100):
        dE = (M - E + e * math.sin(E)) / (1.0 - e * math.cos(E))
        E += dE
        if abs(dE) < tol:
            break
    return E


def elements_to_state(
    a: float,
    e: float,
    inc_deg: float,
    raan_deg: float,
    argp_deg: float,
    M0_deg: float,
) -> list:
    """
    Convert classical orbital elements to an ECI state vector.

    Parameters
    ----------
    a : float
        Semi-major axis (km).
    e : float
        Eccentricity.
    inc_deg : float
        Inclination (degrees).
    raan_deg : float
        Right ascension of the ascending node (degrees).
    argp_deg : float
        Argument of perigee (degrees).
    M0_deg : float
        Mean anomaly at epoch (degrees).

    Returns
    -------
    list[float]
        [x, y, z, vx, vy, vz] in ECI (km, km s⁻¹).

    Reference
    ---------
    Vallado (2013) eq. 2-22 (perifocal → ECI rotation matrix).
    """
    M  = math.radians(M0_deg) % (2 * math.pi)
    EA = solve_kepler(M, e)

    nu = math.atan2(
        math.sqrt(1 - e**2) * math.sin(EA),
        math.cos(EA) - e,
    )

    r = a * (1 - e * math.cos(EA))
    p = a * (1 - e**2)
    h = math.sqrt(GM * p)

    # Position and velocity in the perifocal (PQW) frame
    Px, Py = r * math.cos(nu), r * math.sin(nu)
    Vx     = -GM / h * math.sin(nu)
    Vy     =  GM / h * (e + math.cos(nu))

    # Rotation angles
    i  = math.radians(inc_deg)
    o  = math.radians(raan_deg)
    w  = math.radians(argp_deg)
    cO, sO = math.cos(o), math.sin(o)
    ci, si = math.cos(i), math.sin(i)
    cw, sw = math.cos(w), math.sin(w)

    # Perifocal → ECI rotation matrix (columns: P̂, Q̂)
    R = [
        [ cO*cw - sO*sw*ci,  -cO*sw - sO*cw*ci ],
        [ sO*cw + cO*sw*ci,  -sO*sw + cO*cw*ci ],
        [ sw*si,               cw*si             ],
    ]

    def rot(px, py):
        return [R[row][0]*px + R[row][1]*py for row in range(3)]

    pos = rot(Px, Py)
    vel = rot(Vx, Vy)
    return pos + vel
