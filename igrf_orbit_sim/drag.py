"""
drag.py
=======
Atmospheric density (CIRA-72 exponential model) and aerodynamic
drag acceleration in the ECI frame.

The atmosphere is assumed to co-rotate rigidly with the Earth, so the
relative velocity between satellite and air accounts for Earth's spin.
"""

import math
from .constants import OMEGA_E, ATMO_LAYERS


def atmo_density(alt_km: float) -> float:
    """
    CIRA-72 exponential atmosphere density [kg m⁻³].

    Parameters
    ----------
    alt_km : float
        Geodetic altitude (km). Clamped to 0 km minimum.

    Returns
    -------
    float
        Density in kg m⁻³.
    """
    h = max(0.0, alt_km)
    for h0, h1, rho0, H in ATMO_LAYERS:
        if h0 <= h < h1:
            return rho0 * math.exp(-(h - h0) / H)
    # Above 1000 km — extrapolate last layer
    return 3.019e-15 * math.exp(-(h - 1000.0) / 268.0)


def drag_accel(
    x: float, y: float, z: float,
    vx: float, vy: float, vz: float,
    CD: float, A_m2: float, mass_kg: float,
):
    """
    Aerodynamic drag acceleration in ECI [km s⁻²].

    The co-rotating atmospheric velocity is subtracted from the
    satellite velocity to get the relative (wind-relative) velocity.

    Unit conversions applied internally:
      rho [kg m⁻³] → [kg km⁻³]  ×  1e-9
      A   [m²]     → [km²]       ×  1e-6

    Parameters
    ----------
    x, y, z : float
        ECI position (km).
    vx, vy, vz : float
        ECI velocity (km s⁻¹).
    CD : float
        Drag coefficient (dimensionless).
    A_m2 : float
        Satellite cross-section area (m²).
    mass_kg : float
        Satellite mass (kg).

    Returns
    -------
    tuple[float, float, float]
        Drag acceleration (ax, ay, az) in km s⁻².
        Returns (0, 0, 0) if density is negligible.
    """
    r   = math.sqrt(x**2 + y**2 + z**2)
    alt = r - 6371.0          # approximate geodetic altitude for density

    rho = atmo_density(alt)
    if rho < 1e-21:
        return 0.0, 0.0, 0.0

    # Atmospheric velocity in ECI (co-rotating with Earth)
    va_x = -OMEGA_E * y
    va_y =  OMEGA_E * x
    va_z =  0.0

    # Satellite velocity relative to the atmosphere
    dvx = vx - va_x
    dvy = vy - va_y
    dvz = vz - va_z
    dv  = math.sqrt(dvx**2 + dvy**2 + dvz**2)

    if dv < 1e-12:
        return 0.0, 0.0, 0.0

    # Drag force per unit mass:  F/m = -½ CD (A/m) ρ |Δv| Δv
    # All quantities converted to km-based units
    coeff = -0.5 * CD * (A_m2 * 1e-6 / mass_kg) * (rho * 1e-9) * dv
    return coeff * dvx, coeff * dvy, coeff * dvz
