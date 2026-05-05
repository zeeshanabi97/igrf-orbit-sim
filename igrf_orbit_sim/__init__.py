"""
igrf_orbit_sim
==============
Satellite orbit simulator: EGM96 J2-J6 gravity, RK4 integration,
IGRF-14 dipole magnetic field, IAU 1982 GMST, CIRA-72 drag.

Quick start
-----------
>>> from igrf_orbit_sim import run_simulation
>>> results = run_simulation(h_perigee=400, h_apogee=400, inc=51.6, n_orbits=3)
"""

from .simulation import run_simulation, CSV_COLUMNS
from .igrf       import interp_igrf, dipole_field, geomag_pole_location
from .earth      import gmst_rad, eci_to_ecef, ecef_to_geodetic
from .gravity    import gravity_eci
from .drag       import atmo_density, drag_accel
from .orbit      import solve_kepler, elements_to_state
from .integrator import rk4_step, eom

__all__ = [
    "run_simulation",
    "CSV_COLUMNS",
    "interp_igrf",
    "dipole_field",
    "geomag_pole_location",
    "gmst_rad",
    "eci_to_ecef",
    "ecef_to_geodetic",
    "gravity_eci",
    "atmo_density",
    "drag_accel",
    "solve_kepler",
    "elements_to_state",
    "rk4_step",
    "eom",
]
