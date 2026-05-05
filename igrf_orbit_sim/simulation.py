"""
simulation.py
=============
Top-level simulation loop.

Propagates a satellite orbit using RK4 + EGM96 J2-J6 gravity, converts
ECI positions to geodetic at each output sample, evaluates the IGRF-14
dipole field, and writes all results to a CSV file.
"""

import csv
import math
from datetime import datetime, timezone

from .constants   import GM, R_E, J2000_UNIX
from .orbit       import elements_to_state
from .integrator  import rk4_step
from .earth       import gmst_rad, eci_to_ecef, ecef_to_geodetic
from .igrf        import interp_igrf, dipole_field, geomag_pole_location


# CSV column order — also used by the plotting module
CSV_COLUMNS = [
    "idx", "t_s", "t_unix", "orbit",
    "lat_deg", "lon_deg", "alt_km", "r_km",
    "X_ecef_km", "Y_ecef_km", "Z_ecef_km",
    "x_eci_km",  "y_eci_km",  "z_eci_km",
    "vx_eci_kms","vy_eci_kms","vz_eci_kms",
    "v_kms", "gmst_deg",
    "Br_nT", "Btheta_nT", "Bphi_nT",
    "Bn_nT", "Be_nT", "Bd_nT",
    "Bx_nT", "By_nT", "Bz_nT",
    "Bmag_nT", "inc_deg", "dec_deg",
]


def run_simulation(
    year        : float = 2025.0,
    h_perigee   : float = 400.0,
    h_apogee    : float = 400.0,
    inc         : float = 51.6,
    raan        : float = 0.0,
    argp        : float = 0.0,
    M0          : float = 0.0,
    sample_rate : float = 1.0,
    dt          : float = 1.0,
    n_orbits    : float = 3.0,
    output_csv  : str   = "igrf_orbit_sim.csv",
    use_drag    : bool  = False,
    CD          : float = 2.2,
    area_m2     : float = 10.0,
    mass_kg     : float = 500.0,
    t0_unix     : float | None = None,
    verbose     : bool  = True,
) -> list:
    """
    Run the orbit simulation and write results to a CSV file.

    Parameters
    ----------
    year        : IGRF epoch (decimal year, 1900–2025)
    h_perigee   : Perigee altitude (km)
    h_apogee    : Apogee altitude (km)
    inc         : Inclination (degrees)
    raan        : Right ascension of ascending node (degrees)
    argp        : Argument of perigee (degrees)
    M0          : Mean anomaly at epoch (degrees)
    sample_rate : Output cadence (Hz)
    dt          : RK4 timestep (s) — use 1 s for LEO, 10 s for GEO/Molniya
    n_orbits    : Number of complete orbits to propagate
    output_csv  : Path for the output CSV file
    use_drag    : Enable CIRA-72 atmospheric drag
    CD          : Drag coefficient
    area_m2     : Satellite cross-section area (m²)
    mass_kg     : Satellite mass (kg)
    t0_unix     : Start epoch as Unix timestamp (default: 2020-01-01 UTC)
    verbose     : Print progress to stdout

    Returns
    -------
    list[dict]
        One dict per output sample with keys:
        t, lat, lon, alt, Bmag, Bn, Be, Bd, inc.
    """
    if t0_unix is None:
        t0_unix = J2000_UNIX + 7305.0 * 86400   # 2020-01-01 00:00 UTC

    # ── Orbit geometry ────────────────────────────────────────────────────────
    a = R_E + 0.5 * (h_perigee + h_apogee)
    e = (h_apogee - h_perigee) / (2*R_E + h_apogee + h_perigee)
    T = 2 * math.pi * math.sqrt(a**3 / GM)      # Keplerian period (s)

    # ── IGRF coefficients ─────────────────────────────────────────────────────
    coeffs                 = interp_igrf(year)
    pole_lat, pole_lon     = geomag_pole_location(coeffs)

    # ── Initial state and integration parameters ──────────────────────────────
    state       = elements_to_state(a, e, inc, raan, argp, M0)
    drag_params = (CD, area_m2, mass_kg) if use_drag else None

    dt_out  = 1.0 / sample_rate
    t_total = n_orbits * T
    n_out   = int(t_total * sample_rate) + 1

    if verbose:
        _print_header(
            year, pole_lat, pole_lon, h_perigee, h_apogee, inc, e,
            a, T, raan, argp, M0, t0_unix, dt, use_drag, CD, area_m2,
            mass_kg, sample_rate, n_orbits, n_out, output_csv,
        )

    # ── Main loop ─────────────────────────────────────────────────────────────
    results   = []
    report_ev = max(1, n_out // 25)

    with open(output_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(CSV_COLUMNS)

        t_sim    = 0.0
        next_out = 0.0
        idx      = 0
        orbit    = 0
        prev_sgn = 1 if state[2] >= 0 else -1

        while t_sim <= t_total + dt + 1e-6:

            # ── Output sample ─────────────────────────────────────────────────
            if t_sim >= next_out - 1e-9 and idx <= n_out:
                t_unix = t0_unix + t_sim
                theta  = gmst_rad(t_unix)
                x, y, z, vx, vy, vz = state

                r              = math.sqrt(x**2 + y**2 + z**2)
                v              = math.sqrt(vx**2 + vy**2 + vz**2)
                Xe, Ye, Ze     = eci_to_ecef(x, y, z, theta)
                lat, lon, alt  = ecef_to_geodetic(Xe, Ye, Ze)
                B              = dipole_field(coeffs, r, lat, lon)

                writer.writerow([
                    idx,
                    f"{t_sim:.3f}",     f"{t_unix:.3f}",    orbit,
                    f"{lat:.6f}",       f"{lon:.6f}",        f"{alt:.4f}",    f"{r:.4f}",
                    f"{Xe:.4f}",        f"{Ye:.4f}",         f"{Ze:.4f}",
                    f"{x:.4f}",         f"{y:.4f}",          f"{z:.4f}",
                    f"{vx:.6f}",        f"{vy:.6f}",         f"{vz:.6f}",
                    f"{v:.5f}",         f"{math.degrees(theta) % 360:.5f}",
                    f"{B['Br']:.4f}",   f"{B['Bth']:.4f}",   f"{B['Bphi']:.4f}",
                    f"{B['Bn']:.4f}",   f"{B['Be']:.4f}",    f"{B['Bd']:.4f}",
                    f"{B['Bx']:.4f}",   f"{B['By']:.4f}",    f"{B['Bz']:.4f}",
                    f"{B['Bmag']:.4f}", f"{B['inc']:.5f}",   f"{B['dec']:.5f}",
                ])

                results.append(dict(
                    t=t_sim, lat=lat, lon=lon, alt=alt,
                    Bmag=B['Bmag'], Bn=B['Bn'], Be=B['Be'], Bd=B['Bd'],
                    inc=B['inc'],
                ))

                if verbose and idx % report_ev == 0:
                    print(
                        f"  [{100*idx/n_out:5.1f}%]  t={t_sim/60:8.2f} min  "
                        f"lat={lat:+7.3f}°  lon={lon:+8.3f}°  "
                        f"alt={alt:8.2f} km  |B|={B['Bmag']:8.2f} nT  orbit#{orbit}"
                    )

                idx      += 1
                next_out  = idx * dt_out

            if idx > n_out:
                break

            # ── RK4 step ──────────────────────────────────────────────────────
            step  = min(dt, t_total + dt - t_sim + 1e-6)
            state = rk4_step(state, step, drag_params)
            t_sim += step

            # Track northward equatorial crossings as orbit counter
            sgn = 1 if state[2] >= 0 else -1
            if sgn > prev_sgn:
                orbit += 1
            prev_sgn = sgn

    if verbose:
        _print_summary(results, output_csv)

    return results


# ── Internal helpers ───────────────────────────────────────────────────────────

def _print_header(
    year, pole_lat, pole_lon, h_peri, h_apo, inc, e,
    a, T, raan, argp, M0, t0_unix, dt, use_drag,
    CD, area, mass, sample_rate, n_orbits, n_out, output_csv,
):
    from datetime import datetime, timezone
    print("=" * 65)
    print("  EGM96 J2-J6  ×  RK4  ×  IGRF-14 Dipole  ×  GMST rotation")
    print("=" * 65)
    print(f"  Epoch              : {year}  →  geomag pole {pole_lat:.2f}°N {pole_lon:.2f}°E")
    print(f"  Orbit              : {h_peri:.0f}×{h_apo:.0f} km  i={inc:.1f}°  e={e:.5f}")
    print(f"  Semi-major axis    : {a:.3f} km")
    print(f"  Keplerian period   : {T/60:.4f} min  ({T:.1f} s)")
    print(f"  RAAN / argp / M0   : {raan:.1f}° / {argp:.1f}° / {M0:.1f}°")
    print(f"  t0 epoch           : {datetime.fromtimestamp(t0_unix, tz=timezone.utc):%Y-%m-%d %H:%M:%S} UTC")
    print(f"  Gravity            : EGM96 J2-J6 (RK4 dt={dt} s)")
    if use_drag:
        print(f"  Drag               : ON   CD={CD:.2f}  A={area:.1f} m²  m={mass:.1f} kg")
    else:
        print(f"  Drag               : OFF")
    print(f"  Output             : {sample_rate} Hz × {n_orbits} orbits → {n_out:,} samples → {output_csv}")
    print("=" * 65)


def _print_summary(results, output_csv):
    Bm = [r['Bmag'] for r in results]
    al = [r['alt']  for r in results]
    print("=" * 65)
    print(f"  Written {len(results):,} samples → '{output_csv}'")
    if Bm:
        print(f"  |B|  min/mean/max : {min(Bm):.1f} / {sum(Bm)/len(Bm):.1f} / {max(Bm):.1f} nT")
    if al:
        print(f"  Alt  min/mean/max : {min(al):.1f} / {sum(al)/len(al):.1f} / {max(al):.1f} km")
    print("=" * 65)
