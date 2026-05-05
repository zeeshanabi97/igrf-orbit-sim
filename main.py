#!/usr/bin/env python3
"""
main.py
=======
Command-line interface for igrf_orbit_sim.

Usage
-----
    python main.py                          # ISS-like defaults
    python main.py --help

    # Molniya orbit, 2 orbits, drag on, with plot
    python main.py \\
        --h-perigee 1000 --h-apogee 39000 \\
        --inc 63.4 --argp 270 --year 2020 \\
        --sample-rate 0.1 --dt 10 --n-orbits 2 \\
        --drag --output molniya.csv --plot
"""

import argparse
from igrf_orbit_sim.simulation import run_simulation


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Satellite orbit simulator: EGM96 J2-J6 + RK4 + IGRF-14 dipole + GMST.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # ── Epoch & magnetic model ────────────────────────────────────────────────
    p.add_argument("--year",        type=float, default=2025.0,
                   help="IGRF epoch (decimal year, 1900–2025)")

    # ── Orbital elements ──────────────────────────────────────────────────────
    p.add_argument("--h-perigee",   type=float, default=400.0,
                   help="Perigee altitude (km)")
    p.add_argument("--h-apogee",    type=float, default=400.0,
                   help="Apogee altitude (km)")
    p.add_argument("--inc",         type=float, default=51.6,
                   help="Inclination (degrees)")
    p.add_argument("--raan",        type=float, default=0.0,
                   help="Right ascension of ascending node (degrees)")
    p.add_argument("--argp",        type=float, default=0.0,
                   help="Argument of perigee (degrees)")
    p.add_argument("--M0",          type=float, default=0.0,
                   help="Mean anomaly at epoch (degrees)")

    # ── Integration ───────────────────────────────────────────────────────────
    p.add_argument("--sample-rate", type=float, default=1.0,
                   help="Output cadence (Hz)")
    p.add_argument("--dt",          type=float, default=1.0,
                   help="RK4 timestep (s) — use 1 for LEO, 10 for GEO/Molniya")
    p.add_argument("--n-orbits",    type=float, default=3.0,
                   help="Number of orbits to simulate")
    p.add_argument("--t0-unix",     type=float, default=None,
                   help="Start epoch as Unix timestamp (default: 2020-01-01 UTC)")

    # ── Output ────────────────────────────────────────────────────────────────
    p.add_argument("--output",      type=str,   default="igrf_orbit_sim.csv",
                   help="Output CSV file path")
    p.add_argument("--plot",        action="store_true",
                   help="Generate and save a diagnostic plot (requires matplotlib)")
    p.add_argument("--quiet",       action="store_true",
                   help="Suppress progress output")

    # ── Drag ──────────────────────────────────────────────────────────────────
    p.add_argument("--drag",        action="store_true",
                   help="Enable CIRA-72 atmospheric drag")
    p.add_argument("--CD",          type=float, default=2.2,
                   help="Drag coefficient")
    p.add_argument("--area",        type=float, default=10.0,
                   help="Satellite cross-section area (m²)")
    p.add_argument("--mass",        type=float, default=500.0,
                   help="Satellite mass (kg)")

    return p


def main():
    args    = build_parser().parse_args()
    results = run_simulation(
        year        = args.year,
        h_perigee   = args.h_perigee,
        h_apogee    = args.h_apogee,
        inc         = args.inc,
        raan        = args.raan,
        argp        = args.argp,
        M0          = args.M0,
        sample_rate = args.sample_rate,
        dt          = args.dt,
        n_orbits    = args.n_orbits,
        output_csv  = args.output,
        use_drag    = args.drag,
        CD          = args.CD,
        area_m2     = args.area,
        mass_kg     = args.mass,
        t0_unix     = args.t0_unix,
        verbose     = not args.quiet,
    )

    if args.plot:
        from plot import quick_plot
        quick_plot(results, args.output)


if __name__ == "__main__":
    main()
