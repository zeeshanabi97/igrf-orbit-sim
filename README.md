# igrf-orbit-sim

A pure-Python satellite orbit simulator combining real orbital mechanics with geomagnetic field modelling. No external dependencies beyond the standard library (and optionally matplotlib for plotting).

---

## Physics

| Module | Implementation |
|---|---|
| Gravity | EGM96 zonal harmonics **J2–J6** (WGS-84 constants) |
| Integrator | Classic **4th-order Runge-Kutta** (fixed timestep) |
| Earth rotation | Full **GMST** (IAU 1982) from a user-supplied Unix epoch |
| Geodetic conversion | **Bowring iterative** method on the WGS-84 ellipsoid |
| Magnetic field | **IGRF-14** geocentric dipole (degree-1), 1900–2025 |
| Atmosphere | **CIRA-72** exponential model, co-rotating with Earth (optional drag) |

---

## Repository structure

```
igrf-orbit-sim/
├── igrf_orbit_sim/          ← Python package (importable)
│   ├── __init__.py          — public API exports
│   ├── constants.py         — physical constants, IGRF-14 table, CIRA-72 layers
│   ├── earth.py             — GMST, ECI↔ECEF rotation, geodetic conversion
│   ├── gravity.py           — EGM96 J2-J6 zonal harmonics
│   ├── drag.py              — CIRA-72 density + drag acceleration
│   ├── igrf.py              — IGRF-14 dipole field evaluation
│   ├── integrator.py        — equations of motion + RK4
│   ├── orbit.py             — Kepler solver, elements → ECI state
│   └── simulation.py        — main loop, CSV output
├── plot.py                  ← standalone 6-panel diagnostic plot
├── main.py                  ← CLI entry point
├── requirements.txt
├── .gitignore
└── LICENSE
```

---

## Requirements

- Python ≥ 3.10
- No third-party packages required for the simulation
- `matplotlib` only needed for `--plot`

```bash
pip install matplotlib        # optional, for plotting only
```

---

## Quick start

```bash
# ISS-like orbit, 3 orbits, 1 Hz output
python main.py

# Molniya orbit, 2 orbits, drag enabled, with plot
python main.py \
    --h-perigee 1000 --h-apogee 39000 \
    --inc 63.4 --argp 270 --year 2020 \
    --sample-rate 0.1 --dt 10 --n-orbits 2 \
    --drag --output molniya.csv --plot

# Sun-synchronous orbit, 5 orbits
python main.py \
    --h-perigee 550 --h-apogee 550 \
    --inc 97.6 --n-orbits 5 --output sso.csv --plot

# Plot an existing CSV without re-running the simulation
python plot.py igrf_orbit_sim.csv
```

---

## CLI reference

| Argument | Default | Description |
|---|---|---|
| `--year` | `2025.0` | IGRF epoch (decimal year, 1900–2025) |
| `--h-perigee` | `400.0` | Perigee altitude (km) |
| `--h-apogee` | `400.0` | Apogee altitude (km) |
| `--inc` | `51.6` | Inclination (degrees) |
| `--raan` | `0.0` | Right ascension of ascending node (degrees) |
| `--argp` | `0.0` | Argument of perigee (degrees) |
| `--M0` | `0.0` | Mean anomaly at epoch (degrees) |
| `--sample-rate` | `1.0` | Output cadence (Hz) |
| `--dt` | `1.0` | RK4 timestep (s) — use `10` for GEO/Molniya |
| `--n-orbits` | `3.0` | Number of orbits to simulate |
| `--output` | `igrf_orbit_sim.csv` | Output CSV path |
| `--drag` | off | Enable CIRA-72 atmospheric drag |
| `--CD` | `2.2` | Drag coefficient |
| `--area` | `10.0` | Satellite cross-section area (m²) |
| `--mass` | `500.0` | Satellite mass (kg) |
| `--t0-unix` | 2020-01-01 UTC | Simulation start time (Unix timestamp) |
| `--plot` | off | Generate and save a diagnostic PNG |
| `--quiet` | off | Suppress progress output |

---

## Importing as a library

```python
from igrf_orbit_sim import run_simulation
from plot import quick_plot

results = run_simulation(
    year=2024.5,
    h_perigee=450,
    h_apogee=450,
    inc=53.0,
    n_orbits=5,
    output_csv="my_run.csv",
)

quick_plot(results, "my_run.csv")
```

You can also import individual modules:

```python
from igrf_orbit_sim.igrf    import interp_igrf, dipole_field
from igrf_orbit_sim.gravity import gravity_eci
from igrf_orbit_sim.earth   import gmst_rad, ecef_to_geodetic
from igrf_orbit_sim.orbit   import elements_to_state
from igrf_orbit_sim.drag    import atmo_density
```

---

## Output CSV columns

| Column | Unit | Description |
|---|---|---|
| `idx` | — | Sample index |
| `t_s` | s | Simulation time |
| `t_unix` | s | Absolute Unix timestamp |
| `orbit` | — | Orbit count (northward equatorial crossing) |
| `lat_deg` | ° | Geodetic latitude |
| `lon_deg` | ° | Geodetic longitude |
| `alt_km` | km | Geodetic altitude |
| `r_km` | km | Geocentric radius |
| `X/Y/Z_ecef_km` | km | ECEF position |
| `x/y/z_eci_km` | km | ECI position |
| `vx/vy/vz_eci_kms` | km s⁻¹ | ECI velocity |
| `v_kms` | km s⁻¹ | Speed |
| `gmst_deg` | ° | Greenwich Mean Sidereal Time |
| `Br/Btheta/Bphi_nT` | nT | Spherical geocentric field components |
| `Bn/Be/Bd_nT` | nT | NED field components |
| `Bx/By/Bz_nT` | nT | ECEF field components |
| `Bmag_nT` | nT | Total field intensity |
| `inc_deg` | ° | Magnetic inclination |
| `dec_deg` | ° | Magnetic declination |

---

## Timestep guidance

| Orbit type | Recommended `--dt` |
|---|---|
| LEO (< 2000 km) | `1` s |
| MEO / GPS | `5` s |
| GEO / Molniya | `10` s |

---

## References

- Vallado, D.A. (2013) *Fundamentals of Astrodynamics and Applications*, 4th ed.
- Lemoine et al. (1998) *EGM96*, NASA/TP-1998-206861
- NGA.STND.0036 (2014) *WGS-84*
- IGRF-14 coefficients: https://wdc.kugi.kyoto-u.ac.jp/igrf/coef/igrf14coeffs.txt
- Montenbruck & Gill (2001) *Satellite Orbits*

---

## Related

- [swarm_dipole](https://github.com/zeeshanabi97/swarm_dipole) — Swarm satellite dipole analysis

---

## License

MIT
