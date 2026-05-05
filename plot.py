"""
plot.py
=======
Diagnostic 6-panel figure for igrf_orbit_sim results.

Requires matplotlib (not part of the core simulation):
    pip install matplotlib

Can be called directly:
    python plot.py igrf_orbit_sim.csv

Or imported:
    from plot import quick_plot
    quick_plot(results, "igrf_orbit_sim.csv")
"""

import sys


def quick_plot(results: list, output_csv: str):
    """
    Generate and save a 6-panel diagnostic figure.

    Panels
    ------
    1. Total field intensity |B| vs time          (full width)
    2. Altitude vs time                           (J2-J6 perturbations visible)
    3. Geodetic latitude vs time
    4. Ground track coloured by |B|
    5. NED magnetic components vs time
    6. Magnetic inclination vs time
    7. |B| vs latitude coloured by time

    Parameters
    ----------
    results : list[dict]
        Output of run_simulation() — list of per-sample dicts.
    output_csv : str
        Path used for the simulation CSV; the plot is saved alongside it
        with a _plot.png suffix.
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib.gridspec as mgs
    except ImportError:
        print("matplotlib is not installed.  Run:  pip install matplotlib")
        return

    # ── Unpack ────────────────────────────────────────────────────────────────
    tm  = [r['t'] / 60  for r in results]
    Bm  = [r['Bmag']    for r in results]
    alt = [r['alt']     for r in results]
    lat = [r['lat']     for r in results]
    lon = [r['lon']     for r in results]
    Bn  = [r['Bn']      for r in results]
    Be  = [r['Be']      for r in results]
    Bd  = [r['Bd']      for r in results]
    inc = [r['inc']     for r in results]

    # ── Theme colours ─────────────────────────────────────────────────────────
    BG  = "#080d16"
    PAN = "#060b14"
    GRD = "#1a2d4a"
    TXT = "#7a9ab8"
    TTL = "#a0c8ff"

    fig = plt.figure(figsize=(16, 10), facecolor=BG)
    G   = mgs.GridSpec(3, 3, figure=fig, hspace=0.5, wspace=0.35)

    def style(ax, title, xlabel="Time (min)"):
        ax.set_facecolor(PAN)
        ax.grid(color=GRD, lw=0.5)
        for spine in ax.spines.values():
            spine.set_color(GRD)
        ax.tick_params(colors=TXT, labelsize=8)
        ax.xaxis.label.set_color(TXT)
        ax.yaxis.label.set_color(TXT)
        ax.set_title(title, color=TTL, fontsize=10, pad=5)
        if xlabel:
            ax.set_xlabel(xlabel, fontsize=8)

    def colorbar(fig, sc, ax, label):
        cb = fig.colorbar(sc, ax=ax)
        cb.set_label(label, color=TXT)
        cb.ax.yaxis.set_tick_params(color=TXT)
        plt.setp(cb.ax.yaxis.get_ticklabels(), color=TXT)

    # ── Row 0: |B| full width ─────────────────────────────────────────────────
    ax = fig.add_subplot(G[0, :])
    ax.plot(tm, Bm, color="#00ffaa", lw=0.8)
    ax.set_ylabel("|B| (nT)")
    style(ax, "Total Field Intensity  (EGM96 J2-J6 orbit, IGRF-14 dipole)")

    # ── Row 1 ─────────────────────────────────────────────────────────────────
    ax = fig.add_subplot(G[1, 0])
    ax.plot(tm, alt, color="#4fc3f7", lw=0.8)
    ax.set_ylabel("Alt (km)")
    style(ax, "Altitude — J2-J6 perturbations visible")

    ax = fig.add_subplot(G[1, 1])
    ax.plot(tm, lat, color="#ffb74d", lw=0.8)
    ax.axhline(0, color=GRD, lw=0.5)
    ax.set_ylabel("Lat (°)")
    style(ax, "Geodetic Latitude")

    ax = fig.add_subplot(G[1, 2])
    sc = ax.scatter(lon, lat, c=Bm, cmap="plasma", s=0.6, alpha=0.8)
    colorbar(fig, sc, ax, "|B| nT")
    ax.set_xlabel("Lon (°)")
    ax.set_ylabel("Lat (°)")
    style(ax, "Ground Track  (colour = |B|)", xlabel=None)

    # ── Row 2 ─────────────────────────────────────────────────────────────────
    ax = fig.add_subplot(G[2, 0])
    ax.plot(tm, Bn, color="#4fc3f7", lw=0.7, label="Bn")
    ax.plot(tm, Be, color="#81d4fa", lw=0.7, label="Be")
    ax.plot(tm, Bd, color="#29b6f6", lw=0.7, label="Bd")
    ax.legend(fontsize=7, facecolor=PAN, edgecolor=GRD, labelcolor=TTL)
    ax.set_ylabel("nT")
    style(ax, "NED Components")

    ax = fig.add_subplot(G[2, 1])
    ax.plot(tm, inc, color="#ce93d8", lw=0.8)
    ax.axhline(0, color=GRD, lw=0.5)
    ax.set_ylabel("°")
    style(ax, "Magnetic Inclination")

    ax = fig.add_subplot(G[2, 2])
    sc = ax.scatter(lat, Bm, c=tm, cmap="viridis", s=0.6, alpha=0.8)
    colorbar(fig, sc, ax, "Time (min)")
    ax.set_xlabel("Lat (°)")
    ax.set_ylabel("|B| (nT)")
    style(ax, "|B| vs Latitude", xlabel=None)

    fig.suptitle(
        "IGRF-14 Dipole  ×  EGM96 J2-J6  ×  RK4  ×  GMST Earth Rotation",
        color="#c0d8ff", fontsize=12, y=0.998,
    )

    plot_path = output_csv.replace(".csv", "_plot.png")
    plt.savefig(plot_path, dpi=150, bbox_inches="tight", facecolor=BG)
    print(f"  Plot saved → '{plot_path}'")
    plt.show()


# ── CLI: python plot.py <csv_file> ────────────────────────────────────────────

def _load_csv(path: str) -> list:
    """Read a simulation CSV back into the results list format."""
    import csv
    results = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            results.append(dict(
                t    = float(row["t_s"]),
                lat  = float(row["lat_deg"]),
                lon  = float(row["lon_deg"]),
                alt  = float(row["alt_km"]),
                Bmag = float(row["Bmag_nT"]),
                Bn   = float(row["Bn_nT"]),
                Be   = float(row["Be_nT"]),
                Bd   = float(row["Bd_nT"]),
                inc  = float(row["inc_deg"]),
            ))
    return results


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage:  python plot.py <simulation_csv>")
        sys.exit(1)
    csv_path = sys.argv[1]
    data     = _load_csv(csv_path)
    quick_plot(data, csv_path)
