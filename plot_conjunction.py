import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, AutoMinorLocator
import swisseph as swe

# Ensure workspace is in the python path
sys.path.append(os.path.abspath(os.path.dirname(__file__)))

from test_conjunction import DrkkarmanConjunctionSolver, _flags

# Set ephemeris path to use high-precision files if present
ephe_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "ephe"))
if os.path.isdir(ephe_path):
    swe.set_ephe_path(ephe_path)

# ----------------------------------------------------------------- style
plt.rcParams.update({
    "font.family":      "serif",
    "font.size":        9,
    "axes.linewidth":   0.8,
    "xtick.direction":  "in",
    "ytick.direction":  "in",
    "xtick.top":        True,
    "ytick.right":      True,
    "xtick.major.size": 4,
    "ytick.major.size": 4,
    "xtick.minor.size": 2,
    "ytick.minor.size": 2,
    "legend.frameon":   False,
    "mathtext.fontset": "dejavuserif",
})

C_APP  = "#1f3b73"   # apparent gap
C_TRUE = "#b02a2a"   # true gap
C_ZERO = "#888888"

def jd_to_label(jd):
    """Gregorian calendar label from a Julian date (Meeus, ch. 7)."""
    jd = jd + 0.5
    Z, F = int(jd), jd - int(jd)
    alpha = int((Z - 1867216.25) / 36524.25)
    A = Z + 1 + alpha - alpha // 4 if Z >= 2299161 else Z
    B = A + 1524
    C = int((B - 122.1) / 365.25)
    D = int(365.25 * C)
    E = int((B - D) / 30.6001)
    day = B - D - int(30.6001 * E) + F
    month = E - 1 if E < 14 else E - 13
    names = ["", "Jan", "Feb", "Mar", "Apr", "May", "Jun",
             "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    return f"{names[month]} {int(day)}"

def jd_to_year(jd):
    """Gregorian calendar year from a Julian date."""
    jd = jd + 0.5
    Z = int(jd)
    alpha = int((Z - 1867216.25) / 36524.25)
    A = Z + 1 + alpha - alpha // 4 if Z >= 2299161 else Z
    B = A + 1524
    C = int((B - 122.1) / 365.25)
    D = int(365.25 * C)
    E = int((B - D) / 30.6001)
    month = E - 1 if E < 14 else E - 13
    year = C - 4716 if month > 2 else C - 4715
    return str(year)

def make_gap_plot(lat, period, jd_0, lst_0_deg, solver, output_dir, save_pdf=False):
    # Determine true geocentric conjunction offset
    pid1 = swe.MARS
    pid2 = swe.MERCURY
    
    res_geo = solver.solve("mars", "mercury", jd_0, lst_0_deg, step_days=0.01)
    
    if period == "previous":
        t_conj = res_geo["previous"].anchor.t
        t_start, t_end = t_conj - 6.0, t_conj + 3.0
        crossings = res_geo["previous"].crossings
    else:
        t_conj = res_geo["next"].anchor.t
        t_start, t_end = t_conj - 5.5, t_conj + 2.5
        crossings = res_geo["next"].crossings

    # Dense grid
    t_dense = np.linspace(t_start, t_end, 2000)
    gap_true = []
    gap_app = []
    
    OMEGA_EARTH = 360.985647366
    
    for time_offset in t_dense:
        res1, _ = swe.calc_ut(jd_0 + time_offset, pid1, _flags(speed=False))
        res2, _ = swe.calc_ut(jd_0 + time_offset, pid2, _flags(speed=False))
        gap_t = (res2[0] - res1[0] + 180.0) % 360.0 - 180.0
        gap_true.append(gap_t)
        
        lst_t = (lst_0_deg + OMEGA_EARTH * time_offset) % 360.0
        app1 = solver.compute_apparent_position(res1[0] % 360.0, res1[1], lst_t, jd_0 + time_offset)
        app2 = solver.compute_apparent_position(res2[0] % 360.0, res2[1], lst_t, jd_0 + time_offset)
        gap_a = (app2["apparent_longitude_deg"] - app1["apparent_longitude_deg"] + 180.0) % 360.0 - 180.0
        gap_app.append(gap_a)
        
    gap_true = np.array(gap_true)
    gap_app = np.array(gap_app)
    
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    
    # Shade from first to last crossing
    if crossings:
        t_cross = np.array([c.t for c in crossings])
        ax.axvspan(t_cross.min(), t_cross.max(), color="#1f3b73", alpha=0.05, lw=0)
        for c in crossings:
            # Draw crossings as white circles with a dark blue outline matching the apparent curve
            ax.plot(c.t, 0.0, "o", ms=4.5,
                    mfc="white",
                    mec=C_APP, mew=1.0, zorder=5)
                
    ax.axhline(0.0, color=C_ZERO, lw=0.7, zorder=1)
    
    ax.plot(t_dense, gap_app,  color=C_APP,  lw=1.0, zorder=3,
            label=r"apparent, $\Delta\lambda_{app}$")
    ax.plot(t_dense, gap_true, color=C_TRUE, lw=1.4, ls="--", zorder=4,
            label=r"true, $\Delta\lambda_{true}$")
            
    ax.axvline(t_conj, color=C_TRUE, lw=0.7, ls=":", zorder=2)
    _lo, _hi = gap_app.min(), gap_app.max()
    ax.annotate("true geocentric\nconjunction",
                xy=(t_conj, 0), xytext=(t_conj + 0.35, _lo + 0.16 * (_hi - _lo)),
                fontsize=7.5, color=C_TRUE, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=C_TRUE,
                                shrinkA=0, shrinkB=2))
                                
    # limits
    pad = 0.06 * (_hi - _lo)
    ax.set_ylim(_lo - pad, _hi + pad)
    ax.set_xlim(t_dense.min(), t_dense.max())
    
    ax.yaxis.set_major_locator(MultipleLocator(1.0))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.xaxis.set_major_locator(MultipleLocator(1.0))
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    
    ax.set_xlabel(r"$t$ (days from epoch $JD_0 = 2461248.8176$)")
    ax.set_ylabel(r"Mercury $-$ Mars longitude gap (deg)")
    
    # Calendar dates on top
    sec = ax.secondary_xaxis("top", functions=(lambda x: x, lambda x: x))
    _ticks = [tv for tv in ax.get_xticks() if t_dense.min() <= tv <= t_dense.max()]
    sec.set_xticks(_ticks)
    sec.set_xticklabels([jd_to_label(jd_0 + tv) for tv in _ticks], fontsize=7.5)
    sec.tick_params(direction="in", length=3)
    sec.set_xlabel(f"{jd_to_year(jd_0 + t_conj)}", fontsize=8, labelpad=6)
    
    ax.legend(loc="upper left", fontsize=8.5, handlelength=2.6, borderaxespad=0.8)
    fig.tight_layout()
    
    filename = f"gap_figure_lat_{lat}_{period}.png"
    filepath = os.path.join(output_dir, filename)
    fig.savefig(filepath, dpi=200, bbox_inches="tight")
    if save_pdf:
        pdf_path = os.path.join(output_dir, f"gap_figure_lat_{lat}_{period}.pdf")
        fig.savefig(pdf_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Generated plot: {filepath}")
    return filename

def main():
    # Epoch of Table 1: 2026 July 27, 07:37:20 UTC, New York.
    jd_0 = swe.julday(2026, 7, 27, 7.622222)
    phi, lon = 40.7127, -74.0060
    lst_0 = (swe.sidtime(jd_0) * 15 + lon) % 360.0

    print("Generating default gap_figure.png and gap_figure.pdf...")
    solver = DrkkarmanConjunctionSolver(phi_deg=phi)
    
    # Generate original named files (previous set in New York)
    make_gap_plot(phi, "previous", jd_0, lst_0, solver, ".")
    # Copy/save with original names
    os.rename(f"gap_figure_lat_{phi}_previous.png", "gap_figure.png")
    
    # Regenerate pdf
    make_gap_plot(phi, "previous", jd_0, lst_0, solver, ".", save_pdf=True)
    os.rename(f"gap_figure_lat_{phi}_previous.png", "gap_figure.png")
    os.rename(f"gap_figure_lat_{phi}_previous.pdf", "gap_figure.pdf")

    # Generate all other figures
    latitudes = [0.0, 23.5, 40.7127, 60.0]
    for lat in latitudes:
        solver_lat = DrkkarmanConjunctionSolver(phi_deg=lat)
        for period in ["previous", "next"]:
            make_gap_plot(lat, period, jd_0, lst_0, solver_lat, ".")

if __name__ == "__main__":
    main()
