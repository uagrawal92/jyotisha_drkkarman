import os
import math
import datetime
import pytz
import swisseph as swe
from test_conjunction import DrkkarmanConjunctionSolver, _flags
from plot_conjunction import make_gap_plot

def main():
    # Force Swiss Ephemeris
    swe.set_ephe_path(os.path.abspath('ephe'))

    # Baseline epoch: 2026-07-27 07:37:20 UTC
    jd_0 = swe.julday(2026, 7, 27, 7.622222)
    lon = -74.0060  # Longitude 74.0060 W
    lst_0_deg = (swe.sidtime(jd_0) * 15 + lon) % 360.0
    retvals, _ = swe.calc_ut(jd_0, swe.ECL_NUT, swe.FLG_SWIEPH)
    eps_deg = retvals[0]

    latitudes = [0.0, 23.5, 40.7127, 60.0]

    # Resolve true geocentric conjunction times (latitude-independent, compute using phi=0)
    solver_geo = DrkkarmanConjunctionSolver(phi_deg=0.0)
    res_geo = solver_geo.solve("mars", "mercury", jd_0, lst_0_deg, step_days=0.01)
    
    def jd_to_utc_str(jd):
        y, m, d, h_dec = swe.revjul(jd, swe.GREG_CAL)
        h = int(h_dec)
        min_dec = (h_dec - h) * 60
        mi = int(min_dec)
        s = int(round((min_dec - mi) * 60))
        if s == 60: s = 0; mi += 1
        if mi == 60: mi = 0; h += 1
        return f"{y:04d}-{m:02d}-{d:02d} {h:02d}:{mi:02d}:{s:02d} UTC"

    utc_prev_geo = jd_to_utc_str(jd_0 + res_geo["previous"].anchor.t)
    utc_next_geo = jd_to_utc_str(jd_0 + res_geo["next"].anchor.t)
    
    output_path = "generated/drkkarman_latitudes_conjunctions.md"
    base_dir = os.path.dirname(os.path.abspath(__file__))
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("# Mars-Mercury Conjunction Sets at Varying Terrestrial Latitudes\n\n")
        f.write("This document contains the calculated apparent conjunction tables for the immediate previous (April 2026) and immediate next (January 2028) sets of apparent Mars-Mercury conjunctions relative to the baseline epoch of **2026 July 27, 07:37:20 UTC**.\n\n")
        f.write(f"- **True Geocentric Conjunction (April 2026)**: {utc_prev_geo}\n")
        f.write(f"- **True Geocentric Conjunction (January 2028)**: {utc_next_geo}\n\n")
        f.write("All calculations are performed using high-precision **Swiss Ephemeris** coordinates (GEOMETRIC=True) for an observer at longitude $74.0060^\\circ$ W.\n\n")
        f.write("---\n\n")

        for idx, lat in enumerate(latitudes):
            lat_names = {0.0: "Equator", 23.5: "Tropic of Cancer", 40.7127: "New York, USA", 60.0: "Subarctic"}
            lat_name = lat_names.get(lat, "")
            
            f.write(f"## {idx + 1}. Latitude $\\phi = {lat}^\\circ$ ({lat_name})\n\n")
            if lat == 0.0:
                f.write("At the equator, the apparent parallax shifts are minimal, resulting in a single direct crossing for both sets.\n\n")
            elif lat == 23.5:
                f.write("At this latitude, the diurnal paralactic loops begin to cause multiple crossings.\n\n")
            elif lat == 60.0:
                f.write("At high latitudes, large diurnal parallactic loops generate up to 13 crossings for both sets.\n\n")

            print(f"\n==================== Latitude phi = {lat}° ====================")
            solver = DrkkarmanConjunctionSolver(phi_deg=lat)
            res = solver.solve("mars", "mercury", jd_0, lst_0_deg, step_days=0.01)
            
            for period in ["previous", "next"]:
                print(f"\n--- {period.upper()} SET ---")
                crossings = res[period].crossings
                
                period_title = "Immediate Previous Set (April 2026)" if period == "previous" else "Immediate Next Set (January 2028)"
                geo_time = utc_prev_geo if period == "previous" else utc_next_geo
                f.write(f"### {period_title}\n")
                f.write(f"*(True geocentric conjunction: {geo_time})*\n\n")
                
                if not crossings:
                    print("No conjunctions found.")
                    f.write("No conjunctions resolved in this window.\n\n")
                    continue
                
                headers = ["#", "Time (UTC)", "lambda_apparent", "beta_app,1 (Mars)", "beta_app,2 (Mercury)", "grahantaram vector", "grahantaram SS"]
                print(" | ".join(headers))
                print(" | ".join(["---"] * len(headers)))
                
                f.write("| # | Time (UTC) | $\\lambda_{\\text{apparent}}$ | $\\beta_{\\text{app}, 1}$ (Mars) | $\\beta_{\\text{app}, 2}$ (Mercury) | grahāntaram vector | grahāntaram SS |\n")
                f.write("| :--- | :--- | :--- | :--- | :--- | :--- | :--- |\n")
                
                for c in crossings:
                    # Convert JD to UTC time string
                    y, m, d, h_dec = swe.revjul(c.jd, swe.GREG_CAL)
                    h = int(h_dec)
                    min_dec = (h_dec - h) * 60
                    mi = int(min_dec)
                    s = int(round((min_dec - mi) * 60))
                    if s == 60: s = 0; mi += 1
                    if mi == 60: mi = 0; h += 1
                    utc_str = f"{y:04d}-{m:02d}-{d:02d} {h:02d}:{mi:02d}:{s:02d}"

                    # Calculate True Latitudes at the conjunction time to get grahantaram SS
                    res1, _ = swe.calc_ut(c.jd, swe.MARS, _flags(speed=False))
                    beta1_true = res1[1]
                    res2, _ = swe.calc_ut(c.jd, swe.MERCURY, _flags(speed=False))
                    beta2_true = res2[1]

                    # grahantaram vector = |beta_app,1 - beta_app,2|
                    g_vec = abs(c.beta1_apparent_deg - c.beta2_apparent_deg) * 60.0

                    # grahantaram SS
                    if beta1_true * beta2_true >= 0.0:
                        g_ss = abs(beta1_true - beta2_true) * 60.0
                    else:
                        g_ss = (abs(beta1_true) + abs(beta2_true)) * 60.0

                    row_vals = [
                        str(c.index),
                        utc_str,
                        f"${c.lam_apparent_deg:.4f}^\\circ$",
                        f"${c.beta1_apparent_deg:.3f}^\\circ$",
                        f"${c.beta2_apparent_deg:.3f}^\\circ$",
                        f"${g_vec:.2f}'$",
                        f"${g_ss:.2f}'$"
                    ]
                    print(" | ".join(row_vals))
                    
                    f.write(f"| **{c.index}** | {utc_str} | ${c.lam_apparent_deg:.4f}^\\circ$ | ${c.beta1_apparent_deg:.3f}^\\circ$ | ${c.beta2_apparent_deg:.3f}^\\circ$ | ${g_vec:.2f}'$ | ${g_ss:.2f}'$ |\n")
                f.write("\n")
                
                # Generate plot for this latitude and period
                plot_filename = make_gap_plot(lat, period, jd_0, lst_0_deg, solver, ".")
                f.write(f"![Mars-Mercury Apparent Longitude Gap ({period_title}) at Latitude {lat}° N](file://{base_dir}/{plot_filename})\n\n")
                
            f.write("---\n\n")
            
    print(f"\nTables and figures successfully written to: {output_path}")

if __name__ == "__main__":
    main()
