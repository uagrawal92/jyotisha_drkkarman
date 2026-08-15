import os
import math
import swisseph as swe
from test_vector_drkkarman import Direct3DVectorDrkkarman, _flags
from appendix_c_ss_code import SuryaSiddhantaDrkkarman

def run_table_generation(use_swiss=False):
    jd = 2461248.8175925925
    lat = 40.7127
    lon = -74.0060

    if use_swiss:
        swe.set_ephe_path(os.path.abspath('ephe'))
        ephe_name = "Swiss Ephemeris"
    else:
        swe.set_ephe_path('')
        ephe_name = "Moshier Fallback"

    lst_deg = (swe.sidtime(jd) * 15 + lon) % 360.0
    retvals, _ = swe.calc_ut(jd, swe.ECL_NUT, swe.FLG_SWIEPH)
    eps_deg = retvals[0]

    grahas = {
        'Sun': swe.SUN,
        'Moon': swe.MOON,
        'Mars': swe.MARS,
        'Mercury': swe.MERCURY,
        'Jupiter': swe.JUPITER,
        'Venus': swe.VENUS,
        'Saturn': swe.SATURN,
    }

    # Initialize calculators
    ss = SuryaSiddhantaDrkkarman(eps_deg=eps_deg, phi_deg=lat)
    vec_solver = Direct3DVectorDrkkarman(eps_deg=eps_deg, phi_deg=lat)

    rows = []
    for name, pid in grahas.items():
        res, _ = swe.calc_ut(jd, pid, _flags(speed=False))
        true_lon = res[0] % 360.0
        true_lat = res[1]

        # Surya Siddhanta calculations
        ss_out = ss.apparent_longitude(true_lon, true_lat, lst_deg)
        
        # 3D Vector apparent longitude and latitude
        app_pos = vec_solver.compute_apparent_position(true_lon, true_lat, lst_deg, jd_ut=jd)
        lambda_vector = app_pos["apparent_longitude_deg"]
        beta_vector = app_pos["apparent_latitude_deg"]

        # SS - vector difference in arcminutes (longitude)
        diff_deg = ss_out["apparent_longitude_deg"] - lambda_vector
        diff_deg = (diff_deg + 180.0) % 360.0 - 180.0
        diff_arcmin = diff_deg * 60.0

        # Latitude shift in arcminutes (apparent latitude - true latitude)
        diff_beta_arcmin = (beta_vector - true_lat) * 60.0

        # Extract values
        ha = ss_out["hour_angle_deg"]
        above = ss_out["applicable"] # matches our horizon test
        position = "above" if above else "below"
        nata_ratio = ss_out["nata_ratio"]
        
        ayana_val = ss_out["ayana_shift_arcmin"]
        aksa_val = ss_out["aksa_shift_arcmin"]
        lambda_ss = ss_out["apparent_longitude_deg"]

        rows.append({
            'Body': name,
            'lambda_true': f"{true_lon:.4f}°",
            'beta': f"{true_lat:+.4f}°",
            'H': f"{ha:+.2f}°",
            'position': position,
            'tm_D': f"{nata_ratio:.3f}",
            'ayana': f"{ayana_val:+.2f}'",
            'aksa': f"{aksa_val:+.2f}'",
            'lambda_SS': f"{lambda_ss:.4f}°",
            'lambda_vector': f"{lambda_vector:.4f}°",
            'diff': f"{diff_arcmin:+.2f}'",
            'beta_vector': f"{beta_vector:.4f}°",
            'diff_beta': f"{diff_beta_arcmin:+.2f}'"
        })

    # Generate Markdown Table 3
    md = f"### Table 3. Apparent Coordinate Comparison ({ephe_name}, GEOMETRIC=True)\n\n"
    md += "| Body | $\\lambda_{\\text{true}}$ | $\\beta_{\\text{true}}$ | $H$ | Position | $t_m / D_{1/2}$ | ayana | akṣa | $\\lambda_{\\text{SS}}$ | $\\lambda_{\\text{vector}}$ | SS - vector (Lon Shift) | $\\beta_{\\text{app}}$ (vector) | $\\beta_{\\text{app}} - \\beta_{\\text{true}}$ (Lat Shift) |\n"
    md += "| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |\n"
    for r in rows:
        md += f"| {r['Body']} | {r['lambda_true']} | {r['beta']} | {r['H']} | {r['position']} | {r['tm_D']} | {r['ayana']} | {r['aksa']} | {r['lambda_SS']} | {r['lambda_vector']} | {r['diff']} | {r['beta_vector']} | {r['diff_beta']} |\n"
    md += "\n"
    return md

def generate_saturn_table(use_swiss=True):
    jd = 2461248.8175925925
    lat = 40.7127
    lon = -74.0060

    if use_swiss:
        swe.set_ephe_path(os.path.abspath('ephe'))
        ephe_name = "Swiss Ephemeris"
    else:
        swe.set_ephe_path('')
        ephe_name = "Moshier Fallback"

    phi_rad = math.radians(lat)
    
    retvals, _ = swe.calc_ut(jd, swe.ECL_NUT, swe.FLG_SWIEPH)
    eps_deg = retvals[0]
    
    res, _ = swe.calc_ut(jd, swe.SATURN, _flags(speed=False))
    true_lon = res[0] % 360.0
    true_lat = res[1]
    
    ss = SuryaSiddhantaDrkkarman(eps_deg=eps_deg, phi_deg=lat)
    vec_solver = Direct3DVectorDrkkarman(eps_deg=eps_deg, phi_deg=lat)
    
    eq = ss.equatorial(true_lon, true_lat)
    alpha = eq["ra_deg"]
    dec = eq["dec_deg"]
    
    t = math.tan(phi_rad) * math.tan(math.radians(dec))
    cara = math.degrees(math.asin(t))
    sda_arc = 90.0 + cara
    
    ratios = [0.00, 0.20, 0.40, 0.60, 0.80, 1.00]
    rows = []
    
    for r in ratios:
        # East: H_E = -r * sda_arc
        ha_e = -r * sda_arc
        lst_e = (alpha + ha_e) % 360.0
        
        # West: H_W = r * sda_arc
        ha_w = r * sda_arc
        lst_w = (alpha + ha_w) % 360.0
        
        # Calculate East
        ss_e = ss.apparent_longitude(true_lon, true_lat, lst_e)
        vec_e = vec_solver.compute_apparent_position(true_lon, true_lat, lst_e, jd_ut=jd)
        
        corr_ss_e = ss_e["total_shift_arcmin"]
        corr_vec_e = vec_e["total_shift_arcmin"]
        error_e = corr_ss_e - corr_vec_e
        
        # Calculate West
        ss_w = ss.apparent_longitude(true_lon, true_lat, lst_w)
        vec_w = vec_solver.compute_apparent_position(true_lon, true_lat, lst_w, jd_ut=jd)
        
        corr_ss_w = ss_w["total_shift_arcmin"]
        corr_vec_w = vec_w["total_shift_arcmin"]
        error_w = corr_ss_w - corr_vec_w
        
        rows.append({
            'ratio': f"{r:.2f}",
            'ss_e': f"{corr_ss_e:+.2f}'",
            'vec_e': f"{corr_vec_e:+.2f}'",
            'err_e': f"{error_e:+.2f}'",
            'ss_w': f"{corr_ss_w:+.2f}'",
            'vec_w': f"{corr_vec_w:+.2f}'",
            'err_w': f"{error_w:+.2f}'"
        })
        
    md = f"### Table 4. Saturn Correction Meridian-to-Horizon ({ephe_name}, GEOMETRIC=True)\n\n"
    md += "| $t_m / D_{1/2}$ | SS (E) | Vector (E) | Error (E) | SS (W) | Vector (W) | Error (W) |\n"
    md += "| :--- | :--- | :--- | :--- | :--- | :--- | :--- |\n"
    for row in rows:
        md += f"| {row['ratio']} | {row['ss_e']} | {row['vec_e']} | {row['err_e']} | {row['ss_w']} | {row['vec_w']} | {row['err_w']} |\n"
    md += "\n"
    return md

if __name__ == "__main__":
    md_moshier_t3 = run_table_generation(use_swiss=False)
    md_swiss_t3 = run_table_generation(use_swiss=True)
    
    md_moshier_t4 = generate_saturn_table(use_swiss=False)
    md_swiss_t4 = generate_saturn_table(use_swiss=True)
    
    output_path = "generated/comparison_table_results.md"
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("# Apparent Longitude: Surya Siddhanta vs 3D Vector Method\n\n")
        f.write("Computed for New York, USA (40.7127° N, 74.0060° W) on 2026 July 27 at 07:37:20 UTC (03:37:20 local time).\n\n")
        f.write("## Table 3 Comparison\n\n")
        f.write(md_moshier_t3)
        f.write("\n---\n\n")
        f.write(md_swiss_t3)
        f.write("\n---\n\n")
        f.write("## Table 4 Comparison (Saturn)\n\n")
        f.write(md_moshier_t4)
        f.write("\n---\n\n")
        f.write(md_swiss_t4)
        
    print("Tables generated and saved to comparison_table_results.md")
