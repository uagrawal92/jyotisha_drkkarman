import os
import datetime
import pytz
import swisseph as swe

# Set Swiss Ephemeris path to use high-precision files
ephe_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "ephe"))
if os.path.isdir(ephe_path):
    swe.set_ephe_path(ephe_path)

from test_vector_drkkarman import Direct3DVectorDrkkarman, get_coordinates_and_timezone, _flags

def main():
    place = "New York, USA"
    lat, lon, addr, tz_name = get_coordinates_and_timezone(place)
    
    # Span of times in UTC (3-hour intervals)
    times = [
        "2026-07-27 07:37:20",
        "2026-07-27 10:37:20",
        "2026-07-27 13:37:20",
        "2026-07-27 16:37:20",
        "2026-07-27 19:37:20",
        "2026-07-27 22:37:20",
        "2026-07-28 01:37:20",
        "2026-07-28 04:37:20",
        "2026-07-28 07:37:20"
    ]

    # Column headers for display/markdown
    headers = [
        "UTC", "LST", "λ_true", "β_true", "λ_apparent", "β_apparent", "Δλ", "Δβ"
    ]

    # Data container
    rows = []

    for t_str in times:
        dt = datetime.datetime.strptime(t_str, "%Y-%m-%d %H:%M:%S")
        jd_ut = swe.julday(dt.year, dt.month, dt.day, dt.hour + dt.minute/60.0 + dt.second/3600.0)
        
        # Observer LST (Local Sidereal Time)
        lst_deg = (swe.sidtime(jd_ut) * 15 + lon) % 360.0
        
        # Obliquity of Date
        retvals, _ = swe.calc_ut(jd_ut, swe.ECL_NUT, swe.FLG_SWIEPH)
        eps_deg = retvals[0]
        
        # True geocentric tropical coordinates for Mercury
        res = swe.calc_ut(jd_ut, swe.MERCURY, _flags(speed=False))
        true_lon = res[0][0] % 360.0
        true_lat = res[0][1]
        
        # Compute apparent coordinates
        solver = Direct3DVectorDrkkarman(eps_deg=eps_deg, phi_deg=lat)
        app_pos = solver.compute_apparent_position(true_lon, true_lat, lst_deg, jd_ut=jd_ut)
        
        app_lon = app_pos["apparent_longitude_deg"]
        app_lat = app_pos["apparent_latitude_deg"]
        
        # Differences in arcminutes (apparent - true)
        diff_lon = (app_lon - true_lon + 180.0) % 360.0 - 180.0
        diff_lat = app_lat - true_lat
        
        diff_lon_arcmin = diff_lon * 60.0
        diff_lat_arcmin = diff_lat * 60.0
        
        # Format values to match the style of the user's reference table
        # UTC format: MM-DD HH:MM
        utc_fmt = dt.strftime("%m-%d %H:%M")
        
        # Formatted strings
        lst_str = f"{lst_deg:.3f}°"
        true_lon_str = f"{true_lon:.4f}°"
        true_lat_str = f"{true_lat:.4f}°"
        app_lon_str = f"{app_lon:.4f}°"
        app_lat_str = f"{app_lat:.4f}°"
        diff_lon_str = f"{diff_lon_arcmin:+.1f}'"
        diff_lat_str = f"{diff_lat_arcmin:+.1f}'"
        
        rows.append([
            utc_fmt, lst_str, true_lon_str, true_lat_str, app_lon_str, app_lat_str, diff_lon_str, diff_lat_str
        ])

    # 1. Print Standard Output to Console
    print("Resolved Observer: ", addr)
    print(f"Coordinates      : Lat {lat:.4f}°, Lon {lon:.4f}°, TZ {tz_name}")
    print()
    
    col_widths = [12, 12, 12, 12, 14, 14, 10, 10]
    header_line = "".join(f"{h:<{w}}" for h, w in zip(headers, col_widths))
    print(header_line)
    print("-" * sum(col_widths))
    for row in rows:
        row_line = "".join(f"{val:<{w}}" for val, w in zip(row, col_widths))
        print(row_line)

    # 2. Write Markdown Table to File
    md_file_path = "generated/mercury_comparison_table.md"
    with open(md_file_path, "w", encoding="utf-8") as f:
        f.write("# Mercury True vs Apparent Geocentric Coordinates (Swiss Ephemeris)\n\n")
        f.write(f"- **Observer Place**: {addr}\n")
        f.write(f"- **Observer Latitude**: {lat:.6f}°\n")
        f.write(f"- **Observer Longitude**: {lon:.6f}°\n")
        f.write(f"- **Observer Timezone**: {tz_name}\n\n")
        
        # Table headers
        f.write("| " + " | ".join(headers) + " |\n")
        f.write("| " + " | ".join(["---"] * len(headers)) + " |\n")
        # Table rows
        for row in rows:
            f.write("| " + " | ".join(row) + " |\n")
    print(f"\nSaved Markdown table to: {os.path.abspath(md_file_path)}")

    # 3. Write CSV Table to File
    csv_file_path = "generated/mercury_comparison_table.csv"
    import csv
    with open(csv_file_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headers)
        writer.writerows(rows)
    print(f"Saved CSV table to: {os.path.abspath(csv_file_path)}")

if __name__ == "__main__":
    main()
