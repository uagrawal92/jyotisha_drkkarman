import os
import math
import swisseph as swe
from test_vector_drkkarman import Direct3DVectorDrkkarman, _flags

def run_calculations(use_swiss=True):
    lat = 40.7127
    lon = -74.0060

    if use_swiss:
        swe.set_ephe_path(os.path.abspath('ephe'))
    else:
        swe.set_ephe_path('')

    # Conjunction times for Table 1 (April 2026)
    times_table1 = [
        "2026-04-16 08:58:50",
        "2026-04-16 10:22:10",
        "2026-04-17 07:12:07",
        "2026-04-17 12:10:27",
        "2026-04-18 05:59:36",
        "2026-04-18 13:28:48",
        "2026-04-19 04:46:36",
        "2026-04-19 14:56:29",
        "2026-04-20 03:19:51",
        "2026-04-20 17:04:10",
        "2026-04-21 01:11:54"
    ]

    # Conjunction times for Table 2 (January 2028)
    times_table2 = [
        "2028-01-07 11:18:13",
        "2028-01-07 15:48:08",
        "2028-01-08 07:45:21",
        "2028-01-08 18:34:07",
        "2028-01-09 02:56:55"
    ]

    def solve_for_times(times):
        rows = []
        for idx, t_str in enumerate(times):
            parts = t_str.split()
            date_parts = list(map(int, parts[0].split('-')))
            time_parts = list(map(float, parts[1].split(':')))
            
            h = time_parts[0] + time_parts[1]/60.0 + time_parts[2]/3600.0
            jd = swe.julday(date_parts[0], date_parts[1], date_parts[2], h)
            
            lst_deg = (swe.sidtime(jd) * 15 + lon) % 360.0
            retvals, _ = swe.calc_ut(jd, swe.ECL_NUT, swe.FLG_SWIEPH)
            eps_deg = retvals[0]

            res1, _ = swe.calc_ut(jd, swe.MARS, _flags(speed=False))
            lon1 = res1[0] % 360.0
            beta1 = res1[1]

            res2, _ = swe.calc_ut(jd, swe.MERCURY, _flags(speed=False))
            lon2 = res2[0] % 360.0
            beta2 = res2[1]

            solver = Direct3DVectorDrkkarman(eps_deg=eps_deg, phi_deg=lat)
            app1 = solver.compute_apparent_position(lon1, beta1, lst_deg, jd_ut=jd)
            app2 = solver.compute_apparent_position(lon2, beta2, lst_deg, jd_ut=jd)

            app_lon1 = app1['apparent_longitude_deg']
            app_lat1 = app1['apparent_latitude_deg']
            app_lat2 = app2['apparent_latitude_deg']

            g_vec = abs(app_lat1 - app_lat2) * 60.0

            if beta1 * beta2 >= 0.0:
                g_ss = abs(beta1 - beta2) * 60.0
            else:
                g_ss = (abs(beta1) + abs(beta2)) * 60.0

            rows.append({
                'num': idx + 1,
                'time': t_str,
                'lambda_app': f"{app_lon1:.4f}",
                'beta1_app': f"{app_lat1:.3f}",
                'beta2_app': f"{app_lat2:.3f}",
                'g_vec': f"{g_vec:.2f}",
                'g_ss': f"{g_ss:.2f}"
            })
        return rows

    rows1 = solve_for_times(times_table1)
    rows2 = solve_for_times(times_table2)

    return rows1, rows2

if __name__ == "__main__":
    for mode in [False, True]:
        r1, r2 = run_calculations(use_swiss=mode)
        mode_str = "Swiss Ephemeris" if mode else "Moshier Fallback"
        print(f"\n==================== {mode_str} ====================")
        print("=== Table 1 (April 2026) ===")
        for r in r1:
            print(f"{r['num']:<2} | {r['time']:<19} | {r['lambda_app']:<8} | {r['beta1_app']:<6} | {r['beta2_app']:<6} | {r['g_vec']:<6} | {r['g_ss']:<6}")
        print("=== Table 2 (January 2028) ===")
        for r in r2:
            print(f"{r['num']:<2} | {r['time']:<19} | {r['lambda_app']:<8} | {r['beta1_app']:<6} | {r['beta2_app']:<6} | {r['g_vec']:<6} | {r['g_ss']:<6}")
