import math
import sys
import os
import datetime
import pytz
import swisseph as swe
from geopy.geocoders import Nominatim
from timezonefinder import TimezoneFinder

# Set Swiss Ephemeris path to use high-precision files
ephe_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "ephe"))
if os.path.isdir(ephe_path):
    swe.set_ephe_path(ephe_path)

GEOMETRIC = True

_BASE_FLAGS = swe.FLG_SWIEPH
_GEOM_FLAGS = swe.FLG_SWIEPH | swe.FLG_TRUEPOS | swe.FLG_NOABERR | swe.FLG_NOGDEFL

def _flags(speed=False):
    f = _GEOM_FLAGS if GEOMETRIC else _BASE_FLAGS
    return f | swe.FLG_SPEED if speed else f


class SuryaSiddhantaDrkkarman:
    """
    The classical two-stage drkkarman of the Surya-Siddhanta, chapter 7:
    ayanadrkkarman (verse 7.10) and aksadrkkarman (verses 7.7-9).

    Self-contained; uses only the standard math library. The formulae and
    the rationale behind them are set out in Burgess (1860), in the notes
    to the verses concerned.
    """

    def __init__(self, eps_deg: float = 24.0, phi_deg: float = 23.2):
        """
        :param eps_deg: obliquity of the ecliptic in degrees
            (24.0 deg is the Siddhantic constant)
        :param phi_deg: observer's terrestrial latitude in degrees
            (23.2 deg for the central meridian of Ujjayini)
        """
        self.eps_deg = eps_deg
        self.eps_rad = math.radians(eps_deg)
        self.phi_deg = phi_deg
        self.phi_rad = math.radians(phi_deg)
        # visuvacchaya: the equinoctial midday shadow of a 12-digit gnomon
        self.g_s = 12.0 * math.tan(self.phi_rad)

    # ---------------------------------------------------------------
    # equatorial reduction (needed for the meridian distance and the
    # semi-diurnal arc; not itself part of the drkkarman)
    # ---------------------------------------------------------------

    def equatorial(self, lam_deg: float, beta_deg: float) -> dict:
        """Right ascension and declination from ecliptic coordinates."""
        lam_r = math.radians(lam_deg)
        beta_r = math.radians(beta_deg)
        x = math.cos(beta_r) * math.cos(lam_r)
        y = (math.cos(beta_r) * math.sin(lam_r) * math.cos(self.eps_rad)
             - math.sin(beta_r) * math.sin(self.eps_rad))
        z = (math.cos(beta_r) * math.sin(lam_r) * math.sin(self.eps_rad)
             + math.sin(beta_r) * math.cos(self.eps_rad))
        return {
            "ra_deg": math.degrees(math.atan2(y, x)) % 360.0,
            "dec_deg": math.degrees(math.asin(max(-1.0, min(1.0, z)))),
        }

    def semi_diurnal_arc(self, dec_deg: float) -> dict:
        """
        Svadinardha: the planet's own semi-diurnal arc, in degrees of
        equatorial rotation. It is 90 deg increased by the ascensional
        difference (cara), which is positive for northern declination.
        Returns None for a circumpolar body, for which the rule does
        not apply.
        """
        t = math.tan(self.phi_rad) * math.tan(math.radians(dec_deg))
        if abs(t) > 1.0:
            return {"cara_deg": None, "arc_deg": None, "circumpolar": True}
        cara = math.degrees(math.asin(t))
        return {"cara_deg": cara, "arc_deg": 90.0 + cara,
                "circumpolar": False}

    # ---------------------------------------------------------------
    # stage one: ayanadrkkarman (SS 7.10)
    # ---------------------------------------------------------------

    def ayana_drkkarman(self, lam_deg: float, beta_arcmin: float) -> dict:
        """
        Multiply the minutes of latitude by the degrees of declination
        of the point three signs (90 deg) ahead of the planet; the
        result in seconds of arc is subtractive when declination and
        latitude agree in direction, additive when they differ.
        """
        dec90 = math.degrees(math.asin(
            math.sin(self.eps_rad) * math.sin(math.radians(lam_deg + 90.0))))
        corr_arcsec = abs(beta_arcmin) * abs(dec90)
        corr_arcmin = corr_arcsec / 60.0
        like = (beta_arcmin > 0.0) == (dec90 > 0.0)
        shift_arcmin = -corr_arcmin if like else +corr_arcmin
        return {
            "dec_plus_90_deg": dec90,
            "corr_arcmin": corr_arcmin,
            "sign": "subtractive" if like else "additive",
            "shift_arcmin": shift_arcmin,
        }

    # ---------------------------------------------------------------
    # stage two: aksadrkkarman (SS 7.7-9)
    # ---------------------------------------------------------------

    def aksa_drkkarman(self, beta_arcmin: float, dec_deg: float,
                       hour_angle_deg: float) -> dict:
        """
        Multiply the latitude by the equinoctial shadow and divide by
        twelve; multiply the result by the meridian distance in nadis
        and divide by the planet's own semi-diurnal arc. The result is
        subtractive in the east and additive in the west for northern
        latitude, and the reverse for southern.

        :param hour_angle_deg: signed hour angle in (-180, 180],
            negative east of the meridian.
        """
        sda = self.semi_diurnal_arc(dec_deg)
        max_shift = abs(beta_arcmin) * self.g_s / 12.0
        if sda["circumpolar"]:
            return {"nata_ratio": None, "above_horizon": None,
                    "max_horizon_arcmin": max_shift,
                    "shift_arcmin": None, "applicable": False}
        
        abs_ha = abs(hour_angle_deg)
        above = abs_ha <= sda["arc_deg"]
        
        if above:
            nata_ratio = abs_ha / sda["arc_deg"]
        else:
            # Below the horizon, use the semi-nocturnal arc (90 - cara)
            nocturnal_arc = 180.0 - sda["arc_deg"]
            nata_ratio = (180.0 - abs_ha) / nocturnal_arc
            
        corr = max_shift * nata_ratio
        east = hour_angle_deg < 0.0
        if beta_arcmin > 0.0:
            shift = -corr if east else +corr
        else:
            shift = +corr if east else -corr
        return {
            "cara_deg": sda["cara_deg"],
            "semi_diurnal_arc_deg": sda["arc_deg"],
            "nata_ratio": nata_ratio,
            "above_horizon": above,
            "max_horizon_arcmin": max_shift,
            "shift_arcmin": shift,
            "applicable": above,
        }

    # ---------------------------------------------------------------
    # the two stages combined
    # ---------------------------------------------------------------

    def apparent_longitude(self, lam_deg: float, beta_deg: float,
                           lst_deg: float) -> dict:
        """
        Apparent longitude by the classical two-stage procedure.

        :param lam_deg:  true ecliptic longitude in degrees
        :param beta_deg: true ecliptic latitude in degrees
        :param lst_deg:  observer's local sidereal time in degrees
        :return: dictionary with the apparent longitude and the two
             component corrections. The 'applicable' flag is False when
             the planet is below the horizon, where the linear scaling
             of the aksa rule is extrapolated beyond the horizon for
             which it is defined.
        """
        beta_arcmin = beta_deg * 60.0
        eq = self.equatorial(lam_deg, beta_deg)
        hour_angle = ((lst_deg - eq["ra_deg"] + 180.0) % 360.0) - 180.0

        ayana = self.ayana_drkkarman(lam_deg, beta_arcmin)
        aksa = self.aksa_drkkarman(beta_arcmin, eq["dec_deg"], hour_angle)

        if aksa["shift_arcmin"] is None:
            return {"applicable": False, "reason": "circumpolar",
                    "ayana": ayana, "aksa": aksa}

        total = ayana["shift_arcmin"] + aksa["shift_arcmin"]
        return {
            "true_longitude_deg": lam_deg,
            "true_latitude_deg": beta_deg,
            "right_ascension_deg": eq["ra_deg"],
            "declination_deg": eq["dec_deg"],
            "hour_angle_deg": hour_angle,
            "ayana_shift_arcmin": ayana["shift_arcmin"],
            "aksa_shift_arcmin": aksa["shift_arcmin"],
            "total_shift_arcmin": total,
            "apparent_longitude_deg": (lam_deg + total / 60.0) % 360.0,
            "nata_ratio": aksa["nata_ratio"],
            "applicable": aksa["applicable"],
        }


def get_coordinates_and_timezone(place):
    """Geocodes place and determines timezone using local fallbacks or Nominatim"""
    place_lower = place.lower()
    if "ujjain" in place_lower:
        lat, lon, addr = 23.1793, 75.7849, "Ujjain, Madhya Pradesh, India"
    elif "delhi" in place_lower:
        lat, lon, addr = 28.6139, 77.2090, "New Delhi, Delhi, India"
    else:
        geolocator = Nominatim(user_agent="astro_chart_app_jyotish")
        location = geolocator.geocode(place)
        if not location:
            raise ValueError(f"Could not find coordinates for place: {place}")
        lat, lon, addr = location.latitude, location.longitude, location.address

    tf = TimezoneFinder()
    tz_name = tf.timezone_at(lat=lat, lng=lon) or "UTC"
    return lat, lon, addr, tz_name


def run_interactive_app():
    print("=================================================================")
    print("      DRKKARMAN APP - Apparent Positions Surya Siddhanta Solver ")
    print("      (Using Tropical Zodiac / Tropical Coordinates)            ")
    print("=================================================================")
    
    # Get user inputs with default values
    local_date = input("Enter Local Date (YYYY-MM-DD) [default: 2026-07-27]: ").strip() or "2026-07-27"
    local_time = input("Enter Local Time (HH:MM:SS)    [default: 03:37:20]: ").strip() or "03:37:20"
    place = input("Enter Place                    [default: New York, USA]: ").strip() or "New York, USA"

    try:
        # 1. Resolve Timezone and Coordinates
        lat, lon, full_address, tz_name = get_coordinates_and_timezone(place)
        print(f"\nResolved Place : {full_address}")
        print(f"Coordinates    : Lat {lat:.4f}°, Lon {lon:.4f}°")
        print(f"Timezone       : {tz_name}")
        
        # 2. Local Time -> UTC -> Julian Date
        local_tz = pytz.timezone(tz_name)
        local_dt_naive = datetime.datetime.strptime(f"{local_date} {local_time}", "%Y-%m-%d %H:%M:%S")
        local_dt = local_tz.localize(local_dt_naive)
        utc_dt = local_dt.astimezone(pytz.utc)
        
        jd_ut = swe.julday(
            utc_dt.year, utc_dt.month, utc_dt.day,
            utc_dt.hour + utc_dt.minute / 60.0 + utc_dt.second / 3600.0
        )
        print(f"Julian Date UT : {jd_ut:.4f}")
        
        # 3. Compute Local Sidereal Time (LST) and obliquity of date
        lst_deg = (swe.sidtime(jd_ut) * 15 + lon) % 360.0
        retvals, _ = swe.calc_ut(jd_ut, swe.ECL_NUT, swe.FLG_SWIEPH)
        eps_deg = retvals[0]
        
        print(f"Observer LST   : {lst_deg:.4f}°")
        print(f"Obliquity (eps): {eps_deg:.4f}°")
        print("-" * 88)

        # 4. Instantiate Solver
        solver = SuryaSiddhantaDrkkarman(eps_deg=eps_deg, phi_deg=lat)

        # 5. Define 7 Grahas (excluding Rahu & Ketu)
        grahas = {
            "Sun": swe.SUN,
            "Moon": swe.MOON,
            "Mars": swe.MARS,
            "Mercury": swe.MERCURY,
            "Jupiter": swe.JUPITER,
            "Venus": swe.VENUS,
            "Saturn": swe.SATURN,
        }

        # 6. Print Results Table
        print(f"{'Body':<10} | {'True Lon':<10} | {'True Lat':<9} | {'App Lon':<10} | {'Δλ (arcmin)':<12}")
        print("-" * 68)
        for name, pid in grahas.items():
            # Get true geocentric tropical positions (no FLG_SIDEREAL flag)
            res = swe.calc_ut(jd_ut, pid, _flags(speed=True))
            true_lon = res[0][0] % 360.0
            true_lat = res[0][1]
            
            # Compute apparent position using Surya Siddhanta method
            app_pos = solver.apparent_longitude(true_lon, true_lat, lst_deg)
            
            delta_lambda = (((app_pos["apparent_longitude_deg"] - true_lon + 180.0) % 360.0) - 180.0) * 60.0
            
            print(
                f"{name:<10} | "
                f"{true_lon:10.4f}° | "
                f"{true_lat:9.4f}° | "
                f"{app_pos['apparent_longitude_deg']:10.4f}° | "
                f"{delta_lambda:12.4f}'"
            )
        print("=================================================================")
    except Exception as e:
        print(f"Error executing application: {e}")


if __name__ == "__main__":
    run_interactive_app()
