import math
import sys
import os
import datetime
import pytz
import functools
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


@functools.lru_cache(maxsize=200000)
def obliquity_rad(jd_ut):
    """True obliquity of date, radians."""
    retvals, _ = swe.calc_ut(jd_ut, swe.ECL_NUT, swe.FLG_SWIEPH)
    return math.radians(retvals[0])


class Direct3DVectorDrkkarman:
    """
    Direct 3D Vector Method for Computing Apparent Longitude and Apparent Latitude.
    Uses standard 3D Cartesian vector geometry without intermediate two-stage decoupling.
    """
    def __init__(self, eps_deg: float = 24.0, phi_deg: float = 23.2):
        """
        :param eps_deg: Obliquity of the Ecliptic in degrees (default 24.0° as per SS)
        :param phi_deg: Observer Terrestrial Latitude in degrees (default 23.2° for Ujjayinī)
        """
        self.eps_deg = eps_deg
        self.eps_rad = math.radians(eps_deg)
        self.phi_deg = phi_deg
        self.phi_rad = math.radians(phi_deg)

    @staticmethod
    def dot(a: tuple, b: tuple) -> float:
        """3D Vector Dot Product"""
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    @staticmethod
    def cross(a: tuple, b: tuple) -> tuple:
        """3D Vector Cross Product"""
        return (
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]
        )

    @classmethod
    def normalize(cls, v: tuple) -> tuple:
        """Normalizes a 3D vector to unit length"""
        norm = math.sqrt(cls.dot(v, v))
        if norm < 1e-15:
            return None
        return (v[0] / norm, v[1] / norm, v[2] / norm)

    def compute_apparent_position(self, lam_deg: float, beta_deg: float, lst_deg: float, jd_ut: float = None) -> dict:
        """
        Computes apparent coordinates directly from true coordinates and LST.
        
        :param lam_deg: True Ecliptic Longitude in degrees
        :param beta_deg: True Ecliptic Latitude in degrees
        :param lst_deg: Observer Local Sidereal Time in degrees
        :param jd_ut: Optional Julian Date (UT) to calculate dynamic true obliquity of date.
                      If None, falls back to self.eps_rad.
        :return: Dictionary containing apparent longitude, apparent latitude, and total shift
        """
        if jd_ut is not None:
            eps_rad = obliquity_rad(jd_ut)
        else:
            eps_rad = self.eps_rad

        lam_r = math.radians(lam_deg)
        beta_r = math.radians(beta_deg)
        lst_r = math.radians(lst_deg)

        ce, se = math.cos(eps_rad), math.sin(eps_rad)

        # Step 1: Planet Unit Vector in Ecliptic Cartesian Frame
        P_ecl = (
            math.cos(beta_r) * math.cos(lam_r),
            math.cos(beta_r) * math.sin(lam_r),
            math.sin(beta_r)
        )

        # Rotate around X-axis by obliquity (epsilon) to get Equatorial Frame vector P
        P = (
            P_ecl[0],
            P_ecl[1] * ce - P_ecl[2] * se,
            P_ecl[1] * se + P_ecl[2] * ce
        )

        # Step 2: Observer's North Horizon Vector N in Equatorial Coordinates
        N = (
            -math.sin(self.phi_rad) * math.cos(lst_r),
            -math.sin(self.phi_rad) * math.sin(lst_r),
            math.cos(self.phi_rad)
        )

        # Step 3: Local Sky Observation Plane Normal M = (N x P) / ||N x P||
        M = self.normalize(self.cross(N, P))
        if M is None:
            return {
                "true_longitude_deg": lam_deg,
                "true_latitude_deg": beta_deg,
                "lst_deg": lst_deg,
                "apparent_longitude_deg": float("nan"),
                "apparent_latitude_deg": float("nan"),
                "total_shift_arcmin": float("nan")
            }

        # Step 4: Ecliptic Normal Vector K_ecl = (0, -sin(eps), cos(eps))
        K_ecl = (0.0, -se, ce)

        # Intersection Vector S_app = (M x K_ecl) / ||M x K_ecl||
        S_raw = self.cross(M, K_ecl)
        S_app = self.normalize(S_raw)
        if S_app is None:
            # If M and K_ecl are parallel, the observation plane coincides with the ecliptic.
            # In this case, the planet lies in the ecliptic, and the apparent position matches the true position.
            S_app = P
        else:
            # Hemisphere Selection: Ensure S_app lies in the hemisphere containing planet P
            if self.dot(S_app, P) < 0.0:
                S_app = (-S_app[0], -S_app[1], -S_app[2])

        # Step 5: Convert S_app back to Ecliptic Frame by rotating by -epsilon
        S_x_ecl = S_app[0]
        S_y_ecl = S_app[1] * ce + S_app[2] * se

        # Extract Direct Apparent Longitude
        lam_app_deg = math.degrees(math.atan2(S_y_ecl, S_x_ecl)) % 360.0

        # Extract Direct Apparent Latitude
        cos_sep = max(-1.0, min(1.0, self.dot(P, S_app)))
        sep_deg = math.degrees(math.acos(cos_sep))
        p_dot_k = self.dot(P, K_ecl)
        signed_beta_app_deg = sep_deg if p_dot_k >= 0.0 else -sep_deg

        # Total Shift
        shift_deg = (lam_app_deg - lam_deg + 180.0) % 360.0 - 180.0

        return {
            "true_longitude_deg": lam_deg,
            "true_latitude_deg": beta_deg,
            "lst_deg": lst_deg,
            "apparent_longitude_deg": lam_app_deg,
            "apparent_latitude_deg": signed_beta_app_deg,
            "total_shift_arcmin": shift_deg * 60.0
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
    print("      DRKKARMAN APP - Apparent Positions 3D Vector Solver       ")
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
        solver = Direct3DVectorDrkkarman(eps_deg=eps_deg, phi_deg=lat)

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
        print(f"{'Body':<10} | {'True Lon':<10} | {'True Lat':<9} | {'App Lon':<10} | {'App Lat':<9} | {'Δλ (arcmin)':<12} | {'Δβ (arcmin)':<12}")
        print("-" * 96)
        for name, pid in grahas.items():
            # Get true geocentric tropical positions (no FLG_SIDEREAL flag)
            res = swe.calc_ut(jd_ut, pid, _flags(speed=True))
            true_lon = res[0][0] % 360.0
            true_lat = res[0][1]
            
            # Compute apparent position using 3D vector method
            app_pos = solver.compute_apparent_position(true_lon, true_lat, lst_deg, jd_ut=jd_ut)
            
            delta_beta = (app_pos["apparent_latitude_deg"] - true_lat) * 60.0
            delta_lambda = (((app_pos["apparent_longitude_deg"] - true_lon + 180.0) % 360.0) - 180.0) * 60.0
            
            print(
                f"{name:<10} | "
                f"{true_lon:10.4f}° | "
                f"{true_lat:9.4f}° | "
                f"{app_pos['apparent_longitude_deg']:10.4f}° | "
                f"{app_pos['apparent_latitude_deg']:9.4f}° | "
                f"{delta_lambda:12.4f}' | "
                f"{delta_beta:12.4f}'"
            )
        print("=================================================================")
    except Exception as e:
        print(f"Error executing application: {e}")

if __name__ == "__main__":
    run_interactive_app()
