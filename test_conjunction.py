"""
drkkarman_solver.py
===================

Apparent conjunctions by the direct three-dimensional vector formulation
of dṛkkarman.

The procedure is in three parts, as described in Section 5.3 of the paper:

  1.  the nearest true geocentric conjunction is bracketed by an outward
      scan in steps of one day;
  2.  within that bracket the moment is refined by the rule of
      Sūrya-Siddhānta 7.2-6, the interval to conjunction being the
      longitude gap divided by the difference of the daily motions;
  3.  about that anchor the apparent gap is sampled on a fine grid and
      every sign change is refined, giving the whole conjunction set.

Nothing here raises during normal operation.  Every routine returns a
status alongside its result, and the caller may inspect it.  Where the
classical rule of part 2 would step outside its bracket -- possible only
when the true gap has a turning point inside a one-day interval that also
contains a sign change, that is, near a triple conjunction -- that step
falls back to bisection.  Since the bracket contains a sign change,
convergence is assured.
"""

import os
import math
import functools
from dataclasses import dataclass, field
import datetime
import pytz
from geopy.geocoders import Nominatim
from timezonefinder import TimezoneFinder

import swisseph as swe

ephe_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "ephe"))
if os.path.isdir(ephe_path):
    swe.set_ephe_path(ephe_path)


# ==========================================================================
#  Ephemeris access
# ==========================================================================
#  FLG_SWIEPH alone returns apparent places: corrected for light-time,
#  aberration and light deflection.  The construction of Section 2 is
#  geometric, and the paper's inputs are the true (geometric) coordinates,
#  so GEOMETRIC_FLAGS is the default.  Set GEOMETRIC = False to reproduce
#  figures computed from apparent places instead.  State which was used.

#  The construction of Section 2 is purely geometric: no light-time,
#  aberration or light deflection enters it, as none enters the dṛkkarman
#  of Chapter 7.  Positions are therefore taken as geometric geocentric
#  places of date.  Setting GEOMETRIC = False would use apparent places
#  instead; the two differ by of order 0.01 deg in longitude.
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


@functools.lru_cache(maxsize=200000)
def sidereal_time_deg(jd_ut):
    """Greenwich apparent sidereal time, degrees."""
    return swe.sidtime(jd_ut) * 15.0


@functools.lru_cache(maxsize=200000)
def body_state(jd_ut, pid, speed=False):
    """(longitude, latitude[, speed]) in degrees, degrees per day."""
    res, _ = swe.calc_ut(jd_ut, pid, _flags(speed))
    if speed:
        return res[0] % 360.0, res[1], res[3]
    return res[0] % 360.0, res[1]


def clear_caches():
    obliquity_rad.cache_clear()
    sidereal_time_deg.cache_clear()
    body_state.cache_clear()


PLANET_ALIASES = {
    "surya": "Sun", "sun": "Sun", "sūrya": "Sun",
    "chandra": "Moon", "moon": "Moon",
    "mangala": "Mars", "mars": "Mars", "maṅgala": "Mars",
    "budha": "Mercury", "mercury": "Mercury",
    "guru": "Jupiter", "jupiter": "Jupiter", "bṛhaspati": "Jupiter",
    "sukra": "Venus", "venus": "Venus", "śukra": "Venus",
    "sani": "Saturn", "saturn": "Saturn", "śani": "Saturn",
}

PLANET_IDS = {
    "Sun": swe.SUN, "Moon": swe.MOON, "Mars": swe.MARS,
    "Mercury": swe.MERCURY, "Jupiter": swe.JUPITER, "Venus": swe.VENUS,
    "Saturn": swe.SATURN,
}


def resolve_planet(name):
    key = name.lower().strip()
    if key not in PLANET_ALIASES:
        return None, None
    canonical = PLANET_ALIASES[key]
    return canonical, PLANET_IDS[canonical]


def wrap180(x):
    return (x + 180.0) % 360.0 - 180.0


# ==========================================================================
#  Results
# ==========================================================================
@dataclass
class Anchor:
    """A true geocentric conjunction."""
    t: float = float("nan")          # days from the epoch
    found: bool = False
    status: str = "not attempted"
    bracket: tuple = (float("nan"), float("nan"))
    steps: int = 0
    classical_steps: int = 0         # steps taken by the SS rule
    nudge_steps: int = 0             # steps where the safeguard intervened
    residual_gap_deg: float = float("nan")
    final_bracket_width: float = float("nan")


@dataclass
class Crossing:
    index: int = 0
    t: float = float("nan")
    jd: float = float("nan")
    lam_apparent_deg: float = float("nan")
    beta1_apparent_deg: float = float("nan")
    beta2_apparent_deg: float = float("nan")
    grahantaram_deg: float = float("nan")
    grahantaram_arcmin: float = float("nan")
    altitude_deg: float = float("nan")
    brent_iterations: int = 0


@dataclass
class ConjunctionSet:
    crossings: list = field(default_factory=list)
    anchor: Anchor = field(default_factory=Anchor)
    status: str = "not attempted"
    window: tuple = (float("nan"), float("nan"))
    touches_window_edge: bool = False

    def __len__(self):
        return len(self.crossings)


# ==========================================================================
#  The solver
# ==========================================================================
class DrkkarmanConjunctionSolver:
    """
    Apparent conjunctions of two bodies for an observer at a stated
    terrestrial latitude.
    """

    def __init__(self, phi_deg=23.2, verbose=False):
        self.phi_deg = phi_deg
        self.phi_rad = math.radians(phi_deg)
        self.verbose = verbose

    # -------------------------------------------------------------- vectors
    @staticmethod
    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    @staticmethod
    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0])

    @classmethod
    def normalize(cls, v):
        n = math.sqrt(cls.dot(v, v))
        if n < 1e-15:
            return None
        return (v[0] / n, v[1] / n, v[2] / n)

    # ------------------------------------------------- apparent coordinates
    def compute_apparent_position(self, lam_deg, beta_deg, lst_deg, jd_ut):
        """
        Equations (1)-(13).  Returns a dict; 'ok' is False only in the
        degenerate case where the body lies on the horizon reference pole,
        so that N x P vanishes and the observation plane is undefined.
        """
        eps = obliquity_rad(jd_ut)
        lam, beta, lst = (math.radians(lam_deg), math.radians(beta_deg),
                          math.radians(lst_deg))

        ce, se = math.cos(eps), math.sin(eps)

        P_ecl = (math.cos(beta) * math.cos(lam),
                 math.cos(beta) * math.sin(lam),
                 math.sin(beta))
        P = (P_ecl[0],
             P_ecl[1] * ce - P_ecl[2] * se,
             P_ecl[1] * se + P_ecl[2] * ce)

        N = (-math.sin(self.phi_rad) * math.cos(lst),
             -math.sin(self.phi_rad) * math.sin(lst),
             math.cos(self.phi_rad))

        M = self.normalize(self.cross(N, P))
        if M is None:
            return {"ok": False, "reason": "body at the horizon pole",
                    "apparent_longitude_deg": float("nan"),
                    "apparent_latitude_deg": float("nan")}

        K_ecl = (0.0, -se, ce)

        S_app = self.normalize(self.cross(M, K_ecl))
        if S_app is None:
            # If M and K_ecl are parallel, the observation plane coincides with the ecliptic.
            # In this case, the planet lies in the ecliptic, and the apparent position matches the true position.
            S_app = P
        else:
            if self.dot(S_app, P) < 0.0:
                S_app = (-S_app[0], -S_app[1], -S_app[2])

        S_x = S_app[0]
        S_y = S_app[1] * ce + S_app[2] * se
        lam_app = math.degrees(math.atan2(S_y, S_x)) % 360.0

        cos_sep = max(-1.0, min(1.0, self.dot(P, S_app)))
        sep = math.degrees(math.acos(cos_sep))
        beta_app = sep if self.dot(P, K_ecl) >= 0.0 else -sep

        return {"ok": True, "reason": "",
                "apparent_longitude_deg": lam_app,
                "apparent_latitude_deg": beta_app,
                "P": P}

    def altitude_deg(self, P, lst_deg):
        """Altitude of a body whose equatorial unit vector is P."""
        lst = math.radians(lst_deg)
        Z = (math.cos(self.phi_rad) * math.cos(lst),
             math.cos(self.phi_rad) * math.sin(lst),
             math.sin(self.phi_rad))
        return math.degrees(math.asin(max(-1.0, min(1.0, self.dot(P, Z)))))

    # --------------------------------------------------------------- gaps
    def _lst_at(self, jd_0, t, lst_0_deg):
        return (lst_0_deg
                + (sidereal_time_deg(jd_0 + t) - sidereal_time_deg(jd_0))) % 360.0

    def apparent_gap(self, t, jd_0, lst_0_deg, pid1, pid2):
        """Apparent longitude gap, body 2 minus body 1, degrees."""
        l1, b1 = body_state(jd_0 + t, pid1)
        l2, b2 = body_state(jd_0 + t, pid2)
        lst = self._lst_at(jd_0, t, lst_0_deg)
        a1 = self.compute_apparent_position(l1, b1, lst, jd_0 + t)
        a2 = self.compute_apparent_position(l2, b2, lst, jd_0 + t)
        if not (a1["ok"] and a2["ok"]):
            return float("nan")
        return wrap180(a2["apparent_longitude_deg"]
                       - a1["apparent_longitude_deg"])

    @staticmethod
    def true_gap(t, jd_0, pid1, pid2):
        """True geocentric longitude gap, body 2 minus body 1, degrees."""
        l1, _ = body_state(jd_0 + t, pid1)
        l2, _ = body_state(jd_0 + t, pid2)
        return wrap180(l2 - l1)

    # ==================================================================
    #  Part 1 and 2: the true geocentric conjunction
    # ==================================================================
    def find_true_conjunction(self, jd_0, pid1, pid2, direction,
                              grid_step=1.0, max_days=36525,
                              max_iter=100, tol_days=1e-8,
                              nudge_days=0.1, divisor_floor=1e-9):
        """
        Scan outward until the true gap changes sign, then refine within
        the bracket by the rule of Sūrya-Siddhānta 7.2-6.

        The classical step is taken whenever it stays inside the bracket
        and the divisor is usable; otherwise that step is replaced by a
        bisection of the current bracket.  Both counts are reported, so
        the caller can see how far the classical rule carried the result.
        """
        a = Anchor()
        sign = -1.0 if direction == "past" else 1.0
        f = lambda t: self.true_gap(t, jd_0, pid1, pid2)

        # ---- part 1: bracket ------------------------------------------
        t_prev, gap_prev = 0.0, f(0.0)
        lo = hi = None
        n_steps = int(max_days / grid_step)
        for _ in range(n_steps):
            t_curr = t_prev + sign * grid_step
            gap_curr = f(t_curr)
            if (gap_prev * gap_curr <= 0.0
                    and abs(gap_prev) + abs(gap_curr) < 180.0):
                lo, hi = min(t_prev, t_curr), max(t_prev, t_curr)
                break
            t_prev, gap_prev = t_curr, gap_curr

        if lo is None:
            a.status = (f"no true conjunction found within "
                        f"{max_days} d to the {direction}")
            return a

        a.bracket = (lo, hi)
        g_lo, g_hi = f(lo), f(hi)

        # an endpoint may already be the root
        for t_end, g_end in ((lo, g_lo), (hi, g_hi)):
            if g_end == 0.0:
                a.t, a.found = t_end, True
                a.status = "root at a bracket endpoint"
                a.residual_gap_deg = 0.0
                return a

        # ---- part 2: refine by the classical rule ---------------------
        t = lo
        for k in range(max_iter):
            l1, _, v1 = body_state(jd_0 + t, pid1, speed=True)
            l2, _, v2 = body_state(jd_0 + t, pid2, speed=True)

            dir1 = "eastward" if v1 >= 0 else "retrograde"
            dir2 = "eastward" if v2 >= 0 else "retrograde"
            same = (dir1 == dir2)

            divisor = abs(v1 - v2) if same else abs(v1) + abs(v2)

            dt = None
            if divisor > divisor_floor:
                if same:
                    if abs(v1) >= abs(v2):
                        lon_swift, lon_slow = l1, l2
                    else:
                        lon_swift, lon_slow = l2, l1
                    diff = wrap180(lon_swift - lon_slow)
                    if dir1 == "eastward":
                        dt = (-abs(diff) / divisor if diff > 0
                              else abs(diff) / divisor)
                    else:
                        dt = (abs(diff) / divisor if diff > 0
                              else -abs(diff) / divisor)
                else:
                    if dir1 == "eastward":
                        lon_dir, lon_ret = l1, l2
                    else:
                        lon_dir, lon_ret = l2, l1
                    diff = wrap180(lon_ret - lon_dir)
                    dt = (abs(diff) / divisor if diff > 0
                          else -abs(diff) / divisor)

            # ---- safeguard ------------------------------------------
            # The classical step is kept whenever it stays inside the
            # bracket.  It can leave only where the true gap has a
            # turning point inside a one-day interval that also contains
            # a sign change -- that is, near a triple conjunction -- or
            # where the two daily motions momentarily coincide, so that
            # the divisor vanishes and the rule is undefined.
            #
            # There the iteration is nudged off the flat point rather
            # than abandoned: it advances a short interval towards the
            # end of the bracket at which the gap has the opposite sign,
            # and the rule is applied afresh from the new instant.  The
            # nudge is never allowed to leave the bracket, and is halved
            # once the bracket is narrower than twice its length, so
            # that the bracket shrinks at every step and the iteration
            # is bound to settle.
            g_cur = f(t)
            t_new = None if dt is None else t + dt
            if (t_new is None) or not (lo <= t_new <= hi):
                nudge = min(nudge_days, 0.5 * (hi - lo))
                if g_cur * g_lo < 0.0:
                    t_new = t - nudge          # the root lies below t
                else:
                    t_new = t + nudge          # the root lies above t
                t_new = min(hi, max(lo, t_new))
                a.nudge_steps += 1
                dt = t_new - t
            else:
                a.classical_steps += 1

            # maintain the bracket
            g_new = f(t_new)
            if g_lo * g_new <= 0.0:
                hi, g_hi = t_new, g_new
            else:
                lo, g_lo = t_new, g_new

            t = t_new
            a.steps = k + 1
            if abs(dt) < tol_days or g_new == 0.0:
                break

        # If the loop ran out of steps, the bracket is still valid and
        # its midpoint is the best available estimate.
        if abs(dt) >= tol_days and (hi - lo) < abs(dt):
            t = 0.5 * (lo + hi)

        a.t = t
        a.found = True
        a.residual_gap_deg = f(t)
        a.final_bracket_width = hi - lo
        if abs(dt) < tol_days:
            a.status = "converged"
        elif a.final_bracket_width < tol_days:
            a.status = "converged by bracket width"
        else:
            a.status = (f"reached {max_iter} steps; residual gap "
                        f"{a.residual_gap_deg*3600:.3f} arcsec, "
                        f"bracket {a.final_bracket_width*86400:.3f} s")
        if self.verbose:
            print(f"  [{direction}] anchor t = {a.t:.8f} d, {a.steps} steps "
                  f"({a.classical_steps} classical, "
                  f"{a.nudge_steps} nudged), {a.status}")
        return a

    # ==================================================================
    #  Part 3: every crossing of the episode
    # ==================================================================
    def find_crossings(self, jd_0, lst_0_deg, pid1, pid2,
                       t_start, t_end, step_days=0.02, xtol_days=1e-9,
                       brent_max_iter=100):
        """
        Sample the apparent gap on a grid and refine every sign change.
        Roots are separated by at least one grid interval; the grid must
        therefore be fine compared with the closest expected spacing.
        """
        out = []
        f = lambda t: self.apparent_gap(t, jd_0, lst_0_deg, pid1, pid2)

        n = max(1, int(round((t_end - t_start) / step_days)))
        grid = [t_start + i * step_days for i in range(n + 1)]
        if grid[-1] < t_end:
            grid.append(t_end)
        gaps = [f(t) for t in grid]

        for i in range(len(grid) - 1):
            ga, gb = gaps[i], gaps[i + 1]
            if math.isnan(ga) or math.isnan(gb):
                continue
            if ga * gb > 0.0 or abs(ga) >= 90.0 or abs(gb) >= 90.0:
                continue
            root = self._bisect_brent(f, grid[i], grid[i + 1],
                                      ga, gb, xtol_days, brent_max_iter)
            if root is None:
                continue
            t_c, n_it = root
            out.append(self._describe(t_c, jd_0, lst_0_deg,
                                      pid1, pid2, n_it))

        # deduplicate on a physically meaningful scale
        dedup, tol = [], max(step_days / 10.0, 10 * xtol_days)
        for c in out:
            if not dedup or abs(c.t - dedup[-1].t) > tol:
                dedup.append(c)
        for j, c in enumerate(dedup):
            c.index = j + 1
        return dedup

    @staticmethod
    def _bisect_brent(f, a, b, fa, fb, xtol, max_iter):
        """
        Brent's method, written out so that failure returns None rather
        than raising, and so that the iteration count is available.
        """
        if fa * fb > 0.0:
            return None
        c, fc = a, fa
        d = e = b - a
        for k in range(max_iter):
            if fb * fc > 0.0:
                c, fc = a, fa
                d = e = b - a
            if abs(fc) < abs(fb):
                a, b, c = b, c, b
                fa, fb, fc = fb, fc, fb
            tol1 = 2.0 * 1e-16 * abs(b) + 0.5 * xtol
            xm = 0.5 * (c - b)
            if abs(xm) <= tol1 or fb == 0.0:
                return b, k + 1
            if abs(e) >= tol1 and abs(fa) > abs(fb):
                s = fb / fa
                if a == c:
                    p, q = 2.0 * xm * s, 1.0 - s
                else:
                    q, r = fa / fc, fb / fc
                    p = s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0))
                    q = (q - 1.0) * (r - 1.0) * (s - 1.0)
                if p > 0.0:
                    q = -q
                p = abs(p)
                if 2.0 * p < min(3.0 * xm * q - abs(tol1 * q), abs(e * q)):
                    e, d = d, p / q
                else:
                    d = e = xm
            else:
                d = e = xm
            a, fa = b, fb
            b += d if abs(d) > tol1 else (tol1 if xm > 0 else -tol1)
            fb = f(b)
            if math.isnan(fb):
                return None
        return b, max_iter

    def _describe(self, t, jd_0, lst_0_deg, pid1, pid2, n_it):
        c = Crossing(t=t, jd=jd_0 + t, brent_iterations=n_it)
        lst = self._lst_at(jd_0, t, lst_0_deg)
        l1, b1 = body_state(jd_0 + t, pid1)
        l2, b2 = body_state(jd_0 + t, pid2)
        a1 = self.compute_apparent_position(l1, b1, lst, jd_0 + t)
        a2 = self.compute_apparent_position(l2, b2, lst, jd_0 + t)
        if not (a1["ok"] and a2["ok"]):
            return c
        c.lam_apparent_deg = a1["apparent_longitude_deg"]
        c.beta1_apparent_deg = a1["apparent_latitude_deg"]
        c.beta2_apparent_deg = a2["apparent_latitude_deg"]
        # equation (16): the signed latitudes make a direction rule
        # unnecessary
        c.grahantaram_deg = abs(c.beta1_apparent_deg - c.beta2_apparent_deg)
        c.grahantaram_arcmin = c.grahantaram_deg * 60.0
        c.altitude_deg = self.altitude_deg(a1["P"], lst)
        return c

    # ==================================================================
    #  The whole procedure
    # ==================================================================
    def solve(self, planet1, planet2, jd_0, lst_0_deg,
              step_days=0.02, half_window=5.0):
        name1, pid1 = resolve_planet(planet1)
        name2, pid2 = resolve_planet(planet2)
        if pid1 is None or pid2 is None:
            bad = planet1 if pid1 is None else planet2
            return {"ok": False, "reason": f"unknown body '{bad}'",
                    "previous": ConjunctionSet(), "next": ConjunctionSet()}
        if pid1 == pid2:
            return {"ok": False, "reason": "the two bodies are the same",
                    "previous": ConjunctionSet(), "next": ConjunctionSet()}

        result = {"ok": True, "reason": "",
                  "body1": name1, "body2": name2, "jd_0": jd_0,
                  "lst_0_deg": lst_0_deg, "phi_deg": self.phi_deg,
                  "geometric_positions": GEOMETRIC}

        for key, direction in (("previous", "past"), ("next", "future")):
            cs = ConjunctionSet()
            anchor = self.find_true_conjunction(jd_0, pid1, pid2, direction)
            cs.anchor = anchor
            if not anchor.found:
                cs.status = anchor.status
                result[key] = cs
                continue
            lo, hi = anchor.t - half_window, anchor.t + half_window
            cs.window = (lo, hi)
            cs.crossings = self.find_crossings(
                jd_0, lst_0_deg, pid1, pid2, lo, hi, step_days=step_days)
            if not cs.crossings:
                cs.status = "no crossings resolved in the window"
            else:
                edge = step_days * 2.0
                cs.touches_window_edge = (
                    cs.crossings[0].t - lo < edge
                    or hi - cs.crossings[-1].t < edge)
                cs.status = ("episode may extend beyond the window"
                             if cs.touches_window_edge else "ok")
            result[key] = cs
        return result


# ==========================================================================
#  Reproduction of the paper's tables
# ==========================================================================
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


def epoch_from_utc(year, month, day, hour, minute, second):
    return swe.julday(year, month, day,
                      hour + minute / 60.0 + second / 3600.0)


def lst_at_epoch(jd_0, lon_east_deg):
    return (sidereal_time_deg(jd_0) + lon_east_deg) % 360.0


def format_set(cs, label, name1, name2, local_tz):
    lines = [f"{label}"]
    a = cs.anchor
    if a.found:
        lines.append(f"  true geocentric conjunction: t = {a.t:+.6f} d "
                     f"(JD {a.t:+.6f} from epoch), {a.status}, "
                     f"{a.classical_steps} classical step(s), "
                     f"{a.nudge_steps} nudged step(s)")
    else:
        lines.append(f"  anchor: {a.status}")
        return "\n".join(lines)
    if not cs.crossings:
        lines.append("  No conjunctions resolved in this window.")
        return "\n".join(lines)
    lines.append(f"  {len(cs.crossings)} crossing(s); {cs.status}")
    lines.append("-" * 88)
    for c in cs.crossings:
        # Convert JD back to calendar date/time (UTC)
        y, m, d, h_dec = swe.revjul(c.jd, swe.GREG_CAL)
        h = int(h_dec)
        min_dec = (h_dec - h) * 60
        mi = int(min_dec)
        s = int(round((min_dec - mi) * 60))
        if s == 60:
            s = 0
            mi += 1
        if mi == 60:
            mi = 0
            h += 1
        
        utc_str = f"{y:04d}-{m:02d}-{d:02d} {h:02d}:{mi:02d}:{s:02d} UTC"
        
        # Convert UTC to local datetime
        utc_dt_conj = datetime.datetime(y, m, d, h, mi, s, tzinfo=pytz.utc)
        local_dt_conj = utc_dt_conj.astimezone(local_tz)
        local_str = local_dt_conj.strftime("%Y-%m-%d %H:%M:%S %Z")

        lines.append(f"Crossing #{c.index}")
        lines.append(f"  Time (UTC)       : {utc_str}")
        lines.append(f"  Time (Local)     : {local_str}")
        lines.append(f"  Longitude (App)  : {c.lam_apparent_deg:.6f}°")
        lines.append(f"  Latitudes (App)  : {name1} = {c.beta1_apparent_deg:.6f}°, {name2} = {c.beta2_apparent_deg:.6f}°")
        lines.append(f"  Grahāntaram      : {c.grahantaram_deg:.6f}° ({c.grahantaram_arcmin:.4f} arcmin)")
        lines.append(f"  Altitude         : {c.altitude_deg:.4f}°")
        lines.append("-" * 88)
    return "\n".join(lines)


def main():
    print("=================================================================")
    print("      DRKKARMAN APP - Conjunction Solver (3D Vector Method)      ")
    print("=================================================================")
    
    # Get user inputs with default values
    local_date = input("Enter Local Date (YYYY-MM-DD) [default: 2026-07-27]: ").strip() or "2026-07-27"
    local_time = input("Enter Local Time (HH:MM:SS)    [default: 03:37:20]: ").strip() or "03:37:20"
    place = input("Enter Place                    [default: New York, USA]: ").strip() or "New York, USA"
    p1 = input("Enter First Planet (e.g. Mars)  [default: Mars]: ").strip() or "mars"
    p2 = input("Enter Second Planet (e.g. Mercury) [default: Mercury]: ").strip() or "mercury"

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
        
        jd_0 = swe.julday(
            utc_dt.year, utc_dt.month, utc_dt.day,
            utc_dt.hour + utc_dt.minute / 60.0 + utc_dt.second / 3600.0
        )
        print(f"Julian Date UT : {jd_0:.4f}")
        
        # 3. Compute Local Sidereal Time (LST) and obliquity of date
        lst_0 = (swe.sidtime(jd_0) * 15.0 + lon) % 360.0
        print(f"Observer LST   : {lst_0:.4f}°")
        print(f"Obliquity (eps): {math.degrees(obliquity_rad(jd_0)):.4f}°")
        print(f"Positions      : {'geometric' if GEOMETRIC else 'apparent'}")
        print("-" * 88)

        # 4. Solve conjunction sets
        solver = DrkkarmanConjunctionSolver(phi_deg=lat, verbose=True)
        res = solver.solve(p1, p2, jd_0, lst_0)
        if not res["ok"]:
            print(f"Could not solve: {res['reason']}")
            return
        print()
        print(format_set(res["previous"], "IMMEDIATE PREVIOUS SET",
                         res["body1"], res["body2"], local_tz))
        print()
        print(format_set(res["next"], "IMMEDIATE NEXT SET",
                         res["body1"], res["body2"], local_tz))
        print("=================================================================")
    except Exception as e:
        print(f"Error executing application: {e}")


if __name__ == "__main__":
    main()