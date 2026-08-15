# Dṛkkarman by Vector Geometry

This repository contains source codes pertaining to the paper titled **"Dṛkkarman by vector geometry: exact apparent coordinates and the multiplicity of apparent conjunctions"**.

## Implementations

There are three independent implementations provided in this repository:

1. **[`test_conjunction.py`](test_conjunction.py)**
   * **Description**: Solves apparent planetary conjunctions using the direct three-dimensional vector formulation of dṛkkarman. It first brackets the nearest true geocentric conjunction using daily scans, refines the moment via the Sūrya-Siddhānta rule (longitude gap divided by daily motion difference), and then samples the apparent gap on a fine grid to identify all zero-crossings (resolving cases of multiple conjunctions).

2. **[`test_ss_drkkarman.py`](test_ss_drkkarman.py)**
   * **Description**: Implements the classical two-stage dṛkkarman of the Sūrya-Siddhānta (Chapter 7: ayanadṛkkarman and akṣadṛkkarman, based on the Burgess 1860 formulation). It computes the apparent longitude of the seven primary grahas (Sun, Moon, Mars, Mercury, Jupiter, Venus, and Saturn) for a given time and location.

3. **[`test_vector_drkkarman.py`](test_vector_drkkarman.py)**
   * **Description**: Implements the Direct 3D Vector Method for computing both apparent longitude and apparent latitude directly from true equatorial/ecliptic coordinates using 3D Cartesian vector geometry, without intermediate two-stage decoupling. It evaluates and outputs the coordinates and coordinate shifts for the seven primary grahas.
   
---

## Installation & Setup

Before running the scripts, make sure to install the required Python packages.

1. **Clone or navigate** to the repository root directory.
2. **Install dependencies** using `pip`:
   ```bash
   pip install -r requirements.txt
   ```
   *Note: This installs dependencies such as `pyswisseph` (Swiss Ephemeris Python bindings), `geopy`, `timezonefinder`, `pytz`, `numpy`, and others.*

---

## Execution Instructions

All three files are interactive command line applications. When executed, they will prompt you to enter:
* Local Date (e.g., `YYYY-MM-DD`, with a default provided)
* Local Time (e.g., `HH:MM:SS`, with a default provided)
* Observer Place/City (e.g., `New York, USA` or `Ujjain, India`, with a default provided)
* Target planets (only for the conjunction solver)

The scripts dynamically resolve coordinates via Nominatim and determine local timezones and Local Sidereal Time (LST) accordingly.

### 1. Running the Conjunction Solver
To compute apparent planetary conjunctions using the 3D Vector Method:
```bash
python test_conjunction.py
```

### 2. Running the Surya-Siddhanta Two-Stage Dṛkkarman
To compute apparent longitudes of the seven grahas using the classic Sūrya-Siddhānta formulation:
```bash
python test_ss_drkkarman.py
```

### 3. Running the Direct 3D Vector Dṛkkarman
To compute apparent coordinates (both longitude and latitude) of the seven grahas using the Direct 3D Vector formulation:
```bash
python test_vector_drkkarman.py
```
