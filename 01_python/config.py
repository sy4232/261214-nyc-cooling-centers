"""CCP project config — paths and public dataset identifiers."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]          # 260615_CCP/
DATA = ROOT / "data"
RAW = DATA / "raw"
PROC = DATA / "processed"
OUT = ROOT / "output"
FIG = OUT / "figures"
TAB = OUT / "tables"
for p in (RAW, PROC, FIG, TAB):
    p.mkdir(parents=True, exist_ok=True)

# heat-wave event (env CCP_EVENT; default 2022 = design event). Other events are robustness checks:
# the hottest 7-day windows of 2019 and 2025 in the NYS Mesonet NYC record (cc104). EV_TAG suffixes outputs.
import os as _os, datetime as _dt
EVENT = _os.environ.get("CCP_EVENT", "2022")
_EV = {"2022": "2022-07-19", "2019": "2019-07-16", "2025": "2025-06-19"}
_d0 = _dt.date.fromisoformat(_EV[EVENT])
EV_DAYS = [str(_d0 + _dt.timedelta(days=i)) for i in range(7)]
EV_WINDOW = (str(_d0 - _dt.timedelta(days=7)), str(_d0 + _dt.timedelta(days=9)))   # UTC, covers 5-day spin-up
EV_TAG = "" if EVENT == "2022" else f"_ev{EVENT}"

# NYC Open Data (Socrata) dataset ids
SOCRATA_DOMAIN = "data.cityofnewyork.us"
DS = {
    "hyperlocal_temp": "qdq3-9eqn",   # Hyperlocal Temperature Monitoring (street-tree air-temp sensors, 2018+)
    "coolit_sites": "h2bn-gu9k",      # Cool It! NYC - Cooling Sites (OUTDOOR: misting/spray) — not indoor centers
    "building_footprints": "5zhs-2jue",  # BUILDING (has height_roof, ground_elevation) -> DSM for SVF
}

# OFFICIAL NYC Cooling Center program — backend of finder.nyc.gov/coolingcenters (NYC OEM/OTI).
# 1,352 features; 485 indoor "Cooling Center" (Admin-Code) + 15 other indoor; 761 spray + 91 pool outdoor.
# Fields incl. NYCEM_ID, Location_type, Space_type, Finder_status, hours, Accessible, Age_restriction.
COOL_OPTIONS_URL = ("https://services6.arcgis.com/yG5s3afENB5iO9fj/arcgis/rest/services/"
                    "Cool_Options/FeatureServer/0/query")

# study geography
NYC_BBOX = dict(min_lon=-74.30, min_lat=40.47, max_lon=-73.68, max_lat=40.93)

# physiological parameters (literature; cite in manuscript)
RECOVERY = {  # Meade & Kenny 2023, daylong heat-wave simulation, older adults
    "dTc_during_C": -0.8,     # core temp reduction at end of cooling-center dwell
    "dTc_1h_after_C": -0.3,   # residual reduction 1 h after returning to heat
}
WALK_SPEED_MS = 0.89          # ~2 mph (OSHA casual pace used by accessibility lit)
