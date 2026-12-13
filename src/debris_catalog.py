"""Published ATSB / Malaysian ICAO Annex 13 MH370 debris recovery catalog.

Sources:
  - ATSB Final Report AE-2014-054 (3 Oct 2017), Table / Section on recovered debris.
  - Malaysian ICAO Annex 13 Safety Investigation Team for MH370,
    'Summary of Possible MH370 Debris Recovered' (Apr 2017 & Jul 2018 Final Report).

Release epoch: 2014-03-08 (UTC).
"""
from __future__ import annotations

from datetime import date
import numpy as np

from .geometry import assign_coastal_stratum

T0_DATE = date(2014, 3, 8)

# Published confirmed, almost certain, and highly likely items with documented dates, locations, and finder class
MH370_DEBRIS_CATALOG = [
    {
        "item_id": "MOT-01",
        "description": "Right flaperon",
        "date": "2015-07-29",
        "location": "Saint-Andre, Reunion",
        "lat": -20.96,
        "lon": 55.66,
        "tier": "confirmed",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-02",
        "description": "Right wing No. 7 flap track fairing (676EB)",
        "date": "2015-12-27",
        "location": "Daghatane Beach, Mozambique",
        "lat": -24.64,
        "lon": 35.12,
        "tier": "almost_certain",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-03",
        "description": "Right horizontal stabiliser panel (NO STEP)",
        "date": "2016-02-27",
        "location": "Paluma Sandbank, Vilankulo, Mozambique",
        "lat": -22.00,
        "lon": 35.33,
        "tier": "almost_certain",
        "finder_class": "blaine_gibson",
        "expedition": True,
    },
    {
        "item_id": "MOT-04",
        "description": "Engine nose cowl segment (Rolls-Royce)",
        "date": "2016-03-22",
        "location": "Mossel Bay, South Africa",
        "lat": -34.18,
        "lon": 22.15,
        "tier": "almost_certain",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-05",
        "description": "Door R1 stowage closet interior panel",
        "date": "2016-03-30",
        "location": "Rodrigues Island, Mauritius",
        "lat": -19.72,
        "lon": 63.43,
        "tier": "almost_certain",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-06",
        "description": "Right-hand engine fan cowling segment",
        "date": "2016-04-24",
        "location": "South of Chidenguele, Mozambique",
        "lat": -25.00,
        "lon": 34.15,
        "tier": "almost_certain",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-07",
        "description": "Wing-body fairing segment",
        "date": "2016-04-30",
        "location": "Anvil Bay / Chemucane, Mozambique",
        "lat": -26.18,
        "lon": 32.96,
        "tier": "highly_likely",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-10",
        "description": "Left outboard aft flap section",
        "date": "2016-05-10",
        "location": "Ilot Bernache, Mauritius",
        "lat": -20.03,
        "lon": 57.69,
        "tier": "confirmed",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-08",
        "description": "Flap support fairing tail cone",
        "date": "2016-05-24",
        "location": "Gris Gris Beach, Mauritius",
        "lat": -20.52,
        "lon": 57.53,
        "tier": "highly_likely",
        "finder_class": "independent_local",
        "expedition": False,
    },
    {
        "item_id": "MOT-11",
        "description": "Seat-back monitor surround / interior panel",
        "date": "2016-06-06",
        "location": "Riake Beach, Nosy Boraha, Madagascar",
        "lat": -16.82,
        "lon": 49.95,
        "tier": "highly_likely",
        "finder_class": "blaine_gibson",
        "expedition": True,
    },
    {
        "item_id": "MOT-12",
        "description": "Wing trailing edge / exterior panel fragment",
        "date": "2016-06-06",
        "location": "Riake Beach, Nosy Boraha, Madagascar",
        "lat": -16.82,
        "lon": 49.95,
        "tier": "highly_likely",
        "finder_class": "blaine_gibson",
        "expedition": True,
    },
    {
        "item_id": "MOT-16",
        "description": "Cabin interior / galley panel",
        "date": "2016-06-12",
        "location": "Antsiraka Beach, Pointe a Larree, Madagascar",
        "lat": -16.83,
        "lon": 49.72,
        "tier": "highly_likely",
        "finder_class": "blaine_gibson",
        "expedition": True,
    },
    {
        "item_id": "MOT-18",
        "description": "Nose landing gear / fairing fragment",
        "date": "2016-06-12",
        "location": "Antsiraka Beach, Pointe a Larree, Madagascar",
        "lat": -16.83,
        "lon": 49.72,
        "tier": "highly_likely",
        "finder_class": "blaine_gibson",
        "expedition": True,
    },
    {
        "item_id": "MOT-19",
        "description": "Right outboard flap",
        "date": "2016-06-20",
        "location": "Kojani, Pemba Island, Tanzania",
        "lat": -5.03,
        "lon": 39.85,
        "tier": "confirmed",
        "finder_class": "independent_local",
        "expedition": False,
    },
]


def load_debris_subset(subset: str = "independent_local") -> dict[str, np.ndarray]:
    """Return structured numpy arrays for a named subset of the MH370 debris catalog.

    Subsets:
      - 'independent_local': Primary strict dataset (excludes Blaine Gibson targeted expeditions).
      - 'confirmed_almost_certain': Confirmed + Almost Certain items only.
      - 'all_catalog': All 14 documented Confirmed/Almost Certain/Highly Likely items.
    """
    if subset == "independent_local":
        rows = [r for r in MH370_DEBRIS_CATALOG if not r["expedition"]]
    elif subset == "confirmed_almost_certain":
        rows = [r for r in MH370_DEBRIS_CATALOG if r["tier"] in ("confirmed", "almost_certain")]
    elif subset == "all_catalog":
        rows = list(MH370_DEBRIS_CATALOG)
    else:
        raise ValueError(f"Unknown subset: {subset}")

    times_d = np.array([(date.fromisoformat(r["date"]) - T0_DATE).days for r in rows], dtype=np.float64)
    lats = np.array([r["lat"] for r in rows], dtype=np.float64)
    lons = np.array([r["lon"] for r in rows], dtype=np.float64)
    strata = np.array([assign_coastal_stratum(r["lat"], r["lon"]) for r in rows], dtype=np.int32)
    exp = np.array([r["expedition"] for r in rows], dtype=bool)
    ids = [r["item_id"] for r in rows]
    locs = [r["location"] for r in rows]
    return {
        "item_ids": ids,
        "locations": locs,
        "times_d": times_d,
        "lats": lats,
        "lons": lons,
        "strata": strata,
        "expedition": exp,
    }
