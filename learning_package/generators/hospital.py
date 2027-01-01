#!/usr/bin/env python3
"""Generate two linked, realistic-looking hospital tables modelled on MIMIC-IV.

Outputs (CSV, written to --out-dir):

  patients.csv    one row per patient, primary key ``subject_id``
  encounters.csv  one row per hospital stay, primary key ``hadm_id``,
                  foreign key ``subject_id`` -> patients.csv

The column names and value vocabularies follow the MIMIC-IV ``hosp`` module
(``patients`` and ``admissions`` tables) so the files can stand in for them
in pipelines, demos and tests.  Departures from MIMIC-IV are deliberate and
small:

  * ``race`` and ``language`` live on the patient table (MIMIC repeats them
    on every admission row).
  * ``los_days`` is pre-computed on the encounter table for convenience.
  * Dates are plausible calendar dates (2012-2022) rather than MIMIC's
    de-identification shift into the 2100s.  ``anchor_year`` is the year of
    the patient's first admission and ``anchor_age`` is their age that year,
    so age at any encounter = anchor_age + (admission year - anchor_year).

Everything is driven by a single RNG seed, so the same arguments always
produce byte-identical files.

Usage:
    python generate_hospital_data.py                       # 19,301 patients
    python generate_hospital_data.py --n-patients 500 --seed 7 --out-dir /tmp/x
"""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Vocabularies (values taken from the MIMIC-IV documentation)
# ---------------------------------------------------------------------------

ADMISSION_TYPES = [
    "EW EMER.",
    "URGENT",
    "OBSERVATION ADMIT",
    "EU OBSERVATION",
    "ELECTIVE",
    "SURGICAL SAME DAY ADMISSION",
    "DIRECT EMER.",
    "DIRECT OBSERVATION",
    "AMBULATORY OBSERVATION",
]
ADMISSION_TYPE_P = [0.30, 0.10, 0.17, 0.15, 0.08, 0.10, 0.04, 0.04, 0.02]

# Where a patient was admitted from, conditional on how they were admitted.
ADMISSION_LOCATION_BY_TYPE = {
    "EW EMER.": (["EMERGENCY ROOM", "TRANSFER FROM HOSPITAL"], [0.92, 0.08]),
    "URGENT": (
        ["EMERGENCY ROOM", "PHYSICIAN REFERRAL", "TRANSFER FROM HOSPITAL",
         "TRANSFER FROM SKILLED NURSING FACILITY"],
        [0.45, 0.25, 0.20, 0.10],
    ),
    "OBSERVATION ADMIT": (["EMERGENCY ROOM", "PHYSICIAN REFERRAL"], [0.85, 0.15]),
    "EU OBSERVATION": (["EMERGENCY ROOM"], [1.0]),
    "ELECTIVE": (
        ["PHYSICIAN REFERRAL", "CLINIC REFERRAL", "PROCEDURE SITE"],
        [0.70, 0.20, 0.10],
    ),
    "SURGICAL SAME DAY ADMISSION": (
        ["PHYSICIAN REFERRAL", "PROCEDURE SITE", "PACU"],
        [0.65, 0.20, 0.15],
    ),
    "DIRECT EMER.": (
        ["PHYSICIAN REFERRAL", "CLINIC REFERRAL", "TRANSFER FROM HOSPITAL"],
        [0.45, 0.25, 0.30],
    ),
    "DIRECT OBSERVATION": (["PHYSICIAN REFERRAL", "CLINIC REFERRAL"], [0.6, 0.4]),
    "AMBULATORY OBSERVATION": (
        ["WALK-IN/SELF REFERRAL", "CLINIC REFERRAL", "AMBULATORY SURGERY TRANSFER"],
        [0.4, 0.3, 0.3],
    ),
}

DISCHARGE_LOCATIONS = [
    "HOME",
    "HOME HEALTH CARE",
    "SKILLED NURSING FACILITY",
    "REHAB",
    "HOSPICE",
    "CHRONIC/LONG TERM ACUTE CARE",
    "AGAINST ADVICE",
    "PSYCH FACILITY",
    "ACUTE HOSPITAL",
    "ASSISTED LIVING",
    "OTHER FACILITY",
]

INSURANCE = ["Medicare", "Medicaid", "Private", "Other", "No charge"]

RACES = [
    "WHITE",
    "BLACK/AFRICAN AMERICAN",
    "HISPANIC/LATINO - PUERTO RICAN",
    "HISPANIC/LATINO - DOMINICAN",
    "HISPANIC OR LATINO",
    "ASIAN - CHINESE",
    "ASIAN",
    "WHITE - RUSSIAN",
    "WHITE - OTHER EUROPEAN",
    "BLACK/CAPE VERDEAN",
    "BLACK/CARIBBEAN ISLAND",
    "PORTUGUESE",
    "AMERICAN INDIAN/ALASKA NATIVE",
    "MULTIPLE RACE/ETHNICITY",
    "OTHER",
    "UNKNOWN",
    "UNABLE TO OBTAIN",
    "PATIENT DECLINED TO ANSWER",
]
RACE_P = [
    0.56, 0.12, 0.025, 0.012, 0.03, 0.02, 0.025, 0.015, 0.015, 0.008, 0.006,
    0.008, 0.003, 0.004, 0.06, 0.04, 0.025, 0.014,
]

LANGUAGES = ["ENGLISH", "SPANISH", "RUSSIAN", "PORTUGUESE", "CHINESE",
             "HAITIAN", "VIETNAMESE", "ARABIC", "OTHER", "?"]
LANGUAGE_P = [0.885, 0.035, 0.015, 0.012, 0.012, 0.006, 0.005, 0.004, 0.011, 0.015]

MARITAL_STATUSES = ["MARRIED", "SINGLE", "WIDOWED", "DIVORCED", ""]  # "" -> missing


def _norm(weights) -> np.ndarray:
    """Turn hand-written weights into a probability vector that sums to 1."""
    w = np.asarray(weights, dtype=float)
    return w / w.sum()


ADMISSION_TYPE_P = _norm(ADMISSION_TYPE_P)
RACE_P = _norm(RACE_P)
LANGUAGE_P = _norm(LANGUAGE_P)
ADMISSION_LOCATION_BY_TYPE = {k: (v[0], _norm(v[1])) for k, v in ADMISSION_LOCATION_BY_TYPE.items()}


# ---------------------------------------------------------------------------
# Patient-level generation
# ---------------------------------------------------------------------------

def _sample_adult_ages(rng: np.random.Generator, n: int) -> np.ndarray:
    """Age at first admission: a mix of younger and older adults.

    A two-component mixture gives the long left shoulder (obstetric and
    young-adult admissions) and the big older-adult hump that inpatient
    populations show.  MIMIC caps ages above 89 at 91, which we copy.
    """
    young = rng.normal(34, 10, size=n)
    old = rng.normal(67, 13, size=n)
    pick_old = rng.random(n) < 0.68
    ages = np.where(pick_old, old, young)
    ages = np.clip(np.round(ages), 18, 105).astype(int)
    ages[ages > 89] = 91
    return ages


def _year_group(year: int) -> str:
    start = 2012 + ((year - 2012) // 3) * 3
    return f"{start} - {start + 2}"


def _marital_probs(age: int) -> list[float]:
    if age < 30:
        return [0.22, 0.70, 0.00, 0.03, 0.05]
    if age < 50:
        return [0.52, 0.30, 0.01, 0.12, 0.05]
    if age < 70:
        return [0.55, 0.15, 0.08, 0.17, 0.05]
    return [0.40, 0.08, 0.37, 0.10, 0.05]


def _insurance_probs(age: int) -> list[float]:
    # Medicare dominates at 65+; otherwise a Private/Medicaid mix.
    if age >= 65:
        return [0.86, 0.04, 0.06, 0.03, 0.01]
    return [0.08, 0.27, 0.52, 0.10, 0.03]


# ---------------------------------------------------------------------------
# Encounter-level generation
# ---------------------------------------------------------------------------

_OBS_TYPES = {"OBSERVATION ADMIT", "EU OBSERVATION", "DIRECT OBSERVATION",
              "AMBULATORY OBSERVATION"}
_SCHEDULED_TYPES = {"ELECTIVE", "SURGICAL SAME DAY ADMISSION"}
_ED_TYPES = {"EW EMER.", "EU OBSERVATION", "OBSERVATION ADMIT"}


def _los_hours(rng: np.random.Generator, adm_type: str, age: int) -> float:
    """Length of stay in hours, log-normal with type-specific centres."""
    if adm_type in _OBS_TYPES:
        mu, sigma = np.log(26), 0.45          # ~1 day, rarely > 2.5 days
    elif adm_type == "SURGICAL SAME DAY ADMISSION":
        mu, sigma = np.log(60), 0.55          # 2-3 days
    elif adm_type == "ELECTIVE":
        mu, sigma = np.log(78), 0.60
    else:                                     # emergency / urgent
        mu, sigma = np.log(96), 0.75          # median 4 days, long right tail
    mu += 0.004 * max(age - 50, 0)            # older patients stay longer
    return float(np.clip(rng.lognormal(mu, sigma), 3, 24 * 120))


def _admit_datetime(rng: np.random.Generator, day: datetime, adm_type: str) -> datetime:
    """Pick an admission timestamp with a plausible hour-of-day profile."""
    if adm_type in _SCHEDULED_TYPES:
        # Scheduled cases arrive weekday mornings.
        while day.weekday() >= 5:
            day += timedelta(days=1)
        hour = int(np.clip(rng.normal(7.5, 1.5), 5, 15))
    else:
        # ED-driven admissions peak in the afternoon/evening.
        hour = int(np.clip(rng.normal(16, 5), 0, 23))
    minute = int(rng.integers(0, 60))
    return day.replace(hour=hour, minute=minute, second=0)


def _death_prob(adm_type: str, age: int) -> float:
    base = {"EW EMER.": 0.035, "URGENT": 0.030, "DIRECT EMER.": 0.028}.get(adm_type, 0.0)
    if adm_type == "ELECTIVE":
        base = 0.004
    elif adm_type == "SURGICAL SAME DAY ADMISSION":
        base = 0.003
    elif adm_type in _OBS_TYPES:
        base = 0.0015
    age_mult = 1.0 + max(age - 60, 0) / 25.0
    return min(base * age_mult, 0.35)


def _discharge_location(rng: np.random.Generator, adm_type: str, age: int, los_h: float) -> str:
    if adm_type in _OBS_TYPES:
        p = [0.86, 0.07, 0.02, 0.01, 0.0, 0.0, 0.03, 0.005, 0.005, 0.0, 0.0]
    elif age >= 75 and los_h > 96:
        p = [0.22, 0.24, 0.30, 0.10, 0.05, 0.03, 0.005, 0.005, 0.02, 0.02, 0.01]
    elif age >= 65:
        p = [0.45, 0.25, 0.14, 0.07, 0.02, 0.02, 0.01, 0.01, 0.015, 0.01, 0.005]
    else:
        p = [0.72, 0.13, 0.03, 0.04, 0.005, 0.01, 0.03, 0.02, 0.01, 0.0, 0.005]
    p = np.asarray(p) / np.sum(p)
    return str(rng.choice(DISCHARGE_LOCATIONS, p=p))


def _n_encounters(rng: np.random.Generator, age: int) -> int:
    """Encounters per patient: most have one, a heavy tail has many.

    Negative-binomial on top of 1, with older patients revisiting more.
    About 7% of patients have no hospital stay at all (they exist in the
    registration system only), which is useful for testing left joins.
    """
    if rng.random() < 0.07:
        return 0
    mean_extra = 0.35 + 0.012 * max(age - 40, 0)
    n_param, p_param = 0.6, 0.6 / (0.6 + mean_extra)
    return 1 + int(rng.negative_binomial(n_param, p_param))


# ---------------------------------------------------------------------------
# Main generator
# ---------------------------------------------------------------------------

def generate(n_patients: int, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)

    # ---- patients ---------------------------------------------------------
    subject_ids = rng.choice(np.arange(10_000_000, 20_000_000), size=n_patients, replace=False)
    subject_ids.sort()
    genders = rng.choice(["F", "M"], size=n_patients, p=[0.52, 0.48])
    anchor_ages = _sample_adult_ages(rng, n_patients)
    # First admission falls somewhere in 2012-2020; later ones follow.
    anchor_years = rng.integers(2012, 2021, size=n_patients)
    races = rng.choice(RACES, size=n_patients, p=RACE_P)
    languages = rng.choice(LANGUAGES, size=n_patients, p=LANGUAGE_P)
    # Non-English speakers skew toward matching race categories; keep it simple
    # but avoid obviously odd combinations.
    languages = np.where(
        (languages == "RUSSIAN") & ~np.char.startswith(races.astype(str), "WHITE"),
        "ENGLISH", languages,
    )

    providers = np.array([f"P{rng.integers(0, 36**5):05X}"[:6] for _ in range(450)])

    # ---- encounters -------------------------------------------------------
    hadm_pool = rng.choice(np.arange(20_000_000, 30_000_000), size=n_patients * 12, replace=False)
    hadm_cursor = 0

    enc_rows: list[dict] = []
    dod: list[str] = []

    for i in range(n_patients):
        sid = int(subject_ids[i])
        age0 = int(anchor_ages[i])
        year0 = int(anchor_years[i])
        marital = str(rng.choice(MARITAL_STATUSES, p=_norm(_marital_probs(age0))))

        n_enc = _n_encounters(rng, age0)
        # First admission: random day in the anchor year.
        day = datetime(year0, 1, 1) + timedelta(days=int(rng.integers(0, 365)))
        patient_died = False
        last_discharge: datetime | None = None
        age_at_last = age0
        insurance: str | None = None

        for k in range(n_enc):
            if patient_died:
                break
            if k > 0:
                # Gap to next stay: exponential, median ~4 months, min 1 day.
                gap_days = max(1.0, rng.exponential(180))
                day = last_discharge + timedelta(days=float(gap_days))
                if day.year > 2022:
                    break
            age = age0 + (day.year - year0)
            if age > 89:
                age = 91

            adm_type = str(rng.choice(ADMISSION_TYPES, p=ADMISSION_TYPE_P))
            # Observation stays rarely recur as the first stay for the frail;
            # nudge very old first-timers toward emergency admission.
            if age >= 85 and k == 0 and rng.random() < 0.4:
                adm_type = "EW EMER."

            admittime = _admit_datetime(rng, day, adm_type)
            los_h = _los_hours(rng, adm_type, age)
            dischtime = admittime + timedelta(hours=los_h)

            locs, loc_p = ADMISSION_LOCATION_BY_TYPE[adm_type]
            admission_location = str(rng.choice(locs, p=loc_p))

            # ED registration precedes admission for ED-sourced stays.
            if admission_location == "EMERGENCY ROOM" or adm_type in _ED_TYPES:
                ed_wait_h = float(np.clip(rng.lognormal(np.log(4.5), 0.6), 0.5, 30))
                edregtime = admittime - timedelta(hours=ed_wait_h)
                edouttime = admittime + timedelta(minutes=float(rng.integers(5, 240)))
                edreg_s = edregtime.strftime("%Y-%m-%d %H:%M:%S")
                edout_s = edouttime.strftime("%Y-%m-%d %H:%M:%S")
            else:
                edreg_s = edout_s = ""

            died = rng.random() < _death_prob(adm_type, age)
            if died:
                patient_died = True
                discharge_location = "DIED"
                deathtime_s = dischtime.strftime("%Y-%m-%d %H:%M:%S")
            else:
                discharge_location = _discharge_location(rng, adm_type, age, los_h)
                deathtime_s = ""

            # Insurance is sticky: drawn once, re-drawn when the patient
            # crosses 65 (Medicare eligibility) or with a small churn chance.
            if (insurance is None
                    or (age >= 65 and insurance != "Medicare" and age_at_last < 65)
                    or rng.random() < 0.05):
                insurance = str(rng.choice(INSURANCE, p=_norm(_insurance_probs(age))))
            # Marital status drifts occasionally between stays.
            if k > 0 and rng.random() < 0.06:
                marital = str(rng.choice(MARITAL_STATUSES, p=_norm(_marital_probs(age))))

            enc_rows.append({
                "subject_id": sid,
                "hadm_id": int(hadm_pool[hadm_cursor]),
                "admittime": admittime.strftime("%Y-%m-%d %H:%M:%S"),
                "dischtime": dischtime.strftime("%Y-%m-%d %H:%M:%S"),
                "deathtime": deathtime_s,
                "admission_type": adm_type,
                "admit_provider_id": str(rng.choice(providers)),
                "admission_location": admission_location,
                "discharge_location": discharge_location,
                "insurance": insurance,
                "marital_status": marital,
                "edregtime": edreg_s,
                "edouttime": edout_s,
                "hospital_expire_flag": int(died),
                "los_days": round(los_h / 24.0, 2),
            })
            hadm_cursor += 1
            last_discharge = dischtime
            age_at_last = age

        # Date of death on the patient table: in-hospital deaths, plus
        # post-discharge deaths within a year (age-dependent), as MIMIC gets
        # from state death records.
        if patient_died:
            dod.append(last_discharge.strftime("%Y-%m-%d"))
        elif last_discharge is not None:
            p_post = 0.004 + 0.0035 * max(age_at_last - 55, 0)
            if rng.random() < min(p_post, 0.25):
                d = last_discharge + timedelta(days=int(rng.integers(1, 366)))
                dod.append(d.strftime("%Y-%m-%d"))
            else:
                dod.append("")
        else:
            dod.append("")

    patients = pd.DataFrame({
        "subject_id": subject_ids,
        "gender": genders,
        "anchor_age": anchor_ages,
        "anchor_year": anchor_years,
        "anchor_year_group": [_year_group(int(y)) for y in anchor_years],
        "race": races,
        "language": languages,
        "dod": dod,
    })

    encounters = pd.DataFrame(enc_rows)
    encounters = encounters.sort_values(["subject_id", "admittime"]).reset_index(drop=True)
    return patients, encounters


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n-patients", type=int, default=19_301)
    ap.add_argument("--seed", type=int, default=20240101)
    ap.add_argument("--out-dir", type=Path, default=Path("data/synthetic_hospital"))
    args = ap.parse_args()

    patients, encounters = generate(args.n_patients, args.seed)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    p_path = args.out_dir / "patients.csv"
    e_path = args.out_dir / "encounters.csv"
    patients.to_csv(p_path, index=False)
    encounters.to_csv(e_path, index=False)

    n_linked = encounters["subject_id"].nunique()
    print(f"patients.csv   : {len(patients):>7,} rows -> {p_path}")
    print(f"encounters.csv : {len(encounters):>7,} rows -> {e_path}")
    print(f"patients with >=1 encounter: {n_linked:,} "
          f"({n_linked / len(patients):.1%}); "
          f"in-hospital deaths: {int(encounters['hospital_expire_flag'].sum()):,}")


if __name__ == "__main__":
    main()
