# %% [markdown]
# # 02 · Joining tables and working with dates
#
# **Goal:** combine the patient and encounter tables correctly, parse timestamps, compute
# intervals, and build a per-patient summary from per-encounter rows.
#
# **Data:** `hospital/patients.csv`, `hospital/encounters.csv`.
#
# **Read first:** primer section 2 (keys and joins) and 3 (dates).
#
# pandas vocabulary: `merge` (`how="left"` vs `"inner"`), `pd.to_datetime`, datetime arithmetic,
# `.dt` accessor, `sort_values`, `groupby().shift()`, `pd.cut`.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

DATA = Path("..") / "data" / "hospital"
pts = pd.read_csv(DATA / "patients.csv")
enc = pd.read_csv(DATA / "encounters.csv")

# %% [markdown]
# ## 1. Parse the timestamps
#
# `admittime`, `dischtime`, `deathtime`, `edregtime`, `edouttime` were read as text. Convert them
# with `pd.to_datetime`. Check `enc.dtypes` afterwards. Blank values should become `NaT`
# (not-a-time), the datetime version of `NaN`.

# %% tags=["solution"]
# --- your code from here
for col in ["admittime", "dischtime", "deathtime", "edregtime", "edouttime"]:
    enc[col] = pd.to_datetime(enc[col])
pts["dod"] = pd.to_datetime(pts["dod"])
enc.dtypes

# %% [markdown]
# ## 2. Recompute length of stay
#
# Compute `dischtime - admittime`. The result is a `Timedelta`. Convert it to days as a float
# (`.dt.total_seconds() / 86400`) and compare with the `los_days` column that came with the file.
# Do they agree? (Allow for rounding.)

# %% tags=["solution"]
# --- your code from here
los = (enc["dischtime"] - enc["admittime"]).dt.total_seconds() / 86400
print("max abs difference from los_days:", (los - enc["los_days"]).abs().max().round(3))

# %% [markdown]
# ## 3. Time spent in the emergency department
#
# For stays that came through the ED (`edregtime` not missing), compute hours from `edregtime` to
# `admittime`. Report the median and the 90th percentile. How many stays have no ED time?

# %% tags=["solution"]
# --- your code from here
ed_hours = (enc["admittime"] - enc["edregtime"]).dt.total_seconds() / 3600
print("stays without ED time:", ed_hours.isna().sum())
print("median ED wait (h):", ed_hours.median().round(2), " 90th percentile:", ed_hours.quantile(0.9).round(2))

# %% [markdown]
# ## 4. Left join versus inner join
#
# Join `pts` to `enc` on `subject_id` twice: once with `how="left"` (keep every patient) and once
# with `how="inner"` (keep only matches). Print the number of rows of each result and explain the
# difference. Which patients are in one and not the other?
#
# Then: why does the left join have *more* rows than `pts`, even though we kept "every patient"?

# %% tags=["solution"]
# --- your code from here
left = pts.merge(enc, on="subject_id", how="left")
inner = pts.merge(enc, on="subject_id", how="inner")
print("pts rows:", len(pts), " enc rows:", len(enc))
print("left join rows:", len(left), " inner join rows:", len(inner))
print("patients with no stay (blank hadm_id after left join):", left["hadm_id"].isna().sum())

# %% [markdown] tags=["solution"]
# The left join keeps the patients with no stay as rows with blank encounter columns; the inner join
# drops them. Both have more rows than `pts` because a patient with three stays becomes three rows:
# the join is one-to-many, so the result has the grain of `enc`, not of `pts`.

# %% [markdown]
# ## 5. Age at admission
#
# The patient table gives `anchor_age` in `anchor_year`. Age at an admission is
# `anchor_age + (year of admittime - anchor_year)`. Add an `age_at_admission` column to the inner
# join. Then bucket it with `pd.cut` into `<50`, `50-64`, `65-79`, `80+` and show in-hospital
# mortality per bucket.

# %% tags=["solution"]
# --- your code from here
df = inner.copy()
df["age_at_admission"] = df["anchor_age"] + (df["admittime"].dt.year - df["anchor_year"])
df["age_band"] = pd.cut(df["age_at_admission"], bins=[0, 49, 64, 79, 200], labels=["<50", "50-64", "65-79", "80+"])
out = df.groupby("age_band", observed=True).agg(n=("hadm_id", "size"), mortality=("hospital_expire_flag", "mean"))
out["mortality"] = (100 * out["mortality"]).round(1)
out

# %% [markdown]
# ## 6. Readmission within 30 days
#
# A classic quality measure. For each stay, find the patient's *next* stay and compute the gap from
# this discharge to the next admission. A stay is a "30-day readmission index" if that gap is 30
# days or less.
#
# Steps:
# 1. Sort `enc` by `subject_id` then `admittime`.
# 2. `groupby("subject_id")["admittime"].shift(-1)` gives the next admission time on each row.
# 3. Subtract `dischtime`, convert to days.
# 4. Count how many stays were followed by a readmission within 30 days, and what fraction of
#    stays that ended alive that is.
#
# Exclude stays that ended in death from the denominator (a dead patient cannot be readmitted).

# %% tags=["solution"]
# --- your code from here
e = enc.sort_values(["subject_id", "admittime"]).copy()
e["next_admit"] = e.groupby("subject_id")["admittime"].shift(-1)
e["days_to_next"] = (e["next_admit"] - e["dischtime"]).dt.total_seconds() / 86400
alive = e[e["hospital_expire_flag"] == 0]
readmit30 = (alive["days_to_next"] <= 30).sum()
print(f"30-day readmissions: {readmit30} of {len(alive)} live discharges ({100 * readmit30 / len(alive):.1f}%)")

# %% [markdown]
# ## 7. From encounter grain to patient grain
#
# Build a table with one row per patient and these columns: number of stays, total days in
# hospital, date of first admission, date of last discharge, and whether the patient ever died in
# hospital. Join it back to `pts` with a left join so patients with no stays appear with 0 stays.
#
# Hint: after `groupby("subject_id").agg(...)`, use `fillna` for the counts.

# %% tags=["solution"]
# --- your code from here
per_pt = (enc.groupby("subject_id")
             .agg(n_stays=("hadm_id", "size"),
                  total_days=("los_days", "sum"),
                  first_admit=("admittime", "min"),
                  last_discharge=("dischtime", "max"),
                  died_in_hospital=("hospital_expire_flag", "max")))
summary = pts.merge(per_pt, on="subject_id", how="left")
summary["n_stays"] = summary["n_stays"].fillna(0).astype(int)
summary["total_days"] = summary["total_days"].fillna(0)
print(summary["n_stays"].value_counts().sort_index().head(8))
summary.head()

# %% [markdown]
# ## 8. Deaths inside and outside hospital
#
# `pts.dod` records deaths from any source. `hospital_expire_flag` records deaths during a stay.
# How many patients died in total, how many of those in hospital, and how many after discharge?
# Use the per-patient table you just built.

# %% tags=["solution"]
# --- your code from here
died_any = summary["dod"].notna()
died_hosp = summary["died_in_hospital"].fillna(0).astype(bool)
print("died (any source):", died_any.sum())
print("died in hospital: ", (died_any & died_hosp).sum())
print("died after discharge:", (died_any & ~died_hosp).sum())

# %% [markdown]
# ## Check yourself
#
# - After the left join there are blank `hadm_id` rows for the ~280 patients with no stay.
# - Mortality rises steeply with age band.
# - The 30-day readmission rate is a few percent.
# - Most patients have exactly one stay; a small tail has five or more.
#
# ## What you practised
#
# Parsing timestamps, subtracting them, left vs inner joins and why the row count changes,
# computing derived variables (age at admission), per-group `shift` for "the next event", and
# collapsing an encounter-level table to a patient-level one.
