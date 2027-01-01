# %% [markdown]
# # 01 · First look at a clinical table
#
# **Goal:** open a table, understand what one row is, summarise columns, filter rows, count things.
#
# **Data:** `hospital/patients.csv` and `hospital/encounters.csv`, imitating the MIMIC-IV EHR.
#
# **Read first:** `docs/01_clinical_data_primer.md` sections 1 and 2.
#
# pandas vocabulary used here: `read_csv`, `head`, `shape`, `info`, `describe`, `value_counts`,
# `isna`, boolean filtering (`df[df.col > 5]`), `groupby`, `agg`, `plot`.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

DATA = Path("..") / "data" / "hospital"
pts = pd.read_csv(DATA / "patients.csv")
enc = pd.read_csv(DATA / "encounters.csv")

# %% [markdown]
# ## 1. What is one row?
#
# Look at the first few rows of each table and at the column types. Then answer, in the text cell
# below: what does one row of `pts` represent, and one row of `enc`? Which column identifies a row
# in each?

# %%
pts.head()

# %%
enc.head()

# %%
enc.info()

# %% [markdown]
# *Your answer:* one row of `pts` is ...; one row of `enc` is ...; the keys are ...

# %% [markdown] tags=["solution"]
# *Answer:* one row of `pts` is a **person** (key `subject_id`); one row of `enc` is a **hospital
# stay** (key `hadm_id`). A person can have many stays, so `subject_id` repeats in `enc`.

# %% [markdown]
# ## 2. Is the key unique?
#
# Check that `subject_id` is unique in `pts` and `hadm_id` is unique in `enc`. Then count how many
# distinct patients appear in `enc`. Is that the same as the number of rows in `pts`? Why not?

# %% tags=["solution"]
# --- your code from here
print("subject_id unique in pts:", pts["subject_id"].is_unique)
print("hadm_id unique in enc:   ", enc["hadm_id"].is_unique)
print("patients:", len(pts), " distinct patients with a stay:", enc["subject_id"].nunique())

# %% [markdown] tags=["solution"]
# Some patients are registered but never admitted, so they have no row in `enc`. That is normal in
# EHR extracts and it is why the choice of join type matters in the next exercise.

# %% [markdown]
# ## 3. Summarise columns
#
# - `describe()` on the numeric columns of `enc`. What is the median length of stay? The maximum?
# - `value_counts()` of `admission_type`. Which type is most common?
# - What fraction of `marital_status` is missing?
#
# Hint: `df.col.isna().mean()` gives the fraction missing.

# %% tags=["solution"]
# --- your code from here
display(enc[["los_days"]].describe().round(2))
print()
print(enc["admission_type"].value_counts())
print()
print("marital_status missing:", round(enc["marital_status"].isna().mean(), 3))

# %% [markdown]
# ## 4. Histograms
#
# Plot a histogram of `los_days`. It will be hard to read. Why? Try `bins=60` and then try plotting
# `np.log10(enc.los_days)` instead. Which summary statistic (mean or median) is the honest one for
# a variable shaped like this?

# %% tags=["solution"]
# --- your code from here
fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
enc["los_days"].plot.hist(bins=60, ax=axes[0], edgecolor="white")
axes[0].set_xlabel("Length of stay (days)")
np.log10(enc["los_days"]).plot.hist(bins=40, ax=axes[1], edgecolor="white")
axes[1].set_xlabel("log10 length of stay")
plt.tight_layout()
plt.show()
print("mean LOS  :", enc["los_days"].mean().round(2))
print("median LOS:", enc["los_days"].median().round(2))

# %% [markdown] tags=["solution"]
# Length of stay is right-skewed: most stays are short and a few are very long. The mean is pulled
# up by the tail; the median (with IQR) describes the typical stay.

# %% [markdown]
# ## 5. Filter and count
#
# 1. How many stays were emergency admissions (`admission_type == "EW EMER."`)?
# 2. Among those, how many ended in death (`hospital_expire_flag == 1`)? What is the in-hospital
#    mortality as a percentage?
# 3. Same two numbers for `ELECTIVE` admissions. Compare.

# %% tags=["solution"]
# --- your code from here
for kind in ["EW EMER.", "ELECTIVE"]:
    sub = enc[enc["admission_type"] == kind]
    deaths = sub["hospital_expire_flag"].sum()
    print(f"{kind:<10} stays={len(sub):>5}  deaths={deaths:>3}  mortality={100 * deaths / len(sub):.1f}%")

# %% [markdown]
# ## 6. Group and aggregate
#
# Use `groupby("admission_type")` to produce one table with, per admission type: number of stays,
# median length of stay, and in-hospital mortality (the mean of `hospital_expire_flag`). Sort it by
# mortality.
#
# Hint: `enc.groupby("admission_type").agg(n=("hadm_id", "size"), ...)`

# %% tags=["solution"]
# --- your code from here
by_type = (enc.groupby("admission_type")
              .agg(n=("hadm_id", "size"),
                   median_los=("los_days", "median"),
                   mortality=("hospital_expire_flag", "mean"))
              .sort_values("mortality", ascending=False))
by_type["mortality"] = (100 * by_type["mortality"]).round(1)
by_type

# %% [markdown]
# ## 7. A bar chart
#
# Plot in-hospital mortality by admission type as a horizontal bar chart. Label the axis with units
# (%). Give the chart a title that states the finding, not the variable ("Emergency admissions have
# the highest in-hospital mortality", not "Mortality by type").

# %% tags=["solution"]
# --- your code from here
ax = by_type["mortality"].sort_values().plot.barh(figsize=(7, 4))
ax.set_xlabel("In-hospital mortality (%)")
ax.set_ylabel("")
ax.set_title("Emergency and urgent admissions carry the highest in-hospital mortality")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Check yourself
#
# - `pts` has 4,000 rows; `enc` has 5,764 rows; about 3,720 distinct patients have at least one stay.
# - The median length of stay is about 2.2 days; the maximum is around 50.
# - `EW EMER.` is the most common admission type.
# - Emergency mortality is about 5%; elective mortality is well under 1%.
#
# ## What you practised
#
# Reading a CSV, telling a patient table from an encounter table, checking keys, describing skewed
# variables honestly, filtering with boolean masks, grouping, and making a chart whose title is a
# sentence.
