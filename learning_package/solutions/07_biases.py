# %% [markdown]
# # 07 · Two biases that fool everyone once
#
# **Goal:** see immortal-time bias and left truncation happen in data, learn to spot them, and apply
# the standard fixes.
#
# **Data:** `cohort.csv` and `data/nsclc/regimen_cancer_level_dataset.csv`.
#
# **Read first:** statistics primer section 5. Then Lévesque et al., *BMJ* 2010 (reading list).
#
# This notebook is the most important one in the package. The methods in 05 and 06 are easy to run;
# what separates a careful analyst from a careless one is asking "when was group membership decided?"

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.plotting import add_at_risk_counts

cohort = pd.read_csv("cohort.csv")
reg = pd.read_csv(Path("..") / "data" / "nsclc" / "regimen_cancer_level_dataset.csv")
reg.head()

# %% [markdown]
# ## Part A · Immortal-time bias
#
# Osimertinib is a drug for EGFR-mutant lung cancer. Clinicians in this (simulated) cohort gave it
# mostly as a *second* treatment, after an older drug stopped working. We want to know whether
# patients who received it lived longer.
#
# ### 1. The naive comparison
#
# Among EGFR-mutant patients who received any treatment for advanced disease (they appear in `reg`),
# split into "ever received osimertinib" and "never did". Compare overall survival **from
# diagnosis** with KM and log-rank, as cBioPortal would if you made two patient groups.

# %% tags=["solution"]
# --- your code from here
egfr = cohort[cohort["EGFR"] == 1].copy()
treated = egfr[egfr["record_id"].isin(reg["record_id"])].copy()
osi_ids = reg.loc[reg["regimen_drugs"] == "Osimertinib", "record_id"].unique()
treated["osi"] = treated["record_id"].isin(osi_ids).astype(int)

def km_compare(df, flag, time, event, labels, title):
    fig, ax = plt.subplots(figsize=(8, 5))
    fits = []
    for val, lab in zip([1, 0], labels):
        m = df[flag] == val
        k = KaplanMeierFitter().fit(df.loc[m, time], df.loc[m, event], label=f"{lab} (n={m.sum()})")
        k.plot_survival_function(ax=ax); fits.append(k)
    add_at_risk_counts(*fits, ax=ax)
    lr = logrank_test(df.loc[df[flag] == 1, time], df.loc[df[flag] == 0, time],
                      df.loc[df[flag] == 1, event], df.loc[df[flag] == 0, event])
    ax.set_title(f"{title}\nmedian {fits[0].median_survival_time_:.1f} vs {fits[1].median_survival_time_:.1f} mo, log-rank p = {lr.p_value:.2g}")
    ax.set_xlabel("Months"); ax.set_ylabel("Proportion alive")
    plt.tight_layout(); plt.show()
    print(f"median {fits[0].median_survival_time_:.1f} vs {fits[1].median_survival_time_:.1f} months, log-rank p = {lr.p_value:.2g}")
    return fits, lr

_ = km_compare(treated, "osi", "tt_os_dx_mos", "os_dx_status", ["received osimertinib", "never received"], "OS from diagnosis (naive)")

# %% [markdown]
# A huge benefit. Before believing it, answer: **at the moment of diagnosis, did we know which group
# each patient would end up in?**

# %% [markdown]
# ### 2. When did osimertinib start?
#
# From `reg`, for the osimertinib regimens, plot a histogram of `dx_reg_start_int_mos` (months from
# diagnosis to the start of osimertinib) and print the distribution of `regimen_number`. How long
# did a typical patient have to survive before they could be in the "received" group?

# %% tags=["solution"]
# --- your code from here
osi = reg[reg["regimen_drugs"] == "Osimertinib"]
print(osi["regimen_number"].value_counts().sort_index().rename("line of therapy"))
print("months from diagnosis to osimertinib start, median:", osi["dx_reg_start_int_mos"].median().round(1))
ax = osi["dx_reg_start_int_mos"].plot.hist(bins=30, edgecolor="white")
ax.set_xlabel("Months from diagnosis to osimertinib start")
plt.show()

# %% [markdown] tags=["solution"]
# Every patient in the "received" group was, by construction, alive at the time osimertinib started,
# a median of six months after diagnosis and often much later. The "never received" group includes everyone who died before
# that could happen. The months before the drug started are *immortal time* credited to the drug.

# %% [markdown]
# ### 3. Fix 1: measure from the start of treatment
#
# Compare OS **from the start of the regimen** (`tt_os_g_mos`, `os_g_status`): osimertinib regimens
# versus platinum-chemotherapy regimens (`regimen_drugs` containing `platin`), restricted to
# EGFR-mutant patients. Now the clock starts when the exposure starts for both groups.
#
# Hint: merge `reg` with `cohort[["record_id", "EGFR"]]`, filter `EGFR == 1`, then build a 0/1
# column for "this regimen is osimertinib" and drop regimens that are neither.

# %% tags=["solution"]
# --- your code from here
r = reg.merge(cohort[["record_id", "EGFR"]], on="record_id")
r = r[r["EGFR"] == 1].copy()
r["kind"] = np.select([r["regimen_drugs"] == "Osimertinib", r["regimen_drugs"].str.contains("platin")], ["osi", "chemo"], default="other")
r = r[r["kind"] != "other"].copy()
r["osi"] = (r["kind"] == "osi").astype(int)
_ = km_compare(r, "osi", "tt_os_g_mos", "os_g_status", ["osimertinib", "platinum chemo"], "OS from start of regimen (EGFR-mutant)")

# %% [markdown]
# ### 4. Fix 2: a landmark analysis
#
# Pick a landmark, 12 months after diagnosis. Keep only patients alive at 12 months. Classify them
# by whether osimertinib had **started before** 12 months. Measure survival from the landmark
# (`tt_os_dx_mos - 12`). Now group membership is known at time zero.
#
# Steps: from `osi`, get each patient's osimertinib start; `treated` gets a column `osi_before_12`;
# filter `tt_os_dx_mos > 12`; compare.

# %% tags=["solution"]
# --- your code from here
LANDMARK = 12
osi_start = osi.groupby("record_id")["dx_reg_start_int_mos"].min()
lm = treated[treated["tt_os_dx_mos"] > LANDMARK].copy()
lm["osi_before"] = (lm["record_id"].map(osi_start) < LANDMARK).fillna(False).astype(int)
lm["t_from_landmark"] = lm["tt_os_dx_mos"] - LANDMARK
_ = km_compare(lm, "osi_before", "t_from_landmark", "os_dx_status", ["osimertinib started before 12 mo", "not started by 12 mo"], "OS from 12-month landmark")

# %% [markdown] tags=["solution"]
# The advantage has not just shrunk, it has reversed, and the p-value no longer supports a difference
# either way. The reversal is itself instructive: the patients who started osimertinib *early* were
# mostly those whose first-line drug failed early, which marks aggressive disease. That is confounding
# by indication, the other classic trap in treatment comparisons from observational data. A landmark
# analysis removes immortal time; it does not remove the reasons clinicians chose a drug.

# %% [markdown]
# ### 5. Write it up
#
# In three sentences: what the naive analysis showed, why it was wrong, and what the corrected
# analyses show. This is the paragraph a reviewer would want.

# %% [markdown] tags=["solution"]
# Measured from diagnosis, patients who ever received osimertinib appeared to live roughly three times
# as long as those who did not. That comparison credited the drug with the months patients had to
# survive before it was started, since it was often second-line. Measured from the start of treatment
# the difference is a few months and not statistically convincing; from a 12-month landmark it
# disappears or reverses, because early starters were the patients whose first drug had already
# failed. The data do not support a large survival benefit, and a fair test would need a design that
# accounts for why each patient got the drug.

# %% [markdown]
# ## Part B · Left truncation (delayed entry)
#
# Patients enter GENIE when they are sequenced, at `dx_cpt_rep_mos` months after diagnosis. Anyone
# who died before sequencing is not in the file. Survival *from diagnosis* is therefore overstated,
# and differently so for patients sequenced late.
#
# ### 6. How late is entry?
#
# Plot `dx_cpt_rep_mos` by `stage_dx` (a boxplot or `groupby().describe()`). Which stage enters
# latest? Why would that be, clinically?

# %% tags=["solution"]
# --- your code from here
display(cohort.groupby("stage_dx")["dx_cpt_rep_mos"].describe()[["count", "25%", "50%", "75%"]].round(1))
ax = cohort.boxplot(column="dx_cpt_rep_mos", by="stage_dx", figsize=(7, 4))
ax.set_ylabel("Months from diagnosis to sequencing report"); ax.set_title(""); plt.suptitle("")
ax.set_yscale("log")
plt.show()

# %% [markdown] tags=["solution"]
# Stage IV patients are sequenced within a couple of months because the result guides treatment.
# Early-stage patients are often sequenced only at recurrence, years later. So the early-stage group is
# more heavily selected for having survived.

# %% [markdown]
# ### 7. Telling the model when patients entered
#
# Fit the stage-and-age adjusted EGFR Cox model from exercise 06 twice: once as before, once with
# `entry_col="dx_cpt_rep_mos"`. Compare the EGFR HR and the stage HRs. Which moves more, and in
# which direction?
#
# Then do the same with KM: `KaplanMeierFitter().fit(T, E, entry=cohort.dx_cpt_rep_mos)` for stage I
# patients, naive versus left-truncated, on one plot.

# %% tags=["solution"]
# --- your code from here
stage_dummies = pd.get_dummies(cohort["stage_dx"], drop_first=True, dtype=int)
df = pd.concat([cohort[["tt_os_dx_mos", "os_dx_status", "dx_cpt_rep_mos", "EGFR", "age_dx"]], stage_dummies], axis=1)
naive = CoxPHFitter().fit(df.drop(columns="dx_cpt_rep_mos"), "tt_os_dx_mos", "os_dx_status")
lt = CoxPHFitter().fit(df, "tt_os_dx_mos", "os_dx_status", entry_col="dx_cpt_rep_mos")
pd.DataFrame({"naive HR": naive.summary["exp(coef)"], "left-truncated HR": lt.summary["exp(coef)"]}).round(3)

# %% tags=["solution"]
s1 = cohort[cohort["stage_dx"] == "Stage I"]
fig, ax = plt.subplots(figsize=(7, 4))
KaplanMeierFitter().fit(s1["tt_os_dx_mos"], s1["os_dx_status"], label="naive").plot_survival_function(ax=ax)
KaplanMeierFitter().fit(s1["tt_os_dx_mos"], s1["os_dx_status"], entry=s1["dx_cpt_rep_mos"], label="left-truncated").plot_survival_function(ax=ax)
ax.set_title("Stage I: ignoring delayed entry overstates early survival")
ax.set_xlabel("Months from diagnosis"); ax.set_ylabel("Proportion alive")
plt.show()

# %% [markdown] tags=["solution"]
# The stage HRs move most. The naive model counts stage I patients as at risk from diagnosis, through
# the year or more before they were sequenced, during which none of them could have died (anyone who
# did is not in the data). That makes stage I look safer than it is and inflates the stage IV HR to
# about 10. Telling the model when each patient entered brings it down to about 6. The EGFR HR barely
# moves, because EGFR status is not strongly tied to when patients were sequenced. In the real GENIE
# data this correction was the difference between a "treatment effect" and no effect for several
# questions.

# %% [markdown]
# ## Check yourself
#
# - Naive: osimertinib median ~30+ months vs ~11 for never-received, p very small.
# - About half of osimertinib starts are second line; the median start is six months after diagnosis.
# - From regimen start: medians within ~6 months of each other, p not small.
# - Landmark: no advantage; the early-start group does worse if anything, p > 0.1.
# - Stage I patients enter a median of over a year after diagnosis; stage IV within 2 months.
# - The left-truncated stage IV HR (~6) is well below the naive one (~10); EGFR barely changes.
#
# ## What you practised
#
# Asking when group membership was decided, time-origin choices, landmark analysis, `entry_col` and
# `entry=` in lifelines, and writing a bias up honestly.
