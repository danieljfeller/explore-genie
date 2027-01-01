# %% [markdown]
# # 05 · Survival curves: Kaplan-Meier and the log-rank test
#
# **Goal:** understand censoring, draw and read a Kaplan-Meier curve, compare groups with the
# log-rank test, and reproduce the kind of plot cBioPortal shows.
#
# **Data:** `cohort.csv` from exercise 03.
#
# **Read first:** statistics primer section 3.
#
# Tools: `lifelines.KaplanMeierFitter`, `lifelines.statistics.logrank_test`,
# `multivariate_logrank_test`, `lifelines.plotting.add_at_risk_counts`.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test
from lifelines.plotting import add_at_risk_counts

cohort = pd.read_csv("cohort.csv")
T, E = cohort["tt_os_dx_mos"], cohort["os_dx_status"]

# %% [markdown]
# ## 1. Censoring by hand
#
# Eight patients, followed from diagnosis. `time` is months to death (event = 1) or to last
# contact while alive (event = 0).
#
# | patient | time | event |
# |---|---|---|
# | A | 3 | 1 |
# | B | 5 | 0 |
# | C | 7 | 1 |
# | D | 7 | 1 |
# | E | 9 | 0 |
# | F | 12 | 1 |
# | G | 15 | 0 |
# | H | 20 | 1 |
#
# Fill in the Kaplan-Meier table by hand (a text cell is fine). At each *event* time: how many were
# at risk just before it, how many died, what fraction survived that moment, and the running
# product. Patient B (censored at 5) leaves the at-risk set after month 5 but is not a death.
#
# Then fit `KaplanMeierFitter` to the same eight numbers and compare `kmf.survival_function_` with
# your table.

# %%
toy = pd.DataFrame({"time": [3, 5, 7, 7, 9, 12, 15, 20], "event": [1, 0, 1, 1, 0, 1, 0, 1]})

# %% [markdown]
# *Your table here:* at t=3, at risk 8, died 1, survive 7/8 = 0.875 ...

# %% tags=["solution"]
# --- your code from here
# t=3: at risk 8, 1 death -> 0.875
# t=7: at risk 6 (B censored), 2 deaths -> 0.875 * 4/6 = 0.583
# t=12: at risk 3 (E censored), 1 death -> 0.583 * 2/3 = 0.389
# t=20: at risk 1 (G censored), 1 death -> 0
kmf = KaplanMeierFitter().fit(toy["time"], toy["event"])
kmf.survival_function_

# %% [markdown]
# ## 2. The whole cohort
#
# Fit KM to `tt_os_dx_mos` / `os_dx_status` for everyone. Plot it with `kmf.plot_survival_function()`.
# Report the median survival (`kmf.median_survival_time_`) and survival at 24 and 60 months
# (`kmf.survival_function_at_times([24, 60])`). Label the axes with units.

# %% tags=["solution"]
# --- your code from here
kmf = KaplanMeierFitter().fit(T, E, label="all patients")
ax = kmf.plot_survival_function(figsize=(7, 4))
ax.set_xlabel("Months from diagnosis")
ax.set_ylabel("Proportion alive")
ax.set_ylim(0, 1)
plt.show()
print("median OS (months):", round(kmf.median_survival_time_, 1))
print(kmf.survival_function_at_times([24, 60]).round(3))

# %% [markdown]
# ## 3. Survival by stage
#
# Fit one KM per stage and draw them on the same axes, in stage order. Add the at-risk table with
# `add_at_risk_counts(kmf1, kmf2, ..., ax=ax)`. Report the median for each stage ("not reached" if
# `inf`). Then test whether the four curves differ with `multivariate_logrank_test(T, groups, E)`.

# %% tags=["solution"]
# --- your code from here
fig, ax = plt.subplots(figsize=(8, 5))
fits = []
for stage in ["Stage I", "Stage II", "Stage III", "Stage IV"]:
    m = cohort["stage_dx"] == stage
    k = KaplanMeierFitter().fit(T[m], E[m], label=f"{stage} (n={m.sum()})")
    k.plot_survival_function(ax=ax, ci_show=False)
    fits.append(k)
    med = k.median_survival_time_
    print(f"{stage}: median {'not reached' if np.isinf(med) else f'{med:.1f} mo'}")
add_at_risk_counts(*fits, ax=ax)
ax.set_xlabel("Months from diagnosis")
ax.set_ylabel("Proportion alive")
ax.set_title("Survival falls steeply with stage at diagnosis")
plt.tight_layout()
plt.show()
res = multivariate_logrank_test(T, cohort["stage_dx"], E)
print(f"log-rank across stages: p = {res.p_value:.1e}")

# %% [markdown]
# ## 4. EGFR-mutant versus wild-type
#
# This is the package's central comparison, and the one cBioPortal draws. Two curves, at-risk table,
# medians, and a two-group `logrank_test`. Put the p-value and the medians in the plot title.

# %% tags=["solution"]
# --- your code from here
def km_two_groups(df, flag, label_yes, label_no, time="tt_os_dx_mos", event="os_dx_status", title=None):
    df = df.dropna(subset=[flag])
    yes, no = df[flag] == 1, df[flag] == 0
    k1 = KaplanMeierFitter().fit(df.loc[yes, time], df.loc[yes, event], label=f"{label_yes} (n={yes.sum()})")
    k0 = KaplanMeierFitter().fit(df.loc[no, time], df.loc[no, event], label=f"{label_no} (n={no.sum()})")
    fig, ax = plt.subplots(figsize=(8, 5))
    k1.plot_survival_function(ax=ax)
    k0.plot_survival_function(ax=ax)
    add_at_risk_counts(k1, k0, ax=ax)
    lr = logrank_test(df.loc[yes, time], df.loc[no, time], df.loc[yes, event], df.loc[no, event])
    ax.set_xlabel("Months from diagnosis")
    ax.set_ylabel("Proportion alive")
    ax.set_title(title or f"median {k1.median_survival_time_:.1f} vs {k0.median_survival_time_:.1f} mo, log-rank p = {lr.p_value:.2g}")
    plt.tight_layout()
    plt.show()
    return k1, k0, lr

k1, k0, lr = km_two_groups(cohort, "EGFR", "EGFR mutant", "EGFR wild-type")

# %% [markdown]
# ## 5. Stage IV only
#
# Exercise 04 showed that the EGFR group has more stage IV patients, which should make it look
# *worse*, not better. Repeat the comparison within stage IV patients only. Does the gap widen or
# narrow? This is the simplest way to deal with a confounder: compare within a stratum.

# %% tags=["solution"]
# --- your code from here
iv = cohort[cohort["stage_dx"] == "Stage IV"]
_ = km_two_groups(iv, "EGFR", "EGFR mutant", "EGFR wild-type")

# %% [markdown] tags=["solution"]
# Within stage IV the gap is clearer: restricting to one stage removes the stage imbalance that was
# working against the EGFR group in the crude comparison.

# %% [markdown]
# ## 6. A comparison that must respect coverage
#
# Compare KEAP1-mutant versus wild-type survival. Because `KEAP1` is `NaN` for untested patients,
# make sure they are dropped with `dropna` before fitting. How many patients are in the
# comparison? Compare with the 1,500 in the cohort.

# %% tags=["solution"]
# --- your code from here
k1, k0, lr = km_two_groups(cohort, "KEAP1", "KEAP1 mutant", "KEAP1 wild-type")
print("patients in the comparison:", cohort["KEAP1"].notna().sum())

# %% [markdown]
# ## 7. Reading the tail
#
# Look at the at-risk numbers under the EGFR curves beyond 80 months. Why should you not interpret
# the shape of the curves out there? Write one sentence.

# %% [markdown] tags=["solution"]
# Beyond 80 months only a handful of patients remain at risk, so each death moves the curve by a
# large step and the confidence band is wide; the apparent shape there is mostly noise.

# %% [markdown]
# ## Check yourself
#
# - Your hand-built KM table for the toy data: 0.875, 0.583, 0.389, 0 at months 3, 7, 12, 20.
# - Whole-cohort median OS is around 32 months; about a third are alive at 5 years.
# - Stage I median is around 8 years; stage IV is under 20 months.
# - EGFR-mutant median OS is roughly 10 months longer than wild-type; log-rank p < 0.05.
# - The KEAP1 comparison uses about 1,360 patients, not 1,500.
#
# ## What you practised
#
# Censoring, computing KM by hand once, reading medians and landmarks off a curve, at-risk tables,
# the log-rank test, stratifying to handle a confounder, and never letting a not-tested patient
# pass as wild-type.
