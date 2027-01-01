# %% [markdown]
# # 06 · Hazard ratios, the Cox model, and adjustment
#
# **Goal:** put a number on a survival difference (the hazard ratio), adjust it for confounders,
# fit several genes at once, and draw a forest plot.
#
# **Data:** `cohort.csv` from exercise 03.
#
# **Read first:** statistics primer sections 3 (hazard ratio, Cox) and 4 (confounding).
#
# Tools: `lifelines.CoxPHFitter`, `pd.get_dummies`, `cph.summary`, `cph.plot()`, `cph.check_assumptions`.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter

cohort = pd.read_csv("cohort.csv")

# %% [markdown]
# ## 1. One variable: the crude hazard ratio
#
# `CoxPHFitter` wants a DataFrame with the duration column, the event column, and the covariates
# (nothing else). Fit a model with `EGFR` alone. Print `cph.summary` and read off `exp(coef)` (the
# HR), its 95% confidence interval (`exp(coef) lower 95%` / `upper 95%`), and `p`.
#
# Write one sentence interpreting the HR: "EGFR-mutant patients have ... times the hazard of death
# of wild-type patients."

# %% tags=["solution"]
# --- your code from here
cph = CoxPHFitter().fit(cohort[["tt_os_dx_mos", "os_dx_status", "EGFR"]], "tt_os_dx_mos", "os_dx_status")
cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3)

# %% [markdown] tags=["solution"]
# EGFR-mutant patients have about 0.8 times the hazard of death of wild-type patients at any moment,
# i.e. roughly a 20% lower instantaneous risk; the interval excludes 1, so the crude association is
# unlikely to be chance.

# %% [markdown]
# ## 2. Adjusting for stage and age
#
# Stage is text, and the Cox model needs numbers. Use `pd.get_dummies(cohort.stage_dx, drop_first=True,
# dtype=int)` to make three 0/1 columns (Stage II, III, IV; Stage I is the reference). Build a frame
# with `tt_os_dx_mos, os_dx_status, EGFR, age_dx` and the stage dummies; fit; show the summary.
#
# Compare the EGFR HR with the crude one. Did adjustment move it up or down? Relate that to the
# Table 1 from exercise 04.

# %% tags=["solution"]
# --- your code from here
stage_dummies = pd.get_dummies(cohort["stage_dx"], drop_first=True, dtype=int)
base = pd.concat([cohort[["tt_os_dx_mos", "os_dx_status", "EGFR", "age_dx"]], stage_dummies], axis=1)
cph_adj = CoxPHFitter().fit(base, "tt_os_dx_mos", "os_dx_status")
cph_adj.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3)

# %% [markdown] tags=["solution"]
# The adjusted EGFR HR is lower (further from 1) than the crude one. The EGFR group had more stage IV
# patients, which hid part of its advantage in the crude comparison; adjusting for stage reveals it.
# Stage IV has an HR of several-fold against stage I, and each year of age adds about 2%.

# %% [markdown]
# ## 3. Reading the other rows
#
# In the adjusted model, what is the HR for `Stage IV`, and what does it compare against? What is the
# HR for one year of `age_dx`? For ten years? (Hint: HRs multiply: HR for 10 years = HR^10.)

# %% tags=["solution"]
# --- your code from here
hr_age = cph_adj.summary.loc["age_dx", "exp(coef)"]
print(f"Stage IV vs Stage I: HR {cph_adj.summary.loc['Stage IV', 'exp(coef)']:.2f}")
print(f"age: HR {hr_age:.3f} per year, {hr_age ** 10:.2f} per 10 years")

# %% [markdown]
# ## 4. Adding smoking and sex
#
# Add `smoking_status` (dummies, `Never` as reference: use `drop_first=False` then drop the `Never`
# column yourself) and `naaccr_sex_code` (one dummy for Female). Refit. Does the EGFR HR change much?
# This is a fuller adjusted model; keep it for later.

# %% tags=["solution"]
# --- your code from here
smk = pd.get_dummies(cohort["smoking_status"], dtype=int).drop(columns="Never")
full = pd.concat([base, smk, (cohort["naaccr_sex_code"] == "Female").astype(int).rename("female")], axis=1)
cph_full = CoxPHFitter().fit(full, "tt_os_dx_mos", "os_dx_status")
cph_full.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3)

# %% [markdown]
# ## 5. Several genes in one model: a forest plot
#
# Fit an adjusted model (stage, age) that includes `EGFR, TP53, KEAP1, STK11, KRAS, CDKN2A_homdel`
# together. Untested patients have `NaN` in some columns; the Cox model cannot take `NaN`, so drop
# rows with any missing value among those genes first and note how many you lost.
#
# Then `cph.plot()` draws a forest plot of log-HRs with confidence intervals. Which genes are
# clearly associated with survival once the others are in the model?

# %% tags=["solution"]
# --- your code from here
genes = ["EGFR", "TP53", "KEAP1", "STK11", "KRAS", "CDKN2A_homdel"]
multi = pd.concat([cohort[["tt_os_dx_mos", "os_dx_status", "age_dx"] + genes], stage_dummies], axis=1).dropna()
print(f"rows used: {len(multi)} of {len(cohort)}")
cph_multi = CoxPHFitter().fit(multi, "tt_os_dx_mos", "os_dx_status")
display(cph_multi.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3))
ax = cph_multi.plot(columns=genes)
ax.set_title("Adjusted log hazard ratios (stage and age in the model)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 6. Profiles instead of single genes
#
# KEAP1 and STK11 are often co-mutated and are thought to be worse together. Make a four-level
# variable: `none`, `KEAP1 only`, `STK11 only`, `both` (patients untested for either: drop). Draw the
# four KM curves, then fit a Cox model with three dummies (reference `none`), adjusted for stage and
# age. Is `both` worse than either alone?

# %% tags=["solution"]
# --- your code from here
from lifelines import KaplanMeierFitter
sub = cohort.dropna(subset=["KEAP1", "STK11"]).copy()
sub["profile"] = np.select(
    [(sub.KEAP1 == 1) & (sub.STK11 == 1), sub.KEAP1 == 1, sub.STK11 == 1],
    ["both", "KEAP1 only", "STK11 only"], default="none")
fig, ax = plt.subplots(figsize=(8, 5))
for lab in ["none", "KEAP1 only", "STK11 only", "both"]:
    m = sub["profile"] == lab
    KaplanMeierFitter().fit(sub.loc[m, "tt_os_dx_mos"], sub.loc[m, "os_dx_status"], label=f"{lab} (n={m.sum()})").plot_survival_function(ax=ax, ci_show=False)
ax.set_xlabel("Months from diagnosis"); ax.set_ylabel("Proportion alive")
ax.set_title("KEAP1 and STK11 co-mutation has the worst outcome")
plt.show()
prof = pd.get_dummies(sub["profile"], dtype=int).drop(columns="none")
pf = pd.concat([sub[["tt_os_dx_mos", "os_dx_status", "age_dx"]], pd.get_dummies(sub["stage_dx"], drop_first=True, dtype=int), prof], axis=1)
CoxPHFitter().fit(pf, "tt_os_dx_mos", "os_dx_status").summary.loc[["KEAP1 only", "STK11 only", "both"], ["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3)

# %% [markdown]
# ## 7. Checking the proportional-hazards assumption
#
# Run `cph_adj.check_assumptions(base, p_value_threshold=0.05)`. It prints advice when a covariate's
# effect seems to change over time. Read the output; you do not need to act on it here, but you should
# know the check exists and what a failure would mean (the single HR is an average of something that
# changes).

# %% tags=["solution"]
# --- your code from here
_ = cph_adj.check_assumptions(base, p_value_threshold=0.05, show_plots=False)

# %% [markdown]
# ## Check yourself
#
# - Crude EGFR HR ≈ 0.8; adjusted for stage and age it moves to ≈ 0.6-0.65.
# - Stage IV vs I HR is around 10; age adds ~2% per year.
# - TP53, KEAP1 and STK11 all have HR > 1 in the multi-gene model; KRAS is near 1.
# - The `both` profile has the highest HR, around 2.
#
# ## What you practised
#
# Reading a Cox summary, dummy-coding categories, why adjusting can move an estimate *away* from 1,
# multiplying HRs, forest plots, profile variables, and the one assumption check every Cox model
# deserves.
