# %% [markdown]
# # 04 · Table 1 and comparing groups
#
# **Goal:** describe a cohort the way a clinical paper does, then test whether two groups differ,
# choosing the right test and reading its output correctly.
#
# **Data:** `cohort.csv` from exercise 03 (copy it into this folder, or run 03 here first).
#
# **Read first:** statistics primer sections 1 and 2.
#
# Tools: `scipy.stats` (`mannwhitneyu`, `ttest_ind`, `chi2_contingency`, `fisher_exact`),
# `pd.crosstab`, `groupby().describe()`.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

cohort = pd.read_csv("cohort.csv")
cohort.shape

# %% [markdown]
# ## 1. Describe the whole cohort
#
# Produce, for the whole cohort:
# - median and IQR of `age_dx` (`quantile([0.25, 0.5, 0.75])`)
# - counts and % of `stage_dx`, `naaccr_sex_code`, `smoking_status`, `ca_hist_adeno_squamous`
# - the number of deaths and the % who died (`os_dx_status`)

# %% tags=["solution"]
# --- your code from here
print("age at diagnosis, median [IQR]:", cohort["age_dx"].quantile([0.5, 0.25, 0.75]).round(0).tolist())
for col in ["stage_dx", "naaccr_sex_code", "smoking_status", "ca_hist_adeno_squamous"]:
    vc = cohort[col].value_counts()
    print(f"\n{col}")
    print(pd.DataFrame({"n": vc, "%": (100 * vc / len(cohort)).round(1)}))
print(f"\ndeaths: {cohort['os_dx_status'].sum()} ({100 * cohort['os_dx_status'].mean():.1f}%)")

# %% [markdown]
# ## 2. Table 1 split by EGFR status
#
# The question for the rest of the package is whether EGFR-mutant patients live longer. Before
# testing that, see how the two groups differ at baseline. Build a table with one row per
# characteristic and one column per group (EGFR mutant / wild-type). Include age (median [IQR]),
# and % female, % never-smoker, % stage IV, % adenocarcinoma.
#
# Write a function `summarise(df)` that returns a `Series` of those summaries, and apply it with
# `cohort.groupby("EGFR").apply(summarise).T`.

# %% tags=["solution"]
# --- your code from here
def summarise(df):
    q = df["age_dx"].quantile([0.25, 0.5, 0.75])
    return pd.Series({
        "n": len(df),
        "age, median [IQR]": f"{q[0.5]:.0f} [{q[0.25]:.0f}-{q[0.75]:.0f}]",
        "female %": round(100 * (df["naaccr_sex_code"] == "Female").mean(), 1),
        "never-smoker %": round(100 * (df["smoking_status"] == "Never").mean(), 1),
        "stage IV %": round(100 * (df["stage_dx"] == "Stage IV").mean(), 1),
        "adenocarcinoma %": round(100 * (df["ca_hist_adeno_squamous"] == "Adenocarcinoma").mean(), 1),
        "died %": round(100 * df["os_dx_status"].mean(), 1),
    })

table1 = cohort.groupby("EGFR").apply(summarise, include_groups=False).T
table1.columns = ["EGFR wild-type", "EGFR mutant"]
table1

# %% [markdown]
# Look at the table before going on. Which baseline variables differ between the groups? Those are
# the candidate confounders for everything that follows. Write them down.

# %% [markdown] tags=["solution"]
# EGFR-mutant patients are more often female, far more often never-smokers, more often
# adenocarcinoma, and more often stage IV. Smoking and stage in particular could confound any
# survival comparison: stage IV is bad for survival, and the EGFR group has more of it.

# %% [markdown]
# ## 3. Is age different? Two tests, one answer
#
# Compare `age_dx` between EGFR groups with (a) Welch's t-test (`stats.ttest_ind(..., equal_var=False)`)
# and (b) the Mann-Whitney U test (`stats.mannwhitneyu`). Report both p-values and the difference
# in medians. Plot the two age distributions on one histogram (`alpha=0.5`) to see what the tests
# are testing.

# %% tags=["solution"]
# --- your code from here
a = cohort.loc[cohort["EGFR"] == 1, "age_dx"]
b = cohort.loc[cohort["EGFR"] == 0, "age_dx"]
t = stats.ttest_ind(a, b, equal_var=False)
u = stats.mannwhitneyu(a, b)
print(f"median age: mutant {a.median():.0f}, wild-type {b.median():.0f}")
print(f"Welch t-test p = {t.pvalue:.3f};  Mann-Whitney p = {u.pvalue:.3f}")
ax = b.plot.hist(bins=25, alpha=0.5, label="EGFR wild-type", density=True)
a.plot.hist(bins=25, alpha=0.5, label="EGFR mutant", density=True, ax=ax)
ax.set_xlabel("Age at diagnosis")
ax.legend()
plt.show()

# %% [markdown]
# ## 4. Is smoking status different? Chi-square
#
# Cross-tabulate `smoking_status` by `EGFR` (counts). Run `stats.chi2_contingency` on the table.
# Report the p-value. Then show the same table as row percentages so the reader can see the size
# of the difference, which the p-value does not tell them.

# %% tags=["solution"]
# --- your code from here
ct = pd.crosstab(cohort["smoking_status"], cohort["EGFR"])
chi2, p, dof, expected = stats.chi2_contingency(ct)
print(ct)
print(f"\nchi-square = {chi2:.1f}, dof = {dof}, p = {p:.2e}")
print("\nrow %:")
print((100 * pd.crosstab(cohort["smoking_status"], cohort["EGFR"], normalize="index")).round(1))

# %% [markdown]
# ## 5. Small counts: Fisher's exact test
#
# Is an `NKX2-1` amplification associated with EGFR status? Build the 2×2 table (drop patients
# where `NKX2-1_amp` is `NaN`, i.e. not tested). Some cells may be small, so use
# `stats.fisher_exact`, which returns an odds ratio and a p-value. Explain in one sentence what
# the odds ratio means here.

# %% tags=["solution"]
# --- your code from here
sub = cohort.dropna(subset=["NKX2-1_amp"])
ct2 = pd.crosstab(sub["EGFR"], sub["NKX2-1_amp"])
odds, p = stats.fisher_exact(ct2)
print(ct2)
print(f"\nodds ratio = {odds:.2f}, p = {p:.3f}")

# %% [markdown] tags=["solution"]
# The odds ratio compares the odds of NKX2-1 amplification in EGFR-mutant versus wild-type patients.
# An odds ratio near 1 with p > 0.05 means the data are consistent with no association.

# %% [markdown]
# ## 6. Effect size versus p-value
#
# A demonstration. Take the first 150 rows of the cohort and repeat the chi-square test of smoking
# by EGFR. Then repeat it on the full cohort. Compare the row percentages (the effect) and the
# p-values. What changed and what did not?

# %% tags=["solution"]
# --- your code from here
for label, df in [("first 150 patients", cohort.head(150)), ("all patients", cohort)]:
    ct = pd.crosstab(df["smoking_status"], df["EGFR"])
    p = stats.chi2_contingency(ct)[1]
    pct_never = 100 * (df.loc[df["smoking_status"] == "Never", "EGFR"].mean())
    pct_ever = 100 * (df.loc[df["smoking_status"] != "Never", "EGFR"].mean())
    print(f"{label:<20} EGFR in never-smokers {pct_never:.0f}%, in ever-smokers {pct_ever:.0f}%, p = {p:.1e}")

# %% [markdown] tags=["solution"]
# The effect (the gap in percentages) is similar in both; the p-value shrinks by orders of magnitude
# with more data. The p-value measures how surprising the data would be under "no difference", which
# depends on sample size. The effect size is what the reader actually wants to know.

# %% [markdown]
# ## Check yourself
#
# - EGFR-mutant patients are ~3× as likely to be never-smokers; chi-square p is tiny.
# - Age differs little between groups; both tests agree.
# - NKX2-1 amplification is not clearly associated with EGFR status.
#
# ## What you practised
#
# Building a Table 1 and reading it for confounders; picking a test by data type and count size;
# reporting an effect size with every p-value; seeing why p-values shrink with n.
