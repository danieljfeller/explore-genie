# %% [markdown]
# # 08 · Screening many genes and controlling false discoveries
#
# **Goal:** run the same survival test across every gene, correct for multiple testing, and see with
# your own eyes why the correction is needed.
#
# **Data:** `cohort.csv`.
#
# **Read first:** statistics primer section 6.
#
# Tools: a `for` loop over columns, `statsmodels.stats.multitest.multipletests`, a volcano-style plot,
# `np.random.default_rng` for a permutation experiment.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter
from statsmodels.stats.multitest import multipletests

cohort = pd.read_csv("cohort.csv")
clinical_cols = ["record_id", "age_dx", "dx_year", "ca_hist_adeno_squamous", "stage_dx", "os_dx_status", "tt_os_dx_mos",
                 "institution", "naaccr_sex_code", "smoking_status", "cpt_genie_sample_id", "cpt_seq_assay_id",
                 "sample_type", "dx_cpt_rep_mos"]
genes = [c for c in cohort.columns if c not in clinical_cols]
print(len(genes), "gene features")

# %% [markdown]
# ## 1. One function, one gene
#
# Write `test_gene(df, gene)` that:
# 1. drops rows where `gene` is `NaN` (not tested);
# 2. returns `None` if fewer than 10 patients are in either group (mutant / wild-type);
# 3. fits a Cox model adjusted for stage and age, left-truncated at `dx_cpt_rep_mos`;
# 4. returns a dict with `gene, n_mut, n_wt, HR, lower, upper, p`.
#
# Test it on `EGFR` and `TP53`.

# %% tags=["solution"]
# --- your code from here
stage_dummies = pd.get_dummies(cohort["stage_dx"], drop_first=True, dtype=int)
base = pd.concat([cohort[["tt_os_dx_mos", "os_dx_status", "dx_cpt_rep_mos", "age_dx"]], stage_dummies], axis=1)

def test_gene(gene, min_n=10):
    d = pd.concat([base, cohort[[gene]]], axis=1).dropna(subset=[gene])
    n_mut, n_wt = int(d[gene].sum()), int((d[gene] == 0).sum())
    if min(n_mut, n_wt) < min_n:
        return None
    cph = CoxPHFitter().fit(d, "tt_os_dx_mos", "os_dx_status", entry_col="dx_cpt_rep_mos")
    s = cph.summary.loc[gene]
    return {"gene": gene, "n_mut": n_mut, "n_wt": n_wt, "HR": s["exp(coef)"],
            "lower": s["exp(coef) lower 95%"], "upper": s["exp(coef) upper 95%"], "p": s["p"]}

pd.DataFrame([test_gene("EGFR"), test_gene("TP53")]).round(4)

# %% [markdown]
# ## 2. Loop over every gene
#
# Run `test_gene` for every column in `genes`, collect the non-`None` results in a DataFrame, sort
# by `p`. How many genes were testable? How many have `p < 0.05`?

# %% tags=["solution"]
# --- your code from here
rows = [r for g in genes if (r := test_gene(g)) is not None]
screen = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
print(f"{len(screen)} of {len(genes)} features testable; {(screen['p'] < 0.05).sum()} with p < 0.05")
screen.round(4).head(12)

# %% [markdown]
# ## 3. Correct for multiple testing
#
# Add a `q` column with `multipletests(screen.p, method="fdr_bh")[1]`. How many genes have
# `q < 0.1`? Which ones? Compare with the `p < 0.05` list. Which genes dropped out?

# %% tags=["solution"]
# --- your code from here
screen["q"] = multipletests(screen["p"], method="fdr_bh")[1]
hits = screen[screen["q"] < 0.1]
print(f"{len(hits)} features at FDR < 0.1:")
display(hits[["gene", "n_mut", "HR", "lower", "upper", "p", "q"]].round(4))
print("p < 0.05 but q >= 0.1:", screen[(screen["p"] < 0.05) & (screen["q"] >= 0.1)]["gene"].tolist())

# %% [markdown]
# ## 4. A volcano plot
#
# Scatter `log2(HR)` on the x-axis against `-log10(p)` on the y-axis, one point per gene. Colour the
# FDR hits differently and label them (`ax.annotate`). Draw a dashed horizontal line at the p = 0.05
# level. Points far right are harmful, far left protective, high up confident.

# %% tags=["solution"]
# --- your code from here
fig, ax = plt.subplots(figsize=(8, 5))
x, y = np.log2(screen["HR"]), -np.log10(screen["p"])
is_hit = screen["q"] < 0.1
ax.scatter(x[~is_hit], y[~is_hit], color="#898781", s=25, label="q ≥ 0.1")
ax.scatter(x[is_hit], y[is_hit], color="#e34948", s=35, label="q < 0.1")
for _, r in screen[is_hit].iterrows():
    ax.annotate(r["gene"], (np.log2(r["HR"]), -np.log10(r["p"])), xytext=(4, 3), textcoords="offset points", fontsize=9)
ax.axhline(-np.log10(0.05), ls="--", color="#c3c2b7"); ax.axvline(0, color="#c3c2b7")
ax.set_xlabel("log2 hazard ratio (adjusted, left-truncated)"); ax.set_ylabel("-log10 p")
ax.set_title("Gene screen: TP53, KEAP1, STK11 harmful; EGFR protective")
ax.legend(); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 5. Why correct at all? A permutation experiment
#
# Shuffle the survival times and events together (so the outcome no longer has anything to do with
# the genes), rerun the screen, and count how many genes reach `p < 0.05` and how many reach
# `q < 0.1`. Repeat 5 times with different seeds. With no real effects, what do the two counts look like?
#
# Hint: `perm = cohort.sample(frac=1, random_state=seed)[["tt_os_dx_mos", "os_dx_status", "dx_cpt_rep_mos"]].values`,
# assign back to a copy of `cohort`, and make `test_gene` read from that copy (the easiest way is to
# make `base` and `cohort` function arguments, or to rebuild them inside the loop).

# %% tags=["solution"]
# --- your code from here
def run_screen(df, min_n=10):
    sd = pd.get_dummies(df["stage_dx"], drop_first=True, dtype=int)
    b = pd.concat([df[["tt_os_dx_mos", "os_dx_status", "dx_cpt_rep_mos", "age_dx"]], sd], axis=1)
    out = []
    for g in genes:
        d = pd.concat([b, df[[g]]], axis=1).dropna(subset=[g])
        if min(d[g].sum(), (d[g] == 0).sum()) < min_n:
            continue
        p = CoxPHFitter().fit(d, "tt_os_dx_mos", "os_dx_status", entry_col="dx_cpt_rep_mos").summary.loc[g, "p"]
        out.append(p)
    p = np.array(out)
    q = multipletests(p, method="fdr_bh")[1]
    return (p < 0.05).sum(), (q < 0.1).sum(), len(p)

for seed in range(5):
    perm = cohort.copy()
    shuffled = cohort.sample(frac=1, random_state=seed)[["tt_os_dx_mos", "os_dx_status", "dx_cpt_rep_mos"]].to_numpy()
    perm[["tt_os_dx_mos", "os_dx_status", "dx_cpt_rep_mos"]] = shuffled
    n05, nq, n = run_screen(perm)
    print(f"seed {seed}: {n} tests, {n05} with p < 0.05, {nq} with q < 0.1")

# %% [markdown] tags=["solution"]
# With the outcome scrambled, one or two genes per run still reach p < 0.05 (about 5% of ~35 tests, as
# expected), while almost none reach q < 0.1. That is the job of the FDR correction: it keeps the
# chance findings out of the hit list at the cost of some power.

# %% [markdown]
# ## 6. The minimum group size rule
#
# Rerun the real screen with `min_n=3` instead of 10. Which new genes become testable, with what
# `n_mut`? Look at their confidence intervals. This is why the rule exists.

# %% tags=["solution"]
# --- your code from here
small = pd.DataFrame([r for g in genes if (r := test_gene(g, min_n=3)) is not None]).sort_values("p")
small["q"] = multipletests(small["p"], method="fdr_bh")[1]
small[small["n_mut"] < 10][["gene", "n_mut", "HR", "lower", "upper", "p", "q"]].round(3)

# %% [markdown]
# ## Check yourself
#
# - About 40 features are testable at the n ≥ 10 rule; around 7 have p < 0.05.
# - At FDR < 0.1 the hits are TP53, KEAP1, STK11, CDKN2A_homdel (HR > 1) and EGFR (HR < 1). Two
#   genes with p < 0.05 drop out.
# - Permuted screens give 0-3 genes at p < 0.05 and 0 at q < 0.1.
# - With `min_n=3`, the only extra gene has 6 mutant patients and a confidence interval from about
#   0.2 to 3: uninformative, whatever the point estimate says.
#
# ## What you practised
#
# Writing a reusable test function, looping a model over features, Benjamini-Hochberg FDR, volcano
# plots, a permutation sanity check, and the reason for minimum group sizes.
