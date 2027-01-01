# %% [markdown]
# # 03 · Building a clinico-genomic cohort
#
# **Goal:** turn the seven GENIE-style files into one analysis table with one row per patient and
# one column per gene, handling the three traps that real sequencing data sets: silent mutations,
# duplicate samples, and genes that were never tested.
#
# **Data:** everything in `data/nsclc/`.
#
# **Read first:** primer sections 4 and 5; the data dictionary for `nsclc/`.
#
# pandas vocabulary: `isin`, `drop_duplicates`, `pivot_table`, `reindex`, `merge` with different
# key names (`left_on` / `right_on`), `np.where`, `crosstab`.
#
# This notebook's output (`cohort.csv`) is the input for every later one, so it saves it.

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

DATA = Path("..") / "data" / "nsclc"
pts = pd.read_csv(DATA / "patient_level_dataset.csv")
ca = pd.read_csv(DATA / "cancer_level_dataset_index.csv")
samples = pd.read_csv(DATA / "cancer_panel_test_level_dataset.csv")
muts = pd.read_csv(DATA / "data_mutations.csv")
cna = pd.read_csv(DATA / "data_cna.csv")
panels = pd.read_csv(DATA / "panel_genes.csv")

for name, df in [("pts", pts), ("ca", ca), ("samples", samples), ("muts", muts), ("cna", cna), ("panels", panels)]:
    print(f"{name:<8} {df.shape}")

# %% [markdown]
# ## 1. What is one row, again?
#
# Print the first rows of `samples` and `muts`. How many rows per patient does each table have?
# (`samples.record_id.value_counts().value_counts()` answers that in one line.)

# %% tags=["solution"]
# --- your code from here
display(samples.head(3))
display(muts.head(3))
print("samples per patient:\n", samples["record_id"].value_counts().value_counts().sort_index())
print("\nmutations per sample (first 5 values):\n", muts["Tumor_Sample_Barcode"].value_counts().value_counts().sort_index().head())

# %% [markdown]
# ## 2. One sample per patient
#
# Keep the earliest sample per patient: sort by `dx_cpt_rep_mos` and keep the first row for each
# `record_id`. Check that `record_id` is unique afterwards and that you kept as many rows as there
# are patients.

# %% tags=["solution"]
# --- your code from here
first = (samples.sort_values(["record_id", "dx_cpt_rep_mos"])
                .drop_duplicates("record_id", keep="first"))
assert first["record_id"].is_unique
print(len(first), "samples kept for", pts["record_id"].nunique(), "patients")
print(first["cpt_number"].value_counts())

# %% [markdown]
# ## 3. Drop silent mutations
#
# Look at `muts.Variant_Classification.value_counts()`. Keep only the non-synonymous classes (the
# list is in the primer). How many rows did you remove?

# %% tags=["solution"]
# --- your code from here
NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
          "Splice_Site", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation", "Translation_Start_Site"}
print(muts["Variant_Classification"].value_counts())
nonsyn = muts[muts["Variant_Classification"].isin(NONSYN)]
print(f"\nkept {len(nonsyn)} of {len(muts)} rows; removed {len(muts) - len(nonsyn)}")

# %% [markdown]
# ## 4. From long to wide: a sample-by-gene matrix
#
# Build a table with one row per sample and one column per gene, value 1 if the sample has at
# least one non-synonymous mutation in that gene, else 0. `pivot_table` with `aggfunc="max"` and
# `fill_value=0` does it. Restrict it to the samples you kept in step 2.
#
# Then: a sample with no mutations at all would be missing from this matrix entirely. Use
# `reindex(first.cpt_genie_sample_id, fill_value=0)` to make sure every kept sample has a row.

# %% tags=["solution"]
# --- your code from here
mut_matrix = (nonsyn.assign(v=1)
                    .pivot_table(index="Tumor_Sample_Barcode", columns="Hugo_Symbol", values="v", aggfunc="max", fill_value=0)
                    .reindex(first["cpt_genie_sample_id"], fill_value=0))
mut_matrix.index.name = "cpt_genie_sample_id"
print(mut_matrix.shape)
mut_matrix.iloc[:5, :8]

# %% [markdown]
# ## 5. Mutation frequency, the naive way
#
# Compute the fraction of kept samples mutated in each gene and show the top 10 as a bar chart.
#
# Then compute the same thing **per panel** (`cpt_seq_assay_id`) for `KEAP1` and `STK11`. Something
# is off with one panel. What?

# %% tags=["solution"]
# --- your code from here
freq = mut_matrix.mean().sort_values(ascending=False)
ax = (100 * freq.head(10)).plot.bar(figsize=(7, 3.5))
ax.set_ylabel("% of samples mutated")
ax.set_title("TP53, KRAS and EGFR are the most frequently mutated genes")
plt.tight_layout()
plt.show()

m = mut_matrix.merge(first[["cpt_genie_sample_id", "cpt_seq_assay_id"]], left_index=True, right_on="cpt_genie_sample_id")
(100 * m.groupby("cpt_seq_assay_id")[["KEAP1", "STK11", "TP53"]].mean()).round(1)

# %% [markdown] tags=["solution"]
# `UHN-48-V1` shows 0% KEAP1 and 0% STK11: not because UHN patients lack those mutations, but
# because the 48-gene panel does not read those genes. Treating those patients as wild-type would
# dilute every KEAP1 and STK11 comparison.

# %% [markdown]
# ## 6. Tested or not: the coverage mask
#
# Use `panels` to build a second sample-by-gene matrix, `tested`, that is 1 when the sample's
# panel includes the gene. Steps: join `first[["cpt_genie_sample_id", "cpt_seq_assay_id"]]` to
# `panels` on the panel id, then pivot as before.
#
# Then define a three-valued call per (sample, gene):
# `"mut"` if mutated, `"wt"` if tested and not mutated, `NaN` if not tested. The simplest way is to
# keep the 0/1 `mut_matrix` but set entries to `NaN` where `tested == 0`: `mut_matrix.where(tested == 1)`.
#
# Recompute the KEAP1 frequency per panel with the masked matrix. `NaN` is ignored by `mean()`, so
# UHN should now show `NaN` rather than 0.

# %% tags=["solution"]
# --- your code from here
tested = (first[["cpt_genie_sample_id", "cpt_seq_assay_id"]]
              .merge(panels, on="cpt_seq_assay_id")
              .assign(v=1)
              .pivot_table(index="cpt_genie_sample_id", columns="Hugo_Symbol", values="v", fill_value=0)
              .reindex(index=mut_matrix.index, columns=mut_matrix.columns, fill_value=0))
masked = mut_matrix.where(tested == 1)
m2 = masked.merge(first[["cpt_genie_sample_id", "cpt_seq_assay_id"]], left_index=True, right_on="cpt_genie_sample_id")
print("tested fraction per gene (lowest 5):\n", tested.mean().sort_values().head())
(100 * m2.groupby("cpt_seq_assay_id")[["KEAP1", "STK11", "TP53"]].mean()).round(1)

# %% [markdown]
# ## 7. Copy number
#
# `cna` lists only the altered genes. Make two 0/1 columns for the kept samples: `CDKN2A_homdel`
# (value −2) and `NKX2-1_amp` (value 2). Remember the coverage mask applies here too.

# %% tags=["solution"]
# --- your code from here
def cna_flag(gene, value):
    hits = cna[(cna["Hugo_Symbol"] == gene) & (cna["value"] == value)]["Tumor_Sample_Barcode"]
    flag = pd.Series(mut_matrix.index.isin(hits).astype(float), index=mut_matrix.index)
    return flag.where(tested[gene] == 1)

cna_cols = pd.DataFrame({"CDKN2A_homdel": cna_flag("CDKN2A", -2), "NKX2-1_amp": cna_flag("NKX2-1", 2)})
cna_cols.mean().round(3)

# %% [markdown]
# ## 8. Assemble the cohort table
#
# One row per patient. Join, in this order: `ca` (clinical outcome), `pts` (demographics), `first`
# (the kept sample, with its panel and entry time), the masked mutation matrix, the CNA columns.
# Check the row count after each join. Save as `cohort.csv` next to this notebook.
#
# Columns to keep from the clinical side: `record_id, institution, naaccr_sex_code, smoking_status,
# age_dx, dx_year, ca_hist_adeno_squamous, stage_dx, os_dx_status, tt_os_dx_mos, cpt_genie_sample_id,
# cpt_seq_assay_id, sample_type, dx_cpt_rep_mos`.

# %% tags=["solution"]
# --- your code from here
cohort = ca[["record_id", "age_dx", "dx_year", "ca_hist_adeno_squamous", "stage_dx", "os_dx_status", "tt_os_dx_mos"]]
print("ca:", len(cohort))
cohort = cohort.merge(pts[["record_id", "institution", "naaccr_sex_code", "smoking_status"]], on="record_id")
print("+pts:", len(cohort))
cohort = cohort.merge(first[["record_id", "cpt_genie_sample_id", "cpt_seq_assay_id", "sample_type", "dx_cpt_rep_mos"]], on="record_id")
print("+sample:", len(cohort))
cohort = cohort.merge(masked, left_on="cpt_genie_sample_id", right_index=True)
print("+mutations:", len(cohort))
cohort = cohort.merge(cna_cols, left_on="cpt_genie_sample_id", right_index=True)
print("+cna:", len(cohort))
assert cohort["record_id"].is_unique
cohort.to_csv("cohort.csv", index=False)
cohort.head(3)

# %% [markdown]
# ## 9. Two quick biology checks
#
# Real lung cancer data has two well-known patterns. Check that this cohort has them too:
#
# 1. EGFR mutations are far more common in never-smokers. Use `pd.crosstab(cohort.smoking_status,
#    cohort.EGFR, normalize="index")`.
# 2. EGFR and KRAS mutations are almost mutually exclusive. Cross-tabulate them.

# %% tags=["solution"]
# --- your code from here
display((100 * pd.crosstab(cohort["smoking_status"], cohort["EGFR"], normalize="index")).round(1))
display(pd.crosstab(cohort["EGFR"], cohort["KRAS"]))

# %% [markdown]
# ## Check yourself
#
# - 1,500 patients, 1,553 samples; 53 patients have a second sample, which you dropped.
# - About a third of the mutation rows are `Silent`.
# - TP53 is mutated in roughly half the cohort, KRAS in ~20%, EGFR in ~18%.
# - KEAP1 and STK11 are `NaN` (not tested) for every UHN patient after masking.
# - Never-smokers have an EGFR mutation rate several times that of smokers.
# - The EGFR × KRAS table has very few patients in the (1, 1) cell.
#
# ## What you practised
#
# Grain checks, de-duplication, filtering by a vocabulary, long-to-wide pivots, the difference
# between "not mutated" and "not tested", and assembling an analysis table one verified join at a
# time.
