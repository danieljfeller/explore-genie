# Glossary

**Adjusted** — an estimate from a model that also includes other variables (confounders), so that the reported effect is "holding those constant".

**Amplification (amp)** — extra copies of a gene in the tumour. Coded `2` in copy-number files.

**At risk** — the patients who, at a given time, are still being followed and have not yet had the event. The denominator of survival estimates.

**BH / FDR** — Benjamini-Hochberg false discovery rate: a correction for testing many hypotheses. A q-value of 0.1 means that, among hits at that threshold, about 10% are expected to be false.

**BPC** — Biopharma Collaborative: the GENIE project that adds curated clinical data (stage, treatment, outcomes) to sequenced patients.

**cBioPortal** — an open web portal for exploring cancer genomics studies. Its survival plots use KM curves and log-rank tests; its "group comparison" feature compares patient groups.

**Censored** — an observation where the event had not happened by the last time the patient was seen. The time is a lower bound.

**Confounder** — a variable that affects both the exposure and the outcome, creating a spurious association between them.

**Copy-number alteration (CNA)** — a gain or loss of DNA copies of a gene.

**Cox model** — the proportional-hazards regression model. Estimates hazard ratios, optionally adjusted for several variables.

**Event** — the outcome being timed (death, progression). `status = 1`.

**Foreign key** — a column that refers to another table's primary key.

**Fusion** — two genes joined by a chromosomal rearrangement (e.g. EML4-ALK). Not in this package's data.

**GENIE** — Genomics Evidence Neoplasia Information Exchange, the AACR consortium pooling tumour sequencing from cancer centres.

**Grain** — what one row of a table represents.

**Hazard** — the instantaneous rate of the event among those at risk.

**Hazard ratio (HR)** — the hazard in one group divided by the hazard in another. HR < 1 = lower risk.

**Histology** — the microscopic tumour type (adenocarcinoma, squamous cell carcinoma).

**Homozygous deletion (homdel)** — both copies of a gene lost. Coded `-2`.

**Hot spot** — a position in a gene that is mutated again and again across tumours (EGFR L858R, KRAS G12C).

**Immortal-time bias** — the bias that arises when group membership depends on surviving long enough to qualify.

**Index cancer** — the cancer that qualified the patient for the cohort (`ca_seq = 0`).

**IQR** — interquartile range, the 25th to 75th percentile.

**Kaplan-Meier (KM)** — the standard non-parametric estimate of the survival curve.

**Landmark analysis** — classify patients by what happened before a fixed time, then measure survival from that time. A fix for immortal-time bias.

**Left truncation / delayed entry** — patients join the at-risk set later than time zero. Ignoring it inflates survival.

**Line of therapy** — first line = first systemic treatment for advanced disease, second line = the next after progression, and so on.

**Log-rank test** — the test for a difference between KM curves.

**MAF** — mutation annotation format; one row per variant per sample.

**Median survival** — the time by which half the patients have had the event. "Not reached" if the curve never falls to 50%.

**Missense / nonsense / frameshift / splice** — kinds of mutation. Missense changes one amino acid; nonsense creates a premature stop; frameshift shifts the reading frame; splice-site mutations break how the gene's exons are joined. All are non-synonymous.

**NSCLC** — non-small cell lung cancer.

**OncoTree** — a hierarchy of tumour type codes (`LUAD` = lung adenocarcinoma).

**Overall survival (OS)** — time from an origin (diagnosis, treatment start) to death from any cause.

**Panel** — the list of genes a sequencing assay reads.

**Primary key** — the column(s) that uniquely identify a row.

**Proportional hazards** — the Cox model's assumption that the HR does not change over time.

**Silent / synonymous mutation** — a DNA change that does not alter the protein. Excluded from "mutated" calls.

**Stage** — how far the cancer has spread at diagnosis (I = small and local, IV = metastatic).

**Table 1** — the baseline-characteristics table at the start of a clinical paper.

**TKI** — tyrosine kinase inhibitor, a targeted drug class (osimertinib, erlotinib are EGFR TKIs).

**Variant allele fraction (VAF)** — the fraction of sequencing reads that carry the variant.

**Wild-type (wt)** — no mutation found in a gene that was tested.
