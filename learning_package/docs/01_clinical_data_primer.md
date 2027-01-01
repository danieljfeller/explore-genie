# Clinical data: what it is and how it is organised

This is the background you need before the exercises. Read it once, then come back to it
whenever a column name or a join surprises you.

## 1. Where clinical data comes from

| Source | What it captures | Typical strengths | Typical traps |
|---|---|---|---|
| **Electronic health record (EHR)** | Everything a hospital records while caring for a patient: admissions, diagnoses, labs, medications, notes | Rich, longitudinal, close to real care | Messy, recorded for billing and care (not research), missing when the patient goes elsewhere |
| **Cancer registry** | A curated summary per cancer: date of diagnosis, stage, histology, vital status | Clean, standardised vocabularies (NAACCR, AJCC stage) | Slow to update, little treatment detail |
| **Claims / billing** | Procedures and drugs that were billed | Large, population-wide | No results (a lab was billed, but what was the value?) |
| **Clinico-genomic databases** | Tumour sequencing joined to curated clinical history | Lets you ask "does mutation X matter?" | Patients enter only when sequenced (selection), panels differ between sites |

The two datasets in this package imitate the first and the last of these.

**`data/hospital/`** imitates the MIMIC-IV `patients` and `admissions` tables, the most widely used
open EHR dataset. One row per patient, one row per hospital stay.

**`data/nsclc/`** imitates the AACR Project GENIE Biopharma Collaborative (BPC) non-small cell lung
cancer release. GENIE is a consortium of cancer centres that pool tumour sequencing results; BPC adds
hand-curated clinical history (stage, treatments, survival) for a subset of patients. The real
release needs a data-use agreement, so these files are simulated, but the table layout and column
names are the real ones.

## 2. Tables, grain and keys

Every table has a **grain**: what one row represents. Get this wrong and every count you produce is
wrong. Ask it of every file you open.

| File | One row is... | Primary key |
|---|---|---|
| `hospital/patients.csv` | a person | `subject_id` |
| `hospital/encounters.csv` | one hospital stay | `hadm_id` (and `subject_id` links to the person) |
| `nsclc/patient_level_dataset.csv` | a person | `record_id` |
| `nsclc/cancer_level_dataset_index.csv` | a person's index lung cancer | `record_id` (one cancer per person here) |
| `nsclc/cancer_panel_test_level_dataset.csv` | one sequenced tumour sample | `cpt_genie_sample_id` |
| `nsclc/data_mutations.csv` | one mutation in one sample | (`Tumor_Sample_Barcode`, `Hugo_Symbol`, `HGVSp_Short`) |
| `nsclc/data_cna.csv` | one copy-number call in one sample | (`Tumor_Sample_Barcode`, `Hugo_Symbol`) |
| `nsclc/regimen_cancer_level_dataset.csv` | one treatment regimen for one person | (`record_id`, `regimen_number`) |
| `nsclc/panel_genes.csv` | one gene on one sequencing panel | (`cpt_seq_assay_id`, `Hugo_Symbol`) |

A **key** is the column (or columns) that identify a row. A **foreign key** is a column that points
at another table's key (`subject_id` in `encounters.csv` points at `patients.csv`). Joining tables
means matching on these.

Three things to check every time you join:

1. **How many rows did I start with and end with?** A join that should not change the row count but
   does has matched one row to many.
2. **Which side can have no match?** A patient with no hospital stay disappears in an inner join and
   is kept (with blanks) in a left join. Decide which you want.
3. **Is the key really unique?** `df[key].is_unique` is a one-line check that saves hours.

## 3. Dates, intervals and de-identification

Real clinical data is full of dates. Shared research data usually removes them and keeps
**intervals** instead: days from diagnosis to death, months from diagnosis to the sequencing report.
That is why `nsclc/` has columns like `tt_os_dx_mos` (time to overall-survival event from diagnosis,
in months) and `dx_cpt_rep_mos` (diagnosis to cancer-panel-test report, in months) but no actual dates.
The hospital tables keep calendar timestamps so you can practise parsing and subtracting them.

Column names in GENIE BPC follow a pattern worth decoding once:

- `tt_` = "time to", `os` = overall survival, `pfs` = progression-free survival
- `_dx` = measured from diagnosis, `_g` = from the start of a regimen (group), `_adv` = from advanced disease
- `_days` / `_mos` / `_yrs` = units
- `os_dx_status` = 1 if the patient died (the event happened), 0 if they were alive at last contact
- `cpt` = cancer panel test (a sequencing sample), `ca_seq` = which cancer (0 = first)
- `naaccr_` = a field coded with the North American cancer-registry standard

## 4. Genomic data in three files

A sequencing panel reads a few hundred cancer genes in a tumour sample and reports what differs from
the reference genome.

**Mutations (`data_mutations.csv`)** is in a simplified MAF ("mutation annotation format") layout:
one row per variant. `Hugo_Symbol` is the gene, `Variant_Classification` says what kind of change it
is, `HGVSp_Short` is the protein change (`p.L858R` means leucine at position 858 became arginine).

Only some classes change the protein. The usual rule, and the one cBioPortal applies, counts these as
**non-synonymous** and ignores the rest:

```
Missense_Mutation  Nonsense_Mutation  Frame_Shift_Del  Frame_Shift_Ins
Splice_Site  In_Frame_Del  In_Frame_Ins  Nonstop_Mutation  Translation_Start_Site
```

`Silent` rows (a DNA change that leaves the protein unchanged) are in the file and must be dropped.

**Copy number (`data_cna.csv`)** lists genes whose copy number is far from normal: `2` is a
high-level amplification, `-2` a homozygous deletion (both copies lost). Genes with a normal copy
number are simply absent from the file.

**Panels (`panel_genes.csv`)** says which genes each assay actually reads. This matters more than it
looks. If a gene is not on a sample's panel, that sample tells you nothing about that gene. Calling
such a patient "wild-type" is a mistake that silently dilutes every comparison. The rule:

> A patient is *mutant* if a non-synonymous mutation in the gene was found, *wild-type* if the gene
> was on the panel and nothing was found, and *not tested* otherwise. Drop the not-tested patients
> from that gene's comparison.

One institution in this dataset uses a 48-gene panel that misses several genes the exercises care
about. You will find it.

## 5. One patient, one sample

Some patients have two sequenced samples (a primary tumour and a later metastasis). For a
"does mutation X predict survival from diagnosis" question you want one row per patient, and the
conventional choice is the **earliest** sample. Sorting by the diagnosis-to-report interval and
keeping the first row per patient does it.

## 6. Missing values

`NaN` in pandas means "no value". It is never equal to anything, even to itself, so `df.col == NaN`
is always `False`. Use `df.col.isna()`. Empty strings in a CSV become `NaN` on reading.

Ask *why* a value is missing before deciding what to do about it. A missing `deathtime` means the
patient was discharged alive. A missing `marital_status` means nobody wrote it down. Those need
different handling.

## 7. Privacy, even with fake data

These files are synthetic, so nothing here is sensitive. The real data you will work with later is.
Habits to build now:

- Never paste rows of data into chat tools, emails, or tickets. Share counts, plots and summaries.
- Never commit data files to a shared repository unless the data owner has said you may.
- Keep the data in one place and point your code at it, rather than copying it around.
