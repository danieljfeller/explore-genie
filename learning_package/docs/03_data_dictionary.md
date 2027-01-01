# Data dictionary

All files are comma-separated with a header row. All data is simulated (see `make_data.py`).
Intervals are measured from the diagnosis of the index lung cancer unless stated. `NaN` / blank = missing.

## `data/hospital/` (MIMIC-IV style EHR extract)

### `patients.csv` — one row per person

| Column | Type | Meaning |
|---|---|---|
| `subject_id` | int | Patient identifier. Primary key. |
| `gender` | `F` / `M` | Sex as recorded. |
| `anchor_age` | int | Age in `anchor_year`. Ages over 89 are recorded as 91 (a de-identification rule copied from MIMIC). |
| `anchor_year` | int | Year of the patient's first admission. Age at any admission = `anchor_age` + (admission year − `anchor_year`). |
| `anchor_year_group` | text | Three-year band containing `anchor_year`. |
| `race` | text | Race/ethnicity as recorded (MIMIC vocabulary, includes `UNKNOWN`, `PATIENT DECLINED TO ANSWER`). |
| `language` | text | Preferred language; `?` = unknown. |
| `dod` | date or blank | Date of death, in or out of hospital, if known. Blank = not known to have died. |

### `encounters.csv` — one row per hospital stay

| Column | Type | Meaning |
|---|---|---|
| `subject_id` | int | Foreign key to `patients.csv`. About 7% of patients have no stay. |
| `hadm_id` | int | Hospital admission identifier. Primary key. |
| `admittime`, `dischtime` | timestamp | Admission and discharge. |
| `deathtime` | timestamp or blank | Time of death if the patient died during this stay. |
| `admission_type` | text | `EW EMER.`, `URGENT`, `ELECTIVE`, `OBSERVATION ADMIT`, ... |
| `admit_provider_id` | text | Admitting clinician (anonymised). |
| `admission_location` | text | Where the patient came from (`EMERGENCY ROOM`, `PHYSICIAN REFERRAL`, ...). |
| `discharge_location` | text | Where they went (`HOME`, `SKILLED NURSING FACILITY`, `DIED`, ...). |
| `insurance` | text | `Medicare`, `Medicaid`, `Private`, `Other`, `No charge`. |
| `marital_status` | text or blank | `MARRIED`, `SINGLE`, `WIDOWED`, `DIVORCED`. |
| `edregtime`, `edouttime` | timestamp or blank | Emergency-department registration and exit, when the stay began in the ED. |
| `hospital_expire_flag` | 0/1 | 1 if the patient died during this stay. |
| `los_days` | float | Length of stay in days (`dischtime` − `admittime`). |

## `data/nsclc/` (GENIE BPC style clinico-genomic cohort)

### `patient_level_dataset.csv` — one row per person

| Column | Type | Meaning |
|---|---|---|
| `record_id` | text | Patient identifier, `GENIE-<site>-<number>`. Primary key. |
| `institution` | text | Contributing centre: `DFCI`, `MSK`, `VICC`, `UHN`. |
| `naaccr_sex_code` | text | `Female` / `Male`. |
| `birth_year` | int | |
| `race_ethnicity` | text | Curated category. |
| `smoking_status` | text | `Never`, `Former`, `Current`. |
| `age_last_fu_yrs` | float | Age at last follow-up or death. |

### `cancer_level_dataset_index.csv` — one row per index cancer (one per patient here)

| Column | Type | Meaning |
|---|---|---|
| `record_id` | text | Foreign key to the patient. |
| `ca_seq` | int | Cancer sequence number; 0 = first (index) cancer. |
| `age_dx` | int | Age at diagnosis. |
| `dx_year` | int | Year of diagnosis. |
| `ca_hist_adeno_squamous` | text | Histology: `Adenocarcinoma`, `Squamous cell carcinoma`, `NSCLC NOS`. |
| `stage_dx` | text | Stage at diagnosis, `Stage I` … `Stage IV`. |
| `stage_dx_iv` | text | Collapsed: `Stage IV` vs `Stage I-III`. |
| `os_dx_status` | 0/1 | 1 = died, 0 = alive at last contact (censored). |
| `tt_os_dx_days`, `tt_os_dx_mos` | number | Time from diagnosis to death or last contact. **The survival outcome.** |

### `cancer_panel_test_level_dataset.csv` — one row per sequenced sample

| Column | Type | Meaning |
|---|---|---|
| `record_id` | text | Foreign key to the patient. |
| `cpt_number` | int | 1 = first sample, 2 = second. About 4% of patients have two. |
| `cpt_genie_sample_id` | text | Sample identifier. Primary key. Matches `Tumor_Sample_Barcode` in the genomic files. |
| `cpt_seq_assay_id` | text | Sequencing panel used. Matches `panel_genes.csv`. |
| `cpt_oncotree_code` | text | Tumour type code: `LUAD`, `LUSC`, `NSCLC`. |
| `sample_type` | text | `Primary` or `Metastasis`. |
| `dx_cpt_rep_days`, `dx_cpt_rep_mos` | number | Diagnosis to sequencing report. **The cohort entry time** for left truncation. |
| `cpt_seq_year` | int | Calendar year of the report. |

### `data_mutations.csv` — one row per variant per sample (MAF-like)

| Column | Type | Meaning |
|---|---|---|
| `Tumor_Sample_Barcode` | text | Foreign key to `cpt_genie_sample_id`. |
| `Hugo_Symbol` | text | Gene symbol. |
| `Variant_Classification` | text | `Missense_Mutation`, `Nonsense_Mutation`, `Frame_Shift_Del`, `Frame_Shift_Ins`, `Splice_Site`, `In_Frame_Del`, **`Silent`** (synonymous; exclude). |
| `HGVSp_Short` | text | Protein change, e.g. `p.L858R`, `p.Q37*` (stop), `p.P281fs` (frameshift). |
| `t_depth` | int | Sequencing reads covering the position. |
| `t_alt_count` | int | Reads carrying the variant. `t_alt_count / t_depth` is the variant allele fraction. |

### `data_cna.csv` — one row per copy-number call per sample

| Column | Type | Meaning |
|---|---|---|
| `Tumor_Sample_Barcode` | text | Foreign key to the sample. |
| `Hugo_Symbol` | text | Gene. |
| `value` | int | `2` = amplification, `-2` = homozygous deletion. Normal genes are absent. |

### `panel_genes.csv` — one row per gene on each panel

| Column | Type | Meaning |
|---|---|---|
| `cpt_seq_assay_id` | text | Panel. |
| `Hugo_Symbol` | text | A gene the panel reads. A (sample, gene) pair missing from this table was **not tested**. |

### `regimen_cancer_level_dataset.csv` — one row per treatment regimen per patient

Only patients treated for advanced disease appear. Regimens are in order.

| Column | Type | Meaning |
|---|---|---|
| `record_id` | text | Foreign key to the patient. |
| `regimen_number` | int | 1 = first line, 2 = second line, ... |
| `regimen_drugs` | text | Drugs, comma-separated, e.g. `Carboplatin, Pemetrexed`. |
| `drugs_ct_yn` | `Yes`/`No` | Given as part of a clinical trial. |
| `dx_reg_start_int_mos` | float | Diagnosis to regimen start, months. |
| `tt_os_g_mos` | float | Regimen start to death or last contact, months. **OS from treatment start.** |
| `os_g_status` | 0/1 | 1 = died. |
