# New cohort - information sheet

Fill in and attach to the pull request (or to the "New cohort" issue). Do **not**
attach data: names of tables and columns only.

## 1. Study
| Item | Answer |
|---|---|
| Name and acronym | |
| Portal / how access is requested | |
| Data use agreement (link) and citation / acknowledgement text | |
| Design (observational, trial, clinic-based ...), country, years | |
| Number of subjects / visits (approximate) | |
| Release / download date of the files described below | |

## 2. Files
One row per raw file the pipeline must read.

| File name (pattern) | One row per (subject / visit / image) | Subject column | Date or time column (and unit) | Content |
|---|---|---|---|---|
| | | | | |

Attach the **data dictionary** (PDF / CSV / XLSX as distributed by the study)
and, for each file, its **header** (the list of column names).

## 3. Time
* Calendar dates, days since entry, months, or visit numbers?
* Are dates shifted / de-identified? Same shift in all files?

## 4. Diagnosis
* Column(s) with the clinical diagnosis and their codes.
* How to derive the **stage** (CN / IMPNOMCI / MCI / DEM) and the **primary
  etiology** (AD, LBD, FTD, VaD, ...). Are **contributing** etiologies recorded
  (UDS Form D1 `...IF = 2` or equivalent)?
* Is the diagnosis per visit or only at entry?

## 5. Demographics
Columns and codes of sex, race, ethnicity, education (years?), handedness,
APOE genotype, age at entry.

## 6. Clinical variables
List the instruments and their columns. Use the names of `docs/variables.md`
when the instrument already exists (MMSE, MoCA, CDR, CDR_SB, LM_I, LM_II,
TMT_A, BNT, GDS, NPI_Q ...); give the version (e.g. BNT 15 / 30 / 60 items) and
the missing-value codes.

## 7. Imaging and fluids
* LONI IDA image search available? Which MRI sequences / PET tracers?
* Quantified PET (SUVR / centiloid), CSF or plasma tables: file, units, assay.
