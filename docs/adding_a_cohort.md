# Adding a new cohort

This guide is for anyone who has access to a dementia / ageing cohort that the
package does not cover yet and wants it added. You prepare the change in your
own copy of the repository (a *fork*) and open a *pull request*; the InBrain
lab reviews it and merges it. **No data are ever sent**: the repository holds
only code, configuration and synthetic test data, because every cohort is
distributed under its own data use agreement.

```
fork + branch ──► fill the information sheet ──► YAML + module (from the templates)
     ──► shared configuration ──► synthetic test ──► run on your real data
     ──► pull request ──► review by the lab ──► merge + new release
```

## 1. What you need before starting

| Item | Why |
|---|---|
| Access to the cohort (approved data use agreement) | you are the one who runs it on the real data |
| The **data dictionary** as distributed by the study | to map columns and codes |
| The **list of raw files** and the **header** of each (column names only) | the dataset YAML declares them |
| How the **diagnosis** is coded (stage, etiology, contributing etiologies) | `docs/diagnosis.md` model |
| **Demographic** codes (sex, race, ethnicity, education, handedness, APOE, age) | harmonised at the merge |
| Whether a **LONI IDA** image search export exists | imaging sessions and image IDs |
| Python ≥ 3.10, git, a GitHub account | to run the tests and open the pull request |

Fill `templates/new_cohort/cohort_information.md` with these answers; it goes
with the pull request (or with a "New cohort" issue if you would rather the
lab writes the code).

## 2. Fork and branch

1. On GitHub, open `inbrainlab/inbrain_dementia_data_analyser` and click **Fork**.
2. Clone your fork, install in editable mode with the test extras:
   ```bash
   git clone https://github.com/<you>/inbrain_dementia_data_analyser.git
   cd inbrain_dementia_data_analyser
   pip install -e ".[test]"
   pytest                      # everything passes before you change anything
   ```
3. Create a branch named after the cohort (not after a version):
   `git checkout -b cohort-mycohort`.

## 3. The files of a new cohort

| File | Start from | What to do |
|---|---|---|
| `configs/datasets/<mycohort>.yaml` | `templates/new_cohort/cohort.yaml` | folder, raw tables, subject ID, time axis, `settings` (diagnosis + demographics) |
| `src/inbrain_dementia_data_analyser/datasets/<mycohort>.py` | `datasets/template_cohort.py` | copy as is; change only the parts marked `ADAPT` if the YAML is not enough |
| `configs/variables.yaml` | `templates/new_cohort/config_snippets.yaml` | one `sources` line per variable the cohort has |
| `configs/integration.yaml` | same | add the cohort to `merge_order` (and the numeric-time lists when needed) |
| `configs/demographics.yaml`, `harmonization.yaml`, `diagnosis.yaml` | same | only codes / names that are not understood yet |
| `tests/test_<mycohort>.py` | `templates/new_cohort/test_cohort.py` | synthetic rows that exercise the cohort's rules |
| `docs/datasets.md`, `docs/variables.md` | generated | `python tools/make_docs.py` |

The names must agree: `name: MYCOHORT` in the YAML is the key used in
`merge_order`, in `variables.yaml` (`sources: MYCOHORT: ...`) and in the merged
table (`Databank = MYCOHORT`, `uid = MYCOHORT_<ID>`); `module: mycohort` is the
file `datasets/mycohort.py`. Do not put the template YAML itself in
`configs/datasets/` - every file there is loaded as a cohort.

### 3.1 Two ways to write the pipeline

**A. Configuration only (most cohorts).** The template module reads:

* the **diagnosis** from one table with one row per visit:
  `settings.diagnosis` gives the table, the date column, the stage column and a
  code map (`stage_map: {1: CN, 2: MCI, 3: DEM}`), and optionally an etiology
  column and map and a contributing-etiology column and map
  (`etiology_contrib_column`, `etiology_contrib_map`; leave them out when the
  cohort does not record contributing causes, so the output says `NA`, not
  `none`); `static_stage: CN` for a cohort of healthy volunteers;
* the **demographics** from one table (`settings.demographics.columns`, raw
  codes; first row per subject);
* every **clinical variable** from tables marked `generic: true`
  (`id_column`, `date_column`): any `variables.yaml` source on such a table is
  read without code, with its transforms, missing codes and valid ranges;
* **imaging** from a LONI IDA search export (`ida: {enabled: true}`):
  sessions, image IDs and scanner per session; MRI types from the series
  description (rules `MRI_RULES` in the module), PET from the tracer.

**B. Configuration + code.** When a rule cannot be written as a code map
(stage from several flags, wide tables with one column per timepoint, a
quantified PET table to attach to the sessions, fluid biomarkers ...), edit
the copied module where it says `ADAPT`, using the shared helpers:

| Need | Helper |
|---|---|
| stage + etiology from the UDS Form D1 | `diagnosis.uds_d1_stage_etiology` (NACC, OASIS-3, ABVIB use it) |
| subject diagnosis columns from the visits | `diagnosis.add_dx_columns`, `diagnosis.trajectory_record` |
| scored series from a long table | `series.scored_series_from_long`, `series.build_scored_columns` |
| plasma / CSF tables (wide or long, platform names) | `fluid.plasma_from_spec` (see the ADNI `plasma_specs`) |
| IDA export | `imaging.ida.ida_load`, `ida_classify`, `ida_build_acquisitions`, `ida_combine_blocks` |
| BMI with units | `clinical.compute_bmi` or the `bmi` transform |

The ten existing modules (`datasets/adni.py` ... `datasets/rtni4.py`) are
worked examples: MCSA and NIFD for one wide table, OASIS for day offsets,
4RTNI for fixed timepoints, A4 for a registry of visit days.

### 3.2 What the module must produce

One row per subject, written to
`<root>/Tables_<MYCOHORT>/Integrated_<MYCOHORT>/<MYCOHORT>_longitudinal.csv`,
in the schema of `docs/output_schema.md`:

* `ID` (subject), the diagnosis trajectory (`all_diag`, `all_diag_date`,
  `all_stage`, `all_etiology`, `1st_/Lst_diag`, `nb_of_visits` ...);
* per measure `X`: `all_X_date`, `all_X_score`, `1st_/Lst_X_*`, `nb_of_X_visits`;
* per imaging type `T`: one token per session in `all_T_date`, `T_IDs`, ...;
* demographics with the cohort's raw codes.

Lists are joined with `|` in time order; `NA` keeps a missing token aligned.

## 4. Test, document and run on the real data

```bash
inbrain-dementia check-config          # the YAML files are consistent
pytest tests/test_mycohort.py          # synthetic data
pytest                                 # nothing else broke
python tools/make_docs.py              # regenerate docs/datasets.md and docs/variables.md
inbrain-dementia validate <root> --datasets MYCOHORT
inbrain-dementia preprocess <root> --datasets MYCOHORT
inbrain-dementia integrate <root>      # with the other cohorts you have
```

Report in the pull request **counts only** (subjects, visits, stage at the
first visit, subjects per imaging type and per main variable). Never attach
output tables.

## 5. Pull request and review

1. Commit (`git add` the files of section 3 only; `git status` must show no
   CSV / XLSX), push the branch to your fork and open a pull request to
   `inbrainlab/inbrain_dementia_data_analyser` `main`.
2. The pull-request form (`.github/pull_request_template.md`) has the
   checklist; attach the information sheet.
3. The lab reviews the mapping against the data dictionary, runs the tests and,
   when it has access to the cohort, the pipeline on the real data. Changes are
   requested on the pull request.
4. After the merge the cohort enters the next release (`docs/REFACTOR_REPORT.md`
   records what changed) and the contributor is credited in the release notes.

## 6. Checklist

- [ ] information sheet filled; data dictionary and headers attached
- [ ] `configs/datasets/<mycohort>.yaml`, `datasets/<mycohort>.py`
- [ ] `merge_order` and, if the time axis is numeric, `day_offset_banks` / `visit_number_banks` / `age_month_banks` and `numeric_acquisition_unit`
- [ ] `variables.yaml` sources (existing names reused; new variables with `label`, `domain`, `valid_range`)
- [ ] demographic / diagnosis codes not understood yet
- [ ] `tests/test_<mycohort>.py` with synthetic data; `pytest` passes
- [ ] `tools/make_docs.py` run
- [ ] counts from the real data in the pull request; no data committed
