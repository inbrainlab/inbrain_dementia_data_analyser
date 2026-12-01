## What this pull request does

<!-- One or two lines. For a new cohort: name, portal, number of subjects. -->

## Type
- [ ] New cohort
- [ ] New variable / new source of an existing variable
- [ ] Bug fix
- [ ] Documentation

## Checklist
- [ ] No data: no CSV / XLSX / images of real subjects, no `Tables_*` / `Integrated_*` folders
- [ ] `inbrain-dementia check-config` passes
- [ ] `pytest` passes (new tests use synthetic data only)
- [ ] `python tools/make_docs.py` run (docs/datasets.md, docs/variables.md updated)

### New cohort only (docs/adding_a_cohort.md)
- [ ] `configs/datasets/<cohort>.yaml`
- [ ] `src/inbrain_dementia_data_analyser/datasets/<cohort>.py` (from `template_cohort.py`)
- [ ] cohort added to `merge_order` in `configs/integration.yaml`
- [ ] sources added in `configs/variables.yaml`; codes in `demographics.yaml` / `harmonization.yaml` / `diagnosis.yaml` when needed
- [ ] `tests/test_<cohort>.py`
- [ ] information sheet attached (`templates/new_cohort/cohort_information.md`) with the data dictionary and the file headers
- [ ] run on the real data by the contributor: number of subjects, visits and diagnoses per stage reported below

## Run on the real data (counts only)
<!-- e.g. 1,234 subjects; 5,678 visits; stage at first visit CN 800 / MCI 300 / DEM 134 -->
