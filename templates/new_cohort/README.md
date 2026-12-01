# Templates for a new cohort

| File | Copy to | Content |
|---|---|---|
| `cohort.yaml` | `configs/datasets/<mycohort>.yaml` | dataset file: raw tables, subject ID, time axis, diagnosis and demographics settings |
| `../../src/inbrain_dementia_data_analyser/datasets/template_cohort.py` | `src/inbrain_dementia_data_analyser/datasets/<mycohort>.py` | working pipeline driven by the YAML; adapt where marked `ADAPT` |
| `config_snippets.yaml` | blocks into `configs/integration.yaml`, `variables.yaml`, `demographics.yaml`, `harmonization.yaml`, `diagnosis.yaml` | registration of the cohort |
| `test_cohort.py` | `tests/test_<mycohort>.py` | synthetic test |
| `cohort_information.md` | attach to the pull request | what the lab needs to review the mapping |

Step by step: [docs/adding_a_cohort.md](../../docs/adding_a_cohort.md).
These files are templates: nothing in `templates/` is loaded by the package.
