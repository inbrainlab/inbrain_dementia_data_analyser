# Contributing

Contributions are welcome through pull requests from a fork:

1. Fork `inbrainlab/inbrain_dementia_data_analyser`, clone your fork and
   install it with `pip install -e ".[test]"`.
2. Create a branch for the change (`cohort-<name>`, `fix-<topic>`,
   `variable-<name>`); never a version number, which is reserved for tags.
3. Make the change, add or update tests (**synthetic data only**), run
   `inbrain-dementia check-config`, `pytest` and, when configuration changed,
   `python tools/make_docs.py`.
4. Push the branch and open a pull request to `main`; fill in the checklist of
   the pull-request form.

**Never commit data.** All cohorts are distributed under data use agreements:
no CSV / XLSX / images of real subjects, no `Tables_*` or `Integrated_*`
folders, no output tables, no figures drawn from real subjects. The
`.gitignore` blocks the usual file types; check `git status` before committing.

| You want to | Read |
|---|---|
| add a **new cohort** | [docs/adding_a_cohort.md](docs/adding_a_cohort.md) and [templates/new_cohort/](templates/new_cohort/) |
| add a variable or a new source of a variable | README section 5 and [docs/configuration.md](docs/configuration.md) |
| change a diagnosis rule | [docs/diagnosis.md](docs/diagnosis.md) |
| report a problem or propose a cohort without writing code | open an issue (template "New cohort") |

Releases are made by the InBrain lab: the version in `pyproject.toml`,
`_version.py` and `CITATION.cff` is bumped, the changes are recorded in
`docs/REFACTOR_REPORT.md`, and the merge commit on `main` is tagged `vX.Y.Z`.
