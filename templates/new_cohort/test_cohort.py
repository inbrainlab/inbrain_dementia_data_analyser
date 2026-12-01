"""TEMPLATE - test of a new cohort. Copy to tests/test_<mycohort>.py.

Rules: synthetic data only (never rows of the real study), a handful of
subjects that exercise the rules of the cohort (diagnosis codes, missing
codes, units, dates). Run with `pytest tests/test_<mycohort>.py`.
Working example: tests/test_template_cohort.py.
"""
from pathlib import Path

import pandas as pd

from inbrain_dementia_data_analyser import integrate, preprocess_dataset

NAME = "MYCOHORT"                       # the `name` of configs/datasets/<mycohort>.yaml


def _raw(root: Path) -> None:
    """Write synthetic raw files with the SAME names and columns as the real ones."""
    d = root / "Tables_MYCOHORT"
    d.mkdir(parents=True)
    pd.DataFrame({
        "<SUBJECT_ID_COLUMN>": ["S1", "S1", "S2"],
        "<VISIT_DATE_COLUMN>": ["2015-01-10", "2016-01-12", "2015-05-05"],
        "<DIAGNOSIS_COLUMN>": [1, 2, 1],
        "<MMSE_TOTAL_COLUMN>": [29, 26, -4],          # include the cohort's missing codes
    }).to_csv(d / "MYCOHORT_visits_01Jan2026.csv", index=False)
    pd.DataFrame({"<SUBJECT_ID_COLUMN>": ["S1", "S2"], "<SEX_COLUMN>": [1, 2],
                  "<AGE_AT_ENTRY_COLUMN>": [71, 68]}
                 ).to_csv(d / "MYCOHORT_demographics_01Jan2026.csv", index=False)


def test_preprocess(cfg, tmp_path):
    _raw(tmp_path)
    t = preprocess_dataset(NAME, tmp_path, config=cfg).set_index("ID")
    # diagnosis: one token per visit, harmonised
    assert t.loc["S1", "all_stage"] == "CN|MCI"
    assert t.loc["S1", "all_diag"] == "CN|MCI"
    # a clinical variable and its missing code
    assert t.loc["S1", "nb_of_MMSE_visits"] == 2
    assert pd.isna(t.loc["S2", "all_MMSE_score"])        # -4 removed


def test_merge(cfg, tmp_path):
    _raw(tmp_path)
    preprocess_dataset(NAME, tmp_path, config=cfg)
    paths = integrate(tmp_path, datasets=[NAME], config=cfg)
    m = pd.read_csv(paths["master"]).set_index("uid")
    assert m.loc[f"{NAME}_S1", "gender"] == "M"
