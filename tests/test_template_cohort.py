"""The new-cohort template (templates/new_cohort + datasets/template_cohort.py)
runs end to end: pre-processing -> merge -> expanded master -> cohort tool.
Synthetic data only. Keeps the contributor guide (docs/adding_a_cohort.md) honest."""
from pathlib import Path

import pandas as pd
import yaml

from inbrain_dementia_data_analyser import (create_anchor_cohort, integrate, load_config,
                                            preprocess_dataset)

ROOT = Path(__file__).resolve().parents[1]
FILL = {"MYCOHORT": "DEMO", "<SUBJECT_ID_COLUMN>": "SUBJ", "<VISIT_DATE_COLUMN>": "VISDATE",
        "<DIAGNOSIS_COLUMN>": "DX", "<ETIOLOGY_COLUMN>": "ETIO", "<SEX_COLUMN>": "SEX",
        "<RACE_COLUMN>": "RACE", "<ETHNICITY_COLUMN>": "HISP",
        "<EDUCATION_YEARS_COLUMN>": "EDUC", "<APOE_COLUMN>": "APOE",
        "<AGE_AT_ENTRY_COLUMN>": "AGE"}


def _register_demo(cfg_dir: Path) -> None:
    text = (ROOT / "templates/new_cohort/cohort.yaml").read_text(encoding="utf-8")
    for k, v in FILL.items():
        text = text.replace(k, v)
    ds = yaml.safe_load(text)
    ds["settings"]["diagnosis"]["etiology_contrib_column"] = "ETIO2"
    ds["settings"]["diagnosis"]["etiology_contrib_map"] = {"4": "VaD"}
    (cfg_dir / "datasets/demo.yaml").write_text(yaml.safe_dump(ds, sort_keys=False), encoding="utf-8")
    var_p = cfg_dir / "variables.yaml"
    var = yaml.safe_load(var_p.read_text(encoding="utf-8"))
    var["variables"]["MMSE"]["sources"]["DEMO"] = {"table": "visits", "column": "MMSE_TOT"}
    var["variables"]["CDR_SB"]["sources"]["DEMO"] = {"table": "visits", "column": "CDRSB",
                                                     "missing_values": [-4]}
    var_p.write_text(yaml.safe_dump(var, sort_keys=False, allow_unicode=True), encoding="utf-8")
    int_p = cfg_dir / "integration.yaml"
    integ = yaml.safe_load(int_p.read_text(encoding="utf-8"))
    integ["merge_order"].append("DEMO")
    int_p.write_text(yaml.safe_dump(integ, sort_keys=False), encoding="utf-8")


def _raw(root: Path) -> None:
    d = root / "Tables_DEMO"
    d.mkdir(parents=True)
    pd.DataFrame({
        "SUBJ": ["D1", "D1", "D1", "D2", "D2", "D3"],
        "VISDATE": ["2015-01-10", "2016-01-12", "2017-02-01", "2015-05-05", "2016-05-20", "2018-03-03"],
        "DX": [1, 2, 3, 1, 1, 2],
        "ETIO": [None, 1, 1, None, None, 2],
        "ETIO2": [None, 4, None, None, None, None],
        "MMSE_TOT": [29, 26, 21, 30, 29, 25],
        "CDRSB": [0, 1.5, -4, 0, 0, 2],
    }).to_csv(d / "DEMO_visits_01Jan2026.csv", index=False)
    pd.DataFrame({"SUBJ": ["D1", "D2", "D3"], "SEX": [1, 2, 2], "RACE": [5, 4, 5],
                  "HISP": [0, 0, 1], "EDUC": [16, 12, 9], "APOE": ["3/4", "3/3", "4/4"],
                  "AGE": [71, 68, 77]}).to_csv(d / "DEMO_demographics_01Jan2026.csv", index=False)


def test_template_cohort_end_to_end(config_copy, tmp_path):
    _register_demo(config_copy)
    cfg = load_config(config_copy, refresh=True)
    root = tmp_path / "data"
    _raw(root)

    t = preprocess_dataset("DEMO", root, config=cfg).set_index("ID")
    assert t.loc["D1", "all_diag"] == "CN|MCI|AD"
    assert t.loc["D1", "all_stage"] == "CN|MCI|DEM"
    assert t.loc["D1", "all_etiology"] == "none|AD|AD"
    assert t.loc["D3", "all_diag"] == "MCI" and t.loc["D3", "all_etiology"] == "LBD"
    assert t.loc["D1", "all_etiology_contrib"] == "none|VaD|none"
    assert t.loc["D1", "all_MMSE_score"].split("|")[-1] in ("21", "21.0")
    assert t.loc["D1", "nb_of_CDR_SB_visits"] == 2           # -4 removed
    assert t.loc["D2", "nb_of_change"] == 0

    paths = integrate(root, datasets=["DEMO"], config=cfg)
    m = pd.read_csv(paths["master"]).set_index("uid")
    assert {"DEMO_D1", "DEMO_D2", "DEMO_D3"} <= set(m.index)
    assert m.loc["DEMO_D1", "gender"] == "M" and m.loc["DEMO_D2", "gender"] == "F"
    assert m.loc["DEMO_D1", "APOE_e4_count"] == 1

    res = create_anchor_cohort(paths["expanded"], anchor="MMSE", required=["CDR_SB"],
                               anchor_events="all", out_dir=tmp_path, config=cfg)
    assert set(res.table["uid"]) == {"DEMO_D1", "DEMO_D2", "DEMO_D3"}
