"""v0.5.0: contributing etiologies (UDS Form D1 ...IF = 2) in their own columns.
The harmonised label and the primary etiology must not change. Synthetic data."""
import numpy as np
import pandas as pd

from inbrain_dementia_data_analyser.diagnosis import (
    add_dx_columns, nacc_stage_etiology, nacc_stage_etiology_contrib, trajectory_record,
    uds_d1_contributing, uds_d1_stage_etiology, uds_d1_stage_etiology_contrib)


def test_contributing_read_from_if_2():
    row = {"DEMENTED": 1, "ALZDIS": 1, "ALZDISIF": 1, "CVD": 1, "CVDIF": 2,
           "EPILEP": 1, "EPILEPIF": 2, "LBDIS": 1, "LBDIF": 3}
    assert uds_d1_stage_etiology_contrib(row) == ("DEM", "AD", True, "VaD")
    # several contributing; lower-case UDS v3 names
    row = {"demented": 1, "alzdis": 1, "alzdisif": 1, "cvd": 1, "cvdif": 2, "lbdis": 1, "lbdif": 2}
    assert uds_d1_stage_etiology_contrib(row)[3] == "LBD+VaD"


def test_old_forms_without_flag_and_primary_not_repeated():
    assert uds_d1_contributing({"PROBADIF": 2}) == "AD"            # v1-v2: IF without its flag
    assert uds_d1_contributing({"PROBAD": 1, "PROBADIF": 1, "POSSAD": 1, "POSSADIF": 2},
                               exclude="AD") == "none"
    assert uds_d1_contributing({"CVD": 0, "CVDIF": 2}) == "none"    # flag says absent


def test_cn_and_label_unchanged():
    cn = {"NORMCOG": 1, "CVD": 1, "CVDIF": 2}
    assert uds_d1_stage_etiology_contrib(cn) == ("CN", "none", False, "none")
    rows = [{"MCIAMEM": 1, "ALZDIS": 1, "ALZDISIF": 1, "CVD": 1, "CVDIF": 2},
            {"DEMENTED": 1, "LBDIS": 1, "LBDIF": 1, "ALZDIS": 1, "ALZDISIF": 2},
            {"IMPNOMCI": 1}]
    for r in rows:
        assert uds_d1_stage_etiology_contrib(r)[:3] == uds_d1_stage_etiology(r)


def test_nacc_uses_naccetpr_primary_and_d1_contributing():
    r = {"NACCUDSD": 3, "NACCETPR": 1, "ALZDIS": 1, "ALZDISIF": 1, "CVD": 1, "CVDIF": 2}
    assert nacc_stage_etiology_contrib(r) == ("MCI", "AD", False, "VaD")
    assert nacc_stage_etiology_contrib(r)[:3] == nacc_stage_etiology(r)
    # derived NACCALZP / NACCLBDP = 2 (raw UDS v3 AD / LBD columns are not released)
    r = {"NACCUDSD": 4, "NACCETPR": 8, "NACCALZP": 2, "NACCLBDP": 3, "CVD": 1, "CVDIF": 1}
    assert nacc_stage_etiology_contrib(r) == ("DEM", "VaD", False, "AD")
    r = {"NACCUDSD": 4, "NACCETPR": 1, "NACCALZP": 1, "NACCLBDP": 2}
    assert nacc_stage_etiology_contrib(r)[3] == "LBD"


def test_trajectory_aligned_and_absent_for_cohorts_without_contrib():
    visits = pd.DataFrame([
        {"NORMCOG": 1},
        {"MCIAMEM": 1, "ALZDIS": 1, "ALZDISIF": 1, "CVD": 1, "CVDIF": 2},
        {"DEMENTED": 1, "ALZDIS": 1, "ALZDISIF": 1}])
    dx = add_dx_columns(visits, uds_d1_stage_etiology_contrib)
    rec = trajectory_record("S1", dx, ["2010-01-01", "2011-01-01", "2012-01-01"])
    assert rec["all_diag"] == "CN|MCI|AD"
    assert rec["all_etiology"] == "none|AD|AD"
    assert rec["all_etiology_contrib"] == "none|VaD|none"
    assert rec["1st_etiology_contrib"] == "none" and rec["Lst_etiology_contrib"] == "none"
    dx3 = add_dx_columns(visits, uds_d1_stage_etiology)          # 3-tuple cohorts
    rec3 = trajectory_record("S1", dx3, ["2010-01-01", "2011-01-01", "2012-01-01"])
    assert "all_etiology_contrib" not in rec3 and "DX_ETIOLOGY_CONTRIB" not in dx3.columns


def test_expand_and_anchor_carry_contrib(tmp_path):
    from inbrain_dementia_data_analyser.cohorts.anchor import create_anchor_cohort
    from inbrain_dementia_data_analyser.integration.expand import expand_master
    master = pd.DataFrame({
        "uid": ["NACC_1", "ADNI_2"], "Databank": ["NACC", "ADNI"], "ID": ["1", "2"],
        "1st_diag": ["CN", "CN"], "Lst_diag": ["AD", "MCI"],
        "1st_diag_date": ["2010-01-01", "2010-01-01"],
        "all_diag": ["CN|MCI|AD", "CN|MCI"], "all_stage": ["CN|MCI|DEM", "CN|MCI"],
        "all_etiology": ["none|AD|AD", "none|AD"],
        "all_etiology_contrib": ["none|VaD|LBD", np.nan],
        "Lst_etiology_contrib": ["LBD", np.nan],
        "all_diag_date": ["2010-01-01|2011-01-01|2012-06-01", "2010-01-01|2011-01-01"],
        "Lst_stage": ["DEM", "MCI"], "Lst_etiology": ["AD", "AD"],
        "all_MRI_T1w_date": ["2011-01-20", "2011-01-10"], "all_MRI_T1w_ID": ["I1", "I2"],
    })
    mp, ep = tmp_path / "m.csv", tmp_path / "e.csv"
    master.to_csv(mp, index=False)
    expand_master(mp, ep)
    e = pd.read_csv(ep).set_index("uid")
    assert e.loc["NACC_1", "etiology_contrib_lt6"] == "none"
    assert e.loc["NACC_1", "etiology_contrib_lt12"] == "VaD"
    assert e.loc["NACC_1", "etiology_contrib_lt30"] == "LBD"
    t = create_anchor_cohort(ep, anchor="MRI_T1w", required=(), out_dir=tmp_path).table.set_index("uid")
    assert t.loc["NACC_1", "stage_at_anchor"] == "MCI"
    assert t.loc["NACC_1", "etiology_contrib_at_anchor"] == "VaD"
    assert pd.isna(t.loc["ADNI_2", "etiology_contrib_at_anchor"])   # not recorded
