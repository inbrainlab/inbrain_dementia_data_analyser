"""
Template pipeline for a NEW cohort (copy, rename, adapt).

How to use (full guide: docs/adding_a_cohort.md):
  1. Copy this file to ``datasets/<mycohort>.py`` and
     ``templates/new_cohort/cohort.yaml`` to ``configs/datasets/<mycohort>.yaml``
     (set ``module: <mycohort>`` there).
  2. Most cohorts only need the YAML: the ``settings`` block of the dataset file
     tells this module which table holds the diagnosis and the demographics, and
     every clinical variable comes from tables marked ``generic: true``
     (one row per visit) through ``configs/variables.yaml``.
  3. Edit the code only where the cohort needs a rule the YAML cannot express
     (look for "ADAPT" below), e.g. a stage derived from several columns.

What the module writes (one row per subject; see docs/output_schema.md):
  §1 diagnosis trajectory  ID, 1st_/Lst_/all_diag, all_diag_date, all_stage,
                           all_etiology, nb_of_visits, conversions ...
  §2 imaging (optional)    all_<TYPE>_date, <TYPE>_IDs ... from a LONI IDA
                           search export (idaSearch_*.csv in the raw folder)
  §3 clinical variables    all_<VAR>_date / all_<VAR>_score ... (generic tables)
  §4 demographics          gender, race, hispanic, education, APOE_genotype,
                           age_at_1st_visit (raw codes; harmonised at the merge)

The module is also used by tests/test_template_cohort.py on synthetic data, so
it must keep working; it is not registered as a dataset (no configs/datasets
file points to it).
"""
from __future__ import annotations

import os
import re
from functools import reduce

import numpy as np
import pandas as pd

from ..datasets.base import DatasetContext
from ..diagnosis import add_dx_columns, trajectory_record
from ..imaging.ida import (
    ida_build_acquisitions,
    ida_classify,
    ida_load,
    ida_report_unclassified,
)
from ..io import read_table
from ..series import d_fmt, days_from, safe_date
from ..variables import attach_generic_variables, load_generic_tables

import logging as _logging
from ..logging_utils import make_print as _make_print

log = _logging.getLogger(__name__)
_print = _make_print(log)

_CTX: DatasetContext | None = None
DATASET = ""


def configure(ctx: DatasetContext) -> None:
    global _CTX, DATASET
    _CTX, DATASET = ctx, ctx.name


def run(ctx: DatasetContext) -> pd.DataFrame:
    """Build and write the per-subject table of the cohort; returns it."""
    configure(ctx)
    return main()


# =============================================================================
# helpers
# =============================================================================
def _settings(key: str) -> dict:
    return dict((_CTX.settings or {}).get(key) or {})


def _table(key: str) -> pd.DataFrame:
    """Raw table declared in the dataset YAML (empty when missing)."""
    if not key:
        return pd.DataFrame()
    path = _CTX.path(key)
    if path is None:
        _print(f"  [SKIP] {key}: not found")
        return pd.DataFrame()
    df = read_table(path, sheet=_CTX.dataset.tables[key].sheet)
    _print(f"  [OK]   {key}: {len(df):,} rows  {df.shape[1]} cols")
    return df


def _numeric_axis() -> bool:
    return _CTX.dataset.time_axis in ("days", "months", "visit")


def _prepare_time(df: pd.DataFrame, col: str) -> pd.DataFrame:
    if _numeric_axis():
        df[col] = pd.to_numeric(df[col], errors="coerce")
    else:
        safe_date(df, col)
    return df


def _norm_code(v) -> str:
    """Raw code as text for the YAML maps ('1.0' -> '1', ' mci ' -> 'MCI')."""
    if pd.isna(v):
        return ""
    s = str(v).strip()
    if re.fullmatch(r"-?\d+\.0+", s):
        s = s.split(".")[0]
    return s.upper()


# =============================================================================
# §1  DIAGNOSIS
# =============================================================================
# settings.diagnosis in the dataset YAML:
#   table:            table key with one row per clinical visit
#   id_column:        subject column of that table (default: subject_id)
#   date_column:      visit date (or day / month offset when time_axis is numeric)
#   stage_column:     raw column giving the cognitive stage
#   stage_map:        {raw code: CN | IMPNOMCI | MCI | DEM}  (unlisted -> Unknown)
#   etiology_column:  raw column giving the primary etiology (optional)
#   etiology_map:     {raw code: AD | LBD | FTD | VaD | PSP | CBS | ... | Other}
#   etiology_contrib_column / etiology_contrib_map:
#                     contributing etiology (optional; v0.5.0). When given, the
#                     output has all_etiology_contrib ('none' = no contributing
#                     cause); without it the cohort "does not record" them (NA).
#   static_stage:     one stage for every subject (e.g. CN for a cohort of healthy
#                     volunteers) when the cohort records no diagnosis
def stage_etiology(row: pd.Series) -> tuple:
    """(stage, primary etiology, epilepsy[, contributing etiologies]) of one visit.

    ADAPT: replace this function when the stage or the etiology needs more than
    a one-column code map (several flags, primary vs contributing ...). See
    diagnosis.uds_d1_stage_etiology_contrib for a cohort that uses the UDS Form D1.
    """
    cfg = _settings("diagnosis")
    if cfg.get("static_stage"):
        st = cfg["static_stage"]
    else:
        smap = {_norm_code(k): v for k, v in (cfg.get("stage_map") or {}).items()}
        st = smap.get(_norm_code(row.get(cfg.get("stage_column"))), "Unknown")
    has_contrib = bool(cfg.get("etiology_contrib_column"))
    if st == "CN":
        return (st, "none", False, "none") if has_contrib else (st, "none", False)
    emap = {_norm_code(k): v for k, v in (cfg.get("etiology_map") or {}).items()}
    et = emap.get(_norm_code(row.get(cfg.get("etiology_column"))), "unknown") \
        if cfg.get("etiology_column") else "unknown"
    if not has_contrib:
        return st, et, False
    cmap = {_norm_code(k): v for k, v in (cfg.get("etiology_contrib_map") or {}).items()}
    co = cmap.get(_norm_code(row.get(cfg["etiology_contrib_column"])), "none")
    return st, et, False, "none" if co == et else co


def build_diagnosis() -> pd.DataFrame:
    _print("  §1  Diagnosis trajectory...")
    cfg = _settings("diagnosis")
    df = _table(cfg.get("table", ""))
    id_col = cfg.get("id_column") or _CTX.dataset.subject_id
    date_col = cfg.get("date_column")
    if df.empty or id_col not in df.columns or date_col not in df.columns:
        _print("    [WARN] no diagnosis table / id / date column -> diagnosis skipped")
        return pd.DataFrame()
    df = _prepare_time(df.copy(), date_col)
    dx = add_dx_columns(df, stage_etiology)
    if _numeric_axis():
        fmt = lambda x: x                                           # noqa: E731
        unit = 30.4375 if _CTX.dataset.time_axis == "months" else 1.0
        delta = lambda a, b: float(b - a) * unit if pd.notna(a) and pd.notna(b) else np.nan  # noqa: E731
    else:
        fmt, delta = d_fmt, days_from
    records = []
    for subj, grp in dx.sort_values([id_col, date_col]).groupby(id_col):
        records.append(trajectory_record(subj, grp, grp[date_col].tolist(), fmt=fmt, delta=delta))
    out = pd.DataFrame(records)
    return out.set_index("ID") if not out.empty else out


# =============================================================================
# §2  IMAGING (LONI IDA search export, optional)
# =============================================================================
# ADAPT: add the series descriptions of the cohort. Order matters (first match
# wins); return None to skip a series. PET series are typed by the tracer of the
# IDA 'Imaging Protocol' (PET_FDG, ABETA_*, TAU_*) when the description does not
# say it.
SKIP = ("scout", "localizer", "field map", "fieldmap", "field_map", "calibration",
        "_fa", "_adc", "_tracew", "fractional aniso", "average dc", "isotropic image")
MRI_RULES = [
    ("MRI_DTI", ("dti", "dwi", "diffusion")),
    ("MRI_T2w_FLAIR", ("flair",)),
    ("MRI_T1w", ("mprage", "mp-rage", "mp rage", "spgr", "t1w", "t1_", "t1 ")),
    ("MRI_T2star", ("t2star", "t2*", "swi", "gre ", "gradient echo")),
    ("MRI_T2w", ("t2w", "t2_", "t2 ", "fse", "tse")),
    ("MRI_fMRI", ("resting", "rsfmri", "fmri", "bold")),
    ("MRI_ASL", ("asl", "pcasl", "pasl", "perfusion")),
]


def classify_description(desc) -> str | None:
    if not isinstance(desc, str) or not desc.strip():
        return None
    d = desc.lower() + " "
    if any(s in d for s in SKIP):
        return None
    for canon, keys in MRI_RULES:
        if any(k in d for k in keys):
            return canon
    return None


def build_imaging() -> pd.DataFrame:
    if not (_CTX.dataset.ida or {}).get("enabled"):
        return pd.DataFrame()
    _print("  §2  MRI & PET sessions (IDA search export)...")
    ida = ida_load(str(_CTX.folder), label=DATASET)
    if ida.empty:
        _print("    [WARN] no idaSearch_*.csv in the raw folder -> imaging skipped")
        return pd.DataFrame()
    ida["canon"] = ida_classify(ida, classify_description)
    is_pet = ida["modality"].astype(str).str.upper().eq("PET")
    ida.loc[is_pet, "canon"] = ida.loc[is_pet, "tracer"]
    ida["visit_tok"] = ida["visit"]
    ida["visit_ord"] = pd.to_numeric(ida["visit"].astype(str).str.extract(r"(\d+)")[0],
                                     errors="coerce")
    ida_report_unclassified(ida, "canon")
    return ida_build_acquisitions(ida, "canon")


# =============================================================================
# §4  DEMOGRAPHICS
# =============================================================================
# settings.demographics:
#   table, id_column (default subject_id), date_column (optional: first visit wins)
#   columns: {gender: <raw>, race: <raw>, hispanic: <raw>, education: <raw>,
#             APOE_genotype: <raw>, age_at_1st_visit: <raw>, ...}
# Raw codes are kept here; demographics.yaml translates them at the merge.
def build_demographics() -> pd.DataFrame:
    _print("  §4  Demographics...")
    cfg = _settings("demographics")
    df = _table(cfg.get("table", ""))
    id_col = cfg.get("id_column") or _CTX.dataset.subject_id
    if df.empty or id_col not in df.columns:
        return pd.DataFrame()
    if cfg.get("date_column") in df.columns:
        df = _prepare_time(df.copy(), cfg["date_column"]).sort_values([id_col, cfg["date_column"]])
    first = df.drop_duplicates(id_col, keep="first").set_index(id_col)
    cols = {out: raw for out, raw in (cfg.get("columns") or {}).items() if raw in first.columns}
    out = pd.DataFrame({o: first[r] for o, r in cols.items()}, index=first.index)
    out.index.name = "ID"
    return out


# =============================================================================
# MAIN
# =============================================================================
def main() -> pd.DataFrame:
    _print("=" * 62)
    _print(f"{DATASET} LONGITUDINAL INTEGRATION (template pipeline)")
    _print("=" * 62)
    os.makedirs(_CTX.output_dir, exist_ok=True)

    parts = [p for p in (build_diagnosis(), build_imaging(), build_demographics())
             if isinstance(p, pd.DataFrame) and not p.empty]
    if not parts:
        _print("ERROR: no diagnosis, imaging or demographics table produced.")
        return pd.DataFrame()
    for p in parts:
        p.index = p.index.map(lambda x: str(x).strip())
    master = reduce(lambda a, b: a.join(b, how="outer"), parts)
    master.index.name = "ID"
    master = master.reset_index()
    if "age_at_1st_visit" in master.columns and "age_at_1st_diag" not in master.columns:
        master["age_at_1st_diag"] = master["age_at_1st_visit"]

    # §3 clinical variables: every variables.yaml source on a generic table
    _print("  §3  Clinical variables (generic tables)...")
    master = attach_generic_variables(master, DATASET, load_generic_tables(DATASET, _CTX),
                                      _CTX.config)

    master.to_csv(_CTX.output_path, index=False)
    _print(f"DONE  {len(master):,} subjects x {master.shape[1]:,} columns -> {_CTX.output_path}")
    return master
