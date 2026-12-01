"""Thirteen native-rate eye-tracking endpoints: ML Task LRT and one BH family.

This module consumes extracted trial features, not colour heatmaps. ``replay``
recomputes likelihood-ratio tests from saved full/null R models; it never uses
the published P or q columns as inference inputs. R performs mixed modelling.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

from .common import TASKS


def _asset(relative: str) -> Path:
    for root in (Path(__file__).resolve().parents[2],
                 Path(sys.prefix) / "share" / "urban-perception-study"):
        path = root / relative
        if path.is_file():
            return path
    raise FileNotFoundError(f"Missing analysis asset {relative}; use --config/--r-script")


def load_spec(path: Path) -> dict:
    spec = json.loads(path.read_text(encoding="utf-8-sig"))
    ends = spec["endpoints"]
    if len(ends) != 13 or len({e["FeatureID"] for e in ends}) != 13:
        raise ValueError("The BH family must contain exactly 13 unique endpoints")
    if [e["DisplayPosition"] for e in ends] != list(range(1, 14)):
        raise ValueError("Endpoint display positions must be 1..13")
    if tuple(spec["tasks"]) != TASKS:
        raise ValueError("Task order differs from the study task order")
    if spec.get("resampling") is not False:
        raise ValueError("The current analysis retains native sampling rates")
    return spec


GROUPS = ("Participant", "Image", "OrderPosition", "SubjectTask", "ImageTask", "GroupRun", "Group")
COMMON = (*GROUPS, "Task", "Run", "NativeRateFactor", "Order_z", "BaseQC", "ExposureSeconds")


def required_columns(endpoint: dict) -> set[str]:
    required = set(COMMON)
    if endpoint["Family"] == "betabinomial":
        required.update((endpoint["Column"], "FixationCount"))
    elif endpoint["Domain"] == "Semantic":
        required.update((endpoint["Column"], "Area_" + endpoint["AOI"]))
    else:
        required.add(endpoint["Column"])
    return required


def prepare_cases(data: pd.DataFrame, endpoint: dict) -> pd.DataFrame:
    """Apply the fixed source analysis's response-specific complete-case rules."""
    missing = required_columns(endpoint) - set(data.columns)
    if missing:
        raise ValueError(f"{endpoint['FeatureID']}: missing columns {sorted(missing)}")
    yes = data.BaseQC.astype(str).str.strip().str.casefold().isin(("true", "1"))
    d = data.loc[yes].copy()
    y = pd.to_numeric(d[endpoint["Column"]], errors="coerce")
    keep = np.isfinite(y)
    if endpoint["Transform"] == "log":
        keep &= y > 0
    elif endpoint["Family"] == "betabinomial":
        n = pd.to_numeric(d.FixationCount, errors="coerce")
        keep &= np.isfinite(n) & (n > 0) & (y >= 0) & (y <= n)
        if not np.allclose(n[keep], np.round(n[keep])):
            raise ValueError("Fixation totals must be integer counts")
    elif endpoint["Domain"] == "Semantic":
        area = pd.to_numeric(d["Area_" + endpoint["AOI"]], errors="coerce")
        if (area[np.isfinite(area)] > 1).any():
            raise ValueError("AOI area must be an image-area fraction, not a pixel count")
        keep &= np.isfinite(area) & (area > 0) & (area <= 1) & (y >= 0)
    elif endpoint["Family"] == "poisson":
        keep &= y >= 0
    d = d.loc[keep].copy()
    if d.empty:
        raise ValueError(f"{endpoint['FeatureID']}: no analysable trials")
    values = pd.to_numeric(d[endpoint["Column"]])
    if endpoint["Column"] == "DepthPreference" and not values.between(0, 1).all():
        raise ValueError("DepthPreference must be a relative depth rank in [0, 1]")
    if endpoint["Family"] in ("poisson", "nbinom2", "betabinomial"):
        if not np.allclose(values, np.round(values)):
            raise ValueError(f"{endpoint['FeatureID']}: outcomes must be counts")
    if set(d.Task) != set(TASKS):
        raise ValueError(f"{endpoint['FeatureID']}: all four tasks are required")
    rates = pd.to_numeric(d.NativeRateFactor, errors="raise")
    if not rates.isin((500, 1000)).all():
        raise ValueError("NativeRateFactor must be 500 or 1000; no resampling is performed")
    exposure = pd.to_numeric(d.ExposureSeconds, errors="raise")
    if not np.allclose(exposure, 4, atol=1e-8, rtol=0):
        raise ValueError("Extracted features must use the original 0–4 s viewing interval")
    if not pd.to_numeric(d.Order_z, errors="coerce").map(np.isfinite).all():
        raise ValueError("Order_z must contain the precomputed, finite order covariate")
    if d[list(GROUPS)].isna().any().any():
        raise ValueError("Random-effect grouping identifiers may not be missing")
    return d


def validate_inputs(input_dir: Path, output_dir: Path, spec: dict) -> pd.DataFrame:
    """Validate schemas and per-endpoint eligibility without fitting a model."""
    tables, hashes = {}, {}
    for filename in {e["Input"] for e in spec["endpoints"]}:
        path = input_dir / filename
        needed = set().union(*(required_columns(e) for e in spec["endpoints"] if e["Input"] == filename))
        header = pd.read_csv(path, nrows=0, encoding="utf-8-sig")
        missing = needed - set(header.columns)
        if missing:
            raise ValueError(f"{path}: missing {sorted(missing)}")
        tables[filename] = pd.read_csv(path, usecols=sorted(needed), encoding="utf-8-sig",
                                      dtype={g: str for g in GROUPS})
        hashes[filename] = hashlib.sha256(path.read_bytes()).hexdigest()
    rows = []
    for e in spec["endpoints"]:
        d = prepare_cases(tables[e["Input"]], e)
        rows.append(dict(FeatureID=e["FeatureID"], DisplayPosition=e["DisplayPosition"],
                         Input=e["Input"], InputSHA256=hashes[e["Input"]], N=len(d),
                         NParticipants=d.Participant.nunique(), NImages=d.Image.nunique(),
                         NativeRates=";".join(map(str, sorted(pd.to_numeric(d.NativeRateFactor).unique()))),
                         NTaskTrials=json.dumps(d.Task.value_counts().reindex(TASKS).to_dict())))
    output_dir.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(rows)
    result.to_csv(output_dir / "Eye_InputValidation.csv", index=False)
    (output_dir / "eye_analysis_specification.json").write_text(json.dumps(spec, indent=2), encoding="utf-8")
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("validate", "fit", "replay"))
    parser.add_argument("--input-dir", type=Path, required=True,
                        help="Directory containing the five extracted feature CSV inputs")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--model-root", type=Path,
                        help="replay only: directory containing models/<FeatureID>/...")
    parser.add_argument("--config", type=Path, help="13-endpoint JSON; defaults to repository config")
    parser.add_argument("--r-script", type=Path, help="Override the packaged R inference entry point")
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable name or absolute path")
    parser.add_argument("--feature", action="append", help="fit only: fit one endpoint; repeat as needed")
    parser.add_argument("--overwrite", action="store_true", help="fit only: replace existing output model files")
    parser.add_argument("--historical-nominal-df", action="store_true",
                        help="replay only: reproduce historical nominal chi-square(3) numbers even when saved full/null nuisance maps differ; emits explicitly labelled historical files")
    args = parser.parse_args(argv)
    config = (args.config or _asset("config/eye_difference_endpoints.json")).resolve()
    spec = load_spec(config)
    if args.mode != "fit" and args.feature:
        parser.error("--feature is only available with fit; replay always uses the full BH13 family")
    if args.historical_nominal_df and args.mode != "replay":
        parser.error("--historical-nominal-df applies only to saved-model replay")
    selected = args.feature or []
    if set(selected) - {e["FeatureID"] for e in spec["endpoints"]}:
        parser.error("Unknown endpoint in --feature")
    if args.mode != "validate":
        final_tables = [args.output_dir / (prefix + "TaskEffects_FDR13.csv")
                        for prefix in ("", "Historical_")]
        final_tables += [args.output_dir / "reporting" / (prefix + "Eye_Density13_TaskProfiles.csv")
                         for prefix in ("", "Historical_")]
        existing = [str(p) for p in final_tables if p.exists()]
        if existing:
            parser.error("Output directory contains completed-family tables; use a new directory. "
                         "--overwrite applies only to model files, not final results: " + "; ".join(existing))
    validate_inputs(args.input_dir.resolve(), args.output_dir.resolve(), spec)
    if args.mode == "validate":
        print("Validated all 13 endpoints; native 500/1000 Hz retained; no models fitted.")
        return
    if args.mode == "replay" and args.model_root is None:
        parser.error("replay requires --model-root")
    if args.mode == "replay" and args.output_dir.resolve() == args.model_root.resolve():
        parser.error("Use a separate --output-dir; replay treats the model root as read-only")
    rscript = shutil.which(args.rscript)
    if rscript is None:
        raise FileNotFoundError(f"Rscript executable not found: {args.rscript}")
    script = (args.r_script or _asset("r/eye/run_eye_differences.R")).resolve()
    command = [rscript, str(script), args.mode, str(config), str(args.input_dir.resolve()),
               str(args.output_dir.resolve()), str((args.model_root or args.output_dir).resolve()),
               ",".join(selected), str(args.overwrite).lower(), str(args.historical_nominal_df).lower()]
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
