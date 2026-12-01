"""Prepare and fit the -1/+1 image-composite Task-difference analysis.

The inferential model is implemented in R (lme4 and emmeans).  This module
reuses the behavioural CSV reader, prepares the model table, and invokes R.
Neither test statistics nor P values are imported from published results.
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

from .behavior import (GROUP_RUN_TASK, basename, collect_binary_ratings,
                       load_inclusion)
from .common import TASKS, canonical_task


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare_model_data(trials: pd.DataFrame,
                       image_manifest: pd.DataFrame | None = None,
                       expected_images: int = 400) -> tuple[pd.DataFrame, dict]:
    """Keep valid responses and reconstruct the recorded design variables.

    Input may be ``binary_rating_trials.csv`` or ``Behavior_ModelData.csv``.
    A supplied manifest's row order defines CanonicalIndex, matching the study
    image manifest. Order_z uses the fixed 100-position within-run schedule,
    not the observed distribution after exclusions.
    """
    d = trials.copy()
    required = {"Group", "Subject", "Run", "Trial", "Task", "ImageName", "RawKey"}
    if not required.issubset(d):
        raise ValueError(f"Trial table is missing columns: {sorted(required-set(d))}")
    n_input = len(d)
    d["Group"] = d.Group.astype(str).str.strip()
    if not d.Group.isin(GROUP_RUN_TASK).all():
        raise ValueError("Group must be Group1, Group2, Group3 or Group4")
    subject = pd.to_numeric(d.Subject, errors="raise")
    if not np.equal(subject, np.floor(subject)).all():
        raise ValueError("Subject identifiers must be whole within-group numbers")
    d["Subject"] = subject.astype(int).map(lambda x: f"{x:03d}")
    for field in ("Run", "Trial"):
        values = pd.to_numeric(d[field], errors="raise")
        if not np.equal(values, np.floor(values)).all():
            raise ValueError(f"{field} must be an integer")
        d[field] = values.astype(int)
    if not d.Run.between(1, 4).all() or not d.Trial.between(1, 100).all():
        raise ValueError("Run must be 1..4 and within-run Trial must be 1..100")
    d["Task"] = d.Task.map(canonical_task)
    expected = [GROUP_RUN_TASK[g][r-1] for g, r in zip(d.Group, d.Run)]
    if not np.array_equal(d.Task.to_numpy(), expected):
        raise ValueError("Task does not match Group/Run Latin-square assignment")
    d["ImageName"] = d.ImageName.map(basename)
    if d.duplicated(["Group", "Subject", "Run", "Trial"]).any():
        raise ValueError("Duplicate participant/run/trial records")
    d["RawKey"] = pd.to_numeric(d.RawKey, errors="coerce")
    valid = d.RawKey.isin([1, 2])
    for field in ("Positive", "SignedRating", "SignedScore"):
        if field in d:
            observed = pd.to_numeric(d.loc[valid, field], errors="coerce")
            wanted = d.loc[valid, "RawKey"].map({1: 0, 2: 1})
            if field != "Positive":
                wanted = 2*wanted-1
            if not np.array_equal(observed.to_numpy(), wanted.to_numpy()):
                raise ValueError(f"{field} disagrees with key 1=-1, key 2=+1")
    d = d.loc[valid].copy()
    if d.empty:
        raise ValueError("No valid binary responses")
    d["Participant"] = d.Group+"_"+d.Subject
    d["Image"] = d.ImageName
    if d.duplicated(["Participant", "Image"]).any():
        raise ValueError("The image-composite analysis requires one response per person/image")
    if image_manifest is not None:
        manifest = image_manifest.copy()
        if "File_Name" in manifest:
            manifest["ImageName"] = manifest.File_Name.map(basename)
        elif "ImageName" in manifest:
            manifest["ImageName"] = manifest.ImageName.map(basename)
        else:
            raise ValueError("Image manifest requires File_Name or ImageName")
        if manifest.ImageName.duplicated().any() or len(manifest) != expected_images:
            raise ValueError("Image manifest must contain the expected number of unique images")
        manifest["CanonicalIndex"] = np.arange(1, len(manifest)+1)
        index = manifest.set_index("ImageName").CanonicalIndex
        d["CanonicalIndex"] = d.Image.map(index)
        if d.CanonicalIndex.isna().any():
            raise ValueError("Trial image absent from image manifest")
        if "Img_ID" in manifest:
            d["Img_ID"] = d.Image.map(manifest.set_index("ImageName").Img_ID)
    elif "CanonicalIndex" not in d:
        raise ValueError("Supply an image manifest when trials lack CanonicalIndex")
    else:
        d["CanonicalIndex"] = pd.to_numeric(d.CanonicalIndex, errors="raise")
    if d.Image.nunique() != expected_images:
        raise ValueError(f"Expected {expected_images} distinct images, got {d.Image.nunique()}")
    if d.groupby("Image").CanonicalIndex.nunique().ne(1).any():
        raise ValueError("A stimulus has conflicting canonical indices")
    if d[["Image", "CanonicalIndex"]].drop_duplicates().CanonicalIndex.duplicated().any():
        raise ValueError("Canonical indices do not identify unique images")
    d["CanonicalIndex"] = d.CanonicalIndex.astype(int)
    d["OrderPosition"] = d.Trial
    order_z = (d.OrderPosition-50.5)/np.sqrt((100**2-1)/12)
    if "Order_z" in d:
        supplied = pd.to_numeric(d.Order_z, errors="raise")
        if not np.allclose(supplied, order_z, rtol=0, atol=1e-10):
            raise ValueError("Order_z differs from the fixed within-run standardisation")
        # Preserve the precision of an archived model table when reproducing it.
        d["Order_z"] = supplied
    else:
        d["Order_z"] = order_z
    d["GlobalOrder"] = (d.Run-1)*100+d.Trial
    d["SubjectTask"] = d.Participant+"_"+d.Task
    d["ImageTask"] = d.Image+"_"+d.Task
    d["GroupRun"] = d.Group+"_Run"+d.Run.astype(str)
    d["ValidResponse"] = True
    d["Positive"] = (d.RawKey==2).astype(int)
    d["SignedScore"] = 2*d.Positive-1
    if not d.groupby(["Image", "Task"]).Group.nunique().eq(1).all():
        raise ValueError("Image/task cells must belong to one Latin-square group")
    counts = d.groupby(["Image", "Task"]).size()
    if len(counts) != expected_images*4 or set(d.Task) != set(TASKS):
        raise ValueError("Every image must have valid responses for all four tasks")
    metadata = dict(analysis="image_composite_differences", n_input_trials=n_input,
                    n_invalid_responses=n_input-len(d), n_valid_trials=len(d),
                    n_participants=d.Participant.nunique(), n_images=d.Image.nunique(),
                    n_image_task_cells=len(counts), min_responses_per_cell=int(counts.min()),
                    max_responses_per_cell=int(counts.max()), coding="RawKey 1=-1; 2=+1",
                    order_standardisation="(Trial-50.5)/sqrt((100^2-1)/12)",
                    model_unit="image-by-task mean; equal cell weights")
    return d.reset_index(drop=True), metadata


def prepare(args: argparse.Namespace) -> Path:
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.behavior_dir is not None:
        if args.participants is None:
            raise ValueError("Raw behaviour preparation requires --participants")
        trials, quality = collect_binary_ratings(
            args.behavior_dir, load_inclusion(args.participants), args.expected_images)
        quality.to_csv(args.output_dir/"behavior_difference_qc.csv", index=False)
    else:
        trials = pd.read_csv(args.trials, dtype={"Subject": str})
    manifest = (pd.read_csv(args.image_manifest) if args.image_manifest else None)
    model, metadata = prepare_model_data(trials, manifest, args.expected_images)
    path = args.output_dir/"Behavior_ModelData.csv"
    model.to_csv(path, index=False, encoding="utf-8-sig", float_format="%.17g")
    metadata["model_data_sha256"] = file_sha256(path)
    metadata["image_manifest"] = str(args.image_manifest) if args.image_manifest else None
    (args.output_dir/"PreparationSummary.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8")
    print(json.dumps(metadata, indent=2))
    return path


def fit(model_data: Path, output_dir: Path, rscript: str | None = None,
        prepare_only: bool = False) -> None:
    executable = rscript or shutil.which("Rscript")
    if not executable:
        raise FileNotFoundError("Rscript not found; provide --rscript /path/to/Rscript")
    candidates = [Path(__file__).resolve().parents[2]/"r"/"behavior"/"analyze_image_scores.R",
                  Path(sys.prefix)/"share"/"urban-perception-study"/"r"/"behavior"/"analyze_image_scores.R"]
    script = next((path for path in candidates if path.is_file()), None)
    if script is None:
        raise FileNotFoundError("R source analyze_image_scores.R not found in the checkout or installed share directory")
    command = [str(executable), str(script), "--model-data", str(model_data.resolve()),
               "--output-dir", str(output_dir.resolve())]
    if prepare_only:
        command.append("--prepare-only")
    subprocess.run(command, check=True)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare", "fit", "run"):
        command = commands.add_parser(name)
        command.add_argument("--output-dir", type=Path, required=True)
        if name != "fit":
            source = command.add_mutually_exclusive_group(required=True)
            source.add_argument("--behavior-dir", type=Path)
            source.add_argument("--trials", type=Path,
                                help="binary_rating_trials.csv or Behavior_ModelData.csv")
            command.add_argument("--participants", type=Path)
            command.add_argument("--image-manifest", type=Path)
            command.add_argument("--expected-images", type=int, default=400)
        else:
            command.add_argument("--model-data", type=Path, required=True)
        if name != "prepare":
            command.add_argument("--rscript", help="Rscript executable; otherwise PATH is used")
            command.add_argument("--prepare-only", action="store_true",
                                 help="Aggregate image scores in R without model fitting")
    args = parser.parse_args(argv)
    if args.command == "prepare":
        prepare(args)
    elif args.command == "fit":
        fit(args.model_data, args.output_dir, args.rscript, args.prepare_only)
    else:
        model_data = prepare(args)
        fit(model_data, args.output_dir, args.rscript, args.prepare_only)


if __name__ == "__main__":
    main()
