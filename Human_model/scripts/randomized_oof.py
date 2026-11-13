#!/usr/bin/env python3
"""One label permutation on the existing five outer folds, with fixed normal OOF parameters."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from evaluate_oof_grid import build_pipeline, load_folds, load_ids, load_model_params
from hy.data_loader import load_sample_info


SEED = 1234


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require_absent(paths):
    for path in paths:
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Refusing to overwrite: {path}")


def fixed_settings(root, base):
    results = root / "results/4_Classification"
    scan = pd.read_csv(results / f"{base}_feature_count_scan.csv", keep_default_na=False)
    best = scan.sort_values(
        ["AUC", "mean_fold_auc", "top_feature", "n_pcas"],
        ascending=[False, False, True, True],
    ).iloc[0]
    saved = json.loads((results / f"{base}_model_params.json").read_text())
    settings = dict(combination_id=str(best["combination_id"]),
                    top_feature=int(best["top_feature"]), n_pcas=int(best["n_pcas"]),
                    oof_auc=float(best["AUC"]))
    if settings["combination_id"] != "PCA_LASSO[lr+xgbm]" or not 0 < settings["n_pcas"] <= settings["top_feature"] <= 1000:
        raise ValueError("Normal OOF top-1 must be a valid PCA_LASSO[lr+xgbm] configuration")
    for key in ("combination_id", "top_feature", "n_pcas"):
        if saved[key] != settings[key]:
            raise ValueError(f"Saved normal model and OOF top-1 disagree: {key}")
    if not np.isclose(saved["oof_auc"], settings["oof_auc"], rtol=0, atol=1e-12):
        raise ValueError("Saved normal model and OOF top-1 AUC disagree")
    return settings


def prepare(root, base):
    md = root / "modelData"
    results = root / "results/4_Classification"
    rnd = f"{base}_randomized"
    run_dir = root / rnd
    output = results / f"{rnd}_outer_prediction.csv"
    ids = load_ids(md, base, "trn")
    if len(ids) != 220:
        raise ValueError(f"Expected the current 220-sample HCC Discovery cohort, got {len(ids)}")
    for cohort in ("test", "indp"):
        held_out_ids = load_ids(md, base, cohort)
        if set(ids) & set(held_out_ids):
            raise ValueError(f"Discovery overlaps the normal {cohort} cohort")
    info = load_sample_info(str(md), base)
    if not info.index.is_unique or not set(ids) <= set(info.index):
        raise ValueError("Discovery IDs are duplicated or missing from sampleinfo")
    info = info.loc[ids].copy()
    if set(info["target"].unique()) != {0, 1}:
        raise ValueError("Discovery target must contain both binary classes")
    if "original_target" in info.columns:
        raise ValueError("Normal sampleinfo already contains original_target")
    original = info["target"].astype(int).to_numpy()
    info["original_target"] = original
    info["target"] = np.random.RandomState(SEED).permutation(original)
    info.index.name = "Sample"
    metadata = info.to_csv(sep="\t").encode("utf-8")
    trn_bytes = (md / f"{base}.trn.ids.txt").read_bytes()
    writes = {md / f"{rnd}.trn.ids.txt": trn_bytes,
              md / f"sampleinfo.{rnd}.txt": metadata}
    source_paths = [md / f"{base}.trn.ids.txt", md / f"{base}.test.ids.txt",
                    md / f"{base}.indp.ids.txt", md / f"sampleinfo.{base}.txt",
                    results / f"{base}_feature_count_scan.csv", results / f"{base}_model_params.json",
                    root / "scripts/configs" / f"configs.{base}.py"]
    destinations = [run_dir, output]
    validation_ids = []
    for fold in range(1, 6):
        normal_fold = f"{base}_trncv_{fold}"
        rnd_fold = f"{rnd}_trncv_{fold}"
        train = load_ids(md, normal_fold, "trn")
        valid = load_ids(md, normal_fold, "test")
        if set(train) & set(valid) or set(train) | set(valid) != set(ids):
            raise ValueError(f"Fold {fold}: invalid existing train/validation partition")
        if set(info.loc[train, "target"]) != {0, 1} or set(info.loc[valid, "target"]) != {0, 1}:
            raise ValueError(f"Fold {fold}: permuted targets must contain both classes")
        validation_ids.extend(valid)
        for role in ("trn", "test"):
            source = md / f"{normal_fold}.{role}.ids.txt"
            writes[md / f"{rnd_fold}.{role}.ids.txt"] = source.read_bytes()
            source_paths.append(source)
        source_paths.append(root / "scripts/configs" / f"configs.{normal_fold}.py")
        writes[md / f"{rnd_fold}.p100.ids.txt"] = trn_bytes
        writes[md / f"sampleinfo.{rnd_fold}.txt"] = metadata
        destinations.extend([root / rnd_fold, md / rnd_fold,
                             root / "results/2_FeatureSelection" / f"all.{rnd_fold}.bed",
                             root / "results/2_FeatureSelection" / f"all.{rnd_fold}.bed.out"])
    if len(validation_ids) != len(set(validation_ids)) or set(validation_ids) != set(ids):
        raise ValueError("Existing five folds must validate each Discovery sample exactly once")

    # Validate everything before creating any randomized input or experiment directory.
    require_absent(destinations + list(writes))
    settings = fixed_settings(root, base)
    model_params = load_model_params(root, base)
    source_hashes = {str(p.relative_to(root)): sha256(p) for p in source_paths}
    protocol = dict(base_experiment=base, randomized_experiment=rnd, n_samples=len(ids),
                    permutation_seed=SEED, permutations=1, inner_tuning=False,
                    settings=settings, model_params=model_params,
                    source_hashes=source_hashes,
                    generated_hashes={str(p.relative_to(root)): hashlib.sha256(data).hexdigest()
                                      for p, data in writes.items()},
                    interpretation="Single randomized-label negative control; not a permutation p-value")
    protocol_text = json.dumps(protocol, indent=2, allow_nan=False) + "\n"
    run_dir.mkdir()
    for path, data in writes.items():
        with path.open("xb") as handle:
            handle.write(data)
    for fold in range(1, 6):
        (root / f"{rnd}_trncv_{fold}").mkdir()
    with (run_dir / "protocol.json").open("x") as handle:
        handle.write(protocol_text)
    print(f"Prepared {rnd}: 220 samples, unchanged outer IDs, seed={SEED}, fixed {settings}", flush=True)


def evaluate(root, base):
    rnd = f"{base}_randomized"
    run_dir = root / rnd
    output = root / "results/4_Classification" / f"{rnd}_outer_prediction.csv"
    complete = run_dir / "COMPLETE.json"
    require_absent([output, complete])
    protocol = json.loads((run_dir / "protocol.json").read_text())
    for group in ("source_hashes", "generated_hashes"):
        for relative, expected in protocol[group].items():
            if sha256(root / relative) != expected:
                raise ValueError(f"Input changed since prepare: {relative}")
    if protocol["settings"] != fixed_settings(root, base):
        raise ValueError("Normal OOF top-1 changed since prepare")
    settings = protocol["settings"]
    top, npcs = settings["top_feature"], settings["n_pcas"]
    labels = load_sample_info(str(root / "modelData"), rnd)
    expected = np.random.RandomState(SEED).permutation(labels["original_target"].to_numpy())
    if not np.array_equal(labels["target"].to_numpy(), expected):
        raise ValueError("Randomized labels do not match the fixed permutation")
    base_ids, folds = load_folds(root, rnd, 1000)
    if labels.index.tolist() != base_ids or len(base_ids) != protocol["n_samples"]:
        raise ValueError("Randomized sampleinfo does not preserve Discovery order")
    if any(npcs > min(len(train), top) for _, train, _, _, _ in folds):
        raise ValueError("Fixed PC count exceeds a fold's training matrix")

    # Audit all 250 resamples before fitting any model. FS must only see randomized outer training labels.
    for fold, train, _, _, _ in folds:
        name = f"{rnd}_trncv_{fold}"
        for resample in range(1, 51):
            path = root / name / f"all.{name}.sample.info.{resample}"
            lines = path.read_text().splitlines()
            rows = [line.split() for line in lines[1:]]
            samples = [row[0] for row in rows]
            targets = [int(row[1]) for row in rows]
            if (len(rows) != int(lines[0]) or not rows or len(samples) != len(set(samples))
                    or not set(samples) <= set(train.index)
                    or targets.count(0) != targets.count(1)
                    or targets != labels.loc[samples, "target"].tolist()):
                raise ValueError(f"Invalid randomized training resample: {path}")

    frames, fold_metrics = [], []
    for fold, train, y_train, valid, y_valid in folds:
        train, valid = train.iloc[:, :top], valid.iloc[:, :top]
        # Reuse the same hy-based PCA-LASSO LR+XGBM pipeline as the normal OOF search.
        pipe = build_pipeline(protocol["model_params"], npcs)
        pipe.fit(train, y_train)
        if list(pipe.classes_) != [0, 1]:
            raise ValueError("Unexpected fitted class order")
        voting = pipe.predict_proba(valid)[:, 1]
        separate = np.asarray(pipe.transform(valid))
        lr, xgbm = separate[:, 1], separate[:, 3]
        np.testing.assert_allclose(voting, (lr + xgbm) / 2, rtol=1e-12, atol=1e-12)
        if not np.isfinite(separate).all() or np.any((separate < 0) | (separate > 1)):
            raise ValueError("Invalid fold probabilities")
        frames.append(pd.DataFrame({
            "Sample": valid.index, "target": y_valid.to_numpy(),
            "original_target": labels.loc[valid.index, "original_target"].to_numpy(),
            "outer_fold": fold, "voting": voting, "top_feature": top,
            "n_pcas": npcs, "permutation_seed": SEED, "lr": lr, "xgbm": xgbm,
        }))
        fold_metrics.append(dict(fold=fold, n_train=len(train), n_valid=len(valid),
                                 AUC=float(roc_auc_score(y_valid, voting))))
        print(fold_metrics[-1], flush=True)
    prediction = pd.concat(frames, ignore_index=True).set_index("Sample")
    if not prediction.index.is_unique or set(prediction.index) != set(base_ids):
        raise ValueError("Outer predictions must cover each Discovery sample exactly once")
    prediction = prediction.loc[base_ids].reset_index()
    text = prediction.to_csv(index=False, float_format="%.17g")
    with output.open("x") as handle:
        handle.write(text)
    result = dict(status="PASS", n_samples=len(prediction),
                  AUC=float(roc_auc_score(prediction["target"], prediction["voting"])),
                  folds=fold_metrics, prediction_sha256=sha256(output),
                  protocol_sha256=sha256(run_dir / "protocol.json"))
    with complete.open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare", "evaluate"))
    parser.add_argument("--basename", default="hcc")
    parser.add_argument("--working_dir", default=".")
    args = parser.parse_args()
    if not args.basename or Path(args.basename).name != args.basename or args.basename in (".", ".."):
        parser.error("--basename must be an experiment name, not a path")
    {"prepare": prepare, "evaluate": evaluate}[args.command](Path(args.working_dir).resolve(), args.basename)
