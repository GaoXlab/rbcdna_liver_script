#!/usr/bin/env python3
import argparse
import copy
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from hy.PipelineBuilder import PipelineBuilder
from hy.Estimator import BedFeatureSelector
from hy.data_loader import load_normalized_data, load_sample_info, load_separate_cohorts


def load_model_params(working_dir, exp_name):
    path = working_dir / "scripts" / "configs" / f"configs.{exp_name}.py"
    spec = importlib.util.spec_from_file_location("oof_model_config", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return copy.deepcopy(module.MODEL_PARAMS)


def load_ids(model_data_dir, exp_name, cohort):
    frame = load_separate_cohorts(str(model_data_dir), exp_name, cohort)
    if frame is None or len(frame.index) == 0 or not frame.index.is_unique:
        raise ValueError(f"Missing, empty or duplicate IDs: {exp_name}.{cohort}")
    return frame.index.tolist()


def build_pipeline(model_params, npcs):
    params = copy.deepcopy(model_params)
    if npcs is not None:
        params.setdefault("pca_params", {})["n_pcas"] = npcs

    builder = PipelineBuilder(params)
    lr = builder.start_sub_pipeline("lr")
    if npcs is not None:
        lr.add_pca_feature_combiner().add_lasso_selector()
    lr.add_lr_classifier().end_sub_pipeline()

    xgbm = builder.start_sub_pipeline("xgbm")
    if npcs is not None:
        xgbm.add_pca_feature_combiner().add_lasso_selector()
    xgbm.add_xgb_classifier().end_sub_pipeline()

    pipe = builder.add_voting_classifier().build()
    # XGBM uses its configured threads; fit the two branches sequentially.
    pipe.set_params(ensemble__n_jobs=1)
    return pipe


def load_folds(working_dir, exp_name, max_features):
    model_data_dir = working_dir / "modelData"
    sample_info = load_sample_info(str(model_data_dir), exp_name)
    if not sample_info.index.is_unique:
        raise ValueError("Duplicate IDs in sampleinfo")
    base_ids = load_ids(model_data_dir, exp_name, "trn")
    folds = []
    seen_validation = set()

    for fold in range(1, 6):
        fold_name = f"{exp_name}_trncv_{fold}"
        train_ids = load_ids(model_data_dir, fold_name, "trn")
        valid_ids = load_ids(model_data_dir, fold_name, "test")
        if set(train_ids) & set(valid_ids):
            raise ValueError(f"Fold {fold}: training/validation overlap")
        if set(train_ids) | set(valid_ids) != set(base_ids):
            raise ValueError(f"Fold {fold}: pool differs from base training IDs")
        if seen_validation & set(valid_ids):
            raise ValueError(f"Fold {fold}: repeated validation samples")
        seen_validation.update(valid_ids)

        fold_dir = working_dir / fold_name
        counts = load_normalized_data(str(fold_dir), fold_name)
        ranked = BedFeatureSelector(
            str(fold_dir / f"all.{fold_name}.bed.out"), top_n=max_features
        ).fit_transform(counts)
        if ranked.shape[1] != max_features or not ranked.columns.is_unique:
            raise ValueError(f"Fold {fold}: incomplete or duplicate ranked features")
        X_train = ranked.loc[train_ids]
        X_valid = ranked.loc[valid_ids]
        y_train = sample_info.loc[train_ids, "target"]
        y_valid = sample_info.loc[valid_ids, "target"]
        if set(y_train.unique()) != {0, 1} or set(y_valid.unique()) != {0, 1}:
            raise ValueError(f"Fold {fold}: both target classes are required")
        if not np.isfinite(X_train.to_numpy()).all() or not np.isfinite(X_valid.to_numpy()).all():
            raise ValueError(f"Fold {fold}: nonfinite input")
        folds.append((fold, X_train, y_train, X_valid, y_valid))
        print(f"Fold {fold}: train={len(train_ids)}, validation={len(valid_ids)}", flush=True)

    if seen_validation != set(base_ids):
        raise ValueError("Five validation folds do not cover the base training pool")
    return base_ids, folds


def main():
    parser = argparse.ArgumentParser(description="Five-fold LR+XGBM OOF feature/PC search using hy.")
    parser.add_argument("--basename", required=True)
    parser.add_argument("--working_dir", default=".")
    parser.add_argument("--top_features", type=int, nargs="+", default=list(range(100, 1001, 100)))
    parser.add_argument("--npcs", nargs="+", default=["NA", "10", "20", "30", "40", "50", "60"])
    args = parser.parse_args()

    top_features = sorted(set(args.top_features))
    npcs_values = [None if value.upper() == "NA" else int(value) for value in args.npcs]
    if not top_features or min(top_features) <= 0:
        parser.error("--top_features must contain positive integers")
    if len(npcs_values) != len(set(npcs_values)) or any(value is not None and value <= 0 for value in npcs_values):
        parser.error("--npcs must contain distinct positive integers or NA")

    working_dir = Path(args.working_dir).resolve()
    output_dir = working_dir / "results" / "4_Classification"
    output_paths = [
        output_dir / f"{args.basename}_feature_count_scan.csv",
        output_dir / f"{args.basename}_feature_count_scan_predictions.csv",
        output_dir / f"{args.basename}_feature_count_scan_fold_auc.csv",
    ]
    for path in output_paths:
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite existing output: {path}")

    model_params = load_model_params(working_dir, args.basename)
    base_ids, folds = load_folds(working_dir, args.basename, max(top_features))
    maximum_pcs = min(min(len(train), min(top_features)) for _, train, _, _, _ in folds)
    if any(value is not None and value > maximum_pcs for value in npcs_values):
        raise ValueError(f"PC count exceeds the smallest training matrix: {maximum_pcs}")

    score_rows, prediction_frames, fold_auc_rows = [], [], []
    for top_feature in top_features:
        for npcs in npcs_values:
            family = "RAW" if npcs is None else "PCA_LASSO"
            combination = f"{family}[lr+xgbm]"
            current_frames, fold_aucs = [], []
            for fold, X_train, y_train, X_valid, y_valid in folds:
                train = X_train.iloc[:, :top_feature]
                valid = X_valid.iloc[:, :top_feature]
                pipe = build_pipeline(model_params, npcs)
                pipe.fit(train, y_train)
                if list(pipe.classes_) != [0, 1]:
                    raise ValueError("Unexpected class order")

                voting = pipe.predict_proba(valid)[:, 1]
                separate = np.asarray(pipe.transform(valid))
                lr, xgbm = separate[:, 1], separate[:, 3]
                np.testing.assert_allclose(voting, (lr + xgbm) / 2, rtol=1e-12, atol=1e-12)
                if not np.isfinite(separate).all() or np.any((separate < 0) | (separate > 1)):
                    raise ValueError("Invalid probabilities")

                auc = roc_auc_score(y_valid, voting)
                fold_aucs.append(auc)
                details = dict(
                    family=family, combination_id=combination, top_feature=top_feature,
                    npca="NA" if npcs is None else npcs, n_pcas=0 if npcs is None else npcs,
                )
                current_frames.append(pd.DataFrame({
                    "Sample": valid.index, "target": y_valid.to_numpy(), "outer_fold": fold,
                    "voting": voting, "lr": lr, "xgbm": xgbm, **details,
                }))
                fold_auc_rows.append({
                    **details, "outer_fold": fold, "n_samples": len(valid),
                    "AUC": auc, "lr_auc": roc_auc_score(y_valid, lr),
                    "xgbm_auc": roc_auc_score(y_valid, xgbm),
                })

            combined = pd.concat(current_frames, ignore_index=True).set_index("Sample")
            if not combined.index.is_unique or set(combined.index) != set(base_ids):
                raise ValueError("OOF predictions must cover each base training sample exactly once")
            combined = combined.loc[base_ids].reset_index()
            auc = roc_auc_score(combined["target"], combined["voting"])
            score_rows.append({
                **details, "n_samples": len(combined), "AUC": auc,
                "mean_fold_auc": np.mean(fold_aucs), "std_fold_auc": np.std(fold_aucs, ddof=1),
                "min_fold_auc": min(fold_aucs), "max_fold_auc": max(fold_aucs),
                "lr_auc": roc_auc_score(combined["target"], combined["lr"]),
                "xgbm_auc": roc_auc_score(combined["target"], combined["xgbm"]),
            })
            prediction_frames.append(combined)
            print(f"top_feature={top_feature}, PC={details['npca']}, {combination}, OOF AUC={auc:.6f}", flush=True)

    scores = pd.DataFrame(score_rows).sort_values(
        ["AUC", "mean_fold_auc", "top_feature", "n_pcas"], ascending=[False, False, True, True]
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    # Exclusive creation preserves any result produced by another concurrent run.
    for frame, path in zip(
        [scores, pd.concat(prediction_frames, ignore_index=True), pd.DataFrame(fold_auc_rows)],
        output_paths,
    ):
        with path.open("x") as handle:
            frame.to_csv(handle, index=False)
        print(f"Saved: {path}", flush=True)
    print(scores.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()

