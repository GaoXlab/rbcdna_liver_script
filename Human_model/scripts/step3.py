import argparse
import copy
import json
from datetime import datetime
from pathlib import Path
from runpy import run_path

import numpy as np
import pandas as pd

from hy.Estimator import BedFeatureSelector
from hy.PipelineBuilder import PipelineBuilder
from hy.data_loader import load_normalized_data, load_sample_info, load_separate_cohorts
from hy.evaluate import calculate_thresholds, generate_report, save_prediction, save_report
from hy.model import run_model, save_model, train_pipelines_without_cv


def main(args):
    exp_name = args.exp_name
    working_dir = Path(args.working_dir).resolve()
    model_data_dir = working_dir / "modelData"
    result_dir = working_dir / "results/4_Classification"
    selected_bed_path = working_dir / "results/2_FeatureSelection/selected_features.bed"

    discovery = load_separate_cohorts(str(model_data_dir), exp_name, "trn")
    test = load_separate_cohorts(str(model_data_dir), exp_name, "test")
    for cohort in (discovery, test):
        if cohort is None or len(cohort.index) == 0 or not cohort.index.is_unique:
            raise ValueError("Missing, empty or duplicate cohort IDs")
    if set(discovery.index) & set(test.index):
        raise ValueError("Discovery and TEST IDs overlap")
    sample_info = load_sample_info(str(model_data_dir), exp_name)

    search = pd.read_csv(result_dir / f"{exp_name}_feature_count_scan.csv", keep_default_na=False)
    best = search.sort_values(
        ["AUC", "mean_fold_auc", "top_feature", "n_pcas"], ascending=[False, False, True, True]
    ).iloc[0]
    top_feature, n_pcas = int(best["top_feature"]), int(best["n_pcas"])
    if best["combination_id"] != "PCA_LASSO[lr+xgbm]" or top_feature <= 0 or n_pcas <= 0:
        raise ValueError("This step3 expects a PCA_LASSO[lr+xgbm] OOF top-1 configuration")
    parameters = dict(combination_id=best["combination_id"], top_feature=top_feature,
                      n_pcas=n_pcas, oof_auc=float(best["AUC"]))
    print(f"OOF top-1: {parameters}", flush=True)

    predictions = pd.read_csv(result_dir / f"{exp_name}_feature_count_scan_predictions.csv")
    outer = predictions[
        (predictions["combination_id"] == best["combination_id"])
        & (predictions["top_feature"] == top_feature) & (predictions["n_pcas"] == n_pcas)
    ].set_index("Sample")
    if not outer.index.is_unique or set(outer.index) != set(discovery.index):
        raise ValueError("Selected OOF predictions must cover Discovery exactly once")
    outer_result = outer.loc[discovery.index, ["voting", "lr", "xgbm", "target", "outer_fold"]]
    outer_result = outer_result.rename(columns={"voting": 0}).round(8)
    train_y = sample_info.loc[discovery.index, "target"]
    if not np.array_equal(outer_result["target"], train_y):
        raise ValueError("OOF labels differ from Discovery sampleinfo")
    cutoff = calculate_thresholds(train_y, outer_result[[0]])
    for value in cutoff.values():
        value["threshold"] = round(value["threshold"], 8)

    ranked_bed_path = working_dir / exp_name / f"all.{exp_name}.bed.out"
    selected_bed = pd.read_csv(
        ranked_bed_path, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"]
    ).head(top_feature)
    if len(selected_bed) != top_feature or selected_bed.isna().any().any():
        raise ValueError("Ranked BED does not contain the OOF-selected number of complete regions")
    selector = BedFeatureSelector(bed_path=str(ranked_bed_path), top_n=top_feature)
    selected_features = [
        selector.feature_name_format.format(chr=row["chr"], start=row["start"], end=row["end"])
        for _, row in selected_bed.iterrows()
    ]
    normalized_counts = load_normalized_data(str(working_dir / exp_name), exp_name)
    normalized_counts = selector.fit_transform(
        normalized_counts.loc[discovery.index.tolist() + test.index.tolist()]
    )
    if len(set(selected_features)) != top_feature or list(normalized_counts.columns) != selected_features:
        raise ValueError("Selected BED regions differ from the model input features or their order")
    if normalized_counts.shape[1] != top_feature or not np.isfinite(normalized_counts.to_numpy()).all():
        raise ValueError("Missing selected features or nonfinite counts")
    train_x = normalized_counts.loc[discovery.index]
    test_x = normalized_counts.loc[test.index]

    config = run_path(str(working_dir / "scripts/configs" / f"configs.{exp_name}.py"))
    model_params = copy.deepcopy(config["MODEL_PARAMS"])
    model_params.setdefault("pca_params", {})["n_pcas"] = n_pcas
    pipe = (
        PipelineBuilder(model_params)
        .start_sub_pipeline("lr")
        .add_pca_feature_combiner().add_lasso_selector().add_lr_classifier().end_sub_pipeline()
        .start_sub_pipeline("xgbm")
        .add_pca_feature_combiner().add_lasso_selector().add_xgb_classifier().end_sub_pipeline()
        .add_voting_classifier().build()
    )
    pipe.set_params(ensemble__n_jobs=1)

    filenames = [f"model.{exp_name}.pkl", f"{exp_name}_cutoffs.json", f"{exp_name}_model_params.json"]
    filenames += [f"{exp_name}_{kind}_{cohort}.csv"
                  for kind in ("prediction", "report") for cohort in ("outer", "test")]
    for path in [result_dir / filename for filename in filenames] + [selected_bed_path]:
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Output already exists: {path}")

    # Existing OOF fixes the parameters and cutoffs; refit only on full Discovery.
    models = train_pipelines_without_cv({"voting": pipe}, train_x, train_y, model_params=model_params)
    if any(list(model.fitted_features_) != selected_features for model in models.values()):
        raise ValueError("Fitted model features differ from selected_features.bed")
    test_result = run_model(models, test_x).rename(columns={"voting": 0})
    separate_results = np.asarray(models["voting"].transform(test_x))
    test_result["lr"], test_result["xgbm"] = separate_results[:, 1], separate_results[:, 3]
    test_result["target"] = sample_info.loc[test.index, "target"]
    test_result = test_result.round(8)
    test_result.index.name = "Sample"

    save_model(models, cutoff, str(result_dir), exp_name)
    for cohort, result in (("outer", outer_result), ("test", test_result)):
        report = generate_report({cohort.upper(): result}, sample_info, cutoff)
        report[0].update(top_feature=top_feature, n_pcas=n_pcas)
        save_report(report, str(result_dir / f"{exp_name}_report_{cohort}.csv"))
        save_prediction(
            {cohort.upper(): result.rename(columns={0: "voting"})},
            str(result_dir / f"{exp_name}_prediction_{cohort}.csv"),
        )
        print(f"{cohort.upper()}: {report[0]}", flush=True)
    (result_dir / f"{exp_name}_cutoffs.json").write_text(json.dumps(cutoff, indent=2) + "\n")
    (result_dir / f"{exp_name}_model_params.json").write_text(json.dumps(parameters, indent=2) + "\n")
    selected_bed.to_csv(selected_bed_path, sep="\t", header=False, index=False, mode="x")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exp_name", help="Experiment name, e.g. hcc")
    parser.add_argument("working_dir", help="Human_model working directory")
    start_time = datetime.now()
    main(parser.parse_args())
    print(f"Elapsed: {datetime.now() - start_time}")
