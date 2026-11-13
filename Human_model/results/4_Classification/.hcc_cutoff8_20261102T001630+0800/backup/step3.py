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
    if best["combination_id"] != "PCA_LASSO[lr+xgbm]" or n_pcas <= 0:
        raise ValueError("This step3 expects a PCA_LASSO[lr+xgbm] OOF top-1 configuration")
    parameters = dict(combination_id=best["combination_id"], top_feature=top_feature,
                      n_pcas=n_pcas, oof_auc=float(best["AUC"]))
    print(f"OOF top-1: {parameters}", flush=True)

    predictions = pd.read_csv(result_dir / f"{exp_name}_feature_count_scan_predictions.csv")
    outer = predictions[
        (predictions["combination_id"] == best["combination_id"])
        & (predictions["top_feature"] == top_feature) & (predictions["n_pcas"] == n_pcas)
    ].set_index("seqID")
    if not outer.index.is_unique or set(outer.index) != set(discovery.index):
        raise ValueError("Selected OOF predictions must cover Discovery exactly once")
    outer_result = outer.loc[discovery.index, ["voting", "lr", "xgbm", "target", "outer_fold"]]
    outer_result = outer_result.rename(columns={"voting": 0})
    train_y = sample_info.loc[discovery.index, "target"]
    if not np.array_equal(outer_result["target"], train_y):
        raise ValueError("OOF labels differ from Discovery sampleinfo")
    cutoff = calculate_thresholds(train_y, outer_result[[0]])

    normalized_counts = load_normalized_data(str(working_dir / exp_name), exp_name)
    normalized_counts = BedFeatureSelector(
        bed_path=str(working_dir / exp_name / f"all.{exp_name}.bed.out"), top_n=top_feature
    ).fit_transform(normalized_counts.loc[discovery.index.tolist() + test.index.tolist()])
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
    for filename in filenames:
        if (result_dir / filename).exists():
            raise FileExistsError(f"Output already exists: {result_dir / filename}")

    # Existing OOF fixes the parameters and cutoffs; refit only on full Discovery.
    models = train_pipelines_without_cv({"voting": pipe}, train_x, train_y, model_params=model_params)
    test_result = run_model(models, test_x).rename(columns={"voting": 0})
    separate_results = np.asarray(models["voting"].transform(test_x))
    test_result["lr"], test_result["xgbm"] = separate_results[:, 1], separate_results[:, 3]
    test_result["target"] = sample_info.loc[test.index, "target"]
    test_result.index.name = "seqID"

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


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exp_name", help="Experiment name, e.g. hcc")
    parser.add_argument("working_dir", help="Human_model working directory")
    start_time = datetime.now()
    main(parser.parse_args())
    print(f"Elapsed: {datetime.now() - start_time}")
