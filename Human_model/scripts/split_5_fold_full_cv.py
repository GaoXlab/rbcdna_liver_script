import argparse
import importlib.util
import os
from datetime import datetime

import pandas as pd
from sklearn.model_selection import StratifiedKFold


N_SPLITS = 5
RANDOM_STATE = 1637


def load_config(config_path):
    spec = importlib.util.spec_from_file_location("full_cv_config", config_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"无法加载配置文件: {config_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_ids(path):
    with open(path, "r", encoding="utf-8") as handle:
        ids = [line.strip().split(",", 1)[0] for line in handle if line.strip()]
    if len(ids) != len(set(ids)):
        duplicates = pd.Index(ids)[pd.Index(ids).duplicated()].unique().tolist()
        raise ValueError(f"ID 文件存在重复样本: {duplicates[:10]}")
    return ids


def write_ids(path, ids):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for sample_id in ids:
            handle.write(f"{sample_id}\n")


def build_strata(sample_info, stratify_labels):
    missing_columns = [column for column in stratify_labels if column not in sample_info.columns]
    if missing_columns:
        raise ValueError(f"sampleinfo 缺少分层字段: {missing_columns}")

    strata = sample_info[stratify_labels].astype(str).agg("\x1f".join, axis=1)
    small_groups = strata.value_counts()[lambda counts: counts < N_SPLITS]
    if not small_groups.empty:
        raise ValueError(
            f"以下分层组合的样本数少于 {N_SPLITS}，无法进行 {N_SPLITS} 折分层交叉验证: "
            f"{small_groups.to_dict()}"
        )
    return strata


def main():
    parser = argparse.ArgumentParser(description="为完整 5 折交叉验证生成训练集和验证集 ID。")
    parser.add_argument("exp_name", help="基础实验名称，例如 hcc")
    parser.add_argument("--model_data_dir", default="modelData", help="modelData 目录")
    parser.add_argument("--config", help="实验配置文件；默认读取 scripts/configs/configs.<exp_name>.py")
    args = parser.parse_args()

    model_data_dir = os.path.abspath(args.model_data_dir)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    config_path = os.path.abspath(
        args.config or os.path.join(script_dir, "configs", f"configs.{args.exp_name}.py")
    )
    sample_info_path = os.path.join(model_data_dir, f"sampleinfo.{args.exp_name}.txt")
    trn_ids_path = os.path.join(model_data_dir, f"{args.exp_name}.trn.ids.txt")

    for required_path in (config_path, sample_info_path, trn_ids_path):
        if not os.path.isfile(required_path):
            raise FileNotFoundError(f"必需文件不存在: {required_path}")

    config = load_config(config_path)
    sample_config = getattr(config, "SAMPLE_CONFIGS", {})
    stratify_labels = sample_config.get("stratify_labels", ["target"])
    if not stratify_labels:
        raise ValueError("SAMPLE_CONFIGS['stratify_labels'] 不能为空")
    if not isinstance(stratify_labels, (list, tuple)) or not all(
        isinstance(label, str) and label for label in stratify_labels
    ):
        raise TypeError("SAMPLE_CONFIGS['stratify_labels'] 必须是非空字段名列表")

    sample_info = pd.read_csv(sample_info_path, sep="\t", index_col=0, converters={0: str}).rename_axis("Sample").reset_index()
    if "Sample" not in sample_info.columns:
        raise ValueError(f"sampleinfo 缺少 Sample 列: {sample_info_path}")
    if sample_info["Sample"].duplicated().any():
        duplicates = sample_info.loc[sample_info["Sample"].duplicated(), "Sample"].tolist()
        raise ValueError(f"sampleinfo 存在重复 Sample: {duplicates[:10]}")
    sample_info = sample_info.set_index("Sample")

    trn_ids = read_ids(trn_ids_path)
    unknown_ids = pd.Index(trn_ids).difference(sample_info.index)
    if not unknown_ids.empty:
        raise ValueError(f"训练 ID 不在 sampleinfo 中: {unknown_ids.tolist()[:10]}")

    trn_info = sample_info.loc[trn_ids]
    strata = build_strata(trn_info, stratify_labels)
    splitter = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=RANDOM_STATE)

    all_validation_ids = []
    for fold, (train_index, validation_index) in enumerate(splitter.split(trn_info, strata), 1):
        fold_train_ids = trn_info.index[train_index].tolist()
        fold_validation_ids = trn_info.index[validation_index].tolist()
        fold_name = f"{args.exp_name}_trncv_{fold}"

        train_output = os.path.join(model_data_dir, f"{fold_name}.trn.ids.txt")
        validation_output = os.path.join(model_data_dir, f"{fold_name}.test.ids.txt")
        write_ids(train_output, fold_train_ids)
        write_ids(validation_output, fold_validation_ids)
        all_validation_ids.extend(fold_validation_ids)

        print(
            f"Fold {fold}: train={len(fold_train_ids)}, validation={len(fold_validation_ids)}\n"
            f"  {train_output}\n"
            f"  {validation_output}"
        )

    if len(all_validation_ids) != len(trn_ids) or set(all_validation_ids) != set(trn_ids):
        raise RuntimeError("5 折验证集未能无重复地覆盖全部基础训练样本")

    print(
        f"完成：按 {stratify_labels} 分层，random_state={RANDOM_STATE}，"
        f"共处理 {len(trn_ids)} 个样本。"
    )


if __name__ == "__main__":
    start_time = datetime.now()
    main()
    print(f"运行时间: {datetime.now() - start_time}")
