import argparse
import importlib
import os, sys
from datetime import datetime

import pandas as pd

from hy.data_loader import load_sample_info, load_separate_cohorts
from hy.tab_files import aggregate_tab_file
from sklearn.model_selection import train_test_split

def get_location(location):
    if location == "WORKING_DIR":
        return args.working_dir
    elif location == "MODEL_DATA":
        return os.path.join(args.model_data)
    elif location == "SCRIPT":
        return os.path.join(args.script_dir)
    elif location == "REPORT":
        return os.path.join(args.working_dir, "results/3_FeatureReduction")
    else:
        return os.path.join(args.working_dir, "results")


def read_split_ids(path):
    with open(path, "r", encoding="utf-8") as handle:
        ids = [line.strip().split(",", 1)[0] for line in handle if line.strip()]
    if not ids:
        raise ValueError(f"Split ID file is empty: {path}")
    if len(ids) != len(set(ids)):
        raise ValueError(f"Duplicate IDs in split file: {path}")
    return ids


def load_nested_cv_validation(sample_info, train_path, validation_path, pool_path):
    # The pool is explicitly supplied by the caller: the base experiment's TRN IDs.
    if not pool_path:
        raise ValueError("nested_cv_validation requires --split-pool-ids")
    if not sample_info.index.is_unique:
        raise ValueError("Duplicate IDs in sampleinfo")
    train_ids = read_split_ids(train_path)
    validation_ids = read_split_ids(validation_path)
    pool_ids = read_split_ids(pool_path)
    train_set, validation_set, pool_set = set(train_ids), set(validation_ids), set(pool_ids)
    if train_set & validation_set:
        raise ValueError("Nested CV training and validation IDs overlap")
    if train_set | validation_set != pool_set:
        raise ValueError("Nested CV training/validation union must equal --split-pool-ids")
    unknown = pool_set - set(sample_info.index)
    if unknown:
        raise ValueError(f"Nested CV IDs missing from sampleinfo: {sorted(unknown)[:10]}")
    return sample_info.loc[train_ids], sample_info.loc[validation_ids]


def main(args):
    # p100 to p80 and p20
    sample_info = load_sample_info(get_location("MODEL_DATA"), args.exp_name)
    p80_ids_path = os.path.join(get_location("MODEL_DATA") + f"/{args.exp_name}.trn.ids.txt")
    p20_ids_path = os.path.join(get_location("MODEL_DATA") + f"/{args.exp_name}.test.ids.txt")

    seed = 1234
    if args.split_mode == "nested_cv_validation":
        p80, p20 = load_nested_cv_validation(
            sample_info, p80_ids_path, p20_ids_path, args.split_pool_ids
        )
        print(f"Using nested_cv_validation: train={len(p80)}, validation={len(p20)}")
    else:
        if args.split_pool_ids:
            raise ValueError("--split-pool-ids is only valid with nested_cv_validation")
        print(f"generating {args.exp_name}.ids.txt")
        p100 = load_separate_cohorts(get_location("MODEL_DATA"), args.exp_name, "p100")
        if sample_configs['test_percent'] > 0:
            p80, p20, _, _ = train_test_split(
                sample_info.loc[p100.index],
                sample_info.loc[p100.index]['target'],
                test_size=sample_configs['test_percent'],
                stratify=sample_info.loc[p100.index][sample_configs['stratify_labels'][0]],
                random_state=seed,
            )
        else:
            p80 = p100
            p20 = pd.DataFrame()

        p80.to_csv(p80_ids_path, sep=',', index=True, header=False, columns=[])
        p20.to_csv(p20_ids_path, sep=',', index=True, header=False, columns=[])
    for i in range(1, 51):
        p64, _, _, _ = train_test_split(sample_info.loc[p80.index],
                                  sample_info.loc[p80.index]['target'],
                                  test_size=0.2,
                                  stratify=sample_info.loc[p80.index]['target'], #这个特意设置成了 target 维持总数
                                  random_state=i+seed)
        # 获取 p64 中 target=0 和 target=1 的数量
        count_0 = (p64['target'] == 0).sum()
        count_1 = (p64['target'] == 1).sum()

        # 取较少的一个类别数量
        min_count = min(count_0, count_1)

        # 对 target=0 和 target=1 分别采样 min_count 个样本
        balanced_p64 = pd.concat([
            p64[p64['target'] == 0].sample(n=min_count, random_state=i + seed),
            p64[p64['target'] == 1].sample(n=min_count, random_state=i + seed)
        ])

        with open(get_location("WORKING_DIR")+f"/all.{args.exp_name}.sample.info.{i}", 'w') as f:
            f.write(f"{len(balanced_p64)}\n")
            for index, row in balanced_p64.iterrows():
                f.write(f"{index} {row['target']} - -2 0 -1\n")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exp_name", help="实验名称 (如 gc hcc)")
    parser.add_argument('working_dir', help='工作目录')
    parser.add_argument('script_dir', help='工作目录')
    parser.add_argument('model_data', help='工作目录')
    parser.add_argument("--split-mode", choices=("normal", "nested_cv_validation"), default="normal",
                        help="normal: standard split; nested_cv_validation: use existing fold train/validation IDs")
    parser.add_argument("--split-pool-ids", help="Base training ID file required for nested_cv_validation")
    parser.add_argument("--config-name", help="Use an existing experiment config; defaults to exp_name")
    args = parser.parse_args()

    config_name = args.config_name or args.exp_name
    file_path = os.path.abspath(os.path.join(args.script_dir, 'configs', f"configs.{config_name}.py"))

    if not os.path.exists(file_path):
        print(f"Error: File not found at {file_path}")
        sys.exit(1)

    module_name = f"configs.{config_name}"
    spec = importlib.util.spec_from_file_location(module_name, file_path)
    config_module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = config_module
    spec.loader.exec_module(config_module)

    sample_configs = config_module.SAMPLE_CONFIGS
    model_params = config_module.MODEL_PARAMS

    start_time = datetime.now()
    main(args)
    end_time = datetime.now()
    elapsed_time = end_time - start_time

    print(f"程序运行时间: {elapsed_time}")
