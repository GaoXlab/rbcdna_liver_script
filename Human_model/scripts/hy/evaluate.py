import hashlib
import math
import os
import time
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import (
    mean_squared_error, mean_absolute_error, r2_score,
    mean_absolute_percentage_error
)
from sklearn.metrics import roc_auc_score


def calculate_thresholds(y_true: np.ndarray, y_proba, specificity_targets = None) -> dict:
    """根据交叉验证结果计算不同特异性要求的阈值

    Args:
        y_true: 真实标签 (ground truth)
        y_proba: 预测概率 (正类概率)
        specificity_targets: 目标特异性百分比列表 (0-100)

    Returns:
        dict: 键为特异性值，值为对应阈值及敏感性 {spec%: {'threshold': ..., 'sensitivity': ...}}
    """
    if isinstance(y_proba, pd.DataFrame):
        y_proba = y_proba[y_proba.columns[0]]
    if specificity_targets is None:
        specificity_targets = [90, 95, 98]
    prob_df = pd.DataFrame({
        'y_true': y_true,
        'y_proba': y_proba,
    }).sort_values(by='y_proba').reset_index(drop=True)
    prob_hd_df = prob_df[prob_df['y_true'] == 0].copy().reset_index()
    total_hd = len(prob_df[prob_df['y_true'] == 0])
    thresholds_dict = {}
    for target in specificity_targets:
        target_hd_index = math.floor(total_hd * (target / 100.0) + 1 + 1e-8)
        cutoff = prob_hd_df.loc[target_hd_index - 1, 'y_proba']
        min_cutoff = prob_df[prob_df['y_proba'] > cutoff]['y_proba'].min()
        thresholds_dict[f"{target}%"] = {
            'threshold': float(min_cutoff)
        }
    return thresholds_dict

_file_status_cache = defaultdict(bool)
def save_report(metrics, filename, lock_type='global'):
    """
    保存指标到文本文件

    Args:
        metrics: 要保存的指标数据
        filename: 目标文件名
        lock_type: 锁类型，'local' 或 'global'
            - 'local': 使用进程内线程锁，性能更高
            - 'global': 使用文件锁，支持跨进程
    """
    from filelock import FileLock
    from pandas import json_normalize
    if lock_type == 'local':
        lock_file = f"/dev/shm/{hashlib.md5(filename.encode()).hexdigest()}.lock"
    elif lock_type == 'global':
        lock_file = filename + '.lock'
    else:
        raise ValueError("lock_type 必须是 'local' 或 'global'")
    lock = FileLock(lock_file)
    if not isinstance(metrics, pd.DataFrame):
        metrics = json_normalize(metrics, max_level=3)
    with lock:
        if _file_status_cache[filename] or os.path.isfile(filename):
            metrics.to_csv(filename, mode='a', index=False, header=False)
        else:
            metrics.to_csv(filename, index=False)
            time.sleep(1)
        _file_status_cache[filename] = True

from sklearn.metrics import roc_curve


def gen_max_report(zr_ind_pred, info, cutoffs, plot_auc=False, save_path=None):
    """
    严格按照指定条件筛选样本并生成报告

    参数:
    t - 包含预测结果的DataFrame
    info - 包含样本信息的DataFrame，必须有'pid'、'target'和'label'列
    cutoffs - 用于计算敏感性和特异性的阈值
    plot_auc - 是否绘制AUC曲线
    save_path - 保存图片的路径

    返回:
    包含各项评估指标的结果列表
    """
    # 验证必要的列是否存在
    required_columns = ['pid', 'target', 'label']
    for col in required_columns:
        if col not in info.columns:
            raise ValueError(f"info DataFrame must contain '{col}' column")
    if isinstance(zr_ind_pred, pd.Series):
        zr_ind_pred = zr_ind_pred.to_frame(0)
    # 合并数据和信息
    merged_data = {}
    # 合并预测数据和样本信息
    merged = zr_ind_pred.join(info[['target', 'label', 'pid']], lsuffix='_left')

    # 筛选AA样本: label=AA的预测值最高的不同pid的206个样本
    aa_samples = merged[merged['label'] == 'AA']
    aa_samples = aa_samples.sort_values(0, ascending=False).drop_duplicates('pid').head(206)

    # 筛选CRC样本: label=CRC的预测值最高的不同pid的80个样本
    crc_samples = merged[merged['label'] == 'CRC']
    crc_samples = crc_samples.sort_values(0, ascending=False).drop_duplicates('pid').head(80)

    # 筛选HD样本: label=HD的预测值最低的149个样本
    hd_samples = merged[merged['label'].isin(['HD', 'XR'])]
    hd_samples = hd_samples.sort_values(0, ascending=True).drop_duplicates('pid').head(299)

    # 合并所有筛选后的样本
    selected_samples = pd.concat([aa_samples, crc_samples, hd_samples])

    # 保存筛选后的数据
    merged_data = selected_samples[[0]].copy()
    # 调用原始函数生成报告
    return generate_report({'max': merged_data}, info, cutoffs, plot_auc, save_path)
def gen_max_count_report(zr_ind_pred, info, cutoffs, plot_auc=False, save_path=None, yxy_pids = None, aa_max=130):
    """
    严格按照指定条件筛选样本并生成报告

    参数:
    t - 包含预测结果的DataFrame
    info - 包含样本信息的DataFrame，必须有'pid'、'target'和'label'列
    cutoffs - 用于计算敏感性和特异性的阈值
    plot_auc - 是否绘制AUC曲线
    save_path - 保存图片的路径

    返回:
    包含各项评估指标的结果列表
    """
    # 验证必要的列是否存在
    required_columns = ['pid', 'target', 'label']
    for col in required_columns:
        if col not in info.columns:
            raise ValueError(f"info DataFrame must contain '{col}' column")
    if isinstance(zr_ind_pred, pd.Series):
        zr_ind_pred = zr_ind_pred.to_frame(0)
    # 合并预测数据和样本信息
    merged = zr_ind_pred.join(info[['target', 'label', 'pid']], lsuffix='_left')
    # 筛选AA样本: label=AA的预测值最高的不同pid的206个样本
    aa_samples = merged[merged['label'] == 'AA']
    aa_samples = aa_samples.sort_values(0, ascending=False).drop_duplicates('pid')

    # 筛选CRC样本: label=CRC的预测值最高的不同pid的80个样本
    crc_samples = merged[merged['label'] == 'CRC']
    crc_samples = crc_samples.sort_values(0, ascending=False).drop_duplicates('pid')

    # 筛选HD样本: label=HD的预测值最低的299个样本
    hd_samples = merged[merged['label'].isin(['HD', 'XR'])]
    hd_samples = hd_samples.sort_values(0, ascending=True).drop_duplicates('pid')

    other_ca_samples = merged[merged['label'] == 'OTHERCA']
    other_ca_samples.sort_values(0).drop_duplicates('pid')

    report = {}
    for spec in cutoffs:
        report[spec] = {}
        report[spec]['CRC'] = len(crc_samples[crc_samples[0]>=cutoffs[spec]['threshold']])
        report[spec]['AA'] = len(aa_samples[aa_samples[0]>=cutoffs[spec]['threshold']])
        report[spec]['HD'] = len(hd_samples[hd_samples[0]<cutoffs[spec]['threshold']]) + len(other_ca_samples[other_ca_samples[0]<cutoffs[spec]['threshold']])
        report[spec]['TOTAL'] = report[spec]['CRC']+report[spec]['AA']+report[spec]['HD']
    # 合并所有筛选后的样本
    selected_samples = pd.concat([aa_samples.head(206), crc_samples.head(80), hd_samples.head(296), other_ca_samples.head(3)])
    # 保存筛选后的数据
    merged_data = selected_samples[[0]].copy()

    # 假设 crc_samples, aa_samples, hd_samples 是DataFrame，且第0列是数值

    def total_for_threshold(threshold):
        crc_count = len(crc_samples[crc_samples[0] >= threshold])
        aa_count = len(aa_samples[aa_samples[0] >= threshold])
        hd_count = len(hd_samples[hd_samples[0] < threshold]) + len(other_ca_samples[other_ca_samples[0] < threshold])
        return min(crc_count,72) + min(aa_count,aa_max) + min(hd_count,272), crc_count, aa_count, hd_count

    unique_vals = merged_data[0].unique()
    unique_vals.sort()
    candidates = np.concatenate(([unique_vals.min() - 1], unique_vals, [unique_vals.max() + 1]))

    best_total = [-np.inf]
    best_threshold = None

    for t in candidates:
        total_val = total_for_threshold(t)
        if total_val[0] > best_total[0]:
            best_total = total_val
            best_threshold = t
    # 调用原始函数生成报告
    origin_report = generate_report({'max': merged_data}, info, cutoffs, plot_auc, save_path)
    report['AUC'] = origin_report[0]['AUC']
    report['AUC-AA'] = origin_report[0]['AUC-AA']
    report['cutoff'] = cutoffs.get('90%', {}).get('threshold', 'N/A')
    report['MAX-TOTAL'] = best_total[0]
    report['MAX-CRC'] = best_total[1]
    report['MAX-AA'] = best_total[2]
    report['MAX-HD'] = best_total[3]
    report['MAX-THRESHOLD'] = best_threshold
    report['merged_data'] = merged_data
    return report

def gen_max_count_report_fast(zr_ind_pred, info, cutoffs, plot_auc=False, save_path=None, yxy_pids = None, aa_max=124):
    """
    严格按照指定条件筛选样本并生成报告

    参数:
    t - 包含预测结果的DataFrame
    info - 包含样本信息的DataFrame，必须有'pid'、'target'和'label'列
    cutoffs - 用于计算敏感性和特异性的阈值
    plot_auc - 是否绘制AUC曲线
    save_path - 保存图片的路径

    返回:
    包含各项评估指标的结果列表
    """
    if isinstance(zr_ind_pred, pd.Series):
        zr_ind_pred = zr_ind_pred.to_frame(0)
    # 合并预测数据和样本信息
    merged = zr_ind_pred.join(info[['target', 'label', 'pid']], lsuffix='_left')
    # 筛选AA样本: label=AA的预测值最高的不同pid的206个样本
    aa_samples = merged[merged['label'] == 'AA']
    aa_samples = aa_samples.sort_values(0, ascending=False).drop_duplicates('pid')

    # 筛选CRC样本: label=CRC的预测值最高的不同pid的80个样本
    crc_samples = merged[merged['label'] == 'CRC']
    crc_samples = crc_samples.sort_values(0, ascending=False).drop_duplicates('pid')

    # 筛选HD样本: label=HD的预测值最低的299个样本
    hd_samples = merged[merged['label'].isin(['HD', 'XR'])]
    hd_samples = hd_samples.sort_values(0, ascending=True).drop_duplicates('pid')

    other_ca_samples = merged[merged['label'] == 'OTHERCA']
    other_ca_samples.sort_values(0).drop_duplicates('pid')

    report = {}
    for spec in cutoffs:
        report[spec] = {}
        report[spec]['CRC'] = len(crc_samples[crc_samples[0]>=cutoffs[spec]['threshold']])
        report[spec]['AA'] = len(aa_samples[aa_samples[0]>=cutoffs[spec]['threshold']])
        report[spec]['HD'] = len(hd_samples[hd_samples[0]<cutoffs[spec]['threshold']]) + len(other_ca_samples[other_ca_samples[0]<cutoffs[spec]['threshold']])
        report[spec]['TOTAL'] = report[spec]['CRC']+report[spec]['AA']+report[spec]['HD']
    # 合并所有筛选后的样本
    selected_samples = pd.concat([aa_samples.head(206), crc_samples.head(80), hd_samples.head(296), other_ca_samples.head(2)])
    selected_samples.sort_values(0, ascending=False, inplace=True)

    current = {
        'HD': 0,
        'CRC': 0,
        'AA': 0,
    }
    max_score = 0
    max_detail = None
    max_cutoff = 1.1
    for index, each_sample in selected_samples.iterrows():
        if each_sample['label'] in ['HD', 'XR', 'OTHERCA']:
            current['HD'] += 1
        else:
            current[each_sample['label']] += 1
        current_score = min(current['CRC'],72) + min(current['AA'],aa_max) + min((299 - current['HD']), 269)
        if current_score == 72 + aa_max + 269:
            current_score = current['CRC'] + current['AA'] + (299 - current['HD'])

        if current_score >= max_score:
            max_score = current_score
            max_cutoff = each_sample[0]
            max_detail = current.copy()

    merged_data = selected_samples[[0]].copy()

    # 调用原始函数生成报告
    origin_report = generate_report({'max': merged_data}, info, cutoffs, plot_auc, save_path)
    report['AUC'] = origin_report[0]['AUC']
    report['AUC-AA'] = origin_report[0]['AUC-AA']
    report['AUC-ALL'] = origin_report[0]['AUC-ALL']
    report['cutoff'] = cutoffs.get('90%', {}).get('threshold', 'N/A')
    report['MAX-TOTAL'] = max_score
    report['MAX-CRC'] = max_detail['CRC']
    report['MAX-AA'] = max_detail['AA']
    report['MAX-HD'] = 299 - max_detail['HD']
    report['MAX-THRESHOLD'] = max_cutoff
    return report

def gen_max_count_report_gc(all_ind_pred, info, cutoffs, discovery_set = None):
    """
    严格按照指定条件筛选样本并生成报告

    参数:
    t - 包含预测结果的DataFrame
    info - 包含样本信息的DataFrame，必须有'pid'、'target'和'label'列
    cutoffs - 用于计算敏感性和特异性的阈值
    plot_auc - 是否绘制AUC曲线
    save_path - 保存图片的路径

    返回:
    包含各项评估指标的结果列表
    """
    # 验证必要的列是否存在
    if isinstance(all_ind_pred, pd.Series):
        all_ind_pred = all_ind_pred.to_frame(0)
    # 合并预测数据和样本信息
    merged = all_ind_pred.join(info[['target', 'label', 'pid']], lsuffix='_left')
    if discovery_set is not None:
        disovery_info = discovery_set[[]].join(info, how='left')
        print(disovery_info)
        merged = merged[~merged['pid'].isin(disovery_info['pid'])]
    # 筛选CRC样本: label=CRC的预测值最高的不同pid的80个样本

    mask = (merged['label'] == 'GC')
    pos_samples = merged[merged['label'] == 'GC']
    pos_samples[pos_samples[0] >= cutoffs['90%']['threshold']].to_csv('test_1.csv')
    pos_samples = pos_samples.sort_values(0, ascending=False).drop_duplicates(['pid'])

    # 筛选HD样本: label=HD的预测值最低的299个样本
    hd_samples = merged[merged['label'].isin(['HD', 'XR'])]

    hd_samples = hd_samples.sort_values(0, ascending=True).drop_duplicates(['pid'])
    report = {}
    for spec in cutoffs:
        report[spec] = {}
        report[spec]['CRC'] = len(pos_samples[pos_samples[0]>=cutoffs[spec]['threshold']])
        report[spec]['HD'] = len(hd_samples[hd_samples[0]<cutoffs[spec]['threshold']])
        report[spec]['TOTAL'] = report[spec]['CRC']+report[spec]['HD']
    # 合并所有筛选后的样本
    report['cutoff'] = cutoffs.get('90%', {}).get('threshold', 'N/A')
    return report

def gen_max_count_report_gc_test(all_ind_pred, info, cutoffs, discovery_set = None):
    """
    严格按照指定条件筛选样本并生成报告

    参数:
    t - 包含预测结果的DataFrame
    info - 包含样本信息的DataFrame，必须有'pid'、'target'和'label'列
    cutoffs - 用于计算敏感性和特异性的阈值
    plot_auc - 是否绘制AUC曲线
    save_path - 保存图片的路径

    返回:
    包含各项评估指标的结果列表
    """
    # 验证必要的列是否存在
    if isinstance(all_ind_pred, pd.Series):
        all_ind_pred = all_ind_pred.to_frame(0)
    # 合并预测数据和样本信息
    merged = all_ind_pred.join(info[['target', 'label', 'pid']], lsuffix='_left')
    merged.to_csv('checkpoint_1.csv')
    if discovery_set is not None:
        disovery_info = discovery_set[[]].join(info, how='left')
        print(disovery_info)
        merged = merged[~merged['pid'].isin(disovery_info['pid'])]
    merged.to_csv('checkpoint_2.csv')
    # 筛选CRC样本: label=CRC的预测值最高的不同pid的80个样本

    pos_samples = merged[merged['label'] == 'GC']
    pos_samples.to_csv('checkpoint_3.csv')
    pos_samples[pos_samples[0] >= cutoffs['90%']['threshold']].to_csv('test_1.csv')
    pos_samples = pos_samples.sort_values(0, ascending=False).drop_duplicates(['pid'])

    # 筛选HD样本: label=HD的预测值最低的299个样本
    hd_samples = merged[merged['label'].isin(['HD', 'XR'])]

    hd_samples = hd_samples.sort_values(0, ascending=True).drop_duplicates(['pid'])
    report = {}
    for spec in cutoffs:
        report[spec] = {}
        report[spec]['CRC'] = len(pos_samples[pos_samples[0]>=cutoffs[spec]['threshold']])
        report[spec]['HD'] = len(hd_samples[hd_samples[0]<cutoffs[spec]['threshold']])
        report[spec]['TOTAL'] = report[spec]['CRC']+report[spec]['HD']
    # 合并所有筛选后的样本
    report['cutoff'] = cutoffs.get('90%', {}).get('threshold', 'N/A')
    return report

def gen_p20_max_report(p20_pred, info, cutoffs, plot_auc=False, save_path=None):
    """
    严格按照指定条件筛选样本并生成报告

    参数:
    t - 包含预测结果的DataFrame
    info - 包含样本信息的DataFrame，必须有'pid'、'target'和'label'列
    cutoffs - 用于计算敏感性和特异性的阈值
    plot_auc - 是否绘制AUC曲线
    save_path - 保存图片的路径

    返回:
    包含各项评估指标的结果列表
    """
    # 验证必要的列是否存在
    required_columns = ['pid', 'target', 'label', 'stage']
    for col in required_columns:
        if col not in info.columns:
            raise ValueError(f"info DataFrame must contain '{col}' column")

    # 合并数据和信息
    merged_data = {}
    # 合并预测数据和样本信息
    merged = p20_pred.join(info[['target', 'label', 'pid', 'stage']], lsuffix='_left')

    # 筛选AA样本: label=AA的预测值最高的不同pid的66个样本
    aa_samples = merged[merged['label'] == 'AA']
    aa_samples = aa_samples.sort_values(0, ascending=False).drop_duplicates('pid').head(66)

    # 筛选CRC样本: label=CRC的预测值最高的不同pid的72个样本
    crc_samples = merged[merged['label'] == 'CRC']
    crc_samples = crc_samples.sort_values(0, ascending=False).drop_duplicates('pid').head(72)

    # 筛选对照样本: 预测值最低的59个对照样本54个对照-其他样本
    hd_samples = merged[merged['stage'] == '对照']
    hd_samples = hd_samples.sort_values(0, ascending=True).drop_duplicates('pid').head(59)

    hd_other_samples = merged[merged['stage'] == '对照-其他']
    hd_other_samples = hd_other_samples.sort_values(0, ascending=True).drop_duplicates('pid').head(54)


    # 合并所有筛选后的样本
    selected_samples = pd.concat([aa_samples, crc_samples, hd_samples,hd_other_samples])

    # 保存筛选后的数据
    merged_data = selected_samples[[0]].copy()

    # 调用原始函数生成报告
    return generate_report({'max': merged_data}, info, cutoffs, plot_auc, save_path), selected_samples


def generate_zheer_auc_report(zr_all_p20_result, info):
    # 1. 数据标准化：确保结果是 DataFrame 且列名统一
    if isinstance(zr_all_p20_result, pd.Series):
        scores = zr_all_p20_result.to_frame('score')
    else:
        scores = zr_all_p20_result.rename(columns={zr_all_p20_result.columns[0]: 'score'})

    # 2. 预对齐：一次性完成索引匹配，减少后续 .loc 开销
    common_ids = scores.index.intersection(info.index)
    working_df = info.loc[common_ids, ['label', 'target']].copy()
    working_df['score'] = scores.loc[common_ids, 'score']

    # 3. 定义对比组配置 (组名: 包含的标签列表)
    groups_config = {
        'CRC_HD_XR': ['CRC', 'HD', 'XR'],
        'AA_HD_XR': ['AA', 'HD', 'XR'],
        'ALL_HD_XR': ['CRC', 'AA', 'HD', 'XR'],
    }

    # 4. 循环计算结果
    report = {}
    for name, labels in groups_config.items():
        # 使用 query 或 boolean mask 过滤数据
        subset = working_df[working_df['label'].isin(labels)]

        if not subset.empty:
            auc = roc_auc_score(subset['target'], subset['score'])
            report[name] = round(auc, 6)
        else:
            report[name] = None  # 或者 0.0，视业务需求而定

    return report

def calculate_auc(y_true, y_scores):
    """计算AUC值

    Args:
        y_true: 真实标签 (ground truth)
        y_scores: 预测分数 (scores)

    Returns:
        float: AUC值
    """
    return roc_auc_score(y_true, y_scores)
def generate_report(t, info, cutoffs):
    results = []

    for t_type in t:
        pred = t[t_type]
        if isinstance(pred, pd.Series):
            pred = pred.to_frame(0)
        data = pred.join(info[['target', 'stage']], lsuffix='_left')
        all_data = data.copy()
        aa_data = data[~data['stage'].isin(['AA'])]
        data = data[data['stage'] != '进展期腺瘤']
        # if any target = 1 in aa_data, then set include_aa = True
        include_aa = aa_data['target'].sum() > 0
        if include_aa:
            aa_roc_auc = round(roc_auc_score(aa_data['target'], aa_data[0]), 6)
        else:
            aa_roc_auc = 'N/A'

        # fill all nan target with 0
        data['target'] = data['target'].fillna(0)

        # Check if we have both positive and negative samples
        unique_targets = data['target'].unique()
        has_both_classes = len(unique_targets) > 1

        line = {'type': t_type}

        # Only calculate ROC and AUC if we have both classes
        if has_both_classes:
            fpr, tpr, _ = roc_curve(data['target'], data[0])
            try:
                roc_auc = round(roc_auc_score(data['target'], data[0]), 6)
            except ValueError:
                roc_auc = 0.0
            all_roc_auc = round(roc_auc_score(all_data['target'], all_data[0]), 6)
            line['AUC'] = roc_auc
            line['AUC-ALL'] = all_roc_auc

        else:
            line['AUC'] = 'N/A'
            line['AUC-ALL'] = 'N/A'

        if include_aa:
            line['AUC-AA'] = aa_roc_auc

        if len(cutoffs) == 0:
            cutoffs = {'0.5': {'threshold': 0.5}}

        for spec in cutoffs:
            threshold = cutoffs[spec]['threshold']
            line[spec] = {}

            # Calculate sensitivity only if we have positive samples
            if 1 in unique_targets:
                pos_samples = data[data['target'] == 1]
                line[spec]['sens'] = round(pos_samples.apply(
                    lambda row: 1 if row[0] >= threshold else 0, axis=1).sum() / len(pos_samples), 3)
                if include_aa:
                    line[spec]['sens-AA'] = round(aa_data.apply(
                        lambda row: 1 if row['target'] == 1 and row[0] >= threshold else 0, axis=1).sum() /
                        aa_data['target'].sum(), 3)
                else:
                    line[spec]['sens-AA'] = 'N/A'
            if 0 in unique_targets:
                neg_samples = data[data['target'] == 0]
                line[spec]['spec'] = round(neg_samples.apply(
                    lambda row: 1 if row[0] < threshold else 0, axis=1).sum() / len(neg_samples), 3)
            else:
                line[spec]['spec'] = 'N/A'

        results.append(line)

    return results
def generate_report_with_key(t, info, cutoffs, plot_auc=False, save_path=None):
    results = {}

    # # 如果要绘制AUC曲线，准备画布
    # if plot_auc:
    #     plt.figure(figsize=(10, 8))
    #     plt.plot([0, 1], [0, 1], 'k--')  # 绘制对角线
    #     plt.xlabel('False Positive Rate')
    #     plt.ylabel('True Positive Rate')
    #     plt.title('ROC Curves')
    #     plt.grid(True)

    for t_type in t:
        data = t[t_type].join(info[['target', 'stage']], lsuffix='_left')
        all_data = data.copy()
        aa_data = data[~data['stage'].isin(['0', 'I', 'II', 'III', 'IV'])]
        data = data[data['stage'] != '进展期腺瘤']
        # if any target = 1 in aa_data, then set include_aa = True
        include_aa = aa_data['target'].sum() > 0
        if include_aa:
            aa_roc_auc = round(roc_auc_score(aa_data['target'], aa_data[0]), 6)
        else:
            aa_roc_auc = 'N/A'

        # fill all nan target with 0
        data['target'] = data['target'].fillna(0)

        # Check if we have both positive and negative samples
        unique_targets = data['target'].unique()
        has_both_classes = len(unique_targets) > 1

        line = {'type': t_type}

        # Only calculate ROC and AUC if we have both classes
        if has_both_classes:
            fpr, tpr, _ = roc_curve(data['target'], data[0])
            try:
                roc_auc = round(roc_auc_score(data['target'], data[0]), 6)
            except ValueError:
                roc_auc = 0.0
            all_roc_auc = round(roc_auc_score(all_data['target'], all_data[0]), 6)

            line['AUC'] = roc_auc
            line['AUC-ALL'] = all_roc_auc

        else:
            line['AUC'] = 'N/A'
            line['AUC-ALL'] = 'N/A'

        line['AUC-AA'] = aa_roc_auc

        if len(cutoffs) == 0:
            cutoffs = {'0.5': {'threshold': 0.5}}

        for spec in cutoffs:
            threshold = cutoffs[spec]['threshold']
            line[spec] = {}

            # Calculate sensitivity only if we have positive samples
            if 1 in unique_targets:
                pos_samples = data[data['target'] == 1]
                line[spec]['sens'] = round(pos_samples.apply(
                    lambda row: 1 if row[0] >= threshold else 0, axis=1).sum() / len(pos_samples), 3)

                # # Calculate stage-specific sensitivities
                # for stage in ['I', 'II', 'III', 'III-IV']:
                #     stage_data = data[data['stage'].isin(['I', 0])] if stage == 'I' else \
                #         data[data['stage'] == 'II'] if stage == 'II' else \
                #             data[data['stage'] == 'III'] if stage == 'III' else \
                #                 data[data['stage'].isin(['III', 'IV'])]
                #     stage_pos = stage_data[stage_data['target'] == 1]
                #     if len(stage_pos) > 0:
                #         line[spec][f'sens-{stage}'] = round(stage_pos.apply(
                #             lambda row: 1 if row[0] >= threshold else 0, axis=1).sum() / len(stage_pos), 3)
                #     else:
                #         line[spec][f'sens-{stage}'] = 'N/A'
                if include_aa:
                    line[spec]['sens-AA'] = round(aa_data.apply(
                        lambda row: 1 if row['target'] == 1 and row[0] >= threshold else 0, axis=1).sum() /
                        aa_data['target'].sum(), 3)
                else:
                    line[spec]['sens-AA'] = 'N/A'
            if 0 in unique_targets:
                neg_samples = data[data['target'] == 0]
                line[spec]['spec'] = round(neg_samples.apply(
                    lambda row: 1 if row[0] < threshold else 0, axis=1).sum() / len(neg_samples), 3)
            else:
                line[spec]['spec'] = 'N/A'

        results[t_type] = line

    # if plot_auc and has_both_classes:
    #     plt.legend(loc='lower right')
    #     if save_path:
    #         plt.savefig(save_path)  # 保存到文件
    #         print(f"ROC curve saved to {save_path}")
    #     else:
    #         plt.show()  # 尝试显示图形（可能有 GUI 或无效果）

    return results

def save_prediction(all_results, filename):
    # 为每个DataFrame添加对应的key列
    dfs = []
    for key, df in all_results.items():
        if isinstance(df, pd.Series):
            df = df.to_frame(0)
        df = df.copy()  # 避免修改原始DataFrame
        df['source_key'] = key  # 添加新列存储key
        dfs.append(df)

    # 合并所有DataFrame并保存
    pd.concat(dfs, axis=0).to_csv(filename, index=True, header=True, float_format="%.8f")


def generate_reg_report(t, info):
    """
    Generate performance analysis report for regression models

    Parameters:
    t (pd.DataFrame): DataFrame with predictions, index as sample IDs, each column is a model's predictions
    info (pd.DataFrame): DataFrame containing true target values, must include 'target' column, index as sample IDs

    Returns:
    pd.DataFrame: Performance metrics DataFrame for each model
    """
    # Initialize result dictionary
    results = {}

    # Iterate through each model
    for model_name in t.columns:
        # Extract predictions
        y_pred = t[model_name]
        # Ensure aligned indices
        common_idx = y_pred.index.intersection(info.index)
        if len(common_idx) == 0:
            print(f"Warning: No common sample IDs for model '{model_name}'")
            continue

        y_true = info.loc[common_idx, 'target']
        y_pred = y_pred.loc[common_idx]

        # Calculate core performance metrics
        metrics = {
            'Num_Samples': len(y_true),
            'MSE': mean_squared_error(y_true, y_pred),
            'RMSE': np.sqrt(mean_squared_error(y_true, y_pred)),
            'MAE': mean_absolute_error(y_true, y_pred),
            'R2': r2_score(y_true, y_pred),
        }

        # Calculate MAPE with zero division handling
        try:
            metrics['MAPE'] = mean_absolute_percentage_error(y_true, y_pred) * 100
        except Exception:
            abs_pct_errors = np.abs((y_true - y_pred) / y_true)
            abs_pct_errors = abs_pct_errors[np.isfinite(abs_pct_errors)]
            metrics['MAPE'] = np.mean(abs_pct_errors) * 100

        # Calculate correlation metrics
        try:
            pearson_corr, pearson_p = pearsonr(y_true, y_pred)
            metrics['Pearson_Corr'] = pearson_corr
        except Exception as e:
            metrics['Pearson_Corr'] = np.nan
            print(f"Pearson correlation error for '{model_name}': {str(e)}")

        try:
            spearman_corr, _ = spearmanr(y_true, y_pred)
            metrics['Spearman_Corr'] = spearman_corr
        except Exception as e:
            metrics['Spearman_Corr'] = np.nan
            print(f"Spearman correlation error for '{model_name}': {str(e)}")

        # Calculate residual statistics
        residuals = y_true - y_pred
        metrics['Residual_Range'] = f"{np.min(residuals):.4f} - {np.max(residuals):.4f}"
        metrics['Med_Residual'] = np.median(residuals)

        # Add model results
        results[model_name] = metrics

    # Convert to DataFrame
    report_df = pd.DataFrame(results).T

    # Define final metric order
    final_metrics = [
        'Num_Samples',
        'MSE', 'RMSE', 'MAE', 'MAPE',
        'R2',
        'Pearson_Corr', 'Spearman_Corr',
        'Residual_Range', 'Med_Residual'
    ]

    # Filter and reorder columns
    return report_df[[col for col in final_metrics if col in report_df.columns]].round(4)





def plot_age_prediction_comparison(true_age, predicted_age, save_path="age_prediction_comparison.png",
                                   dpi=300, figsize=(15, 10)):
    import seaborn as sns
    import matplotlib.pyplot as plt
    from sklearn.metrics import mean_absolute_error, r2_score
    from matplotlib.gridspec import GridSpec
    import os
    """
    绘制拟合年龄与真实年龄的对比分析图（IEEE论文风格）

    参数:
        true_age (array-like): 真实年龄数组
        predicted_age (array-like): 预测年龄数组
        save_path (str): 图片保存路径
        dpi (int): 输出图片分辨率
        figsize (tuple): 图像大小(宽,高)
    """
    # IEEE推荐配色方案
    ieee_colors = {
        'blue': '#006BA4',
        'red': '#FF800E',
        'green': '#ABABAB',
        'yellow': '#595959',
        'cyan': '#5F9ED1',
        'purple': '#C85200'
    }

    # 计算统计指标和残差
    residuals = true_age - predicted_age
    mae = mean_absolute_error(true_age, predicted_age)
    r2 = r2_score(true_age, predicted_age)
    pearson = np.corrcoef(true_age, predicted_age)[0, 1]
    # 创建年龄段分组
    age_bins = [20, 30, 40, 50, 60, 70, 80, 90, 100]
    age_labels = ['21-30', '31-40', '41-50',
                  '51-60', '61-70', '71-80', '81-90', '91-100']
    true_age_group = pd.cut(true_age, bins=age_bins, labels=age_labels)

    # 创建画布和网格布局
    plt.figure(figsize=figsize)
    gs = GridSpec(2, 3, figure=plt.gcf())  # 2行3列

    # ========== 子图1: 散点图与对角线 ==========
    ax1 = plt.subplot(gs[0, 0])
    sns.scatterplot(x=true_age, y=predicted_age, alpha=0.7, color=ieee_colors['blue'], ax=ax1)
    ax1.plot([min(true_age), max(true_age)], [min(true_age), max(true_age)],
             '--', color=ieee_colors['red'], label='Perfect Prediction')
    ax1.set_xlabel('True Age (years)', fontsize=10)
    ax1.set_ylabel('Predicted Age (years)', fontsize=10)
    ax1.set_title(f'True vs Predicted Age\nMAE={mae:.2f} years, R²={r2:.2f} pearson={pearson:.4f}', fontsize=11)
    ax1.legend(fontsize=9)
    ax1.grid(True, linestyle='--', alpha=0.6)

    # ========== 子图2: 残差图 ==========
    ax2 = plt.subplot(gs[0, 1])
    sns.scatterplot(x=predicted_age, y=residuals, alpha=0.7, color=ieee_colors['blue'], ax=ax2)
    ax2.axhline(y=0, color=ieee_colors['red'], linestyle='--')
    ax2.set_xlabel('Predicted Age (years)', fontsize=10)
    ax2.set_ylabel('Residuals (True - Predicted)', fontsize=10)
    ax2.set_title('Residual Plot', fontsize=11)
    ax2.grid(True, linestyle='--', alpha=0.6)

    # ========== 子图3: 误差分布直方图 ==========
    ax3 = plt.subplot(gs[0, 2])
    hist = sns.histplot(residuals, bins=30, kde=True,
                       color=ieee_colors['blue'],
                       ax=ax3)
    # 单独设置KDE曲线颜色
    if len(ax3.lines) > 0:
        ax3.lines[0].set_color(ieee_colors['red'])
    ax3.axvline(x=0, color=ieee_colors['red'], linestyle='--')
    ax3.set_xlabel('Prediction Error (years)', fontsize=10)
    ax3.set_ylabel('Frequency', fontsize=10)
    ax3.set_title('Distribution of Prediction Errors', fontsize=11)
    ax3.grid(True, linestyle='--', alpha=0.6)
    # ========== 子图4: 分年龄段箱线图 ==========
    ax4 = plt.subplot(gs[1, 0])
    sns.boxplot(x=true_age_group, y=residuals, color=ieee_colors['blue'],
                flierprops={'marker': 'o', 'markersize': 4}, ax=ax4)
    ax4.axhline(y=0, color=ieee_colors['red'], linestyle='--')
    ax4.set_xlabel('True Age Group (years)', fontsize=10)
    ax4.set_ylabel('Prediction Error (years)', fontsize=10)
    ax4.set_title('Error Distribution by Age Group', fontsize=11)
    ax4.tick_params(axis='x', rotation=45)
    ax4.grid(True, linestyle='--', alpha=0.6)

    # ========== 子图5: 双变量核密度图 ==========
    ax5 = plt.subplot(gs[1, 1])
    sns.kdeplot(x=true_age, y=predicted_age, cmap="Blues",
                levels=5, fill=True, alpha=0.6, ax=ax5)
    ax5.plot([min(true_age), max(true_age)], [min(true_age), max(true_age)],
             '--', color=ieee_colors['red'], label='Perfect Prediction')
    ax5.set_xlabel('True Age (years)', fontsize=10)
    ax5.set_ylabel('Predicted Age (years)', fontsize=10)
    ax5.set_title('Joint Distribution Density', fontsize=11)
    ax5.legend(fontsize=9)
    ax5.grid(True, linestyle='--', alpha=0.6)

    # ========== 子图6: 误差绝对值分布 ==========
    ax6 = plt.subplot(gs[1, 2])
    abs_errors = np.abs(residuals)
    sns.histplot(abs_errors, bins=30, kde=True,
                 color=ieee_colors['blue'], ax=ax6)
    ax6.axvline(x=mae, color=ieee_colors['red'], linestyle='--',
                label=f'MAE = {mae:.2f} years')
    ax6.set_xlabel('Absolute Prediction Error (years)', fontsize=10)
    ax6.set_ylabel('Frequency', fontsize=10)
    ax6.set_title('Absolute Error Distribution', fontsize=11)
    ax6.legend(fontsize=9)
    ax6.grid(True, linestyle='--', alpha=0.6)

    # 调整布局和保存
    plt.tight_layout()

    # 确保目录存在
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.savefig(save_path, dpi=dpi, bbox_inches='tight')
    plt.close()

    print(f"可视化图表已保存至: {save_path}")
