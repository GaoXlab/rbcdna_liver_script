"""Predict a named cohort with saved common_pipeline models.

Adapted from ForManu_gc_ASCO/working_dir_final/script/step3_test.py.
The saved classifiers, feature names and cutoffs are used without refitting.
"""
import argparse
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from hy.Estimator import BedFeatureSelector
from hy.data_loader import load_normalized_tab_file, load_separate_cohorts, read_sample_info
from hy.evaluate import generate_report, save_prediction, save_report
from hy.model import load_model, run_model


def relative_to_working_dir(value, working_dir):
    path = Path(value)
    return path if path.is_absolute() else working_dir / path


def main(args):
    working_dir = Path(args.working_dir).resolve()
    model_data_dir = working_dir / 'modelData'
    model_dir = relative_to_working_dir(args.model_dir, working_dir) if args.model_dir else working_dir / 'results/4_Classification'
    models, cutoffs = load_model(str(model_dir), args.model_name or args.exp_name)
    if not isinstance(models, dict) or not models:
        raise ValueError('Saved common_pipeline model must contain a nonempty models dictionary')
    if not cutoffs:
        raise ValueError('Saved model has no frozen cutoffs; do not derive them from the evaluation cohort')
    if any(not np.isfinite(float(c['threshold'])) for c in cutoffs.values()):
        raise ValueError('Saved model cutoffs must be finite')

    feature_sets = []
    for name, model in models.items():
        features = list(getattr(model, 'fitted_features_', []))
        if not features or len(features) != len(set(features)):
            raise ValueError(f'Model {name} has missing or duplicated fitted_features_')
        feature_sets.append(features)
    n_features = max(map(len, feature_sets))

    test = load_separate_cohorts(str(model_data_dir), args.exp_name, args.test_name)
    if test is None or len(test.index) == 0 or test.index.has_duplicates:
        raise ValueError(f'Missing, empty or duplicated cohort: {args.exp_name}.{args.test_name}.ids.txt')
    ids = test.index.tolist()
    if args.test_name in {'ind', 'indp'}:
        discovery = load_separate_cohorts(str(model_data_dir), args.exp_name, 'trn')
        testing = load_separate_cohorts(str(model_data_dir), args.exp_name, 'test')
        for label, cohort in [('TRN', discovery), ('TEST', testing)]:
            overlap = set(ids) & set(cohort.index) if cohort is not None else set()
            if overlap:
                raise ValueError(f'INDP overlaps {label}: {sorted(overlap)}')

    if args.sample_info:
        info_path = relative_to_working_dir(args.sample_info, working_dir)
    else:
        dedicated = model_data_dir / f'sampleinfo.{args.exp_name}_{args.test_name}.txt'
        info_path = dedicated if dedicated.is_file() else model_data_dir / f'sampleinfo.{args.exp_name}.txt'
    sample_info = read_sample_info(info_path)
    if sample_info.index.has_duplicates:
        raise ValueError(f'Duplicated Sample in {info_path}')
    missing_info = [sid for sid in ids if sid not in sample_info.index]
    if missing_info:
        raise ValueError(f'Sampleinfo is missing cohort IDs: {missing_info}')
    sample_info = sample_info.loc[ids]
    if not {'target', 'stage'} <= set(sample_info.columns):
        raise ValueError('Sampleinfo must contain target and stage')
    sample_info['target'] = pd.to_numeric(sample_info['target'], errors='raise')
    if not sample_info['target'].isin([0, 1]).all():
        raise ValueError('Every evaluation sample must have an explicit target=0 or target=1')

    data_exp = args.data_exp or args.exp_name
    tab_path = relative_to_working_dir(args.counts_tab, working_dir) if args.counts_tab else working_dir / data_exp / f'all.{data_exp}.tab'
    bed_path = relative_to_working_dir(args.bed_file, working_dir) if args.bed_file else working_dir / args.exp_name / f'all.{args.exp_name}.bed.out'
    normalized_counts = load_normalized_tab_file(tab_path)
    if normalized_counts.index.has_duplicates or normalized_counts.columns.has_duplicates:
        raise ValueError('Count matrix has duplicated sample IDs or feature coordinates')
    missing_samples = [sid for sid in ids if sid not in normalized_counts.index]
    if missing_samples:
        raise ValueError(f'Count matrix is missing cohort IDs: {missing_samples}. Supply --data-exp or --counts-tab; do not add INDP IDs to training inputs.')
    top_n_selector = BedFeatureSelector(bed_path=str(bed_path), top_n=n_features)
    normalized_counts = top_n_selector.fit_transform(normalized_counts.loc[ids])
    for name, features in zip(models, feature_sets):
        missing = [feature for feature in features if feature not in normalized_counts.columns]
        if missing:
            raise ValueError(f'Feature BED/count matrix does not match saved model {name}: {missing[:10]}')
    if not np.isfinite(normalized_counts.to_numpy()).all():
        raise ValueError('Selected count matrix contains non-finite values')

    # common_pipeline stores a dictionary of fitted classifiers, unlike the GC
    # script's single voting pipeline. Keep each component and average equally.
    separate_results = run_model(models, normalized_counts)
    if separate_results.index.tolist() != ids or not np.isfinite(separate_results.to_numpy()).all():
        raise ValueError('Prediction output has invalid sample alignment or values')
    if not separate_results.ge(0).all().all() or not separate_results.le(1).all().all():
        raise ValueError('Classifier scores must lie in [0, 1]')
    test_result = separate_results.mean(axis=1).to_frame(0).join(separate_results)
    test_result.index.name = 'Sample'
    report = generate_report({args.test_name: test_result}, sample_info, cutoffs)
    output_dir = relative_to_working_dir(args.output_dir, working_dir) if args.output_dir else working_dir / 'results/4_Classification'
    output_dir.mkdir(parents=True, exist_ok=True)
    prediction_path = output_dir / f'{args.exp_name}_prediction_{args.test_name}.csv'
    report_path = output_dir / f'{args.exp_name}_report_{args.test_name}.csv'
    save_prediction({args.test_name: test_result}, str(prediction_path))
    save_report(report, str(report_path))
    print(f'Models: {list(models)}; features: {n_features}; cohort: {args.test_name}; n={len(ids)}')
    print(f'Frozen cutoffs: {cutoffs}')
    print(f'Predictions: {prediction_path}')
    print(f'Report: {report_path}')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exp_name', help='Experiment name, e.g. hcc_final_rc_720_auc93')
    parser.add_argument('working_dir', help='Working directory')
    parser.add_argument('test_name', help='Cohort suffix in modelData/<exp_name>.<test_name>.ids.txt')
    parser.add_argument('--model-dir', help='Saved-model directory; default: results/4_Classification')
    parser.add_argument('--model-name', help='Name in model.<name>.pkl; default: exp_name')
    parser.add_argument('--data-exp', help='Count-matrix experiment; default: exp_name')
    parser.add_argument('--counts-tab', help='Explicit normalized .tab file; relative paths use working_dir')
    parser.add_argument('--bed-file', help='Training feature ranking BED; default: <exp_name>/all.<exp_name>.bed.out')
    parser.add_argument('--sample-info', help='Explicit sampleinfo file; default: cohort-specific sampleinfo, then experiment sampleinfo')
    parser.add_argument('--output-dir', help='Output directory; default: results/4_Classification')
    return parser.parse_args()


if __name__ == '__main__':
    start_time = datetime.now()
    main(parse_args())
    print(f'Elapsed: {datetime.now() - start_time}')
