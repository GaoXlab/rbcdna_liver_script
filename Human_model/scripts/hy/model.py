import os

import joblib
import numpy as np
import pandas as pd
from imblearn.pipeline import Pipeline as ImbPipeline
from sklearn import set_config
from sklearn.base import clone
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import VotingClassifier
from sklearn.linear_model import LogisticRegression, SGDClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

from .Estimator import LassoFeatureSelector, ElasticNetFeatureSelector, PCABasedFeatureCombiner

set_config(transform_output="pandas")


def run_model(models, X_test ):
    y_probas = pd.DataFrame()
    for model_type in models:
        model = models[model_type]
        #
        X_test_aligned = X_test[model.fitted_features_]
        #
        if model_type != 'nn':
            y_proba = model.predict_proba(X_test_aligned)[:, 1]
        else:
            # 使用模型预测
            y_proba = model.predict(X_test_aligned)
            # 处理预测结果
            y_proba = y_proba.flatten()
        y_probas[model_type] = pd.Series(y_proba, index=X_test.index)

    return y_probas


def build_pipeline(model_type='xgb', model_params=None):
    # """构建完整的预处理+模型管道"""
    # 初始化转换器
    if model_params is None:
        model_params = {}

    if model_type == 'xgb':
        return ImbPipeline([
            # ('top n selector', top_n_selector),
            # ('RobustScaler', StandardScaler()),
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('lasso_select', LassoFeatureSelector(cv=5, random_state=1234)),
            # ('els_select', ElasticNetFeatureSelector(cv=5, random_state=1234)),
            # ('feature_selector', XGB_SHAP_FeatureSelector(
            #     task='classification',
            #     n_splits=5,
            #     n_repeats=10,
            #     importance_threshold='90%',
            #     random_state=1234,
            #     verbose=True,
            #     xgb_params=model_params['xgb_params']
            #
            # )),
            ('classifier', XGBClassifier(**model_params['xgb_params']))
            # ('clf', ImbPipeline([
            #     ('smote', SMOTE(random_state=1234)),
            #     ('classifier', XGBClassifier(**model_params['xgb_params']))
            # ]))
        ])
    elif model_type == 'lr':
        return ImbPipeline([
            # ('top n selector', top_n_selector),
            # ('RobustScaler', StandardScaler()),
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            # ('lasso_select', LassoFeatureSelector(cv=5, random_state=1234)),
            # ('els_select', ElasticNetFeatureSelector(cv=5, random_state=1234)),
            # ('feature_selector', XGB_SHAP_FeatureSelector(
            #     task='classification',
            #     n_splits=5,
            #     n_repeats=10,
            #     importance_threshold='90%',
            #     random_state=1234,
            #     verbose=True,
            #     xgb_params=model_params['xgb_params']
            #
            # )),
            ('classifier', LogisticRegression(**model_params['lr_params']))
        ])
    elif model_type == 'lda':
        return ImbPipeline([
            # ('top n selector', top_n_selector),
            # ('RobustScaler', StandardScaler()),
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('lasso_select', LassoFeatureSelector(cv=5, random_state=1234)),
            # ('smote', SMOTE(random_state=1234)),
            ('classifier', LinearDiscriminantAnalysis())
        ])
    elif model_type == 'sgd':
        return ImbPipeline([
            # ('top n selector', top_n_selector),
            # ('RobustScaler', StandardScaler()),
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            # ('lasso_select', LassoFeatureSelector(cv=5, random_state=1234)),
            # ('smote', SMOTE(random_state=1234)),
            ('RobustScaler', StandardScaler()),

            ('classifier', SGDClassifier(
                loss='log_loss',  # 逻辑回归损失（输出概率）
                penalty='elasticnet',  # 结合L1/L2正则化
                alpha=0.001,  # 正则化强度
                l1_ratio=0.5,  # L1/L2混合比例（0.5表示各一半）
                max_iter=2000,  # 迭代次数
                tol=1e-4,  # 早停阈值
                learning_rate='optimal',  # 自适应学习率
                early_stopping=True,  # 启用早停
                validation_fraction=0.1,  # 10%数据作验证集
                random_state=42  # 随机种子
            ))
        ])
    elif model_type == 'vote':
        models = [
            ('xgb', XGBClassifier(**model_params['xgb_params'])),
            ('lr', LogisticRegression(**model_params['lr_params'])),
            ('lda', LinearDiscriminantAnalysis()),
        ]

        return ImbPipeline([
            # ('top n selector', top_n_selector),
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('lasso_select', LassoFeatureSelector(cv=5, random_state=1234)),
            # ('els_select', ElasticNetFeatureSelector(cv=5, random_state=1234)),
            # ('feature_selector', XGB_SHAP_FeatureSelector(
            #     task='classification',
            #     n_splits=5,
            #     n_repeats=10,
            #     importance_threshold='90%',
            #     random_state=1234,
            #     verbose=True,
            #     xgb_params=model_params['xgb_params']
            #
            # )),
            ('ensemble', VotingClassifier(
                estimators=models,
                voting='soft',  # 'hard' 或 'soft'
                n_jobs=-1
            ))
        ])
    elif model_type == 'mixed_1':
        xgb = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('lasso_select', ElasticNetFeatureSelector(cv=5, random_state=1234)),
            ('classifier', XGBClassifier(**model_params['xgb_params']))
        ])
        lr = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('classifier', LogisticRegression(**model_params['lr_params']))
        ])
        lda = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('classifier', LinearDiscriminantAnalysis())
        ])
        models = [
            ('xgb', xgb),
            ('lr', lr),
            ('lda', lda),
        ]
        return Pipeline([
            ('ensemble', VotingClassifier(
                estimators=models,
                voting='soft',  # 'hard' 或 'soft'
                n_jobs=-1
            ))
        ])
    elif model_type == 'mixed_2':
        xgb = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('lasso_select', LassoFeatureSelector(cv=5, random_state=1234)),
            ('classifier', XGBClassifier(**model_params['xgb_params']))
        ])
        lr = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('classifier', LogisticRegression(**model_params['lr_params']))
        ])
        models = [
            ('xgb', xgb),
            ('lr', lr),
        ]
        return Pipeline([
            ('ensemble', VotingClassifier(
                estimators=models,
                voting='soft',  # 'hard' 或 'soft'
                n_jobs=-1
            ))
        ])
    elif model_type == 'mixed_3':
        xgb = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('lasso_select', ElasticNetFeatureSelector(cv=5, random_state=1234)),
            ('classifier', XGBClassifier(**model_params['xgb_params']))
        ])
        lr = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('classifier', LogisticRegression(**model_params['lr_params']))
        ])
        sgd = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('RobustScaler', StandardScaler()),
            ('classifier', SGDClassifier(
                loss='log_loss',  # 逻辑回归损失（输出概率）
                penalty='elasticnet',  # 结合L1/L2正则化
                alpha=0.001,  # 正则化强度
                l1_ratio=0.5,  # L1/L2混合比例（0.5表示各一半）
                max_iter=2000,  # 迭代次数
                tol=1e-4,  # 早停阈值
                learning_rate='optimal',  # 自适应学习率
                early_stopping=True,  # 启用早停
                validation_fraction=0.1,  # 10%数据作验证集
                random_state=42  # 随机种子
            ))
        ])
        models = [
            ('xgb', xgb),
            ('lr', lr),
            ('lda', sgd),
        ]
        return Pipeline([
            ('ensemble', VotingClassifier(
                estimators=models,
                voting='soft',  # 'hard' 或 'soft'
                n_jobs=-1
            ))
        ])
    elif model_type == 'mixed_4':
        sgd = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('RobustScaler', StandardScaler()),

            ('classifier', SGDClassifier(
                loss='log_loss',  # 逻辑回归损失（输出概率）
                penalty='elasticnet',  # 结合L1/L2正则化
                alpha=0.001,  # 正则化强度
                l1_ratio=0.5,  # L1/L2混合比例（0.5表示各一半）
                max_iter=2000,  # 迭代次数
                tol=1e-4,  # 早停阈值
                learning_rate='optimal',  # 自适应学习率
                early_stopping=True,  # 启用早停
                validation_fraction=0.1,  # 10%数据作验证集
                random_state=42  # 随机种子
            ))
        ])
        lr = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('classifier', LogisticRegression(**model_params['lr_params']))
        ])
        lda = ImbPipeline([
            ('feature_combiner', PCABasedFeatureCombiner(model_params['n_pcas'], model_params['n_feas'])),
            ('classifier', LinearDiscriminantAnalysis())
        ])
        models = [
            ('sgd', sgd),
            ('lr', lr),
            ('lda', lda),
        ]
        return Pipeline([
            ('ensemble', VotingClassifier(
                estimators=models,
                voting='soft',  # 'hard' 或 'soft'
                n_jobs=-1
            ))
        ])


def train_model(X: pd.DataFrame, y: pd.Series, cv_splits=5, model_params=None):
    """执行交叉验证训练并保存模型"""
    model_types = ['xgb', 'lr']

    oof_predictions = {}
    models = {}

    for mt in model_types:
        pipe = build_pipeline(mt, model_params)
        # 交叉验证预测
        pipe, oof_proba = run_cv_pipeline_ext(pipe, X, y, cv_splits, model_params)
        models[mt] = pipe
        oof_predictions[mt] = oof_proba

    filtered_probas = {
        k: v
        for k, v in oof_predictions.items()
        if k != 'vote' and not k.startswith('mix')
    }
    combined_oof = np.mean(list(filtered_probas.values()), axis=0)
    combined_oof = pd.DataFrame(combined_oof, index=X.index)
    oof_predictions['mean'] = combined_oof
    return models, oof_predictions


def train_pipelines(pipelines, X, y: pd.Series, cv_splits=5, model_params=None, is_regression=False, oof_test=None):
    oof_predictions = {}
    models = {}
    for mt in pipelines:
        print(mt)
        # 检查是否是 pipeline builder（即是否有 build 方法）
        if hasattr(pipelines[mt], 'build'):
            pipe = pipelines[mt].build()  # 只有 pipeline builder 才调用 build()
        else:
            pipe = pipelines[mt]  # 直接使用已有的 pipeline
        pipe, oof_proba = run_cv_pipeline_ext(pipe, X, y, cv_splits, model_params, is_regression=is_regression, oof_test=oof_test)
        models[mt] = pipe
        oof_predictions[mt] = oof_proba
    return models, oof_predictions

def train_pipeline(pipeline, X, y: pd.Series, cv_splits=5, model_params=None, oof_test=None):

    if hasattr(pipeline, 'build'):
        pipe = pipeline.build()  # 只有 pipeline builder 才调用 build()
    else:
        pipe = pipeline

    pipe, oof_proba = run_cv_pipeline_ext(pipe, X, y, cv_splits, model_params, False, oof_test)
    return pipe, oof_proba

def train_pipelines_without_cv(pipelines, X, y: pd.Series, model_params=None):
    models = {}
    for mt in pipelines:
        print(mt)
        # 检查是否是 pipeline builder（即是否有 build 方法）
        if hasattr(pipelines[mt], 'build'):
            pipe = pipelines[mt].build()  # 只有 pipeline builder 才调用 build()
        else:
            pipe = pipelines[mt]  # 直接使用已有的 pipeline
        pipe.fit(X, y)
        pipe.fitted_features_ = X.columns.tolist()
        models[mt] = pipe
    return models

def run_cv_pipeline(pipeline, X: pd.DataFrame, y: pd.Series, cv_splits=5, model_params=None, is_regression=False):
    if model_params is None:
        model_params = {}
    oof_predictions = {}
    if is_regression:
        cv = KFold(n_splits=cv_splits, shuffle=True, random_state=model_params.get('random_state', 1234))
    else:
        cv = StratifiedKFold(n_splits=cv_splits, shuffle=True, random_state=model_params['smote_random_state'])
    pipe = pipeline
    # 交叉验证预测
    if is_regression:
        oof_proba = cross_val_predict(
            pipe, X, y, cv=cv, method='predict', n_jobs=5
        )
    else:
        oof_proba = cross_val_predict(
            pipe, X, y, cv=cv, method='predict_proba', n_jobs=5
        )[:, 1]
    oof_predictions = pd.DataFrame(oof_proba, index=X.index)

    pipe.fit(X, y)
    pipe.fitted_features_ = X.columns.tolist()

    return pipe, oof_predictions


def run_cv_pipeline_ext(pipeline, X: pd.DataFrame, y: pd.Series, cv_splits=5, model_params=None, is_regression=False, oof_test=None):
    if model_params is None:
        model_params = {}
    
    cv = StratifiedKFold(n_splits=cv_splits, shuffle=True, random_state=model_params['smote_random_state'])
    pipe = pipeline
    
    # 存储训练集的OOF预测
    oof_proba = np.zeros(len(X))
    test_predictions = []
    fold_models = []
    
    for fold, (train_idx, val_idx) in enumerate(cv.split(X, y)):
        # 训练当前fold的模型
        X_train, X_val = X.iloc[train_idx], X.iloc[val_idx]
        y_train, y_val = y.iloc[train_idx], y.iloc[val_idx]
        
        fold_pipe = clone(pipe)
        fold_pipe.fit(X_train, y_train)
        fold_models.append(fold_pipe)
        
        # OOF预测
        if is_regression:
            oof_proba[val_idx] = fold_pipe.predict(X_val)[:, 1]
        else:
            oof_proba[val_idx] = fold_pipe.predict_proba(X_val)[:, 1]
        
        # 测试集预测
        if oof_test is not None and len(oof_test) > 0:
            if is_regression:
                test_pred = fold_pipe.predict(oof_test)[:, 1]
            else:
                test_pred = fold_pipe.predict_proba(oof_test)[:, 1]
            test_predictions.append(test_pred)
    
    # 创建基础结果DataFrame
    oof_predictions = pd.DataFrame(oof_proba, index=X.index, columns=[0])
    
    # 添加测试集预测
    if oof_test is not None and test_predictions:
        # 计算测试集预测的平均值
        test_pred_mean = np.mean(test_predictions, axis=0)
        test_pred_df = pd.DataFrame(test_pred_mean, index=oof_test.index, columns=[0])
        
        # 合并结果
        final_predictions = pd.concat([oof_predictions, test_pred_df], axis=0)
    else:
        final_predictions = oof_predictions
    
    pipe.fit(X, y)
    pipe.fitted_features_ = X.columns.tolist()
    pipe.fold_models_ = fold_models
    
    return pipe, final_predictions

def save_model(models, cutoffs, location, name):
    results = {
        "models": models,
        "cutoffs": cutoffs
    }
    joblib.dump(results, os.path.join(location, f"model.{name}.pkl"))
    return None


def load_model(location, name):
    saved_model = joblib.load(os.path.join(location, f"model.{name}.pkl"))
    return saved_model['models'], saved_model['cutoffs']

