# pipeline 参数
SAMPLE_CONFIGS = {
    'test_percent': 0.3,
    'stratify_labels': ['stage'], # 可以是['stage'] ['stage', 'gender'] ['target', 'gender']这种
}

# 模型参数
MODEL_PARAMS = {
    'n': 1000,
    'n_pcas': 90,
    'n_feas': 5,
    'n_skip': 0,
    'smote_random_state': 1234,
    'rf_params': {
        'class_weight':'balanced', 'random_state': 1234,
    },
    'xgb_params': {
        'objective': 'binary:logistic',
        'eval_metric': 'logloss',
        'learning_rate': 0.1,
        'n_estimators': 100,
        'max_depth': 3,
        'subsample': 0.6,
        'min_child_weight': 1,
        'colsample_bytree': 0.8,
        'random_state': 1234,
        'n_jobs': 8
    },
    'catboost_params': {
        'thread_count': 24,
        'random_state': 1234, 'verbose': False, 'depth': 8, 'grow_policy': 'SymmetricTree',
                        'iterations': 500, 'l2_leaf_reg': 5, 'learning_rate': 0.1,
    },
    'pca_params': {
        'svd_solver': "full"
    },
    'lr_params': {
        'class_weight': 'balanced',
        'C': 1,
        'penalty': 'l2',
        'solver': 'liblinear',
        'random_state': 1234,

    },
    'sgd_params': {
        'loss': 'log_loss',          # 逻辑回归损失（输出概率）
        'penalty': 'elasticnet',     # 结合L1/L2正则化
        'alpha': 0.001,             # 正则化强度
        'l1_ratio': 0.5,            # L1/L2混合比例（0.5表示各一半）
        'max_iter': 2000,           # 迭代次数
        'tol': 1e-4,                # 早停阈值
        'learning_rate': 'optimal', # 自适应学习率
        'early_stopping': True,     # 启用早停
        'validation_fraction': 0.1, # 10%数据作验证集
        'random_state': 42          # 随机种子
    }
}
