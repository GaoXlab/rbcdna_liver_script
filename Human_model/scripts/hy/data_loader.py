import pandas as pd
from pathlib import Path


def load_normalized_data(file_path: str, model_type: str) -> pd.DataFrame:
    """加载预处理后的标准化数据"""
    return load_normalized_tab_file(Path(file_path) / f"all.{model_type}.tab")

def load_normalized_tab_file(file_path) -> pd.DataFrame:
    """加载预处理后的标准化数据"""
    cpm_file = file_path
    df = pd.read_csv(cpm_file, sep='\t', header=0, dtype={'#chr': str, 'start': int, 'end': int})
    df.columns = df.columns.str.replace(r"\.uniq\.nodup\.bam|'", "", regex=True)
    df.columns = df.columns.str.replace(".mm10", "", regex=False)
    df.index = df.apply(lambda row: f"chr{str(int(row['#chr']))}:{str(int(row['start']))}-{str(int(row['end']))}",
                        axis=1).tolist()
    normalized_df = df.drop(columns=['#chr', 'start', 'end']).T
    return normalized_df
def load_sample_info(path: str, model_type: str) -> pd.DataFrame:
    """加载样本信息表"""
    sample_info = read_sample_info(Path(path) / f'sampleinfo.{model_type}.txt')
    return sample_info



def read_sample_info(path):
    """Read sample metadata, with the sample identifier in the first column."""
    sample_info = pd.read_csv(path, sep='\t', index_col=0, converters={0: str})
    sample_info.index.name = 'Sample'
    return sample_info


def load_cohorts(path: str, model_type: str):
    discovery = load_separate_cohorts(path, model_type, 'trn')
    test = load_separate_cohorts(path, model_type, 'test')
    ind_test = load_separate_cohorts(path, model_type, 'ind')
    return discovery, test, ind_test

def load_separate_cohorts(path: str, model_type: str, cohort_type: str):
    # check if the file exists
    file_path = Path(path) / f"{model_type}.{cohort_type}.ids.txt"
    if not file_path.exists():
        return None
    return pd.read_csv(f"{path}/{model_type}.{cohort_type}.ids.txt", header=None, names=['Sample'], sep=',', usecols=[0],
                       dtype={'Sample': str}).set_index('Sample')
def load_ids_file(path: str):
    """加载ID文件"""
    return pd.read_csv(path, header=None, names=['Sample'], sep=',', usecols=[0],
                       dtype={'Sample': str}).set_index('Sample')
def load_yxy_ids_file(path: str):
    """加载YXY ID文件"""
    return read_sample_info(path)