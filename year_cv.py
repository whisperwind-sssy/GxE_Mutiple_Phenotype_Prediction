import pandas as pd
import os


def create_year_fold_mapping(input_file, output_file=None):
    """
    为年份创建从1开始的编码，并将结果保存为CV_yearfold列

    参数:
    input_file (str): 输入CSV文件路径
    output_file (str): 输出文件路径，如果为None则覆盖原文件
    """
    # 读取CSV文件
    df = pd.read_csv(input_file)

    # 检查是否存在year列
    if 'year_loc' not in df.columns:
        raise ValueError("CSV文件中不存在'year_loc'列")

    # 创建年份到编号的映射（从小到大排序）
    unique_years = sorted(df['year_loc'].unique())
    # unique_years = sorted(df['location'].unique())
    year_mapping = {year: idx + 1 for idx, year in enumerate(unique_years)}

    # 创建新的CV_yearfold列
    df['CV_yearlocfold'] = df['year_loc'].map(year_mapping)

    # 输出信息
    print(f"找到 {len(unique_years)} 个独特年份:")
    for year, fold in year_mapping.items():
        print(f"年份 {year} → 分组 {fold}")

    # 确定输出路径
    if output_file is None:
        output_file = input_file
        print(f"\n将结果保存到原文件: {output_file}")
    else:
        print(f"\n将结果保存到新文件: {output_file}")

    # 保存结果
    df.to_csv(output_file, index=False)
    print("操作完成!")

    return df


if __name__ == "__main__":
    # 文件路径配置
    input_csv = "data/PHENO_15.csv"

    # 创建备份文件路径
    base_name, ext = os.path.splitext(input_csv)
    backup_csv = f"{base_name}_backup{ext}"

    # 备份原始文件
    if os.path.exists(input_csv):
        import shutil

        shutil.copyfile(input_csv, backup_csv)
        print(f"已创建备份文件: {backup_csv}")

    # 执行年份分组映射
    create_year_fold_mapping(input_csv)