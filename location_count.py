import pandas as pd


def count_unique_locations(filename):
    """
    统计CSV文件中location列的唯一值数量和每个值的重复次数

    参数:
    filename (str): CSV文件路径

    返回:
    tuple: (唯一地点数量, 包含地点重复次数的字典)
    """
    # 读取CSV文件（自动处理各种编码和分隔符）
    try:
        df = pd.read_csv(filename)
    except FileNotFoundError:
        print(f"错误：文件 {filename} 未找到")
        exit(1)

    # 检查是否存在location列
    if 'location' not in df.columns:
        print("错误：CSV文件中不存在'location'列")
        exit(1)

    # 统计不重复地点数量
    unique_count = df['location'].nunique()

    # 计算每个地点重复次数
    location_counts = df['location'].value_counts().to_dict()

    return unique_count, location_counts


# 主程序
if __name__ == "__main__":
    input_file = "data/South_PHENO.csv"

    # 执行统计
    total_unique, counts_dict = count_unique_locations(input_file)

    # 打印结果
    print(f"不重复地点总数: {total_unique}")
    print("\n每个地点出现次数:")
    for location, count in counts_dict.items():
        print(f"{location}: {count}")