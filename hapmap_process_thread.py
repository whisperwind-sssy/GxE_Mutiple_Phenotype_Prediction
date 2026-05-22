import pandas as pd
import numpy as np
import time
from concurrent.futures import ThreadPoolExecutor
import os

start_time = time.time()
print("=== 开始处理小麦HapMap数据 (分块处理前100列) ===")

# 步骤1: 快速读取文件头获取列名
print("读取文件头...")
with open("F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.txt",
          "r") as f:
    header = f.readline().strip().split("\t")

# 步骤2: 识别样本列 (GID开头的列)，只取前100列
print("识别样本列...")
all_sample_cols = [col for col in header if col.startswith('GID')]
sample_cols = all_sample_cols  # 仅取前100个样本列
fixed_cols = ['rs#', 'alleles', 'chrom', 'pos', 'strand', 'assembly#', 'QCcode']

print(f"仅处理前 {len(sample_cols)} 个样本列 | 固定列: {fixed_cols}")


# 步骤3: 简化的向量化转换函数
def convert_genotype_vectorized(genotypes, ref, alt):
    """
    简化的向量化基因型转换函数
    """
    # 创建结果数组 (初始化为缺失值)
    result = np.full_like(genotypes, -1, dtype=np.int8)

    # 将基因型转为大写
    gts_upper = np.char.upper(genotypes.astype(str))
    ref_upper = np.char.upper(ref.astype(str))
    alt_upper = np.char.upper(alt.astype(str))

    # 1. 处理纯合子
    hom_ref_mask = (gts_upper == ref_upper)
    hom_alt_mask = (gts_upper == alt_upper)

    # 2. 处理杂合子
    het_codes = ['R', 'Y', 'S', 'W', 'K', 'M', 'B', 'D', 'H', 'V']
    het_mask = np.isin(gts_upper, het_codes)

    # 应用转换规则
    result[hom_ref_mask] = 0
    result[hom_alt_mask] = 2
    result[het_mask] = 1

    return result


# 步骤4: 列处理函数 (用于并行化)
def process_column(chunk, col_name, ref, alt):
    """处理单个样本列"""
    col_data = chunk[col_name].values
    converted = convert_genotype_vectorized(col_data, ref, alt)
    return col_name, converted


# 步骤5: 分块处理文件
chunksize = 5000  # 调整块大小以提高效率
processed_rows = 0
results = []
threads = min(32, os.cpu_count() * 4)  # 使用32个线程或CPU核心数*4
total_columns = len(sample_cols)

print(f"开始分块处理文件 (块大小: {chunksize} 行, 并行线程数: {threads})...")
for chunk_idx, chunk in enumerate(pd.read_csv(
        "F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.txt",
        sep="\t",
        chunksize=chunksize,
        low_memory=False,
        na_values=['', '.', '-', 'N'],
        keep_default_na=False,
        dtype={col: str for col in sample_cols}  # 强制指定样本列为字符串类型
)):
    chunk_start = time.time()
    # 重命名列以避免重复
    chunk.columns = header

    # 只保留需要的列（固定列 + 前100个样本列）
    chunk = chunk[fixed_cols + sample_cols]

    # 提取参考和变异的等位基因
    alleles = chunk['alleles'].str.split('/', expand=True)
    ref = alleles[0].values
    alt = alleles[1].values

    # 并行处理样本列
    results_dict = {}

    with ThreadPoolExecutor(max_workers=threads) as executor:
        # 提交所有任务
        futures = [executor.submit(process_column, chunk, col, ref, alt) for col in sample_cols]

        # 收集结果
        for i, future in enumerate(futures):
            col_name, converted = future.result()
            results_dict[col_name] = converted

            # 每10列打印一次进度
            if (i + 1) % 10 == 0:
                print(f"块 {chunk_idx + 1} - 完成 {i + 1}/{total_columns} 列处理")

    # 更新chunk中的样本列
    for col in sample_cols:
        chunk[col] = results_dict[col]

    # 添加转换时间戳
    chunk['conversion_date'] = pd.Timestamp.now().strftime('%Y-%m-%d')
    chunk[
        'original_file'] = "F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.txt"

    results.append(chunk)
    processed_rows += len(chunk)

    chunk_time = time.time() - chunk_start
    rows_per_sec = len(chunk) / chunk_time if chunk_time > 0 else 0
    print(
        f"块 {chunk_idx + 1} 处理完成: {len(chunk)} 行, 耗时 {chunk_time:.1f} 秒, 速度 {rows_per_sec:.1f} 行/秒 | 累计行数: {processed_rows}")

# 步骤6: 合并并保存结果
print("合并处理结果...")
if results:
    final_df = pd.concat(results, ignore_index=True)
    print(f"合并完成! 总SNP数: {len(final_df)}")
else:
    print("没有处理任何数据")
    final_df = pd.DataFrame()

# 保存结果
print("保存为CSV文件...")
output_file = "converted_wheat_genotypes_samples.csv"
final_df.to_csv(output_file, index=False)

end_time = time.time()
total_time = end_time - start_time
print(f"转换完成! 结果已保存至: {output_file}")
print(f"共处理 {len(final_df)} 个SNP 和 {len(sample_cols)} 个样本")
print(f"总耗时: {round(total_time, 2)} 秒 ({total_time / 60:.2f} 分钟)")