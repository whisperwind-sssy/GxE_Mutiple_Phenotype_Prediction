import pandas as pd
import numpy as np
import time

start_time = time.time()
print("=== 开始处理小麦HapMap数据 ===")

# 步骤1: 快速读取文件头获取列名
print("读取文件头...")
with open("F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.txt", "r") as f:
    header = f.readline().strip().split("\t")

# 步骤2: 识别样本列 (GID开头的列)
print("识别样本列...")
sample_cols = [col for col in header if col.startswith('GID')]
fixed_cols = ['rs#', 'alleles', 'chrom', 'pos', 'strand', 'assembly#', 'QCcode']

print(f"发现 {len(sample_cols)} 个样本列 | 固定列: {fixed_cols}")


# 步骤3: 定义转换函数
def convert_genotype(gt, ref, alt):
    """转换IUPAC基因型到0/1/2编码"""
    gt = str(gt).upper()

    # 纯合REF处理
    if gt == ref:
        return 0

    # 纯合ALT处理
    if gt == alt:
        return 2

    # 杂合处理
    het_codes = {
        'R': ['A', 'G'],
        'Y': ['C', 'T'],
        'S': ['G', 'C'],
        'W': ['A', 'T'],
        'K': ['G', 'T'],
        'M': ['A', 'C']
    }

    # 标准杂合检查
    if gt in het_codes:
        het_alleles = het_codes[gt]
        # 验证是否为预期的杂合组合
        if sorted([ref, alt]) == sorted(het_alleles):
            return 1

    # 特殊杂合处理 (B/D/H/V)
    if gt in ['B', 'D', 'H', 'V']:
        return 1

    # 缺失数据
    if gt in ['N', '.', '-', '']:
        return -1

    return -1  # 未知基因型作为缺失


# 步骤4: 分批处理大型文件
chunksize = 2  # 每次处理10,000行
processed_rows = 0
results = []

print("开始处理数据块...")
for chunk in pd.read_csv("F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.txt",
                         sep="\t",
                         chunksize=chunksize,
                         low_memory=False):

    # 重命名列以避免重复
    chunk.columns = header

    # 提取参考和变异的等位基因
    alleles = chunk['alleles'].str.split('/', expand=True)
    chunk['REF'] = alleles[0]
    chunk['ALT'] = alleles[1]

    # 转换每个样本列
    for sample in sample_cols:
        sample_tim = time.time()
        chunk[sample] = chunk.apply(
            lambda row: convert_genotype(row[sample], row['REF'], row['ALT']),
            axis=1
        )
        sample_tim_end = time.time()
        print(f"样本 {sample} 转换完成, 耗时: {round(sample_tim_end - sample_tim, 2)} 秒")

    # 保留需要的列
    result_chunk = chunk[fixed_cols + sample_cols]
    results.append(result_chunk)
    processed_rows += len(chunk)
    print(f"已处理 {processed_rows} 行...")

# 步骤5: 合并并保存结果
print("合并结果...")
final_df = pd.concat(results, ignore_index=True)

# 添加转换元数据
final_df['conversion_date'] = pd.Timestamp.now().strftime('%Y-%m-%d')
final_df['original_file'] = "F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.txt"

print("保存为CSV文件...")
final_df.to_csv("converted_wheat_genotypes.csv", index=False)

end_time = time.time()
print(f"转换完成! 共处理 {len(final_df)} 个SNP")
print(f"总样本数: {len(sample_cols)}")
print(f"总耗时: {round(end_time - start_time, 2)} 秒")