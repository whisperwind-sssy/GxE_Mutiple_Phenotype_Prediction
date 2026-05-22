import pandas as pd

# 读取 CSV 文件的一部分
chunksize = 10 ** 3  # 每次读取 1000000 行
for chunk in pd.read_csv('F_MAF0.01_Miss50_Het10-Merged.all.discover.lines.and.selection.candidates.vcf.imputed.CIMMYT.2022.hmp.csv', chunksize=chunksize):
    # 在这里处理数据
    print(chunk)  # 这里可以替换为你的处理逻辑