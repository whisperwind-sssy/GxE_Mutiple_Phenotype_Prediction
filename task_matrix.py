import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ================= 配置区域 =================
# 将此处替换为你的Excel文件路径
file_path = 'task_relation_matrix.xlsx'

# 图片保存名称
output_image_name = 'phenotype_relationship_heatmap.png'

# 设置颜色主题 (推荐: 'Blues', 'Reds', 'Greens', 'YlGnBu', 'viridis')
color_theme = 'Blues'


# ===========================================

def plot_heatmap(file_path):
    try:
        # 1. 读取数据
        # 假设第一行是表头，第一列是索引（表型名称）
        df = pd.read_excel(file_path, index_col=0)

        # 检查数据是否读取成功
        print("数据预览:")
        print(df.head())

        # 2. 设置绘图风格
        sns.set_theme(style="white")
        plt.figure(figsize=(10, 8))  # 设置画布大小，根据表型数量适当调整

        # 3. 绘制热力图
        # annot=False: 核心参数，不显示具体数值
        # cmap: 颜色映射
        # square=True: 让每个单元格显示为正方形
        heatmap = sns.heatmap(df,
                              annot=False,  # 不显示数字
                              cmap=color_theme,  # 颜色越深数值越大
                              linewidths=0.5,  # 单元格之间的分割线宽度
                              linecolor='white',  # 分割线颜色
                              cbar_kws={'label': 'Influence Degree'})  # 图例标签

        # 4. 优化标签和标题
        plt.title('Multi-task Relationship Matrix', fontsize=16, pad=20)
        plt.xlabel('Phenotypes', fontsize=12)
        plt.ylabel('Phenotypes', fontsize=12)

        # 旋转x轴标签，防止重叠
        plt.xticks(rotation=45, ha='right')
        plt.yticks(rotation=0)

        # 5. 保存并显示
        plt.tight_layout()  # 自动调整布局防止被裁剪
        plt.savefig(output_image_name, dpi=300)  # dpi=300用于保存高清科研配图
        print(f"图表已生成并保存为: {output_image_name}")
        plt.show()

    except Exception as e:
        print(f"发生错误: {e}")
        print("建议检查：1. 文件路径是否正确 2. Excel格式是否为标准的矩阵格式")


if __name__ == "__main__":
    # 如果你没有实际文件，可以用下面这段代码生成一个模拟文件测试
    # import numpy as np
    # dummy_data = pd.DataFrame(np.random.rand(6,6),
    #                           columns=[f'Phenotype_{i}' for i in range(1,7)],
    #                           index=[f'Phenotype_{i}' for i in range(1,7)])
    # dummy_data.to_excel('task_relation_matrix.xlsx')

    plot_heatmap(file_path)