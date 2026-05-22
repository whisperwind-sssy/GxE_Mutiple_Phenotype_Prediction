import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

# 检查当前字体设置
print("当前字体家族:", plt.rcParams['font.family'])
print("当前无衬线字体:", plt.rcParams['font.sans-serif'])

# 列出所有可用字体
fonts = [f.name for f in fm.fontManager.ttflist]
print("\n可用字体示例:", sorted(set(fonts))[:10])  # 显示前10个

# 测试中文显示
plt.figure()
plt.text(0.5, 0.5, '中文测试', ha='center', fontsize=20)
plt.title('标题测试')
plt.show()