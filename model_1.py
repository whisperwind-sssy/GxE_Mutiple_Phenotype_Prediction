# ================================
# GE-SelectiveNet for SNP+ECOV
# 超高维基因型 + 环境特征表型预测 (回归)
# ================================

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, TensorDataset
import numpy as np
from sklearn.metrics import mean_squared_error, r2_score
from scipy.stats import pearsonr


# --------- 1. Sparse Feature Selector Module (SNP处理) ---------
class SparseFeatureSelector(nn.Module):
    def __init__(self, input_dim, hidden_dim):
        super().__init__()
        self.conv = nn.Conv1d(1, 1, kernel_size=32, stride=16)
        self.linear = nn.Linear((input_dim - 32) // 16 + 1, hidden_dim)

    def forward(self, x):
        x = x.unsqueeze(1)
        x = F.relu(self.conv(x)).squeeze(1)
        x = self.linear(x)
        return x


# --------- 2. CrossNetV2 Module (特征交叉) ---------
class CrossNetV2(nn.Module):
    def __init__(self, input_dim, num_layers=2):
        super().__init__()
        self.cross_layers = nn.ModuleList([
            nn.Linear(input_dim, input_dim) for _ in range(num_layers)
        ])

    def forward(self, x):
        x0 = x
        for layer in self.cross_layers:
            x = x0 * layer(x) + x
        return x


# --------- 3. GE-SelectiveNet 主体模型 ---------
class GESelectiveNet(nn.Module):
    def __init__(self, snp_input_dim, env_input_dim, hidden_dim=512, dropout=0.3):
        super().__init__()
        # SNP encoder
        self.snp_selector = SparseFeatureSelector(snp_input_dim, hidden_dim)
        # ENV encoder
        self.env_encoder = nn.Sequential(
            nn.Linear(env_input_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout)
        )
        # Feature Crossing
        self.cross_net = CrossNetV2(hidden_dim * 2, num_layers=2)
        # Fusion
        self.fusion = nn.Sequential(
            nn.Linear(hidden_dim * 2, hidden_dim),
            nn.ReLU(),
            nn.LayerNorm(hidden_dim),
            nn.Dropout(dropout)
        )
        # Shared representation
        self.shared = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim//2),
            nn.ReLU()
        )
        # Multi-Task Heads
        self.head = nn.Linear(hidden_dim//2, 3)

    def forward(self, snp, env):
        snp_feat = self.snp_selector(snp)
        env_feat = self.env_encoder(env)
        x = torch.cat([snp_feat, env_feat], dim=1)
        x = self.cross_net(x)
        x = self.fusion(x)
        shared_feat = self.shared(x)
        out = self.head(shared_feat)
        return out


# --------- 4. 训练函数 ---------
def train_model(model, train_loader, val_loader, num_epochs=100, lr=1e-3, device='cuda'):
    optimizer = torch.optim.Adam(model.parameters(), lr=lr)
    scheduler = torch.optim.lr_scheduler.StepLR(optimizer, step_size=30, gamma=0.5)
    criterion = nn.SmoothL1Loss()

    model.to(device)
    best_val_loss = float('inf')
    for epoch in range(num_epochs):
        model.train()
        for snp_batch, env_batch, label_batch in train_loader:
            snp_batch, env_batch, label_batch = snp_batch.to(device), env_batch.to(device), label_batch.to(device)
            optimizer.zero_grad()
            outputs = model(snp_batch, env_batch)
            loss = criterion(outputs, label_batch)
            loss.backward()
            optimizer.step()

        scheduler.step()

        # 验证
        val_loss = evaluate_model(model, val_loader, device)
        print(f"Epoch {epoch+1}: Val Loss: {val_loss:.5f}")

        if val_loss < best_val_loss:
            best_val_loss = val_loss
            torch.save(model.state_dict(), "best_model.pth")


# --------- 5. 验证/推理 ---------
def evaluate_model(model, data_loader, device='cuda'):
    model.eval()
    total_loss = 0
    criterion = nn.SmoothL1Loss()
    with torch.no_grad():
        for snp_batch, env_batch, label_batch in data_loader:
            snp_batch, env_batch, label_batch = snp_batch.to(device), env_batch.to(device), label_batch.to(device)
            outputs = model(snp_batch, env_batch)
            loss = criterion(outputs, label_batch)
            total_loss += loss.item() * snp_batch.size(0)
    return total_loss / len(data_loader.dataset)


def predict(model, data_loader, device='cuda'):
    model.eval()
    preds = []
    gts = []
    with torch.no_grad():
        for snp_batch, env_batch, label_batch in data_loader:
            snp_batch, env_batch = snp_batch.to(device), env_batch.to(device)
            outputs = model(snp_batch, env_batch)
            preds.append(outputs.cpu().numpy())
            gts.append(label_batch.numpy())
    return np.vstack(preds), np.vstack(gts)


# --------- 6. 评估指标 ---------
def compute_metrics(y_true, y_pred):
    results = {}
    for i in range(y_true.shape[1]):
        rmse = mean_squared_error(y_true[:, i], y_pred[:, i], squared=False)
        r2 = r2_score(y_true[:, i], y_pred[:, i])
        pearson_corr = pearsonr(y_true[:, i], y_pred[:, i])[0]
        results[f"Trait_{i}_RMSE"] = rmse
        results[f"Trait_{i}_R2"] = r2
        results[f"Trait_{i}_Pearson"] = pearson_corr
    return results


# --------- 7. 超参数搜索表 ---------
hyperparam_grid = {
    'hidden_dim': [256, 512, 768],
    'dropout': [0.2, 0.3, 0.4],
    'lr': [1e-3, 5e-4, 1e-4],
    'batch_size': [64, 128]
}


# --------- 8. 模型结构示意图 ---------
# (将在后续用graphviz绘制)
# SparseSelector + EnvEncoder --> CrossNet --> Fusion --> Shared --> Multi-head output (3 traits)


# ⚡ 示例使用方式 ⚡
if __name__ == "__main__":
    geno_file_path_csv = "data/aligned_GENO.csv"
    geno_file_path_par = "data/aligned_GENO.parquet"

    pheno_file_path_csv = "data/South_PHENO.csv"
    pheno_file_path_par = "data/South_PHENO.parquet"

    ecov_file_path_csv = "data/aligned_ECOV.csv"
    ecov_file_path_par = "data/aligned_ECOV.parquet"

    env_data = load_or_convert_data(ecov_file_path_csv, ecov_file_path_par)
    print("load env data")
    snp_data = load_or_convert_data(geno_file_path_csv, geno_file_path_par)
    print("load snp data")

    y_data = load_or_convert_data(pheno_file_path_csv, pheno_file_path_par)
    print("load pheno data")
    target_columns = ['yield', 'ASI', 'silking', 'anthesis']
    assert all(col in y_data.columns for col in target_columns), "缺失目标列"
    y_data = y_data[target_columns]

    env_data = env_data.drop(env_data.columns[0], axis=1)
    env_data = env_data.reset_index(drop=True)
    env_data = env_data.to_numpy()

    snp_data = snp_data.drop(snp_data.columns[0], axis=1)
    snp_data = snp_data.reset_index(drop=True)
    snp_data = snp_data.to_numpy()

    y_data = y_data.reset_index(drop=True)
    y_data = y_data.to_numpy()

    # 划分训练验证测试
    from sklearn.model_selection import train_test_split

    train_idx, val_idx = train_test_split(np.arange(len(y_data)), test_size=0.2, random_state=42)
    print("train_test_split")

    snp_train = snp_data[train_idx]
    env_train = env_data[train_idx]
    y_train = y_data[train_idx]

    snp_val = snp_data[val_idx]
    env_val = env_data[val_idx]
    y_val = y_data[val_idx]

    # snp_test = snp_data[test_idx]
    # env_test = env_data[test_idx]
    # y_test = y_data[test_idx]

    # 划分训练/验证
    n_samples = snp_data.shape[0]
    # train_idx = np.random.choice(range(n_samples), int(0.8*n_samples), replace=False)
    # val_idx = list(set(range(n_samples)) - set(train_idx))

    train_dataset = TensorDataset(
        torch.FloatTensor(snp_data[train_idx]),
        torch.FloatTensor(env_data[train_idx]),
        torch.FloatTensor(y_data[train_idx])
    )
    val_dataset = TensorDataset(
        torch.FloatTensor(snp_data[val_idx]),
        torch.FloatTensor(env_data[val_idx]),
        torch.FloatTensor(y_data[val_idx])
    )

    train_loader = DataLoader(train_dataset, batch_size=128, shuffle=True)
    val_loader = DataLoader(val_dataset, batch_size=128, shuffle=False)

    model = GESelectiveNet(snp_input_dim=98026, env_input_dim=202)
    train_model(model, train_loader, val_loader)

    # 加载最佳模型评估
    model.load_state_dict(torch.load("best_model.pth"))
    preds, gts = predict(model, val_loader)
    metrics = compute_metrics(gts, preds)
    print(metrics)
