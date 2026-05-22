# GEPhenotypeNet: 多模态融合 GE-CAM 网络，用于表型预测

import torch
import torch.nn as nn
import torch.nn.functional as F
import numpy as np
from sklearn.metrics import mean_squared_error, r2_score
from scipy.stats import pearsonr
from torch.utils.data import Dataset, DataLoader
from data_process.data_aligned import load_or_convert_data

# ============================
# 1. 模块定义
# ============================

class SNPEncoder(nn.Module):
    def __init__(self, input_dim, hidden_dim):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.ReLU(),
            nn.LayerNorm(hidden_dim),
            nn.Dropout(0.3),
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU()
        )

    def forward(self, x):
        return self.encoder(x)

class EnvEncoder(nn.Module):
    def __init__(self, input_dim, hidden_dim):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.ReLU(),
            nn.LayerNorm(hidden_dim),
            nn.Dropout(0.2),
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU()
        )

    def forward(self, x):
        return self.encoder(x)

class GE_CAM(nn.Module):
    def __init__(self, dim):
        super().__init__()
        self.query = nn.Linear(dim, dim)
        self.key = nn.Linear(dim, dim)
        self.value = nn.Linear(dim, dim)
        self.scale = dim ** -0.5

    def forward(self, snp_feat, env_feat):
        Q = self.query(env_feat)
        K = self.key(snp_feat)
        V = self.value(snp_feat)
        attn = torch.softmax((Q * K) * self.scale, dim=-1)
        fused = attn * V
        return fused

class MultiTaskHead(nn.Module):
    def __init__(self, input_dim, num_tasks):
        super().__init__()
        self.heads = nn.ModuleList([
            nn.Sequential(
                nn.Linear(input_dim, input_dim // 2),
                nn.ReLU(),
                nn.Linear(input_dim // 2, 1)
            ) for _ in range(num_tasks)
        ])

    def forward(self, x):
        return torch.cat([head(x) for head in self.heads], dim=-1)

class GEPhenotypeNet(nn.Module):
    def __init__(self, snp_dim, env_dim, hidden_dim, num_tasks):
        super().__init__()
        self.snp_encoder = SNPEncoder(snp_dim, hidden_dim)
        self.env_encoder = EnvEncoder(env_dim, hidden_dim)
        self.fusion = GE_CAM(hidden_dim)
        self.head = MultiTaskHead(hidden_dim, num_tasks)

    def forward(self, snp, env):
        snp_feat = self.snp_encoder(snp)
        env_feat = self.env_encoder(env)
        fused = self.fusion(snp_feat, env_feat)
        return self.head(fused)

# ============================
# 2. 数据集定义
# ============================

class GEPhenoDataset(Dataset):
    def __init__(self, snp, env, y):
        self.snp = torch.tensor(snp, dtype=torch.float32)
        self.env = torch.tensor(env, dtype=torch.float32)
        self.y = torch.tensor(y, dtype=torch.float32)

    def __len__(self):
        return self.snp.size(0)

    def __getitem__(self, idx):
        return self.snp[idx], self.env[idx], self.y[idx]

# ============================
# 3. 训练函数
# ============================

def train_model(model, train_loader, val_loader, optimizer, criterion, device, epochs):
    model.to(device)
    best_val_loss = float('inf')

    for epoch in range(epochs):
        model.train()
        total_loss = 0
        for snp, env, y in train_loader:
            snp, env, y = snp.to(device), env.to(device), y.to(device)
            optimizer.zero_grad()
            output = model(snp, env)
            loss = criterion(output, y)
            loss.backward()
            optimizer.step()
            total_loss += loss.item()

        model.eval()
        val_loss = 0
        with torch.no_grad():
            for snp, env, y in val_loader:
                snp, env, y = snp.to(device), env.to(device), y.to(device)
                output = model(snp, env)
                val_loss += criterion(output, y).item()

        print(f"Epoch {epoch+1}, Train Loss: {total_loss/len(train_loader):.4f}, Val Loss: {val_loss/len(val_loader):.4f}")

# ============================
# 4. 推理 + 指标评估
# ============================

def evaluate_model(model, test_loader, device):
    model.eval()
    y_true, y_pred = [], []
    with torch.no_grad():
        for snp, env, y in test_loader:
            snp, env = snp.to(device), env.to(device)
            output = model(snp, env).cpu().numpy()
            y_pred.append(output)
            y_true.append(y.numpy())

    y_true = np.concatenate(y_true, axis=0)
    y_pred = np.concatenate(y_pred, axis=0)

    for i in range(y_true.shape[1]):
        mse = mean_squared_error(y_true[:, i], y_pred[:, i])
        rmse = np.sqrt(mse)
        r2 = r2_score(y_true[:, i], y_pred[:, i])
        pearson = pearsonr(y_true[:, i], y_pred[:, i])[0]
        print(f"Trait {i+1}: RMSE={rmse:.4f}, R2={r2:.4f}, Pearson={pearson:.4f}")

    return y_true, y_pred

# ============================
# 5. 示例使用
# ============================

# 示例占位数据
# snp_data = np.load("snp.npy")       # shape (19617, 98027)
# env_data = np.load("env.npy")       # shape (19617, 204)
# y_data = np.load("phenotype.npy")   # shape (19617, 3)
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
train_idx, test_idx = train_test_split(np.arange(len(y_data)), test_size=0.2, random_state=42)
val_idx, test_idx = train_test_split(test_idx, test_size=0.5, random_state=42)
print("train_test_split")

snp_train = snp_data[train_idx]
env_train = env_data[train_idx]
y_train = y_data[train_idx]

snp_val = snp_data[val_idx]
env_val = env_data[val_idx]
y_val = y_data[val_idx]

snp_test = snp_data[test_idx]
env_test = env_data[test_idx]
y_test = y_data[test_idx]

train_dataset = GEPhenoDataset(snp_train, env_train, y_train)
val_dataset = GEPhenoDataset(snp_val, env_val, y_val)
test_dataset = GEPhenoDataset(snp_test, env_test, y_test)

train_loader = DataLoader(train_dataset, batch_size=64, shuffle=True)
val_loader = DataLoader(val_dataset, batch_size=64)
test_loader = DataLoader(test_dataset, batch_size=64)
print("DataLoader")

model = GEPhenotypeNet(98026, 202, 512, 4)
optimizer = torch.optim.AdamW(model.parameters(), lr=1e-4)
criterion = nn.MSELoss()
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

epochs = 100

train_model(model, train_loader, val_loader, optimizer, criterion, device, epochs)
evaluate_model(model, test_loader, device)
