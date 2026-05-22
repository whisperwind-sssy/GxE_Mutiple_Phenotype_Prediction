import torch
import torch.nn as nn
from models.feature_selector import SparseFeatureSelector
from models.encoders import GenotypeEncoder, EnvironmentEncoder

class InteractionModel(nn.Module):
    def __init__(self, geno_dim, env_dim, hidden_dim, dropout_rate, output_feature):
        super().__init__()
        self.feature_selector = SparseFeatureSelector(geno_dim, hidden_dim, dropout_rate)
        self.geno_encoder = GenotypeEncoder(geno_dim, hidden_dim, dropout_rate)
        self.env_encoder = EnvironmentEncoder(env_dim, hidden_dim, dropout_rate)
        self.fusion = nn.Sequential(
            nn.Linear(hidden_dim*2, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout_rate),
            nn.Linear(hidden_dim, output_feature)  # 预测3个表型
        )

    def forward(self, geno, env):
        geno_selected, gates = self.feature_selector(geno)
        geno_embed = self.geno_encoder(geno_selected)
        env_embed = self.env_encoder(env)
        fused = torch.cat([geno_embed, env_embed], dim=1)
        out = self.fusion(fused)
        return out, gates
