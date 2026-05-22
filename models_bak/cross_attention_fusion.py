import torch.nn as nn
import torch

class CrossAttentionFusion(nn.Module):
    def __init__(self, hidden_dim, dropout=0.3):
        super(CrossAttentionFusion, self).__init__()
        self.query = nn.Linear(hidden_dim, hidden_dim)
        self.key = nn.Linear(hidden_dim, hidden_dim)
        self.value = nn.Linear(hidden_dim, hidden_dim)
        self.dropout = nn.Dropout(dropout)

    def forward(self, geno_feat, env_feat):
        q = self.query(geno_feat)
        k = self.key(env_feat)
        v = self.value(env_feat)
        attention = torch.softmax(q @ k.transpose(-2, -1) / (k.size(-1) ** 0.5), dim=-1)
        out = attention @ v
        out = self.dropout(out)
        return out
