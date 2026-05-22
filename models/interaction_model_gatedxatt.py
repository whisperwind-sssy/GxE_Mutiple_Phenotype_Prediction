import torch
import torch.nn as nn
import torch.nn.functional as F
from models.feature_selector import SparseFeatureSelector
from models.encoders_v2 import GenotypeEncoder, EnvironmentEncoder, MultiHeadAttention

class GateMLP(nn.Module):
    def __init__(self, task_dim, hidden=32):
        super().__init__()
        self.proj_geno = nn.Sequential(
            nn.Linear(task_dim, hidden),
            nn.ReLU(),
            nn.Linear(hidden, 1)
        )
        self.proj_env = nn.Sequential(
            nn.Linear(task_dim, hidden),
            nn.ReLU(),
            nn.Linear(hidden, 1)
        )

    def forward(self, task_emb):
        # task_emb: [T, task_dim]
        g_geno = torch.sigmoid(self.proj_geno(task_emb)).squeeze(-1)  # [T]
        g_env = torch.sigmoid(self.proj_env(task_emb)).squeeze(-1)    # [T]
        return g_geno, g_env

class GatedCrossAttention(nn.Module):
    """
    Flamingo-style gated cross-attention (no resampler).
    Uses per-task scalar gates to scale modality tokens (geno/env) before attention.
    """
    def __init__(self, hidden_dim, task_dim=None, gate_hidden=32, num_heads=8, dropout=0.1):
        super().__init__()
        self.hidden_dim = hidden_dim
        self.task_dim = task_dim or hidden_dim
        self.gate = GateMLP(self.task_dim, hidden=gate_hidden)
        self.attn = nn.MultiheadAttention(hidden_dim, num_heads, batch_first=True)
        self.norm = nn.LayerNorm(hidden_dim)
        self.dropout = nn.Dropout(dropout)
        # storage for last gates (for visualization)
        self.last_g_geno = None
        self.last_g_env = None

    def forward(self, geno_embed, env_embed, task_queries):
        """
        geno_embed/env_embed: [B, H]
        task_queries: [T, H] (task embeddings or queries)
        returns: task_features [B, T, H]
        """
        B = geno_embed.size(0)
        H = self.hidden_dim
        T = task_queries.size(0)

        # compute gates per task
        g_geno, g_env = self.gate(task_queries)  # [T], [T]
        # store for inspection
        self.last_g_geno = g_geno.detach().cpu()
        self.last_g_env = g_env.detach().cpu()

        # expand modality embeddings to [B, T, H]
        geno_exp = geno_embed.unsqueeze(1).expand(-1, T, -1)  # [B,T,H]
        env_exp = env_embed.unsqueeze(1).expand(-1, T, -1)    # [B,T,H]

        geno_scaled = geno_exp * g_geno.unsqueeze(0).unsqueeze(-1)  # [B,T,H]
        env_scaled = env_exp * g_env.unsqueeze(0).unsqueeze(-1)     # [B,T,H]

        # tokens per task: [B, T, 2, H] -> flatten to [B, T*2, H]
        tokens = torch.stack([geno_scaled.unsqueeze(2), env_scaled.unsqueeze(2)], dim=2)  # [B,T,2,H]
        tokens_flat = tokens.view(B, T * 2, H)  # [B, T*2, H]

        # Q: task_queries expand to batch
        Q = task_queries.unsqueeze(0).expand(B, -1, -1)  # [B,T,H]

        # attention: Q [B,T,H], K/V [B, T*2, H] -> out [B,T,H]
        out, attn_weights = self.attn(Q, tokens_flat, tokens_flat)
        out = self.norm(out)
        out = self.dropout(out)
        return out

class TaskWeightedLoss(nn.Module):
    def __init__(self, num_tasks):
        super().__init__()
        self.log_vars = nn.Parameter(torch.zeros(num_tasks))

    def forward(self, losses):
        weights = torch.exp(-self.log_vars)
        weighted_losses = 0.5 * weights * losses + self.log_vars * 0.5
        return weighted_losses.mean()

class MultiTaskGatedXAttModel(nn.Module):
    """
    Multi-task model with gated cross-attention fusion (no resampler).
    """
    def __init__(self, geno_dim, env_dim, hidden_dim, dropout_rate, num_tasks, task_dim=None, gate_hidden=32):
        super().__init__()
        self.num_tasks = num_tasks
        self.hidden_dim = hidden_dim

        # feature selector and encoders (reuse existing)
        self.feature_selector = SparseFeatureSelector(geno_dim, hidden_dim, dropout_rate)
        self.geno_encoder = GenotypeEncoder(geno_dim, hidden_dim, dropout_rate)
        self.env_encoder = EnvironmentEncoder(env_dim, hidden_dim, dropout_rate)

        # gated cross-attention fusion
        self.gated_fusion = GatedCrossAttention(hidden_dim, task_dim=task_dim or hidden_dim,
                                               gate_hidden=gate_hidden, num_heads=8, dropout=dropout_rate)

        # task-specific output layers
        self.task_outputs = nn.ModuleList([
            nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim),
                nn.ReLU(),
                nn.Dropout(dropout_rate),
                nn.Linear(hidden_dim, 1)
            ) for _ in range(num_tasks)
        ])

        # task relationship matrix (same idea as original)
        init_matrix = torch.eye(num_tasks) * 2.0 + torch.randn(num_tasks, num_tasks) * 0.1
        self.task_relationship = nn.Parameter(init_matrix)

        # loss weighting
        self.task_weight_loss = TaskWeightedLoss(num_tasks)

    def forward(self, geno, env):
        # feature selection
        geno_selected, gates = self.feature_selector(geno)

        # encode
        geno_embed = self.geno_encoder(geno_selected)  # [B,H]
        env_embed = self.env_encoder(env)              # [B,H]

        # task queries: create learnable queries per task (use parameter here)
        # We'll create task_queries as a parameter on first forward if not exist
        if not hasattr(self, 'task_queries'):
            T = self.task_relationship.size(0)
            self.task_queries = nn.Parameter(torch.randn(T, self.hidden_dim)).to(geno.device)

        task_features = self.gated_fusion(geno_embed, env_embed, self.task_queries)  # [B,T,H]

        # apply task relationship learning
        task_weights = torch.softmax(self.task_relationship, dim=1)  # [T,T]
        task_features = torch.einsum('nt,bth->bnh', task_weights, task_features)

        outputs = []
        for i in range(self.num_tasks):
            outputs.append(self.task_outputs[i](task_features[:, i]))
        outputs = torch.cat(outputs, dim=1)

        return outputs, gates, self.task_weight_loss

    def get_task_weights(self):
        return torch.exp(-self.task_weight_loss.log_vars)

    def get_task_relationships(self):
        return torch.softmax(self.task_relationship, dim=1)

    def get_last_gates(self):
        # returns (g_geno, g_env) as cpu numpy if available
        g_geno = None
        g_env = None
        if hasattr(self.gated_fusion, 'last_g_geno'):
            g_geno = self.gated_fusion.last_g_geno.cpu().numpy() if self.gated_fusion.last_g_geno is not None else None
        if hasattr(self.gated_fusion, 'last_g_env'):
            g_env = self.gated_fusion.last_g_env.cpu().numpy() if self.gated_fusion.last_g_env is not None else None
        return g_geno, g_env


