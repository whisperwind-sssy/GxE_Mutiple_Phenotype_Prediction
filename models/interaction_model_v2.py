import torch
import torch.nn as nn
from models.feature_selector import SparseFeatureSelector
from models.encoders_v2 import GenotypeEncoder, EnvironmentEncoder, MultiHeadAttention

class CrossAttentionFusion(nn.Module):
    def __init__(self, hidden_dim, num_heads=8, dropout_rate=0.2):
        super().__init__()
        self.cross_attention = MultiHeadAttention(hidden_dim, num_heads)
        self.norm1 = nn.LayerNorm(hidden_dim)
        self.norm2 = nn.LayerNorm(hidden_dim)
        self.dropout = nn.Dropout(dropout_rate)
        
        self.feed_forward = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim * 4),
            nn.ReLU(),
            nn.Dropout(dropout_rate),
            nn.Linear(hidden_dim * 4, hidden_dim)
        )
    
    def forward(self, geno_embed, env_embed):
        # Cross attention from genotype to environment
        geno_embed = geno_embed.unsqueeze(1)
        env_embed = env_embed.unsqueeze(1)
        
        # Genotype attends to environment
        geno_attn = self.cross_attention(geno_embed, env_embed, env_embed)
        geno_out = self.norm1(geno_embed + self.dropout(geno_attn))
        
        # Environment attends to genotype
        env_attn = self.cross_attention(env_embed, geno_embed, geno_embed)
        env_out = self.norm1(env_embed + self.dropout(env_attn))
        
        # Combine the features
        fused = geno_out + env_out
        fused = fused.squeeze(1)
        
        # Final feed-forward layer with residual connection
        ff_out = self.feed_forward(fused)
        out = self.norm2(fused + self.dropout(ff_out))
        
        return out

class InteractionModel(nn.Module):
    def __init__(self, geno_dim, env_dim, hidden_dim, dropout_rate, output_feature):
        super().__init__()
        self.feature_selector = SparseFeatureSelector(geno_dim, hidden_dim, dropout_rate)
        self.geno_encoder = GenotypeEncoder(geno_dim, hidden_dim, dropout_rate)
        self.env_encoder = EnvironmentEncoder(env_dim, hidden_dim, dropout_rate)
        
        # Cross-attention fusion
        self.fusion = CrossAttentionFusion(hidden_dim, num_heads=8, dropout_rate=dropout_rate)
        
        # Output layer with residual connection
        self.output_layer = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout_rate),
            nn.Linear(hidden_dim, output_feature)
        )

    def forward(self, geno, env):
        # Feature selection
        geno_selected, gates = self.feature_selector(geno)
        
        # Encode genotype and environment
        geno_embed = self.geno_encoder(geno_selected)
        env_embed = self.env_encoder(env)
        
        # Cross-attention fusion
        fused = self.fusion(geno_embed, env_embed)
        
        # Output prediction
        out = self.output_layer(fused)
        
        return out, gates 