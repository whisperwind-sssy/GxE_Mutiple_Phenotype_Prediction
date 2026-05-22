import torch.nn as nn
from models.sparse_selector import SparseFeatureSelector
from models.genotype_encoder import GenotypeEncoder
from models.environment_encoder import EnvironmentEncoder
from models.cross_attention_fusion import CrossAttentionFusion
from models.predictor import Predictor

class GESelectiveNet(nn.Module):
    def __init__(self, geno_input_dim, env_input_dim, hidden_dim=512, select_ratio=0.1, dropout=0.3, output_dim=3):
        super(GESelectiveNet, self).__init__()
        self.selector = SparseFeatureSelector(geno_input_dim, hidden_dim, dropout)
        self.geno_encoder = GenotypeEncoder(geno_input_dim, hidden_dim, dropout)
        self.env_encoder = EnvironmentEncoder(env_input_dim, hidden_dim, dropout)
        self.cross_fusion = CrossAttentionFusion(hidden_dim, dropout)
        self.predictor = Predictor(hidden_dim, output_dim)

    def forward(self, geno, env):
        selected_geno = self.selector(geno)
        geno_feat = self.geno_encoder(selected_geno)
        env_feat = self.env_encoder(env)
        fusion_feat = self.cross_fusion(geno_feat, env_feat)
        output = self.predictor(fusion_feat)
        return output
