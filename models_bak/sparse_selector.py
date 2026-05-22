import torch
import torch.nn as nn

class SparseFeatureSelector(nn.Module):
    def __init__(self, input_dim, hidden_dim, dropout_rate):
        super(SparseFeatureSelector, self).__init__()
        self.selector = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout_rate),
            nn.Linear(hidden_dim, input_dim),
            nn.Sigmoid()
        )

    def forward(self, x):
        gate = self.selector(x)
        x_selected = x * gate
        return x_selected, gate
