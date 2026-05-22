import torch.nn as nn

class EnvironmentEncoder(nn.Module):
    def __init__(self, input_dim, hidden_dim, dropout=0.3):
        super(EnvironmentEncoder, self).__init__()
        self.model = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.ReLU(),
            nn.BatchNorm1d(hidden_dim),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU()
        )

    def forward(self, x):
        return self.model(x)
