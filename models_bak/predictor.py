import torch.nn as nn

class Predictor(nn.Module):
    def __init__(self, hidden_dim, output_dim=3):
        super(Predictor, self).__init__()
        self.fc = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Linear(hidden_dim // 2, output_dim)
        )

    def forward(self, x):
        return self.fc(x)
