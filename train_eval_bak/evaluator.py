import torch
import numpy as np
from sklearn.metrics import mean_squared_error, r2_score
from scipy.stats import pearsonr

def evaluate(model, loader, device):
    model.eval()
    preds, trues = [], []
    with torch.no_grad():
        for geno, env, targets in loader:
            geno, env, targets = geno.to(device), env.to(device), targets.to(device)
            pred = model(geno, env)
            preds.append(pred.cpu().numpy())
            trues.append(targets.cpu().numpy())

    preds = np.vstack(preds)
    trues = np.vstack(trues)

    mse = mean_squared_error(trues, preds)
    rmse = np.sqrt(mse)
    r2 = r2_score(trues, preds)
    pearson = np.mean([pearsonr(preds[:, i], trues[:, i])[0] for i in range(trues.shape[1])])

    return rmse, r2, pearson
