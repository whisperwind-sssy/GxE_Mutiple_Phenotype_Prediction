import numpy as np
from sklearn.metrics import mean_squared_error, r2_score
from scipy.stats import pearsonr

def calculate_metrics(y_true, y_pred):
    rmse = np.sqrt(mean_squared_error(y_true, y_pred))
    r2 = r2_score(y_true, y_pred, multioutput='variance_weighted')
    pearson = np.mean([
        pearsonr(y_true[:,i], y_pred[:,i])[0]
        for i in range(y_true.shape[1])
    ])
    return rmse, r2, pearson
