import itertools
from train_eval.trainer import train_one_epoch
from train_eval.evaluator import evaluate
from torch.utils.data import DataLoader

def hyperparam_search(geno_data, env_data, targets, model_class, device):
    search_space = {
        'hidden_dim': [256, 512, 768],
        'dropout': [0.2, 0.3],
        'select_ratio': [0.05, 0.1, 0.2],
        'lr': [1e-3, 5e-4],
        'batch_size': [64, 128]
    }

    best_rmse = float('inf')
    best_params = None
    best_model = None

    for hidden_dim, dropout, select_ratio, lr, batch_size in itertools.product(
            search_space['hidden_dim'], search_space['dropout'],
            search_space['select_ratio'], search_space['lr'], search_space['batch_size']):

        split_idx = int(0.8 * len(geno_data))
        train_geno, val_geno = geno_data[:split_idx], geno_data[split_idx:]
        train_env, val_env = env_data[:split_idx], env_data[split_idx:]
        train_targets, val_targets = targets[:split_idx], targets[split_idx:]

        train_dataset = torch.utils.data.TensorDataset(train_geno, train_env, train_targets)
        val_dataset = torch.utils.data.TensorDataset(val_geno, val_env, val_targets)

        train_loader = DataLoader(train_dataset, batch_size=batch_size, shuffle=True)
        val_loader = DataLoader(val_dataset, batch_size=batch_size)

        model = model_class(geno_data.shape[1], env_data.shape[1], hidden_dim, select_ratio, dropout).to(device)
        optimizer = torch.optim.Adam(model.parameters(), lr=lr)
        criterion = torch.nn.MSELoss()

        for _ in range(10):
            train_one_epoch(model, train_loader, optimizer, criterion, device)

        rmse, r2, pearson = evaluate(model, val_loader, device)

        if rmse < best_rmse:
            best_rmse = rmse
            best_params = {'hidden_dim': hidden_dim, 'dropout': dropout, 'select_ratio': select_ratio, 'lr': lr, 'batch_size': batch_size}
            best_model = model

    return best_model, best_params
