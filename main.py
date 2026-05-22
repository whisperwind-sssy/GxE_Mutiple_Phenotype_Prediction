import pandas as pd
import torch
import torch.optim as optim
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from models.interaction_model import InteractionModel
from train_eval import train_one_epoch, evaluate_model, hyperparameter_search
from data_process.data_aligned import load_or_convert_data
import matplotlib.pyplot as plt
import numpy as np
import os
import datetime


current_time = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")  # 生成时间戳
def plot_per_trait_curves(train_losses, val_rmse_list, val_r2_list, val_pearson_list, save_dir, trait_names):
    os.makedirs(save_dir, exist_ok=True)
    epochs = range(1, len(train_losses) + 1)

    num_traits = len(trait_names)

    # 绘制每个表型的指标变化
    for i in range(num_traits):
        plt.figure(figsize=(10, 6))

        rmse_curve = [epoch_vals[i] for epoch_vals in val_rmse_list]
        r2_curve = [epoch_vals[i] for epoch_vals in val_r2_list]
        pearson_curve = [epoch_vals[i] for epoch_vals in val_pearson_list]

        plt.plot(epochs, rmse_curve, label='RMSE', color='r')
        plt.plot(epochs, r2_curve, label='R2', color='g')
        plt.plot(epochs, pearson_curve, label='Pearson', color='b')

        plt.xlabel('Epoch')
        plt.title(f'Trait: {trait_names[i]}')
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        plt.savefig(os.path.join(save_dir, f'trait_{trait_names[i]}_metrics_{current_time}.png'))
        plt.close()

    # 绘制训练loss曲线
    plt.figure(figsize=(8, 6))
    plt.plot(epochs, train_losses, label='Train Loss', color='purple')
    plt.xlabel('Epoch')
    plt.ylabel('Loss')
    plt.title('Training Loss')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, 'train_loss_{current_time}.png'))
    plt.close()

def main():
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

    # 数据
    geno_file_path_csv = "data/aligned_GENO.csv"
    geno_file_path_par = "data/aligned_GENO.parquet"

    pheno_file_path_csv = "data/South_PHENO.csv"
    pheno_file_path_par = "data/South_PHENO.parquet"

    ecov_file_path_csv = "data/aligned_ECOV.csv"
    ecov_file_path_par = "data/aligned_ECOV.parquet"

    env_data = load_or_convert_data(ecov_file_path_csv, ecov_file_path_par)
    print("load env data")
    snp_data = load_or_convert_data(geno_file_path_csv, geno_file_path_par)
    print("load snp data")

    y_data = load_or_convert_data(pheno_file_path_csv, pheno_file_path_par)
    print("load pheno data")
    # target_columns = ['yield', 'ASI', 'silking', 'anthesis']
    target_columns = ['ASI']
    assert all(col in y_data.columns for col in target_columns), "缺失目标列"
    y_data = y_data[target_columns]
    output_feature = len(target_columns)

    env_data = env_data.drop(env_data.columns[0], axis=1)
    env_data = env_data.reset_index(drop=True)
    env_data = env_data.to_numpy()

    snp_data = snp_data.drop(snp_data.columns[0], axis=1)
    snp_data = snp_data.reset_index(drop=True)
    snp_data = snp_data.to_numpy()

    y_data = y_data.reset_index(drop=True)
    y_data = y_data.to_numpy()

    geno = torch.tensor(snp_data, dtype=torch.float32)
    env = torch.tensor(env_data, dtype=torch.float32)
    target = torch.tensor(y_data, dtype=torch.float32)

    from sklearn.model_selection import train_test_split
    geno_trainval, geno_test, env_trainval, env_test, target_trainval, target_test = train_test_split(geno, env, target, test_size=0.2)
    geno_train, geno_val, env_train, env_val, target_train, target_val = train_test_split(geno_trainval, env_trainval, target_trainval, test_size=0.2)

    # 搜索超参
    # best_config = hyperparameter_search(geno_train, geno_val, env_train, env_val, target_train, target_val, device)
    best_config = {'hidden_dim': 2048, 'dropout_rate': 0.2, 'lr': 0.0005, 'batch_size': 256}
    epochs = 100
    print("Best Hyperparameters:", best_config)


    train_losses = []
    val_rmse_list = []
    val_r2_list = []
    val_pearson_list = []
    metric_list = []
    best_rmse = np.zeros(output_feature)
    best_r2 = np.zeros(output_feature)
    best_pearson = np.zeros(output_feature)

    model = InteractionModel(
        geno.shape[1], env.shape[1],
        best_config['hidden_dim'], best_config['dropout_rate'], output_feature
    ).to(device)
    optimizer = optim.AdamW(model.parameters(), lr=best_config['lr'], weight_decay=1e-4)
    criterion = nn.MSELoss()

    full_loader = DataLoader(TensorDataset(geno_trainval, env_trainval, target_trainval), batch_size=best_config['batch_size'], shuffle=True)
    test_loader = DataLoader(TensorDataset(geno_test, env_test, target_test), batch_size=best_config['batch_size'],
                             shuffle=False)
    for epoch in range(epochs):
        train_loss = train_one_epoch(model, full_loader, optimizer, criterion, device)
        train_losses.append(train_loss)
        print(f"train epoch:{epoch}/{epochs}，loss:{train_loss}")

        metrics = evaluate_model(model, test_loader, device)
        metric_list.append(metrics)
        val_rmse_list.append(metrics['rmse'])
        val_r2_list.append(metrics['r2'])
        val_pearson_list.append(metrics['pearson'])

        for i in range(output_feature):
            if epoch == 0:
                best_rmse[i] = float(metrics['rmse'][i])
                best_r2[i] = float(metrics['r2'][i])
                best_pearson[i] = float(metrics['pearson'][i])
            current_rmse = float(metrics['rmse'][i])
            current_r2 = float(metrics['r2'][i])
            current_pearson = float(metrics['pearson'][i])

            if current_rmse < best_rmse[i]:
                best_rmse[i] = metrics['rmse'][i]
            if current_r2 > best_r2[i]:
                best_r2[i] = metrics['r2'][i]
            if current_pearson > best_pearson[i]:
                best_pearson[i] = metrics['pearson'][i]

            print(f"rmse {i}: {metrics['rmse'][i]}")
            print(f"r2 {i}: {metrics['r2'][i]}")
            print(f"pearson {i}: {metrics['pearson'][i]}")
        # avg_rmse = np.mean(metrics['rmse'])
        # avg_r2 = np.mean(metrics['r2'])
        # avg_pearson = np.mean(metrics['pearson'])

    for i in range(output_feature):
        print(f"best rmse {i}: {best_rmse[i]}")
        print(f"best r2 {i}: {best_r2[i]}")
        print(f"best pearson {i}: {best_pearson[i]}")


    # 测试集

    # rmse, r2, pearson = evaluate_model(model, test_loader, device)
    # print(f"Test RMSE: {rmse:.4f}, R2: {r2:.4f}, Pearson: {pearson:.4f}")
    plot_per_trait_curves(
        train_losses,
        val_rmse_list,
        val_r2_list,
        val_pearson_list,
        save_dir='./results',
        trait_names=target_columns
    )
    torch.save(model.state_dict(), f"final_model_{current_time}.pth")

if __name__ == '__main__':
    main()
