import pandas as pd
import torch
import torch.optim as optim
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from models.interaction_model_v2 import InteractionModel
from train_eval import train_one_epoch, evaluate_model, hyperparameter_search
from data_process.data_aligned import load_or_convert_data
import matplotlib.pyplot as plt
import numpy as np
import os
import datetime

current_time = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
os.environ["CUDA_VISIBLE_DEVICES"] = "0,1"

def plot_per_trait_curves(train_losses, val_rmse_list, val_r2_list, val_pearson_list, save_dir, trait_names):
    os.makedirs(save_dir, exist_ok=True)
    epochs = range(1, len(train_losses) + 1)

    num_traits = len(trait_names)

    # Plot metrics for each trait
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
        plt.savefig(os.path.join(save_dir, f'trait_{trait_names[i]}_metrics_v2_{current_time}.png'))
        plt.close()

    # Plot training loss
    plt.figure(figsize=(8, 6))
    plt.plot(epochs, train_losses, label='Train Loss', color='purple')
    plt.xlabel('Epoch')
    plt.ylabel('Loss')
    plt.title('Training Loss')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, f'train_loss_v2_{current_time}.png'))
    plt.close()

def main():
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"Using device: {device}")

    # Data paths
    geno_file_path_csv = "data/aligned_GENO.csv"
    geno_file_path_par = "data/aligned_GENO.parquet"
    pheno_file_path_csv = "data/South_PHENO.csv"
    pheno_file_path_par = "data/South_PHENO.parquet"
    ecov_file_path_csv = "data/aligned_ECOV.csv"
    ecov_file_path_par = "data/aligned_ECOV.parquet"

    # Load data
    env_data = load_or_convert_data(ecov_file_path_csv, ecov_file_path_par)
    print("Loaded environment data")
    snp_data = load_or_convert_data(geno_file_path_csv, geno_file_path_par)
    print("Loaded SNP data")
    y_data = load_or_convert_data(pheno_file_path_csv, pheno_file_path_par)
    print("Loaded phenotype data")

    # target_columns = ['ASI']
    target_columns = ['yield', 'ASI', 'silking', 'anthesis']
    assert all(col in y_data.columns for col in target_columns), "Missing target columns"
    y_data = y_data[target_columns]
    output_feature = len(target_columns)

    # Data preprocessing
    env_data = env_data.drop(env_data.columns[0], axis=1)
    env_data = env_data.reset_index(drop=True)
    env_data = env_data.to_numpy()

    snp_data = snp_data.drop(snp_data.columns[0], axis=1)
    snp_data = snp_data.reset_index(drop=True)
    snp_data = snp_data.to_numpy()

    y_data = y_data.reset_index(drop=True)
    y_data = y_data.to_numpy()

    # Convert to tensors
    geno = torch.tensor(snp_data, dtype=torch.float32)
    env = torch.tensor(env_data, dtype=torch.float32)
    target = torch.tensor(y_data, dtype=torch.float32)

    # Split data
    from sklearn.model_selection import train_test_split

    geno_trainval, geno_test, env_trainval, env_test, target_trainval, target_test = train_test_split(
        geno, env, target, test_size=0.2, random_state=42
    )
    geno_train, geno_val, env_train, env_val, target_train, target_val = train_test_split(
        geno_trainval, env_trainval, target_trainval, test_size=0.2, random_state=42
    )

    # Model hyperparameters
    best_config = hyperparameter_search(geno_train, geno_val, env_train, env_val, target_train, target_val, device, output_feature)
    # best_config = {
    #     'hidden_dim': 512,
    #     'dropout_rate': 0.4,
    #     'lr': 0.0003,  # Slightly lower learning rate for attention model
    #     'batch_size': 128,  # Smaller batch size due to increased memory usage
    #     'weight_decay': 1e-4  # Added L2 regularization
    # }
    epochs = 100
    print("Model configuration:", best_config)

    # Training setup
    train_losses = []
    val_rmse_list = []
    val_r2_list = []
    val_pearson_list = []
    metric_list = []
    best_rmse = np.zeros(output_feature)
    best_r2 = np.zeros(output_feature)
    best_pearson = np.zeros(output_feature)

    # Initialize model
    model = InteractionModel(
        geno.shape[1], env.shape[1],
        best_config['hidden_dim'], best_config['dropout_rate'], output_feature
    ).to(device)

    # Optimizer with weight decay
    optimizer = optim.AdamW(
        model.parameters(),
        lr=best_config['lr'],
        weight_decay=best_config['weight_decay']
    )
    
    # Learning rate scheduler
    scheduler = optim.lr_scheduler.ReduceLROnPlateau(
        optimizer, mode='min', factor=0.5, patience=10, verbose=True
    )
    
    criterion = nn.MSELoss()

    # Data loaders
    full_loader = DataLoader(
        TensorDataset(geno_trainval, env_trainval, target_trainval),
        batch_size=best_config['batch_size'],
        shuffle=True
    )
    test_loader = DataLoader(
        TensorDataset(geno_test, env_test, target_test),
        batch_size=best_config['batch_size'],
        shuffle=False
    )

    # Training loop
    for epoch in range(epochs):
        train_loss = train_one_epoch(model, full_loader, optimizer, criterion, device)
        train_losses.append(train_loss)
        print(f"Epoch {epoch+1}/{epochs}, Loss: {train_loss:.6f}")

        metrics = evaluate_model(model, test_loader, device)
        metric_list.append(metrics)
        val_rmse_list.append(metrics['rmse'])
        val_r2_list.append(metrics['r2'])
        val_pearson_list.append(metrics['pearson'])

        # Update learning rate based on validation loss
        scheduler.step(train_loss)

        # Track best metrics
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

            print(f"Trait {i} - RMSE: {metrics['rmse'][i]:.4f}, R2: {metrics['r2'][i]:.4f}, Pearson: {metrics['pearson'][i]:.4f}")

    # Print best results
    print("\nBest Results:")
    for i in range(output_feature):
        print(f"Trait {i}:")
        print(f"Best RMSE: {best_rmse[i]:.4f}")
        print(f"Best R2: {best_r2[i]:.4f}")
        print(f"Best Pearson: {best_pearson[i]:.4f}")

    # Plot results
    plot_per_trait_curves(
        train_losses,
        val_rmse_list,
        val_r2_list,
        val_pearson_list,
        save_dir='./results',
        trait_names=target_columns
    )

    # Save model
    torch.save(model.state_dict(), f"final_model_v2_{current_time}.pth")
    print(f"Model saved as final_model_v2_{current_time}.pth")

if __name__ == '__main__':
    main() 