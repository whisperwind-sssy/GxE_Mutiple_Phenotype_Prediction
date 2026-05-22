import pandas as pd
import torch
import torch.optim as optim
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from models.interaction_model_v3 import MultiTaskInteractionModel
from hyperparameter_search_v3 import hyperparameter_search_v3
from train_eval import train_one_epoch, evaluate_model
from data_process.data_aligned import load_or_convert_data
import matplotlib.pyplot as plt
import numpy as np
import os
import datetime
import seaborn as sns
from sklearn.model_selection import KFold, train_test_split
import json
import copy
import warnings

warnings.filterwarnings("ignore")

current_time = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")


def plot_task_relationships(task_relationships, task_names, save_dir, fold=None):
    os.makedirs(save_dir, exist_ok=True)
    plt.figure(figsize=(8, 6))
    sns.heatmap(task_relationships.detach().cpu().numpy(),
                annot=True, fmt='.2f',
                xticklabels=task_names,
                yticklabels=task_names)
    title = 'Task Relationships'
    if fold is not None:
        title += f' (Fold {fold})'
    plt.title(title)
    plt.tight_layout()
    filename = f'task_relationships_{current_time}'
    if fold is not None:
        filename += f'_fold{fold}'
    filename += '.png'
    plt.savefig(os.path.join(save_dir, filename))
    plt.close()


def plot_task_weights(task_weights, task_names, save_dir, fold=None):
    os.makedirs(save_dir, exist_ok=True)
    plt.figure(figsize=(10, 4))
    plt.bar(task_names, task_weights.detach().cpu().numpy())
    title = 'Task Weights'
    if fold is not None:
        title += f' (Fold {fold})'
    plt.title(title)
    plt.xticks(rotation=45)
    plt.tight_layout()
    filename = f'task_weights_{current_time}'
    if fold is not None:
        filename += f'_fold{fold}'
    filename += '.png'
    plt.savefig(os.path.join(save_dir, filename))
    plt.close()


def plot_per_trait_curves(train_losses, val_metrics_list, save_dir, trait_names, fold=None):
    os.makedirs(save_dir, exist_ok=True)
    epochs = range(1, len(train_losses) + 1)

    # Plot training loss
    plt.figure(figsize=(8, 6))
    plt.plot(epochs, train_losses, label='Train Loss', color='purple')
    plt.xlabel('Epoch')
    plt.ylabel('Loss')
    title = 'Training Loss'
    if fold is not None:
        title += f' (Fold {fold})'
    plt.title(title)
    plt.grid(True)
    plt.tight_layout()
    filename = f'train_loss_v3_{current_time}'
    if fold is not None:
        filename += f'_fold{fold}'
    filename += '.png'
    plt.savefig(os.path.join(save_dir, filename))
    plt.close()

    # Plot metrics for each trait
    for i, trait in enumerate(trait_names):
        plt.figure(figsize=(10, 6))

        rmse_curve = [epoch_vals['rmse'][i] for epoch_vals in val_metrics_list]
        r2_curve = [epoch_vals['r2'][i] for epoch_vals in val_metrics_list]
        pearson_curve = [epoch_vals['pearson'][i] for epoch_vals in val_metrics_list]

        plt.plot(epochs, rmse_curve, label='RMSE', color='r')
        plt.plot(epochs, r2_curve, label='R2', color='g')
        plt.plot(epochs, pearson_curve, label='Pearson', color='b')

        plt.xlabel('Epoch')
        title = f'Metrics for {trait}'
        if fold is not None:
            title += f' (Fold {fold})'
        plt.title(title)
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        filename = f'trait_{trait}_metrics_v3_{current_time}'
        if fold is not None:
            filename += f'_fold{fold}'
        filename += '.png'
        plt.savefig(os.path.join(save_dir, filename))
        plt.close()


def calculate_average_metrics(all_fold_metrics, trait_names):
    """计算所有折叠的指标平均值和标准差"""
    avg_metrics = {trait: {
        'rmse': {'mean': 0, 'std': 0},
        'r2': {'mean': 0, 'std': 0},
        'pearson': {'mean': 0, 'std': 0}
    } for trait in trait_names}

    # 收集每个折叠的数据
    for trait_idx, trait in enumerate(trait_names):
        rmse_list = []
        r2_list = []
        pearson_list = []

        for fold_metrics in all_fold_metrics:
            rmse_list.append(fold_metrics['rmse'][trait_idx])
            r2_list.append(fold_metrics['r2'][trait_idx])
            pearson_list.append(fold_metrics['pearson'][trait_idx])

        # 计算平均值和标准差
        avg_metrics[trait]['rmse']['mean'] = np.mean(rmse_list)
        avg_metrics[trait]['rmse']['std'] = np.std(rmse_list)
        avg_metrics[trait]['r2']['mean'] = np.mean(r2_list)
        avg_metrics[trait]['r2']['std'] = np.std(r2_list)
        avg_metrics[trait]['pearson']['mean'] = np.mean(pearson_list)
        avg_metrics[trait]['pearson']['std'] = np.std(pearson_list)

    return avg_metrics


def run_cross_validation(device, geno, env, target, cv_fold, target_columns, num_tasks, epochs=100):
    """运行交叉验证的训练和评估"""
    unique_folds = np.unique(cv_fold)
    num_folds = len(unique_folds)
    print(f"\n{'=' * 50}")
    print(f"Starting {num_folds}-fold cross-validation")
    print(f"{'=' * 50}\n")

    # 存储所有折叠的结果
    all_fold_metrics = []
    all_best_metrics = []
    all_train_losses = []
    best_config = None

    # 为每个折叠运行训练和评估
    for fold_idx, fold_val in enumerate(unique_folds):
        print(f"\n{'=' * 50}")
        print(f"Starting Fold {fold_idx + 1}/{num_folds} (CV fold value: {fold_val})")
        print(f"{'=' * 50}")

        # 划分训练集和测试集
        test_indices = np.where(cv_fold == fold_val)[0]
        trainval_indices = np.where(cv_fold != fold_val)[0]

        geno_trainval, geno_test = geno[trainval_indices], geno[test_indices]
        env_trainval, env_test = env[trainval_indices], env[test_indices]
        target_trainval, target_test = target[trainval_indices], target[test_indices]

        # 进一步划分训练集和验证集
        geno_train, geno_val, env_train, env_val, target_train, target_val = train_test_split(
            geno_trainval, env_trainval, target_trainval, test_size=0.2, random_state=42
        )

        # 仅在第一个折叠进行超参数搜索
        # if fold_idx == 0:
        #     print("Starting hyperparameter search for this fold...")
        #     fold_best_config = hyperparameter_search_v3(
        #         geno_train, geno_val,
        #         env_train, env_val,
        #         target_train, target_val,
        #         device, num_tasks
        #     )
        #     best_config = fold_best_config
        #     print(f"Best Hyperparameters for all folds: {best_config}")
        # else:
        #     fold_best_config = best_config  # 使用相同的超参数配置

        # Model configuration
        config = {
            'hidden_dim': 512,
            'dropout_rate': 0.2,
            'lr': 0.0001,
            'batch_size': 128,
            'weight_decay': 1e-5
        }
        # config.update(fold_best_config)  # 更新超参数搜索结果
        print(f"Model configuration for Fold {fold_idx + 1}: {config}")

        # Initialize model
        model = MultiTaskInteractionModel(
            geno.shape[1], env.shape[1],
            config['hidden_dim'], config['dropout_rate'], num_tasks
        ).to(device)

        # Optimizer
        optimizer = optim.AdamW(
            model.parameters(),
            lr=config['lr'],
            weight_decay=config['weight_decay']
        )

        # Learning rate scheduler
        scheduler = optim.lr_scheduler.ReduceLROnPlateau(
            optimizer, mode='min', factor=0.5, patience=10
        )

        # Data loaders
        train_loader = DataLoader(
            TensorDataset(
                torch.tensor(geno_trainval, dtype=torch.float32),
                torch.tensor(env_trainval, dtype=torch.float32),
                torch.tensor(target_trainval, dtype=torch.float32)
            ),
            batch_size=config['batch_size'],
            shuffle=True
        )

        val_loader = DataLoader(
            TensorDataset(
                torch.tensor(geno_val, dtype=torch.float32),
                torch.tensor(env_val, dtype=torch.float32),
                torch.tensor(target_val, dtype=torch.float32)
            ),
            batch_size=config['batch_size'],
            shuffle=False
        )

        test_loader = DataLoader(
            TensorDataset(
                torch.tensor(geno_test, dtype=torch.float32),
                torch.tensor(env_test, dtype=torch.float32),
                torch.tensor(target_test, dtype=torch.float32)
            ),
            batch_size=config['batch_size'],
            shuffle=False
        )

        # Training setup
        train_losses = []
        val_metrics_list = []
        fold_best_metrics = {
            'rmse': np.inf * np.ones(num_tasks),
            'r2': -np.inf * np.ones(num_tasks),
            'pearson': -np.inf * np.ones(num_tasks)
        }

        # Training loop
        for epoch in range(epochs):
            # Training step
            model.train()
            epoch_loss = 0
            for batch_geno, batch_env, batch_target in train_loader:
                batch_geno = batch_geno.to(device)
                batch_env = batch_env.to(device)
                batch_target = batch_target.to(device)

                optimizer.zero_grad()
                outputs, gates, task_weight_loss = model(batch_geno, batch_env)

                # Calculate individual losses for each task
                losses = []
                for i in range(num_tasks):
                    losses.append(nn.MSELoss()(outputs[:, i:i + 1], batch_target[:, i:i + 1]))
                losses = torch.stack(losses)

                # Apply task weighting
                loss = task_weight_loss(losses)

                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
                optimizer.step()

                epoch_loss += loss.item()

            avg_epoch_loss = epoch_loss / len(train_loader)
            train_losses.append(avg_epoch_loss)

            # Evaluation on validation set
            model.eval()
            all_outputs = []
            all_targets = []
            with torch.no_grad():
                for batch_geno, batch_env, batch_target in test_loader:
                    batch_geno = batch_geno.to(device)
                    batch_env = batch_env.to(device)
                    outputs, _, _ = model(batch_geno, batch_env)
                    all_outputs.append(outputs.cpu().numpy())
                    all_targets.append(batch_target.numpy())

            all_outputs = np.concatenate(all_outputs, axis=0)
            all_targets = np.concatenate(all_targets, axis=0)

            # Calculate metrics for each task
            metrics = {'rmse': [], 'r2': [], 'pearson': []}
            for i in range(num_tasks):
                task_pred = all_outputs[:, i]
                task_true = all_targets[:, i]

                rmse = np.sqrt(np.mean((task_pred - task_true) ** 2))
                r2 = np.corrcoef(task_pred, task_true)[0, 1] ** 2
                pearson = np.corrcoef(task_pred, task_true)[0, 1]

                metrics['rmse'].append(rmse)
                metrics['r2'].append(r2)
                metrics['pearson'].append(pearson)

            val_metrics_list.append(metrics)

            # Print progress
            print(f"\nFold {fold_idx + 1}/{num_folds}, Epoch {epoch + 1}/{epochs}")
            print(f"Training Loss: {avg_epoch_loss:.6f}")
            for i, trait in enumerate(target_columns):
                print(f"{trait}:")
                print(f"  Validation RMSE: {metrics['rmse'][i]:.4f}")
                print(f"  Validation R2: {metrics['r2'][i]:.4f}")
                print(f"  Validation Pearson: {metrics['pearson'][i]:.4f}")

            # Update learning rate
            scheduler.step(avg_epoch_loss)

            # Plot task relationships and weights every 10 epochs
            if (epoch + 1) % 10 == 0:
                task_relationships = model.get_task_relationships()
                task_weights = model.get_task_weights()
                plot_task_relationships(task_relationships, target_columns, 'results', fold=fold_idx + 1)
                plot_task_weights(task_weights, target_columns, 'results', fold=fold_idx + 1)

        # Plot training curves for this fold
        plot_per_trait_curves(
            train_losses,
            val_metrics_list,
            save_dir='results',
            trait_names=target_columns,
            fold=fold_idx + 1
        )

        # Save training losses for this fold
        all_train_losses.append(train_losses)

        # Evaluate on test set (this fold's test set)
        model.eval()
        all_outputs = []
        all_targets = []
        with torch.no_grad():
            for batch_geno, batch_env, batch_target in test_loader:
                batch_geno = batch_geno.to(device)
                batch_env = batch_env.to(device)
                outputs, _, _ = model(batch_geno, batch_env)
                all_outputs.append(outputs.cpu().numpy())
                all_targets.append(batch_target.numpy())

        all_outputs = np.concatenate(all_outputs, axis=0)
        all_targets = np.concatenate(all_targets, axis=0)

        # Calculate metrics for each task on test set
        test_metrics = {'rmse': [], 'r2': [], 'pearson': []}
        for i in range(num_tasks):
            task_pred = all_outputs[:, i]
            task_true = all_targets[:, i]

            rmse = np.sqrt(np.mean((task_pred - task_true) ** 2))
            r2 = np.corrcoef(task_pred, task_true)[0, 1] ** 2
            pearson = np.corrcoef(task_pred, task_true)[0, 1]

            test_metrics['rmse'].append(rmse)
            test_metrics['r2'].append(r2)
            test_metrics['pearson'].append(pearson)

            # Update best metrics for this fold
            if rmse < fold_best_metrics['rmse'][i]:
                fold_best_metrics['rmse'][i] = rmse
            if r2 > fold_best_metrics['r2'][i]:
                fold_best_metrics['r2'][i] = r2
            if pearson > fold_best_metrics['pearson'][i]:
                fold_best_metrics['pearson'][i] = pearson

        # Store fold results
        all_fold_metrics.append(copy.deepcopy(fold_best_metrics))
        all_best_metrics.append(copy.deepcopy(fold_best_metrics))

        # Print fold results
        print(f"\nFold {fold_idx + 1}/{num_folds} Test Results:")
        for i, trait in enumerate(target_columns):
            print(f"{trait}:")
            print(f"  Test RMSE: {test_metrics['rmse'][i]:.4f}")
            print(f"  Test R2: {test_metrics['r2'][i]:.4f}")
            print(f"  Test Pearson: {test_metrics['pearson'][i]:.4f}")

        print(f"\nFold {fold_idx + 1}/{num_folds} Best Results:")
        for i, trait in enumerate(target_columns):
            print(f"{trait}:")
            print(f"  Best RMSE: {fold_best_metrics['rmse'][i]:.4f}")
            print(f"  Best R2: {fold_best_metrics['r2'][i]:.4f}")
            print(f"  Best Pearson: {fold_best_metrics['pearson'][i]:.4f}")

        # Save fold model
        save_dir = f"fold_models_{current_time}"
        os.makedirs(save_dir, exist_ok=True)
        torch.save({
            'model_state_dict': model.state_dict(),
            'task_relationships': model.get_task_relationships(),
            'task_weights': model.get_task_weights(),
            'config': config,
            'fold': fold_val
        }, os.path.join(save_dir, f"fold_{fold_idx + 1}_model_v3.pth"))

        print(f"Model for fold {fold_idx + 1} saved")
        print(f"\n{'=' * 50}")
        print(f"Completed Fold {fold_idx + 1}/{num_folds}")
        print(f"{'=' * 50}\n")

    # Calculate average metrics across all folds
    avg_metrics = calculate_average_metrics(all_fold_metrics, target_columns)

    return all_fold_metrics, avg_metrics, all_train_losses


def main():
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"Using device: {device}")

    # Data paths
    geno_file_path_csv = "aligned_GENO15.csv"
    geno_file_path_par = "data/aligned_GENO15.parquet"
    pheno_file_path_csv = "data/PHENO_15.csv"
    pheno_file_path_par = "data/PHENO_15.parquet"
    ecov_file_path_csv = "aligned_ECOV15.csv"
    ecov_file_path_par = "data/aligned_ECOV15.parquet"

    # Load data
    env_data = load_or_convert_data(ecov_file_path_csv, ecov_file_path_par)
    print("Loaded environment data")
    snp_data = load_or_convert_data(geno_file_path_csv, geno_file_path_par)
    print("Loaded SNP data")
    pheno_data = load_or_convert_data(pheno_file_path_csv, pheno_file_path_par)
    print("Loaded phenotype data")

    # Extract target columns and CV fold information
    target_columns = ['yield', 'ASI', 'silking', 'anthesis']
    assert all(col in pheno_data.columns for col in target_columns), "Missing target columns"

    # Ensure CV_locationfold column exists
    if 'CV_yearlocfold' not in pheno_data.columns:
        raise ValueError("CV_yearlocfold column not found in phenotype data")

    # Prepare data matrices
    geno = snp_data.drop(snp_data.columns[0], axis=1).reset_index(drop=True).to_numpy()
    env = env_data.drop(env_data.columns[0], axis=1).reset_index(drop=True).to_numpy()
    cv_fold = pheno_data['CV_yearlocfold'].to_numpy()

    # Normalize targets per feature
    target_data = pheno_data[target_columns].reset_index(drop=True).to_numpy()
    y_mean = np.mean(target_data, axis=0)
    y_std = np.std(target_data, axis=0)
    target = (target_data - y_mean) / y_std

    num_tasks = len(target_columns)

    # Run cross-validation
    all_fold_metrics, avg_metrics, all_train_losses = run_cross_validation(
        device, geno, env, target, cv_fold, target_columns, num_tasks
    )

    # 将 NumPy 数组转换为可序列化的 Python 类型
    def convert_to_serializable(obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        elif isinstance(obj, dict):
            return {k: convert_to_serializable(v) for k, v in obj.items()}
        elif isinstance(obj, list):
            return [convert_to_serializable(item) for item in obj]
        elif isinstance(obj, (np.float32, np.float64)):
            return float(obj)
        elif isinstance(obj, (np.int32, np.int64)):
            return int(obj)
        return obj

    # 转换需要序列化的数据
    all_fold_metrics_serializable = convert_to_serializable(all_fold_metrics)
    avg_metrics_serializable = convert_to_serializable(avg_metrics)

    # Save overall results
    results = {
        'all_fold_metrics': all_fold_metrics_serializable,
        'average_metrics': avg_metrics_serializable,
        'normalization': {
            'mean': y_mean.tolist(),
            'std': y_std.tolist()
        },
        'timestamp': current_time
    }

    results_file = f"cross_validation_results_{current_time}.json"
    with open(results_file, 'w') as f:
        json.dump(results, f, indent=4)

    # Print final results
    print("\n" + "=" * 70)
    print("CROSS-VALIDATION SUMMARY".center(70))
    print("=" * 70)

    # Print fold-wise results
    for fold_idx, fold_metrics in enumerate(all_fold_metrics):
        print(f"\nFold {fold_idx + 1} Best Results:")
        for i, trait in enumerate(target_columns):
            print(f"{trait}:")
            print(f"  Best RMSE: {fold_metrics['rmse'][i]:.4f}")
            print(f"  Best R2: {fold_metrics['r2'][i]:.4f}")
            print(f"  Best Pearson: {fold_metrics['pearson'][i]:.4f}")

    # Print average results
    print("\n" + "-" * 70)
    print("AVERAGE RESULTS ACROSS FOLDS".center(70))
    print("-" * 70)
    for trait in target_columns:
        print(f"\n{trait}:")
        print(f"  Average RMSE: {avg_metrics[trait]['rmse']['mean']:.4f} ± {avg_metrics[trait]['rmse']['std']:.4f}")
        print(f"  Average R2: {avg_metrics[trait]['r2']['mean']:.4f} ± {avg_metrics[trait]['r2']['std']:.4f}")
        print(
            f"  Average Pearson: {avg_metrics[trait]['pearson']['mean']:.4f} ± {avg_metrics[trait]['pearson']['std']:.4f}")

    print("\n" + "=" * 70)
    print(f"Results saved to {results_file}")

    # Plot average training loss
    avg_train_losses = np.mean(np.array(all_train_losses), axis=0)
    plt.figure(figsize=(10, 6))
    plt.plot(range(1, len(avg_train_losses) + 1), avg_train_losses, color='purple')
    plt.title('Average Training Loss Across Folds')
    plt.xlabel('Epoch')
    plt.ylabel('Loss')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join('results', f'avg_train_loss_{current_time}.png'))
    plt.close()


if __name__ == '__main__':
    main()