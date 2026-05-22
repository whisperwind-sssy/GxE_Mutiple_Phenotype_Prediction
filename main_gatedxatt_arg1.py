import argparse
import os
import datetime
import numpy as np
import pandas as pd
import torch
import torch.optim as optim
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from models.interaction_model_gatedxatt import MultiTaskGatedXAttModel
from data_process.data_aligned import load_or_convert_data
import matplotlib.pyplot as plt
import seaborn as sns
import itertools
import time
import random

current_time = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

# === Edit here to choose device ===
# Set to 'cuda:0' or 'cuda:1' or 'cpu' as desired. This is a file-level hardcoded choice.
PREFERRED_DEVICE = 'cuda:3'
# ================================

def plot_gate_heatmap(g_geno, g_env, task_names, save_dir, prefix="gates"):
    os.makedirs(save_dir, exist_ok=True)
    fig, axes = plt.subplots(1,2, figsize=(10,4))
    sns.heatmap(np.expand_dims(g_geno,0), annot=True, fmt='.3f', yticklabels=['g_geno'], xticklabels=task_names, ax=axes[0])
    sns.heatmap(np.expand_dims(g_env,0), annot=True, fmt='.3f', yticklabels=['g_env'], xticklabels=task_names, ax=axes[1])
    plt.tight_layout()
    path = os.path.join(save_dir, f"{prefix}_{current_time}.png")
    plt.savefig(path)
    plt.close()
    print(f"Saved gate heatmap to {path}")


def plot_task_relationship_heatmap(task_rel, task_names, save_dir, prefix="task_relationship"):
    """task_rel: [T, T] numpy or tensor"""
    os.makedirs(save_dir, exist_ok=True)
    # handle torch tensors that may require grad
    if not isinstance(task_rel, np.ndarray):
        if hasattr(task_rel, "detach"):
            task_rel = task_rel.detach().cpu().numpy()
        else:
            task_rel = np.array(task_rel)
    plt.figure(figsize=(6,6))
    sns.heatmap(task_rel, annot=True, fmt='.3f', xticklabels=task_names, yticklabels=task_names, cmap='viridis')
    plt.title('Task Relationship Matrix')
    path = os.path.join(save_dir, f"{prefix}_{current_time}.png")
    plt.savefig(path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved task relationship heatmap to {path}")


def plot_gates_from_csv(csv_path, save_dir):
    """Read CSV with per-task gate columns and plot per-task gate evolution"""
    os.makedirs(save_dir, exist_ok=True)
    df = pd.read_csv(csv_path)
    # infer task names from columns like g_geno_<task>
    geno_cols = [c for c in df.columns if c.startswith('g_geno_')]
    env_cols = [c for c in df.columns if c.startswith('g_env_')]
    # get task names
    task_names = [c.replace('g_geno_', '') for c in geno_cols]
    epochs = df['epoch'].values
    for tname in task_names:
        ggen = df[f'g_geno_{tname}'].values
        genv = df[f'g_env_{tname}'].values
        plt.figure(figsize=(8,4))
        plt.plot(epochs, ggen, '-o', label='g_geno')
        plt.plot(epochs, genv, '-s', label='g_env')
        plt.ylim(-0.05, 1.05)
        plt.xlabel('Epoch')
        plt.ylabel('Gate value')
        plt.title(f'Gates over Epochs ({tname})')
        plt.grid(True, alpha=0.3)
        plt.legend()
        save_path = os.path.join(save_dir, f'gates_timeseries_{tname}_{current_time}.png')
        plt.savefig(save_path, dpi=200, bbox_inches='tight')
        plt.close()
        print(f"Saved gate timeseries for {tname} to {save_path}")


def plot_training_metrics(metrics_df, save_dir, task_name):
    """绘制训练指标随epoch变化的图像"""
    epochs = metrics_df['epoch']

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # 1. 绘制RMSE和Pearson相关系数
    ax1 = axes[0, 0]
    ax1.plot(epochs, metrics_df['rmse'], 'b-', linewidth=2, label='RMSE')
    ax1.set_xlabel('Epoch')
    ax1.set_ylabel('RMSE', color='b')
    ax1.tick_params(axis='y', labelcolor='b')
    ax1.grid(True, alpha=0.3)
    ax1.set_title(f'RMSE over Epochs ({task_name})')
    ax1.legend(loc='upper left')

    ax1_r = ax1.twinx()
    ax1_r.plot(epochs, metrics_df['pearson'], 'r-', linewidth=2, label='Pearson')
    ax1_r.set_ylabel('Pearson Correlation', color='r')
    ax1_r.tick_params(axis='y', labelcolor='r')
    ax1_r.legend(loc='upper right')

    # 2. 绘制训练损失
    ax2 = axes[0, 1]
    ax2.plot(epochs, metrics_df['train_loss'], 'g-', linewidth=2)
    ax2.set_xlabel('Epoch')
    ax2.set_ylabel('Training Loss')
    ax2.grid(True, alpha=0.3)
    ax2.set_title(f'Training Loss over Epochs ({task_name})')

    # 3. 绘制gate值变化
    ax3 = axes[1, 0]
    ax3.plot(epochs, metrics_df['g_geno'], 'b-', linewidth=2, label='g_geno', marker='o', markersize=4)
    ax3.plot(epochs, metrics_df['g_env'], 'r-', linewidth=2, label='g_env', marker='s', markersize=4)
    ax3.set_xlabel('Epoch')
    ax3.set_ylabel('Gate Values')
    ax3.grid(True, alpha=0.3)
    ax3.set_title(f'Gate Values over Epochs ({task_name})')
    ax3.legend()
    ax3.set_ylim(0, 1.1)  # gate值通常范围是0-1

    # 4. 绘制gate值的差值
    ax4 = axes[1, 1]
    gate_diff = metrics_df['g_geno'] - metrics_df['g_env']
    colors = ['g' if diff > 0 else 'r' for diff in gate_diff]
    bars = ax4.bar(epochs, np.abs(gate_diff), color=colors, alpha=0.7)
    ax4.set_xlabel('Epoch')
    ax4.set_ylabel('|g_geno - g_env|')
    ax4.grid(True, alpha=0.3)
    ax4.set_title(f'Gate Difference over Epochs ({task_name})')

    # 添加数值标签
    for bar, diff in zip(bars, gate_diff):
        height = bar.get_height()
        ax4.text(bar.get_x() + bar.get_width() / 2., height + 0.01,
                 f'{diff:.3f}', ha='center', va='bottom', fontsize=8)

    # 添加子图间的说明
    fig.text(0.5, 0.02, f'Training Progress for Task: {task_name}',
             ha='center', fontsize=12, fontweight='bold')

    plt.tight_layout()

    # 保存图像
    save_path = os.path.join(save_dir, f'training_metrics_{task_name}_{current_time}.png')
    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close()

    print(f"Saved training metrics plot to {save_path}")

    # 另外单独保存一个更简洁的版本用于快速查看
    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Gate值变化
    ax1.plot(epochs, metrics_df['g_geno'], 'b-', linewidth=2, label='g_geno')
    ax1.plot(epochs, metrics_df['g_env'], 'r-', linewidth=2, label='g_env')
    ax1.set_xlabel('Epoch')
    ax1.set_ylabel('Gate Values')
    ax1.grid(True, alpha=0.3)
    ax1.set_title(f'Gate Values Evolution ({task_name})')
    ax1.legend()

    # 性能指标
    ax2_twin = ax2.twinx()
    l1, = ax2.plot(epochs, metrics_df['rmse'], 'b-', linewidth=2, label='RMSE')
    l2, = ax2_twin.plot(epochs, metrics_df['pearson'], 'r-', linewidth=2, label='Pearson')
    ax2.set_xlabel('Epoch')
    ax2.set_ylabel('RMSE', color='b')
    ax2_twin.set_ylabel('Pearson Correlation', color='r')
    ax2.grid(True, alpha=0.3)
    ax2.set_title(f'Performance Metrics ({task_name})')

    # 合并图例
    lines = [l1, l2]
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, loc='upper center')

    plt.tight_layout()
    save_path2 = os.path.join(save_dir, f'training_summary_{task_name}_{current_time}.png')
    plt.savefig(save_path2, dpi=300, bbox_inches='tight')
    plt.close()

    return save_path, save_path2

def train_single_task(args):
    # choose device based on file-level PREFERRED_DEVICE
    if PREFERRED_DEVICE.lower().startswith('cuda') and torch.cuda.is_available():
        try:
            device = torch.device(PREFERRED_DEVICE)
        except Exception:
            # fallback
            device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    else:
        device = torch.device('cpu')
    print(f"Using device: {device} (preferred: {PREFERRED_DEVICE})")

    # 创建保存结果的目录
    # allow task name or 'all'
    task_arg = args.task
    result_dir = f'results_{task_arg}_{current_time}'
    os.makedirs(result_dir, exist_ok=True)
    print(f"Results will be saved to: {result_dir}")

    # load data (same paths as main_v3)
    geno_file_csv = "data/aligned_GENO.csv"
    geno_file_par = "data/aligned_GENO.parquet"
    pheno_file_csv = "data/South_PHENO.csv"
    pheno_file_par = "data/South_PHENO.parquet"
    ecov_file_csv = "data/aligned_ECOV.csv"
    ecov_file_par = "data/aligned_ECOV.parquet"

    env_data = load_or_convert_data(ecov_file_csv, ecov_file_par)
    snp_data = load_or_convert_data(geno_file_csv, geno_file_par)
    y_data = load_or_convert_data(pheno_file_csv, pheno_file_par)

    target_columns = ['yield', 'silking', 'anthesis', 'plants_stand', 'grain_moisture', 'anthesis_GDD', 'silking_GDD']

    # determine tasks to train: single task name or 'all' or comma-separated list
    if args.task == 'all':
        selected_tasks = target_columns
    elif ',' in args.task:
        selected_tasks = [t.strip() for t in args.task.split(',')]
    else:
        assert args.task in target_columns, "task must be one of target_columns or 'all' or comma-separated list"
        selected_tasks = [args.task]

    # filter NaNs across selected tasks
    y_sel = y_data[selected_tasks]
    missing_mask = y_sel.isna().any(axis=1)
    if missing_mask.sum() > 0:
        common_index = y_sel.index
        y_sel = y_sel[~missing_mask]
        env_data = env_data.loc[common_index[~missing_mask]]
        snp_data = snp_data.loc[common_index[~missing_mask]]

    # preprocessing similar to main_v3
    env_data = env_data.drop(env_data.columns[0], axis=1).reset_index(drop=True).to_numpy()
    snp_data = snp_data.drop(snp_data.columns[0], axis=1).reset_index(drop=True).to_numpy()
    y_sel = y_sel.reset_index(drop=True).to_numpy()

    # normalize target (per-column)
    y_mean = np.mean(y_sel, axis=0)
    y_std = np.std(y_sel, axis=0)
    y_sel = (y_sel - y_mean) / (y_std + 1e-9)

    geno = torch.tensor(snp_data, dtype=torch.float32)
    env = torch.tensor(env_data, dtype=torch.float32)
    target = torch.tensor(y_sel, dtype=torch.float32)

    from sklearn.model_selection import train_test_split
    geno_trainval, geno_test, env_trainval, env_test, target_trainval, target_test = train_test_split(
        geno, env, target, test_size=0.2, random_state=42
    )
    geno_train, geno_val, env_train, env_val, target_train, target_val = train_test_split(
        geno_trainval, env_trainval, target_trainval, test_size=0.2, random_state=42
    )

    # config
    config = {
        'hidden_dim': 2048,
        'dropout_rate': 0.2,
        'lr': 3e-4,
        'batch_size': 128,
        'weight_decay': 1e-5
    }
    # allow override from args (grid search will pass these)
    base_lr = 0.0005
    gate_lr_mul = 1.0
    task_rel_lr_mul = 1.0
    task_query_lr_mul = 5.0
    weight_decay = 0.0001

    num_tasks = len(selected_tasks)
    model = MultiTaskGatedXAttModel(
        geno_dim=geno.shape[1],
        env_dim=env.shape[1],
        hidden_dim=config['hidden_dim'],
        dropout_rate=config['dropout_rate'],
        num_tasks=num_tasks
    ).to(device)

    # build optimizer parameter groups: base, gated_fusion (GateMLP), task_relationship, task_queries
    base_params = []
    gate_params = []
    task_rel_params = []
    task_query_params = []
    for n, p in model.named_parameters():
        if 'task_relationship' in n:
            task_rel_params.append(p)
        elif 'task_queries' in n:
            task_query_params.append(p)
        elif 'gated_fusion' in n or 'gate' in n:
            gate_params.append(p)
        else:
            base_params.append(p)

    param_groups = [
        {'params': base_params, 'lr': base_lr, 'weight_decay': weight_decay},
    ]
    if len(gate_params) > 0:
        param_groups.append({'params': gate_params, 'lr': base_lr * gate_lr_mul, 'weight_decay': weight_decay})
    if len(task_rel_params) > 0:
        param_groups.append({'params': task_rel_params, 'lr': base_lr * task_rel_lr_mul, 'weight_decay': weight_decay})
    if len(task_query_params) > 0:
        param_groups.append({'params': task_query_params, 'lr': base_lr * task_query_lr_mul, 'weight_decay': weight_decay})

    optimizer = optim.AdamW(param_groups)
    train_loader = DataLoader(TensorDataset(geno_train, env_train, target_train), batch_size=config['batch_size'], shuffle=True)
    test_loader = DataLoader(TensorDataset(geno_test, env_test, target_test), batch_size=config['batch_size'], shuffle=False)

    epochs = args.epochs

    # 初始化记录器
    training_metrics = []
    best_val_loss = float('inf')
    best_epoch = 0

    for epoch in range(epochs):
        model.train()
        epoch_loss = 0.0
        for b_geno, b_env, b_target in train_loader:
            b_geno = b_geno.to(device); b_env = b_env.to(device); b_target = b_target.to(device)
            optimizer.zero_grad()
            outputs, gates, task_weight_loss = model(b_geno, b_env)  # outputs: [B, T]

            # per-task MSE losses
            # b_target: [B, T] or [B,1]
            if outputs.dim() == 1:
                outputs = outputs.unsqueeze(1)
            if b_target.dim() == 1:
                b_target = b_target.unsqueeze(1)

            per_task_losses = torch.mean((outputs - b_target) ** 2, dim=0)  # [T]
            if getattr(args, 'disable_task_weighting', False):
                loss = per_task_losses.mean()
            else:
                loss = task_weight_loss(per_task_losses)

            # backward
            loss.backward()

            # collect gradient diagnostics before optimizer.step()
            # gate params grad norm
            gate_grad_norm = None
            task_rel_grad_norm = None
            taskquery_grad_norms = None
            # compute norms
            gate_norms = []
            taskrel_norms = []
            taskquery_norms = None
            for n, p in model.named_parameters():
                if p.grad is None:
                    continue
                if 'gated_fusion' in n or 'gate' in n:
                    gate_norms.append(p.grad.detach().cpu().norm().item())
                if 'task_relationship' in n:
                    taskrel_norms.append(p.grad.detach().cpu().norm().item())
                if 'task_queries' in n:
                    # p.grad shape [T, H]
                    gvals = p.grad.detach().cpu().norm(dim=1).numpy()
                    taskquery_norms = gvals.tolist()
            gate_grad_norm = float(np.mean(gate_norms)) if len(gate_norms) > 0 else 0.0
            task_rel_grad_norm = float(np.mean(taskrel_norms)) if len(taskrel_norms) > 0 else 0.0
            taskquery_grad_list = taskquery_norms if taskquery_norms is not None else [0.0]*num_tasks

            optimizer.step()
            epoch_loss += loss.item()
        avg_train_loss = epoch_loss / len(train_loader)
        print(f"Epoch {epoch+1}/{epochs}, train loss {epoch_loss/len(train_loader):.6f}")

        # eval and save gate heatmap
        model.eval()
        all_outputs = []
        all_targets = []
        with torch.no_grad():
            for b_geno, b_env, b_target in test_loader:
                outputs, _, _ = model(b_geno.to(device), b_env.to(device))
                all_outputs.append(outputs.cpu().numpy())
                all_targets.append(b_target.numpy())
        all_outputs = np.concatenate(all_outputs, axis=0)
        all_targets = np.concatenate(all_targets, axis=0)

        # compute per-task RMSE and Pearson
        task_rmses = []
        task_pearsons = []
        T = all_outputs.shape[1]
        for t in range(T):
            pred_t = all_outputs[:, t]
            true_t = all_targets[:, t]
            rmse_t = np.sqrt(np.mean((pred_t - true_t) ** 2))
            task_rmses.append(rmse_t)
            # Pearson may be NaN if constant; handle safely
            try:
                p = np.corrcoef(pred_t, true_t)[0, 1]
            except Exception:
                p = np.nan
            task_pearsons.append(p)

        # aggregate metrics (mean over tasks)
        rmse = float(np.nanmean(task_rmses))
        pearson = float(np.nanmean([p for p in task_pearsons if not np.isnan(p)])) if any([not np.isnan(p) for p in task_pearsons]) else float('nan')

        # 获取gate值（每任务）
        g_geno, g_env = model.get_last_gates()  # numpy arrays of shape [T]
        if g_geno is not None:
            g_geno_list = [float(x) for x in g_geno.flatten().tolist()]
            g_env_list = [float(x) for x in g_env.flatten().tolist()]
            g_geno_mean = float(np.mean(g_geno_list))
            g_env_mean = float(np.mean(g_env_list))
        else:
            g_geno_list = []
            g_env_list = []
            g_geno_mean = 0.0
            g_env_mean = 0.0

        # taskquery_grad_list and gate/task_rel grad norms from last backward in this epoch
        # (if computed above in the loop)
        # If not present, default zeros
        try:
            tq_grad = taskquery_grad_list
        except NameError:
            tq_grad = [0.0] * num_tasks
        try:
            gate_grad_norm_epoch = gate_grad_norm
        except NameError:
            gate_grad_norm_epoch = 0.0
        try:
            task_rel_grad_norm_epoch = task_rel_grad_norm
        except NameError:
            task_rel_grad_norm_epoch = 0.0

        print(f"  Validation - RMSE: {rmse:.4f}, Pearson: {pearson:.4f}, g_geno(mean): {g_geno_mean:.4f}, g_env(mean): {g_env_mean:.4f}")

        # 保存当前epoch的指标
        metrics = {
            'epoch': epoch + 1,
            'train_loss': avg_train_loss,
            'rmse': rmse,
            'pearson': pearson,
            'g_geno': g_geno_mean,
            'g_env': g_env_mean
        }
        # add per-task gate columns
        for idx, tname in enumerate(selected_tasks):
            try:
                metrics[f'g_geno_{tname}'] = g_geno_list[idx]
            except Exception:
                metrics[f'g_geno_{tname}'] = np.nan
            try:
                metrics[f'g_env_{tname}'] = g_env_list[idx]
            except Exception:
                metrics[f'g_env_{tname}'] = np.nan
        # add per-task rmse/pearson
        for idx, tname in enumerate(selected_tasks):
            try:
                metrics[f'rmse_{tname}'] = task_rmses[idx]
            except Exception:
                metrics[f'rmse_{tname}'] = np.nan
            try:
                metrics[f'pearson_{tname}'] = task_pearsons[idx]
            except Exception:
                metrics[f'pearson_{tname}'] = np.nan
        # add gradient diagnostics
        metrics['gate_param_grad_norm'] = gate_grad_norm_epoch
        metrics['task_rel_grad_norm'] = task_rel_grad_norm_epoch
        for idx, tname in enumerate(selected_tasks):
            metrics[f'taskquery_gradnorm_{tname}'] = float(tq_grad[idx]) if idx < len(tq_grad) else 0.0
        training_metrics.append(metrics)

        # 保存最佳模型
        if rmse < best_val_loss:
            best_val_loss = rmse
            best_epoch = epoch + 1
            best_model_path = os.path.join(result_dir, f"best_model_{task_arg}.pth")
            torch.save({
                'epoch': epoch + 1,
                'model_state_dict': model.state_dict(),
                'optimizer_state_dict': optimizer.state_dict(),
                'train_loss': avg_train_loss,
                'val_rmse': rmse,
                'val_pearson': pearson,
                'g_geno': g_geno_list,
                'g_env': g_env_list,
                'y_mean': y_mean,
                'y_std': y_std
            }, best_model_path)
            print(f"  Saved best model to {best_model_path}")

        # 保存gate热图
        # 保存gate热图
        if g_geno is not None and (epoch + 1) % args.save_gate_freq == 0:
            plot_gate_heatmap(g_geno, g_env, selected_tasks,
                              save_dir=result_dir,
                              prefix=f"gates_{task_arg}_ep{epoch + 1}")

        # 保存任务关系热图
        if (epoch + 1) % args.save_rel_freq == 0:
            rel = model.get_task_relationships()
            plot_task_relationship_heatmap(rel, selected_tasks, save_dir=result_dir,
                                           prefix=f"task_rel_{task_arg}_ep{epoch + 1}")

        # 训练完成后，保存训练指标到CSV文件
    metrics_df = pd.DataFrame(training_metrics)
    csv_path = os.path.join(result_dir, f'training_metrics_{task_arg}_{current_time}.csv')
    metrics_df.to_csv(csv_path, index=False)
    print(f"\nSaved training metrics to {csv_path}")
    # additionally save per-task gate timeseries plots from CSV
    try:
        plot_gates_from_csv(csv_path, save_dir=result_dir)
    except Exception as e:
        print(f"Failed to plot gates from CSV: {e}")

    # 显示最终训练结果
    print(f"\n{'=' * 60}")
    print(f"Training completed for task(s): {task_arg}")
    print(f"Best epoch: {best_epoch} with RMSE: {best_val_loss:.4f}")
    print(f"Final epoch metrics:")
    print(f"  Train loss: {metrics_df['train_loss'].iloc[-1]:.6f}")
    print(f"  RMSE: {metrics_df['rmse'].iloc[-1]:.4f}")
    print(f"  Pearson: {metrics_df['pearson'].iloc[-1]:.4f}")
    print(f"  g_geno: {metrics_df['g_geno'].iloc[-1]:.4f}")
    print(f"  g_env: {metrics_df['g_env'].iloc[-1]:.4f}")
    print(f"{'=' * 60}\n")

    # 绘制训练指标变化图
    plot_path1, plot_path2 = plot_training_metrics(metrics_df, result_dir, task_arg)

    # final save
    torch.save({'model_state_dict': model.state_dict(),
                'y_mean': y_mean, 'y_std': y_std}, f"gated_model_{task_arg}_{current_time}.pth")
    print("Saved model.")
    # return summary for programmatic use (grid search)
    try:
        return {
            'result_dir': result_dir,
            'best_val_rmse': best_val_loss,
            'best_epoch': best_epoch,
            'metrics_csv': csv_path
        }
    except Exception:
        return None

def main():
    parser = argparse.ArgumentParser(description="Train gated cross-attention model (single or multi-task)")
    parser.add_argument('--task', type=str, default='all',
                        help='Task name (e.g., yield) or \"all\" or comma-separated list')
    parser.add_argument('--epochs', type=int, default=10)
    parser.add_argument('--disable_task_weighting', action='store_true', default=False,
                        help='Disable uncertainty-based task loss weighting')
    parser.add_argument('--save_gate_freq', type=int, default=5, help='Save gate heatmap every N epochs')
    parser.add_argument('--save_rel_freq', type=int, default=5, help='Save task relationship heatmap every N epochs')
    # grid search options
    parser.add_argument('--do_grid_search', action='store_true', default=False, help='Run grid search before final training')
    parser.add_argument('--search_epochs', type=int, default=6, help='Number of epochs for each grid search trial')
    parser.add_argument('--final_epochs', type=int, default=100, help='Number of epochs for final training using best config')
    args = parser.parse_args()

    def set_seeds(seed=42):
        random.seed(seed)
        np.random.seed(seed)
        torch.manual_seed(seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(seed)

    if args.do_grid_search:
        # define small search space (can be extended)
        search_space = {
            'base_lr': [1e-3, 5e-4, 1e-4],
            'gate_lr_mul': [1.0, 3.0, 5.0],
            'task_rel_lr_mul': [1.0, 5.0, 10.0],
            'task_query_lr_mul': [1.0, 3.0, 5.0],
            'weight_decay': [1e-4, 1e-5]
        }
        keys = list(search_space.keys())
        combos = list(itertools.product(*[search_space[k] for k in keys]))
        print(f"Grid search running {len(combos)} combinations")
        best_cfg = None
        best_score = float('inf')
        for i, vals in enumerate(combos):
            cfg = dict(zip(keys, vals))
            print(f"[Grid {i+1}/{len(combos)}] Testing {cfg}")
            class GArgs: pass
            gargs = GArgs()
            gargs.task = args.task
            gargs.epochs = args.search_epochs
            gargs.disable_task_weighting = args.disable_task_weighting
            gargs.save_gate_freq = args.save_gate_freq
            gargs.save_rel_freq = args.save_rel_freq
            gargs.base_lr = cfg['base_lr']
            gargs.gate_lr_mul = cfg['gate_lr_mul']
            gargs.task_rel_lr_mul = cfg['task_rel_lr_mul']
            gargs.task_query_lr_mul = cfg['task_query_lr_mul']
            gargs.weight_decay = cfg['weight_decay']
            set_seeds(42 + i)
            summary = train_single_task(gargs)
            score = summary['best_val_rmse'] if summary is not None else float('inf')
            print(f" -> score {score:.6f}")
            if score < best_score:
                best_score = score
                best_cfg = cfg
        print(f"Grid search best config: {best_cfg} score {best_score:.6f}")
        # now run final training with best config for all tasks
        if best_cfg is None:
            print("No best config found; running with default args")
            train_single_task(args)
        else:
            print("Running final training with best config...")
            class FArgs: pass
            fargs = FArgs()
            fargs.task = args.task
            fargs.epochs = args.final_epochs
            fargs.disable_task_weighting = args.disable_task_weighting
            fargs.save_gate_freq = args.save_gate_freq
            fargs.save_rel_freq = args.save_rel_freq
            fargs.base_lr = best_cfg['base_lr']
            fargs.gate_lr_mul = best_cfg['gate_lr_mul']
            fargs.task_rel_lr_mul = best_cfg['task_rel_lr_mul']
            fargs.task_query_lr_mul = best_cfg['task_query_lr_mul']
            fargs.weight_decay = best_cfg['weight_decay']
            set_seeds(42)
            train_single_task(fargs)
    else:
        train_single_task(args)

if __name__ == '__main__':
    main()





