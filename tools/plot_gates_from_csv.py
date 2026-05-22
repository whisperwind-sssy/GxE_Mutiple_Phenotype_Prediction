#!/usr/bin/env python3
"""
读取由 main_gatedxatt.py 保存的 training_metrics_<task>_<time>.csv，
生成每个任务的 g_geno / g_env 随 epoch 变化图（单图文件），并可选生成合并图。

用法:
  python tools/plot_gates_from_csv.py --csv path/to/training_metrics_all_20260101_123456.csv --outdir results/plots
"""
import os
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

sns.set(style="whitegrid")

def infer_task_names(df):
    """从 CSV 列名推断任务名称，查找列名形如 g_geno_<task>"""
    geno_cols = [c for c in df.columns if c.startswith('g_geno_')]
    task_names = [c.replace('g_geno_', '') for c in geno_cols]
    return task_names

def plot_single_task(df, task, outdir, prefix=None, ylim=(0,1)):
    ggen_col = f"g_geno_{task}"
    genv_col = f"g_env_{task}"
    if ggen_col not in df.columns and 'g_geno' in df.columns:
        ggen = df['g_geno'].values
    elif ggen_col in df.columns:
        ggen = df[ggen_col].values
    else:
        print(f"[WARN] 找不到列 {ggen_col}，跳过 {task}")
        return

    if genv_col not in df.columns and 'g_env' in df.columns:
        genv = df['g_env'].values
    elif genv_col in df.columns:
        genv = df[genv_col].values
    else:
        print(f"[WARN] 找不到列 {genv_col}，跳过 {task}")
        return

    epochs = df['epoch'].values if 'epoch' in df.columns else np.arange(1, len(ggen)+1)

    plt.figure(figsize=(8,4))
    plt.plot(epochs, ggen, '-o', label='g_geno', markersize=4)
    plt.plot(epochs, genv, '-s', label='g_env', markersize=4)
    plt.ylim(ylim[0]-0.05, ylim[1]+0.05)
    plt.xlabel('Epoch')
    plt.ylabel('Gate value')
    plt.title(f'Gates over Epochs ({task})')
    plt.legend()
    plt.grid(alpha=0.3)
    fname = f"gates_timeseries_{task}"
    if prefix:
        fname = f"{prefix}_{fname}"
    save_path = os.path.join(outdir, f"{fname}.png")
    plt.tight_layout()
    plt.savefig(save_path, dpi=200)
    plt.close()
    print(f"Saved {save_path}")

def plot_all_tasks_grid(df, tasks, outdir, prefix=None, ncols=3, ylim=(0,1)):
    n = len(tasks)
    ncols = min(ncols, n) if n>0 else 1
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4*ncols, 3*nrows), squeeze=False)
    epochs = df['epoch'].values if 'epoch' in df.columns else np.arange(1, len(df)+1)
    for idx, task in enumerate(tasks):
        r = idx // ncols
        c = idx % ncols
        ax = axes[r][c]
        ggen_col = f"g_geno_{task}"
        genv_col = f"g_env_{task}"
        if ggen_col in df.columns:
            ggen = df[ggen_col].values
        elif 'g_geno' in df.columns:
            ggen = df['g_geno'].values
        else:
            ggen = None
        if genv_col in df.columns:
            genv = df[genv_col].values
        elif 'g_env' in df.columns:
            genv = df['g_env'].values
        else:
            genv = None
        if ggen is None and genv is None:
            ax.text(0.5,0.5, f'No gate cols for {task}', ha='center', va='center')
            ax.set_axis_off()
            continue
        if ggen is not None:
            ax.plot(epochs, ggen, '-o', label='g_geno', markersize=3)
        if genv is not None:
            ax.plot(epochs, genv, '-s', label='g_env', markersize=3)
        ax.set_ylim(ylim[0]-0.05, ylim[1]+0.05)
        ax.set_title(task)
        ax.grid(alpha=0.2)
        if idx == 0:
            ax.legend()
    # turn off empty axes
    for idx in range(n, nrows*ncols):
        r = idx // ncols
        c = idx % ncols
        axes[r][c].set_axis_off()
    plt.tight_layout()
    fname = "gates_timeseries_all"
    if prefix:
        fname = f"{prefix}_{fname}"
    save_path = os.path.join(outdir, f"{fname}.png")
    plt.savefig(save_path, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved combined grid to {save_path}")

def main():
    parser = argparse.ArgumentParser(description="Plot per-task gate timeseries from training metrics CSV")
    parser.add_argument('--csv', type=str, required=True, help='Path to training metrics CSV')
    parser.add_argument('--outdir', type=str, default='results/gate_plots', help='Output directory for plots')
    parser.add_argument('--tasks', type=str, default=None, help='Comma-separated task names to plot (default: infer from CSV)')
    parser.add_argument('--combine', action='store_true', help='Also generate combined grid plot')
    parser.add_argument('--prefix', type=str, default=None, help='Prefix for output filenames')
    parser.add_argument('--ylim', type=float, nargs=2, default=(0.0,1.0), help='y-axis limits (min max)')
    parser.add_argument('--ncols', type=int, default=3, help='Columns for combined grid')
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    df = pd.read_csv(args.csv)
    if args.tasks:
        tasks = [t.strip() for t in args.tasks.split(',')]
    else:
        tasks = infer_task_names(df)
    if len(tasks) == 0:
        print("No tasks inferred from CSV. Ensure columns named like 'g_geno_<task>' exist.")
        return

    for t in tasks:
        plot_single_task(df, t, args.outdir, prefix=args.prefix, ylim=args.ylim)

    if args.combine:
        plot_all_tasks_grid(df, tasks, args.outdir, prefix=args.prefix, ncols=args.ncols, ylim=args.ylim)

if __name__ == '__main__':
    main()


