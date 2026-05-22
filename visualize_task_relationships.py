"""
Task Relationship Matrix Visualization and Analysis Script
For explicitly studying correlations between tasks in multi-task learning models
"""
import torch
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from models.interaction_model_v3 import MultiTaskInteractionModel
import os
import argparse
from pathlib import Path

# Set font
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial', 'sans-serif']
plt.rcParams['axes.unicode_minus'] = False

def load_model_and_relationships(model_path, device='cpu'):
    """
    Load task relationship matrix from saved model file
    
    Args:
        model_path: Model file path
        device: Device ('cpu' or 'cuda')
    
    Returns:
        task_relationships: Task relationship matrix
        task_weights: Task weights
        config: Model configuration
        task_names: Task name list (if available)
    """
    checkpoint = torch.load(model_path, map_location=device, weights_only=False)
    
    task_relationships = checkpoint.get('task_relationships', None)
    task_weights = checkpoint.get('task_weights', None)
    config = checkpoint.get('config', {})
    
    # If relationship matrix not saved in model file, try loading from model state
    if task_relationships is None:
        print("Warning: Task relationship matrix not found in model file, attempting to load from model state...")
        # Need to know number of tasks
        num_tasks = config.get('num_tasks', None)
        if num_tasks is None:
            raise ValueError("Cannot determine number of tasks, please check model file")
        
        # Create model and load state
        model = MultiTaskInteractionModel(
            geno_dim=1,  # Temporary value, only for loading
            env_dim=1,
            hidden_dim=config.get('hidden_dim', 512),
            dropout_rate=config.get('dropout_rate', 0.2),
            num_tasks=num_tasks
        )
        model.load_state_dict(checkpoint['model_state_dict'])
        model.eval()
        
        task_relationships = model.get_task_relationships()
        task_weights = model.get_task_weights()
    
    return task_relationships, task_weights, config

def plot_heatmap(task_relationships, task_names, save_path=None, title="Task Relationship Matrix Heatmap"):
    """
    Plot heatmap of task relationship matrix
    
    Args:
        task_relationships: Task relationship matrix [num_tasks, num_tasks]
        task_names: Task name list
        save_path: Save path
        title: Plot title
    """
    if isinstance(task_relationships, torch.Tensor):
        matrix = task_relationships.detach().cpu().numpy()
    else:
        matrix = np.array(task_relationships)
    
    plt.figure(figsize=(12, 10))
    
    # Use more aesthetic color scheme
    sns.heatmap(matrix, 
                annot=True, 
                fmt='.3f',
                cmap='RdYlBu_r',  # Red-Yellow-Blue colormap, reversed to highlight high values
                center=0,
                vmin=0,
                vmax=1,
                square=True,
                linewidths=0.5,
                cbar_kws={"shrink": 0.8, "label": "Relationship Strength"},
                xticklabels=task_names,
                yticklabels=task_names)
    
    plt.title(title, fontsize=16, fontweight='bold', pad=20)
    plt.xlabel('Target Task', fontsize=12)
    plt.ylabel('Source Task', fontsize=12)
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Heatmap saved to: {save_path}")
    else:
        plt.show()
    
    plt.close()

def plot_network_graph(task_relationships, task_names, save_path=None, threshold=0.1):
    """
    Plot task relationship network graph (only show connections above threshold)
    
    Args:
        task_relationships: Task relationship matrix
        task_names: Task name list
        save_path: Save path
        threshold: Minimum threshold for displaying connections
    """
    try:
        import networkx as nx
    except ImportError:
        print("Warning: networkx library required to plot network graph")
        print("Please run: pip install networkx")
        return
    
    if isinstance(task_relationships, torch.Tensor):
        matrix = task_relationships.detach().cpu().numpy()
    else:
        matrix = np.array(task_relationships)
    
    # Create directed graph
    G = nx.DiGraph()
    
    # Add nodes
    for i, name in enumerate(task_names):
        G.add_node(i, label=name)
    
    # Add edges (only when relationship strength exceeds threshold)
    for i in range(len(task_names)):
        for j in range(len(task_names)):
            if i != j and matrix[i, j] > threshold:
                G.add_edge(i, j, weight=matrix[i, j])
    
    # Plot network graph
    plt.figure(figsize=(14, 10))
    
    # Use spring layout
    pos = nx.spring_layout(G, k=2, iterations=50)
    
    # Draw nodes
    nx.draw_networkx_nodes(G, pos, 
                          node_color='lightblue',
                          node_size=2000,
                          alpha=0.9)
    
    # Draw edges, line width related to weight
    edges = G.edges()
    weights = [G[u][v]['weight'] for u, v in edges]
    nx.draw_networkx_edges(G, pos,
                          width=[w * 5 for w in weights],
                          alpha=0.6,
                          edge_color='gray',
                          arrows=True,
                          arrowsize=20,
                          arrowstyle='->')
    
    # Add labels
    labels = {i: name for i, name in enumerate(task_names)}
    nx.draw_networkx_labels(G, pos, labels, font_size=10, font_weight='bold')
    
    # Add edge weight labels
    edge_labels = {(u, v): f'{G[u][v]["weight"]:.2f}' 
                   for u, v in edges if G[u][v]['weight'] > threshold}
    nx.draw_networkx_edge_labels(G, pos, edge_labels, font_size=8)
    
    plt.title(f'Task Relationship Network Graph (Threshold > {threshold})', fontsize=16, fontweight='bold')
    plt.axis('off')
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Network graph saved to: {save_path}")
    else:
        plt.show()
    
    plt.close()

def analyze_task_relationships(task_relationships, task_names):
    """
    Analyze task relationship matrix and output statistics
    
    Args:
        task_relationships: Task relationship matrix
        task_names: Task name list
    """
    if isinstance(task_relationships, torch.Tensor):
        matrix = task_relationships.detach().cpu().numpy()
    else:
        matrix = np.array(task_relationships)
    
    num_tasks = len(task_names)
    
    print("\n" + "="*60)
    print("Task Relationship Matrix Analysis Report")
    print("="*60)
    
    # 1. Diagonal values (self-correlation)
    print("\n1. Task Self-Correlation Strength (Diagonal Values):")
    for i, name in enumerate(task_names):
        print(f"   {name}: {matrix[i, i]:.4f}")
    
    # 2. Average cross-correlation
    print("\n2. Task Average Cross-Correlation Strength (Excluding Self):")
    for i, name in enumerate(task_names):
        mask = np.ones(num_tasks, dtype=bool)
        mask[i] = False
        avg_corr = np.mean(matrix[i, mask])
        print(f"   {name}: {avg_corr:.4f}")
    
    # 3. Strongest correlation pairs
    print("\n3. Strongest Task Correlation Pairs (Top 5):")
    # Create index pairs and corresponding values
    pairs = []
    for i in range(num_tasks):
        for j in range(num_tasks):
            if i != j:
                pairs.append((i, j, matrix[i, j]))
    
    pairs.sort(key=lambda x: x[2], reverse=True)
    for idx, (i, j, val) in enumerate(pairs[:5]):
        print(f"   {idx+1}. {task_names[i]} -> {task_names[j]}: {val:.4f}")
    
    # 4. Task centrality (out-degree)
    print("\n4. Task Centrality (Out-Degree Sum, indicating task's influence on other tasks):")
    out_degrees = np.sum(matrix, axis=1)
    sorted_indices = np.argsort(out_degrees)[::-1]
    for idx in sorted_indices:
        print(f"   {task_names[idx]}: {out_degrees[idx]:.4f}")
    
    # 5. Task receptivity (in-degree)
    print("\n5. Task Receptivity (In-Degree Sum, indicating task's influence from other tasks):")
    in_degrees = np.sum(matrix, axis=0)
    sorted_indices = np.argsort(in_degrees)[::-1]
    for idx in sorted_indices:
        print(f"   {task_names[idx]}: {in_degrees[idx]:.4f}")
    
    # 6. Matrix symmetry
    print("\n6. Relationship Matrix Symmetry Analysis:")
    diff = np.abs(matrix - matrix.T)
    avg_diff = np.mean(diff)
    max_diff = np.max(diff)
    print(f"   Average Asymmetry: {avg_diff:.4f}")
    print(f"   Maximum Asymmetry: {max_diff:.4f}")
    if avg_diff < 0.05:
        print("   Conclusion: Matrix is essentially symmetric, task relationships are bidirectional")
    else:
        print("   Conclusion: Matrix is asymmetric, task relationships have directionality")
    
    print("\n" + "="*60)

def plot_task_weights(task_weights, task_names, save_path=None, log_vars=None):
    """
    Plot task weight bar chart
    
    Args:
        task_weights: Task weight vector
        task_names: Task name list
        save_path: Save path
        log_vars: log_vars parameter (optional, for displaying original values)
    """
    if isinstance(task_weights, torch.Tensor):
        weights = task_weights.detach().cpu().numpy()
    else:
        weights = np.array(task_weights)
    
    # Calculate log_vars (if not provided)
    if log_vars is None:
        log_vars = -np.log(weights + 1e-8)  # Reverse calculation, avoid log(0)
    elif isinstance(log_vars, torch.Tensor):
        log_vars = log_vars.detach().cpu().numpy()
    else:
        log_vars = np.array(log_vars)
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: weight values
    bars1 = ax1.bar(range(len(task_names)), weights, 
                   color='steelblue', alpha=0.7, edgecolor='black')
    
    # Add value labels
    for i, (bar, weight) in enumerate(zip(bars1, weights)):
        ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + max(weights)*0.02,
                f'{weight:.3f}', ha='center', va='bottom', fontweight='bold', fontsize=9)
    
    ax1.set_xlabel('Task', fontsize=12)
    ax1.set_ylabel('Weight Value (exp(-log_vars))', fontsize=12)
    ax1.set_title('Task Loss Weights', fontsize=14, fontweight='bold')
    ax1.set_xticks(range(len(task_names)))
    ax1.set_xticklabels(task_names, rotation=45, ha='right')
    ax1.grid(axis='y', alpha=0.3, linestyle='--')
    
    # Right plot: log_vars values
    bars2 = ax2.bar(range(len(task_names)), log_vars, 
                   color='coral', alpha=0.7, edgecolor='black')
    
    # Add value labels
    for i, (bar, log_var) in enumerate(zip(bars2, log_vars)):
        ax2.text(bar.get_x() + bar.get_width()/2, 
                bar.get_height() + (0.1 if log_var >= 0 else -0.1) * max(abs(log_vars)),
                f'{log_var:.3f}', ha='center', 
                va='bottom' if log_var >= 0 else 'top', 
                fontweight='bold', fontsize=9)
    
    ax2.axhline(y=0, color='black', linestyle='-', linewidth=0.8)
    ax2.set_xlabel('Task', fontsize=12)
    ax2.set_ylabel('log_vars Parameter Value', fontsize=12)
    ax2.set_title('Task Weight Parameters (log_vars)', fontsize=14, fontweight='bold')
    ax2.set_xticks(range(len(task_names)))
    ax2.set_xticklabels(task_names, rotation=45, ha='right')
    ax2.grid(axis='y', alpha=0.3, linestyle='--')
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Task weight plot saved to: {save_path}")
    else:
        plt.show()
    
    plt.close()

def analyze_task_weights(task_weights, task_names, log_vars=None):
    """
    Analyze task weights and explain reasons for weight differences
    
    Args:
        task_weights: Task weight vector
        task_names: Task name list
        log_vars: log_vars parameter (optional)
    """
    if isinstance(task_weights, torch.Tensor):
        weights = task_weights.detach().cpu().numpy()
    else:
        weights = np.array(task_weights)
    
    # 计算log_vars（如果未提供）
    if log_vars is None:
        log_vars = -np.log(weights + 1e-8)
    elif isinstance(log_vars, torch.Tensor):
        log_vars = log_vars.detach().cpu().numpy()
    else:
        log_vars = np.array(log_vars)
    
    print("\n" + "="*70)
    print("Task Weight Analysis Report")
    print("="*70)
    
    print("\n[Weight Calculation Explanation]")
    print("Weight formula: weight = exp(-log_vars)")
    print("- log_vars < 0 → weight > 1 (high weight, model focuses more on this task)")
    print("- log_vars = 0 → weight = 1 (standard weight)")
    print("- log_vars > 0 → weight < 1 (low weight, model focuses less on this task)")
    
    print("\n[Task Weight Details]")
    print(f"{'Task Name':<20} {'log_vars':<12} {'Weight':<12} {'Explanation':<30}")
    print("-" * 70)
    
    for i, name in enumerate(task_names):
        log_var = log_vars[i]
        weight = weights[i]
        
        if log_var < -1.0:
            explanation = "Very High Weight (Hard/Important)"
        elif log_var < 0:
            explanation = "High Weight (Needs More Focus)"
        elif log_var < 0.5:
            explanation = "Medium Weight (Standard Focus)"
        else:
            explanation = "Low Weight (Easy/Secondary)"
        
        print(f"{name:<20} {log_var:>10.3f}  {weight:>10.3f}  {explanation:<30}")
    
    # Statistics
    print("\n[Weight Statistics]")
    print(f"Maximum Weight: {np.max(weights):.3f} ({task_names[np.argmax(weights)]})")
    print(f"Minimum Weight: {np.min(weights):.3f} ({task_names[np.argmin(weights)]})")
    print(f"Weight Range: {np.max(weights) - np.min(weights):.3f}")
    print(f"Weight Std Dev: {np.std(weights):.3f}")
    print(f"Weight Mean: {np.mean(weights):.3f}")
    
    # Weight difference analysis
    print("\n[Weight Difference Analysis]")
    weight_ratio = np.max(weights) / np.min(weights)
    print(f"Max/Min Weight Ratio: {weight_ratio:.2f}x")
    
    if weight_ratio > 5:
        print("⚠️  Large weight difference indicates:")
        print("   - Some tasks may be harder to learn, requiring higher weights")
        print("   - Some tasks may have larger loss scales, needing balancing")
        print("   - This is a result of adaptive learning, usually normal")
    elif weight_ratio > 2:
        print("✓ Moderate weight difference, model has reasonable attention allocation")
    else:
        print("✓ Small weight difference, all tasks receive relatively balanced attention")
    
    print("\n[Weight Meaning Explanation]")
    high_weight_tasks = [task_names[i] for i in range(len(task_names)) if log_vars[i] < -0.5]
    low_weight_tasks = [task_names[i] for i in range(len(task_names)) if log_vars[i] > 0.5]
    
    if high_weight_tasks:
        print(f"High Weight Tasks ({len(high_weight_tasks)}): {', '.join(high_weight_tasks)}")
        print("  → These tasks' losses account for larger proportion in total loss, model focuses more on optimizing them")
        print("  → Possible reasons: harder to learn, larger loss values, or more important")
    
    if low_weight_tasks:
        print(f"Low Weight Tasks ({len(low_weight_tasks)}): {', '.join(low_weight_tasks)}")
        print("  → These tasks' losses account for smaller proportion in total loss, model focuses less on them")
        print("  → Possible reasons: easier to learn, smaller loss values, or relatively secondary")
    
    print("\n" + "="*70)

def main():
    parser = argparse.ArgumentParser(description='Visualize task relationship matrix')
    parser.add_argument('--model_path', type=str, required=True,
                       help='Model file path (.pth)')
    parser.add_argument('--task_names', type=str, nargs='+', default=None,
                       help='Task name list (if not in model file)')
    parser.add_argument('--output_dir', type=str, default='visualization_results',
                       help='Output directory')
    parser.add_argument('--threshold', type=float, default=0.1,
                       help='Minimum threshold for displaying connections in network graph')
    parser.add_argument('--device', type=str, default='cpu',
                       choices=['cpu', 'cuda'],
                       help='Device type')
    
    args = parser.parse_args()
    
    # Create output directory
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Load model and relationship matrix
    print(f"Loading model: {args.model_path}")
    task_relationships, task_weights, config = load_model_and_relationships(
        args.model_path, args.device
    )
    
    # Get task names
    if args.task_names:
        task_names = args.task_names
    else:
        # Try to get from config
        num_tasks = task_relationships.shape[0]
        default_names = [f'Task_{i+1}' for i in range(num_tasks)]
        task_names = config.get('task_names', default_names)
        if task_names == default_names:
            print(f"Warning: Task names not provided, using default names: {task_names}")
            print("Hint: Use --task_names parameter to specify task names")
    
    print(f"\nNumber of tasks: {len(task_names)}")
    print(f"Task names: {task_names}")
    
    # Analyze task relationships
    analyze_task_relationships(task_relationships, task_names)
    
    # Visualization
    print("\nGenerating visualization plots...")
    
    # 1. Heatmap
    heatmap_path = os.path.join(args.output_dir, 'task_relationships_heatmap.png')
    plot_heatmap(task_relationships, task_names, heatmap_path)
    
    # 2. Network graph
    network_path = os.path.join(args.output_dir, 'task_relationships_network.png')
    plot_network_graph(task_relationships, task_names, network_path, args.threshold)
    
    # 3. Task weight plot
    if task_weights is not None:
        weights_path = os.path.join(args.output_dir, 'task_weights.png')
        plot_task_weights(task_weights, task_names, weights_path)
    
    # 4. Save raw data
    data_path = os.path.join(args.output_dir, 'task_relationships.npy')
    if isinstance(task_relationships, torch.Tensor):
        np.save(data_path, task_relationships.detach().cpu().numpy())
    else:
        np.save(data_path, task_relationships)
    print(f"\nTask relationship matrix saved to: {data_path}")
    
    print(f"\nAll visualization results saved to: {args.output_dir}")

if __name__ == '__main__':
    main()

