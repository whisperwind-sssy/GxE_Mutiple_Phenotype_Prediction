"""
Task Relationship Matrix Visualization Example
Quick usage example script
"""
import torch
import numpy as np
from models.interaction_model_v3 import MultiTaskInteractionModel
from visualize_task_relationships import (
    plot_heatmap, 
    plot_network_graph, 
    analyze_task_relationships,
    plot_task_weights,
    analyze_task_weights
)
import matplotlib.pyplot as plt
import seaborn as sns

# Set font
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial', 'sans-serif']
plt.rcParams['axes.unicode_minus'] = False

def visualize_from_model_file(model_path, task_names=None, output_dir='visualization_results'):
    """
    Visualize task relationships from saved model file
    
    Args:
        model_path: Model file path
        task_names: Task name list, if None then read from model file or use default names
        output_dir: Output directory
    """
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    # Load model
    checkpoint = torch.load(model_path, map_location='cpu', weights_only=False)
    
    # Get task relationship matrix and weights
    task_relationships = checkpoint.get('task_relationships', None)
    task_weights = checkpoint.get('task_weights', None)
    
    # Get log_vars (for detailed analysis)
    log_vars = None
    
    # If not in model file, load from model state
    if task_relationships is None:
        print("Loading task relationship matrix from model state...")
        config = checkpoint.get('config', {})
        num_tasks = config.get('num_tasks', 7)  # Default 7 tasks
        
        # Create temporary model
        model = MultiTaskInteractionModel(
            geno_dim=1,
            env_dim=1,
            hidden_dim=config.get('hidden_dim', 2048),
            dropout_rate=config.get('dropout_rate', 0.2),
            num_tasks=num_tasks
        )
        model.load_state_dict(checkpoint['model_state_dict'])
        model.eval()
        
        task_relationships = model.get_task_relationships()
        task_weights = model.get_task_weights()
        # Get log_vars parameter
        log_vars = model.task_weight_loss.log_vars
    
    # If task names not provided, use defaults
    if task_names is None:
        num_tasks = task_relationships.shape[0]
        # Modify here according to your actual task names
        default_task_names = [
            'yield', 'silking', 'anthesis', 'plants_stand', 
            'grain_moisture', 'anthesis_GDD', 'silking_GDD'
        ]
        if num_tasks == len(default_task_names):
            task_names = default_task_names
        else:
            task_names = [f'Task_{i+1}' for i in range(num_tasks)]
    
    print(f"\nNumber of tasks: {len(task_names)}")
    print(f"Task names: {task_names}\n")
    
    # Analyze task relationships
    analyze_task_relationships(task_relationships, task_names)
    
    # Generate visualizations
    print("\nGenerating visualization plots...")
    
    # 1. Heatmap
    heatmap_path = os.path.join(output_dir, 'task_relationships_heatmap.png')
    plot_heatmap(task_relationships, task_names, heatmap_path)
    
    # 2. Network graph
    try:
        network_path = os.path.join(output_dir, 'task_relationships_network.png')
        plot_network_graph(task_relationships, task_names, network_path, threshold=0.1)
    except ImportError:
        print("Skipping network graph (requires networkx: pip install networkx)")
    
    # 3. Task weight analysis and visualization
    if task_weights is not None:
        # Analyze task weights
        analyze_task_weights(task_weights, task_names, log_vars)
        
        # Visualize task weights
        weights_path = os.path.join(output_dir, 'task_weights.png')
        plot_task_weights(task_weights, task_names, weights_path, log_vars)
    
    print(f"\nAll visualization results saved to: {output_dir}")

def visualize_from_live_model(model, task_names, output_dir='visualization_results'):
    """
    Visualize task relationships from a running model object
    
    Args:
        model: MultiTaskInteractionModel instance
        task_names: Task name list
        output_dir: Output directory
    """
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    model.eval()
    
    # Get task relationship matrix and weights
    task_relationships = model.get_task_relationships()
    task_weights = model.get_task_weights()
    
    print(f"\nNumber of tasks: {len(task_names)}")
    print(f"Task names: {task_names}\n")
    
    # Analyze task relationships
    analyze_task_relationships(task_relationships, task_names)
    
    # Generate visualizations
    print("\nGenerating visualization plots...")
    
    # 1. Heatmap
    heatmap_path = os.path.join(output_dir, 'task_relationships_heatmap.png')
    plot_heatmap(task_relationships, task_names, heatmap_path)
    
    # 2. Network graph
    try:
        network_path = os.path.join(output_dir, 'task_relationships_network.png')
        plot_network_graph(task_relationships, task_names, network_path, threshold=0.1)
    except ImportError:
        print("Skipping network graph (requires networkx: pip install networkx)")
    
    # 3. Task weight analysis and visualization
    if task_weights is not None:
        # Get log_vars parameter
        log_vars = model.task_weight_loss.log_vars
        
        # Analyze task weights
        analyze_task_weights(task_weights, task_names, log_vars)
        
        # Visualize task weights
        weights_path = os.path.join(output_dir, 'task_weights.png')
        plot_task_weights(task_weights, task_names, weights_path, log_vars)
    
    print(f"\nAll visualization results saved to: {output_dir}")

# Usage example
if __name__ == '__main__':
    # Example 1: Visualize from model file
    # Please replace 'final_model_v3_xxx.pth' with your actual model file path
    model_path = 'final_model_v3_20251217_143750.pth'  # Replace with actual path
    
    # Task names (modify according to your actual tasks)
    task_names = [
        'yield',           # Yield
        'silking',         # Silking
        'anthesis',        # Anthesis
        'plants_stand',    # Plant stand
        'grain_moisture',  # Grain moisture
        'anthesis_GDD',    # Anthesis GDD
        'silking_GDD'      # Silking GDD
    ]
    
    try:
        visualize_from_model_file(model_path, task_names)
    except FileNotFoundError:
        print(f"Error: Model file not found {model_path}")
        print("Please modify model_path to your actual model file path")
        print("\nOr, if you have a running model object, you can use:")
        print("visualize_from_live_model(model, task_names)")

