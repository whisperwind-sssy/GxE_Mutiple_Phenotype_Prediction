import torch

def train_one_epoch(model, loader, optimizer, criterion, device):
    model.train()
    total_loss = 0
    for geno, env, targets in loader:
        geno, env, targets = geno.to(device), env.to(device), targets.to(device)
        optimizer.zero_grad()
        preds = model(geno, env)
        loss = criterion(preds, targets)
        loss.backward()
        optimizer.step()
        total_loss += loss.item()
    return total_loss / len(loader)
