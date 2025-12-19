import logging
import torch
import torch.nn as nn


class Trainer():
    def __init__(self,
                 optimizer: torch.optim.Optimizer,
                 criterion: torch.nn.modules.loss._Loss):
        self.optimizer = optimizer
        self.criterion = criterion
        self.logger = logging.getLogger(__name__)

    def train(self,
              network: nn.Module,
              training_dataloader: torch.utils.data.DataLoader,
              test_dataloader: torch.utils.data.DataLoader = None,
              val_dataloader: torch.utils.data.DataLoader = None,
              epochs: int = 1000,
              analyse: bool = False,) -> list[float]:

        self.logger.info(f"Started training network {type(network).__name__}")

        train_losses: list[float] = []

        for epoch in range(epochs):
            for batch_x, batch_y in training_dataloader:
                # Ensure data is float32
                batch_x = batch_x.float()
                batch_y = batch_y.float()

                self.optimizer.zero_grad()
                outputs = network(batch_x)
                loss = self.criterion(outputs, batch_y)
                loss.backward()
                self.optimizer.step()

                if (epoch + 1) % (min(max(epochs * 0.20, 1), 200)) == 0:
                    self.logger.info(
                            f"Epoch {(epoch + 1):4d} / {epochs:4d}, Train Loss: {loss.item():.4e}")

                train_losses.append(loss.item())
                #
                #     network.eval()
                #     with torch.no_grad():
                #         y_test_pred = network(x_test_d)
                #         test_loss = self.criterion(y_test_pred, y_test_d)
                #
                #     test_losses.append(test_loss.item())

        self.logger.info(f"Finished training network {network.get_name()}")
        return train_losses
