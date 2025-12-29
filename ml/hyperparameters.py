from dataclasses import dataclass


@dataclass
class Hyperparameters:
    batch_size: int = 10
    n_samples: int = 101
    learning_rate: float = 0.001
    shuffle: bool = True
    epochs: int = 4000
    train_ratio = 0.8
    validation_ratio = 0.1
