from dataclasses import dataclass


@dataclass
class Hyperparameters:
    batch_size: int = 1
    n_samples: int = 10
    learning_rate: float = 0.001
    shuffle: bool = True
    epochs: int = 5
