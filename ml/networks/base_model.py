import os
import logging
import torch
import torch.nn as nn


class BaseModel(nn.Module):
    subclasses = []

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        cls.subclasses.append(cls)

    def __init__(self):
        super().__init__()
        self.logger = logging.getLogger(__name__)

    def get_name(self):
        return type(self).__name__

    def load_model(self, path: str = "./models/") -> None:
        """Load model weights from binary file"""
        name = self.get_name()

        # check that model file exist in the given path
        if not os.path.exists(os.path.join(path, name + ".pt")):
            raise FileNotFoundError("Model file not found")

        self.logger.debug(f"Loading model {name} from {path}")

        self.load_state_dict(torch.load(os.path.join(path, name + ".pt")))

    def export_model(self, path: str = "./models/") -> None:
        """Export model weights to binary file"""
        name = self.get_name()

        os.makedirs(path, exist_ok=True)

        self.logger.debug(f"Saving model {name} to {path}")

        torch.save(self.state_dict(), os.path.join(path, name + ".pt"))
