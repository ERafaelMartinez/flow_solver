import logging
import torch
from hyperparameters import Hyperparameters

logger = logging.getLogger(__name__)


def load_data(params: Hyperparameters) -> tuple[torch.utils.data.DataLoader,
                                                torch.utils.data.DataLoader,
                                                torch.utils.data.DataLoader]:
    inputs = torch.load("data/inputs.pt")
    outputs = torch.load("data/outputs.pt")

    # We need to make sure that we do not use more samples than what we already
    # have unless we want to augment the data somehow.
    n_samples = min(params.n_samples, inputs.shape[0])
    n_train = int(params.train_ratio * n_samples)
    n_validation = int(params.validation_ratio * n_samples)
    n_test = n_samples - n_train - n_validation

    logger.info(f"Splitting {n_samples} samples into: {n_train} training, {n_validation} validation, {n_test} testing")

    # Generate a random permutation of indices from 0 to n_samples-1
    indices = torch.randperm(inputs.shape[0])

    # Slice the indices for train and test sets
    train_indices = indices[:n_train]
    validation_indices = indices[n_train:(n_train+n_validation)]
    testing_indices = indices[(n_train+n_validation):]

    logger.debug(f"Indices used for training\n{train_indices}")
    logger.debug(f"Indices used for validation\n{validation_indices}")
    logger.debug(f"Indices used for testing\n{testing_indices}")

    # create tensor dataset and dataloader
    train_dataset = torch.utils.data.TensorDataset(
        inputs[train_indices], outputs[train_indices])
    training_dataloader = torch.utils.data.DataLoader(
        train_dataset,
        batch_size=params.batch_size,
        shuffle=params.shuffle)

    # We do not want to shuffle the validation dataset
    validation_dataset = torch.utils.data.TensorDataset(
        inputs[validation_indices], outputs[validation_indices])
    validation_dataloader = torch.utils.data.DataLoader(
        validation_dataset,
        shuffle=False)

    # We do not want to shuffle the testing dataset
    testing_dataset = torch.utils.data.TensorDataset(
        inputs[testing_indices], outputs[testing_indices])
    testing_dataloader = torch.utils.data.DataLoader(
        testing_dataset,
        shuffle=False)

    return (training_dataloader, validation_dataloader, testing_dataloader)
