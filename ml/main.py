import os
import logging
import torch
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from trainer import Trainer
from tester import Tester
from networks.base_model import BaseModel
from hyperparameters import Hyperparameters


logging.basicConfig(filename="log.log", level=logging.INFO, filemode="w")

# ensure the reports dir exists
os.makedirs("reports", exist_ok=True)


def plot(train_losses, test_losses, model_name: str, loss_name: str):
    with PdfPages(f"reports/training_{model_name}.pdf") as pdf:
        # Plot training vs validation loss
        plt.figure()
        plt.semilogy(train_losses, label="Train loss")
        plt.semilogy(test_losses, label="Validation loss")
        plt.xlabel("Epoch")
        plt.ylabel(f"{loss_name} (log scale)")
        plt.legend()
        plt.title(f"Training and validation loss ({model_name})")
        pdf.savefig()
        plt.close()


def load_data(params: Hyperparameters) -> tuple[torch.utils.data.DataLoader,
                                                torch.utils.data.DataLoader,
                                                torch.utils.data.DataLoader]:
    train_ratio = 0.8
    validation_ratio = 0.1

    inputs = torch.load("data/inputs.pt")
    outputs = torch.load("data/outputs.pt")
    # TODO: Should this be something we change in our hyperparameters?
    n_samples = inputs.shape[0]

    n_train = int(train_ratio * n_samples)
    n_validation = int(validation_ratio * n_samples)

    # Generate a random permutation of indices from 0 to n_samples-1
    indices = torch.randperm(inputs.shape[0])

    # Slice the indices for train and test sets
    train_indices = indices[:n_train]
    validation_indices = indices[n_train:(n_train+n_validation)]
    testing_indices = indices[(n_train+n_validation):]

    # create tensor dataset and dataloader
    train_dataset = torch.utils.data.TensorDataset(
        inputs[train_indices], outputs[train_indices])
    training_dataloader = torch.utils.data.DataLoader(
        train_dataset,
        batch_size=params.batch_size,
        shuffle=params.shuffle)

    validation_dataset = torch.utils.data.TensorDataset(
        inputs[validation_indices], outputs[validation_indices])
    validation_dataloader = torch.utils.data.DataLoader(
        validation_dataset,
        shuffle=False)

    testing_dataset = torch.utils.data.TensorDataset(
        inputs[testing_indices], outputs[testing_indices])
    testing_dataloader = torch.utils.data.DataLoader(
        testing_dataset,
        shuffle=False)

    return (training_dataloader, validation_dataloader, testing_dataloader)


def train_all_models(params: Hyperparameters,
                     training_dataloader: torch.utils.data.DataLoader,
                     validation_dataloader: torch.utils.data.DataLoader):
    # Loop over all defined networks and train them then save them
    for network in BaseModel.subclasses:
        net = network()
        # TODO: The optimizer and criterion should be changable
        optimizer = torch.optim.Adam(net.parameters(), lr=params.learning_rate)
        criterion = torch.nn.MSELoss()
        trainer = Trainer(optimizer,
                          criterion,
                          training_dataloader,
                          validation_dataloader)

        result = trainer.train(net, params.epochs)

        # generate report
        plot(result.training_losses, result.validation_losses,
             net.get_name(), criterion._get_name())


def test_all_models(params: Hyperparameters,
                    testing_dataloader: torch.utils.data.DataLoader):
    # Loop over all defined networks and test them agains the testing data
    for network in BaseModel.subclasses:
        net = network()
        criterion = torch.nn.MSELoss()
        tester = Tester(criterion, testing_dataloader)
        result = tester.test(net)

        # TODO: Plot or add to pdf file somehow


def main():
    params = Hyperparameters(epochs=100, batch_size=2)

    # TODO: Use the testing_dataloader for evaluation
    (training_dataloader, validation_dataloader,
     testing_dataloader) = load_data(params)

    train_all_models(params, training_dataloader, validation_dataloader)
    test_all_models(params, testing_dataloader)


main()
