import os
import logging
from datetime import datetime
import torch
from trainer import Trainer, TrainResult
from tester import Tester, TestResult
from reporter import Reporter
from networks.base_model import BaseModel
from hyperparameters import Hyperparameters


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
                     validation_dataloader: torch.utils.data.DataLoader,
                     model_export_path: str) -> dict[str, TrainResult]:

    results = {}
    # Loop over all defined networks and train them then save them
    for network in BaseModel.subclasses:
        net = network(model_export_path)
        # TODO: The optimizer and criterion should be changable
        optimizer = torch.optim.Adam(net.parameters(), lr=params.learning_rate)
        criterion = torch.nn.MSELoss()
        trainer = Trainer(optimizer,
                          criterion,
                          training_dataloader,
                          validation_dataloader)

        result = trainer.train(net, params.epochs)
        results[net.get_name()] = result

        # generate report
        # plot(result.training_losses, result.validation_losses,
        # net.get_name(), criterion._get_name())

    return results


def test_all_models(params: Hyperparameters,
                    testing_dataloader: torch.utils.data.DataLoader,
                    model_export_path: str) -> dict[str, TestResult]:
    # Loop over all defined networks and test them agains the testing data
    results = {}
    for network in BaseModel.subclasses:
        net = network(model_export_path)
        criterion = torch.nn.MSELoss()
        tester = Tester(criterion, testing_dataloader)
        result = tester.test(net)
        results[net.get_name()] = result

    return results


def main():
    # Create run folder
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    run_path = f"assets/runs/run-{timestamp}/"
    reports_export_path = os.path.join(run_path, "reports/")
    models_export_path = os.path.join(run_path, "models/")
    os.makedirs(run_path, exist_ok=True)
    os.makedirs(models_export_path, exist_ok=True)
    os.makedirs(reports_export_path, exist_ok=True)

    # Configure logging
    logging.basicConfig(
        filename=os.path.join(run_path, "log.log"),
        level=logging.INFO,
        filemode="w")

    params = Hyperparameters(epochs=10, batch_size=2)
    reporter = Reporter(reports_export_path)
    (training_dataloader,
     validation_dataloader,
     testing_dataloader) = load_data(params)

    train_results = train_all_models(params,
                                     training_dataloader,
                                     validation_dataloader,
                                     models_export_path)
    reporter.create_training_report(train_results)

    # Create reports
    test_results = test_all_models(
        params,
        testing_dataloader,
        models_export_path)
    reporter.create_testing_report(test_results)


main()
