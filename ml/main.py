import logging
import torch
from trainer import Trainer
from networks.base_model import BaseModel
from hyperparameters import Hyperparameters


logging.basicConfig(filename="log.log", level=logging.DEBUG, filemode="w")


def train_all_models():
    # TODO: Automatically choose these and print them out
    params = Hyperparameters()

    # TODO: This can maybe be abstracted to somewhere else
    inputs = torch.load("data/inputs.pt")
    outputs = torch.load("data/outputs.pt")
    random_idxs = torch.randint(0, inputs.shape[0], (params.n_samples,))
    x = inputs[random_idxs, :, :, :]
    y = outputs[random_idxs, :, :, :]

    # create tensor dataset and dataloader
    train_dataset = torch.utils.data.TensorDataset(x, y)
    training_dataloader = torch.utils.data.DataLoader(
        train_dataset,
        batch_size=params.batch_size,
        shuffle=params.shuffle)

    # Loop over all defined networks and train them then save them
    for network in BaseModel.subclasses:
        net = network()
        # TODO: The optimizer and criterion should be changable
        optimizer = torch.optim.Adam(net.parameters(), lr=params.learning_rate)
        criterion = torch.nn.MSELoss()
        trainer = Trainer(optimizer, criterion)
        losses = trainer.train(net, training_dataloader, epochs=params.epochs)
        net.export_model()


train_all_models()
