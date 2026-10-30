"""Sampler setup needed for sampling and staged learning"""

from __future__ import annotations
from typing import TYPE_CHECKING
import logging
import warnings

from reinvent.runmodes import samplers

if TYPE_CHECKING:
    from reinvent.models import ModelAdapter

logger = logging.getLogger(__name__)
warnings.filterwarnings("once", category=FutureWarning)

def setup_sampler(model_type: str, config: dict, agent: ModelAdapter):
    """Setup the sampling module.

    The sampler module must be for the same model as the optimization strategy.

    :param model_type: name of the model type
    :param config: the config specific to the sampler
    :param agent: the agent model network
    :return: the set up sampler
    """

    # number of smiles to be generated for each input;
    # different from batch size used in dataloader which affect cuda memory
    batch_size = config.get("batch_size", 100)
    randomize_smiles = config.get("randomize_smiles", True)
    max_sequence_length = config.get("max_sequence_length")
    if model_type != "Reinvent":
        raise ValueError(f"Unsupported lignin generator model: {model_type}")

    # Preserve the checkpoint's sequence limit unless the user explicitly
    # supplies an override in the sampling configuration.
    if max_sequence_length is not None:
        agent.set_max_sequence_length(max_sequence_length)

    logger.info(
        "Sampling maximum sequence length: %s tokens",
        agent.max_sequence_length,
    )

    unique_sequences = config.get("unique_sequences", False)

    if unique_sequences:
        warnings.warn(
            "Sequence deduplication is deprecated and will be removed in the future.",
            FutureWarning,
            stacklevel=2,
        )

    sampler = samplers.ReinventSampler(
        agent,
        batch_size=batch_size,
        sample_strategy=None,
        isomeric=False,
        randomize_smiles=randomize_smiles,
        unique_sequences=unique_sequences,
    )

    return sampler, batch_size
