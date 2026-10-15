"""Write out a CSV summary"""

from __future__ import annotations
import logging
from functools import lru_cache
from typing import TYPE_CHECKING

import numpy as np

from reinvent.models.model_factory.sample_batch import SmilesState
from reinvent_plugins.components.comp_lignin_population import LigninPopulationTarget
from reinvent_plugins.mol_cache import get_cached_mol

if TYPE_CHECKING:
    from reinvent.runmodes.RL.reports import RLReportData

csv_logger = logging.getLogger("csv")
logger = logging.getLogger(__name__)


@lru_cache(maxsize=20_000)
def _reported_branching(smiles: str) -> tuple[int | None, float | None]:
    """Calculate branching metadata for CSV reporting without changing scores."""
    mol = get_cached_mol(smiles)
    if mol is None:
        return None, None
    _, branching_rings, branching_index = (
        LigninPopulationTarget._count_monomer_rings(mol)
    )
    return int(branching_rings), float(branching_index)


def _missing(value) -> bool:
    return value is None or str(value).strip().lower() in {"none", "nan", ""}


def _fill_branching_values(values, smilies, states, value_index: int):
    filled = list(values)
    for idx, (smiles, state) in enumerate(zip(smilies, states)):
        if state in (SmilesState.VALID, SmilesState.DUPLICATE) and _missing(filled[idx]):
            filled[idx] = _reported_branching(smiles)[value_index]
    return filled

class RLCSVReporter:
    """CSV writer class"""

    def __init__(self, reporter):
        self.reporter = reporter
        self.__write_csv_header = True

    def submit(self, data: RLReportData) -> None:
        """Write a summary to the CSV logger

        :param data: data to be written
        :returns: headers and columns
        """

        header, columns = write_summary(data, write_header=self.__write_csv_header)
        self.__write_csv_header = False

        lines = [" | " + " ".join(header)]
        NUM_ROWS = 10  # FIXME

        for i, row in enumerate(zip(*columns)):
            if i >= NUM_ROWS:
                break

            out = []

            for item in row:
                if isinstance(item, (float, int, np.floating, np.integer)):
                    num = f"{item:.2f}"
                    out.append(num)
                elif item is None:
                    out.append("--")
                else:
                    out.append(item)

            lines.append(" | " + " ".join(out))

        lines = "\n".join(lines)

        # FIXME: wrong location?
        logger.info(
            f"Score: {data.mean_score:.2f} Agent NLL: {data.agent_mean_nll:.2f} "
            f"Valid: {round(100*data.fraction_valid_smiles):3d}% Step: {data.step}\n"
            f"{lines}"
        )


def write_summary(data, write_header):
    header = ["Agent", "Prior", "Target", "Score", "SMILES", "SMILES_state"]
    results = data.score_results

    columns = [
        [f"{score:.4f}" for score in data.agent_nll],
        [f"{score:.4f}" for score in data.prior_nll],
        [f"{score:.4f}" for score in data.augmented_nll],
        [f"{score:.7f}" for score in results.total_scores],
        results.smilies,
        [str(state.value) for state in data.sampled.states],
    ]

    if data.scaffolds:
        header.append("Scaffold")
        columns.append(data.scaffolds)

    names = []
    scores = []
    raw_scores = []
    metadata_names = []
    metadata_values = []
    has_population_branching_rings = False
    has_population_branching_index = False

    for transformed_result in results.completed_components:
        names.extend(transformed_result.component_names)

        for transformed_scores in transformed_result.transformed_scores:
            _scores = []

            for score in transformed_scores:
                try:
                    _scores.append(f"{float(score):.7f}")
                except ValueError:
                    _scores.append(score)

            scores.append(_scores)

        for original_scores in transformed_result.component_result.fetch_scores(
            results.smilies, transpose=True
        ):
            _scores = []

            for score in original_scores:
                try:
                    _scores.append(f"{float(score):.4f}")
                except ValueError:
                    _scores.append(score)

            raw_scores.append(_scores)

        component_name = transformed_result.component_names[0]
        for _metadata_name, _metadata_value in transformed_result.component_result.fetch_metadata(
            results.smilies
        ).items():
            is_ban_metadata = component_name.lower().startswith(("ban ", "enforce "))
            if _metadata_name == "branching_monomer_rings" and not is_ban_metadata:
                _metadata_value = _fill_branching_values(
                    _metadata_value, results.smilies, data.sampled.states, 0
                )
                has_population_branching_rings = True
            elif _metadata_name == "branching_index" and not is_ban_metadata:
                _metadata_value = _fill_branching_values(
                    _metadata_value, results.smilies, data.sampled.states, 1
                )
                has_population_branching_index = True
            metadata_values.append([str(val) for val in _metadata_value])  # convert to str
            metadata_names.append(f"{_metadata_name} ({component_name})")

    # Stages without a population component still report branching for every
    # chemically valid molecule so their CSV files remain directly plottable.
    if not has_population_branching_rings:
        values = _fill_branching_values(
            [None] * len(results.smilies), results.smilies, data.sampled.states, 0
        )
        metadata_names.append("branching_monomer_rings (Valid SMILES reporting)")
        metadata_values.append([str(value) for value in values])
    if not has_population_branching_index:
        values = _fill_branching_values(
            [None] * len(results.smilies), results.smilies, data.sampled.states, 1
        )
        metadata_names.append("branching_index (Valid SMILES reporting)")
        metadata_values.append([str(value) for value in values])

    for name, score, raw_score in zip(names, scores, raw_scores):
        header.extend((name, f"{name} (raw)"))
        columns.extend((score, raw_score))

    if len(metadata_names) > 0:
        header.extend(metadata_names)
        columns.extend(metadata_values)

    if write_header:
        csv_logger.info(header + ["step"])

    for row in zip(*columns):
        csv_logger.info(row + (data.step,))
    return header, columns
