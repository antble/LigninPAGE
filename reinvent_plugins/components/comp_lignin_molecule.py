"""Molecule-centred lignin score: the ablation baseline for population scoring.

``LigninMoleculeTarget`` takes the same TOML parameters as
``LigninPopulationTarget`` and counts features with the same code. The only
difference is the reward. Each molecule is scored against the targets on its
own, as if it were a population of one, and the rest of the batch has no
effect on its score.

Per-molecule reward. Each term uses the agreement measure the paper uses for
evaluation (``compute_spider_metrics.py``):

* Composition: ``1 - TVD(molecule H/G/S fractions, target)``.
* Linkages: ``1 - TVD(molecule linkage fractions, target)``.
* Molecular weight: ``clip(1 - |M_i - target_mn| / target_mn, 0, 1)``. A single
  molecule has no Mw, so its own mass is compared with the target Mn.
* Branching: ``clip(1 - |b_i - target_branching_index|, 0, 1)``.

TVD is total variation distance, half the L1 distance.

The terms are combined as a weighted mean. Their weights are the ones the
population score would use for the same configuration. The molecular-weight
term therefore takes ``mixture_weight`` when the light/heavy mixture roles are
configured, and ``molecular_weight_weight`` otherwise. Unmeasurable molecules
and terms get ``unknown_score``, as in the population component.

What is shared with the population score:

* Feature counting: SMARTS linkages, ring classification, MolWt, branching.
* Batch statistics and tolerance checks. They are computed exactly as before
  and exposed through ``last_all_tolerances_met``, so ``termination =
  "tolerance"`` stops the run under the same rule. The batch statistics are
  used for monitoring and stopping only, never for the reward.
* All metadata columns, plus ``molecule_*_score`` columns for each term.
"""

from __future__ import annotations

__all__ = ["LigninMoleculeTarget"]

from dataclasses import dataclass
from typing import List

import numpy as np

# Import the module, not the class: the plugin importer registers every tagged
# class found in this module's namespace.
from . import comp_lignin_population as _population
from .add_tag import add_tag
from .component_results import ComponentResults


@add_tag("__parameters")
@dataclass
class Parameters(_population.Parameters):
    """Identical to the LigninPopulationTarget parameters."""


@add_tag("__component")
class LigninMoleculeTarget(_population.LigninPopulationTarget):
    """Score each molecule's own agreement with the population targets."""

    no_cache = True  # same caching behaviour as the population component
    number_of_endpoints = 1

    def __init__(self, params: Parameters):
        super().__init__(params)
        if self.molecular_weight_scoring != "legacy":
            raise ValueError("LigninMoleculeTarget supports molecular_weight_scoring='legacy' only")
        # Same effective MW weight as the population score for this config.
        self.molecule_mw_weight = (
            self.mixture_weight if self.use_mixture_roles else self.molecular_weight_weight
        )
        self.molecule_mw_target = self.target_mn if self.target_mn is not None else self.target_mw

    @staticmethod
    def _tvd_agreement(counts: np.ndarray, target: np.ndarray) -> float:
        fractions = counts / counts.sum()
        return float(1.0 - 0.5 * np.abs(fractions - target).sum())

    def molecule_scores(self, metadata: dict, size: int) -> tuple[np.ndarray, dict]:
        """Per-molecule scores from the feature columns the parent already computed."""
        hgs = np.column_stack(
            [metadata["h_count"], metadata["g_count"], metadata["s_count"]]
        ).astype(float)
        linkages = np.column_stack(
            [metadata[f"{name}_count"] for name in self.linkage_names]
        ).astype(float)
        weights = np.array(
            [np.nan if w is None else w for w in metadata["mol_weight"]], dtype=float
        )
        branching = np.array(
            [np.nan if b is None else b for b in metadata["branching_index"]], dtype=float
        )

        terms = {name: [None] * size for name in ("composition", "linkage", "mw", "branching")}
        scores = np.full(size, self.unknown_score, dtype=float)

        for i in range(size):
            if hgs[i].sum() <= 0:
                continue  # unmeasurable molecule, same rule as the population score

            parts = []
            comp = self._clip01(self._tvd_agreement(hgs[i], self.target))
            terms["composition"][i] = comp
            parts.append((comp, self.composition_weight))

            if self.use_linkage_target:
                if linkages[i].sum() > 0:
                    link = self._clip01(self._tvd_agreement(linkages[i], self.linkage_target))
                else:
                    link = self.unknown_score
                terms["linkage"][i] = link
                parts.append((link, self.linkage_weight))

            if self.use_molecular_weight_target and not np.isnan(weights[i]):
                mw = self._clip01(
                    1.0 - abs(weights[i] - self.molecule_mw_target) / self.molecule_mw_target
                )
                terms["mw"][i] = mw
                parts.append((mw, self.molecule_mw_weight))

            if self.use_branching_target and not np.isnan(branching[i]):
                br = self._clip01(1.0 - abs(branching[i] - self.target_branching_index))
                terms["branching"][i] = br
                parts.append((br, self.branching_weight))

            values = np.array([v for v, _ in parts], dtype=float)
            w = np.array([w for _, w in parts], dtype=float)
            scores[i] = float(np.average(values, weights=w))

        return scores, {f"molecule_{k}_score": v for k, v in terms.items()}

    def __call__(self, smilies: List[str]) -> ComponentResults:
        # The parent computes features, batch statistics and tolerance status.
        # Its population scores are kept only as metadata for comparison.
        population = super().__call__(smilies)
        metadata = dict(population.metadata or {})
        size = len(smilies)

        if "h_count" not in metadata:  # parent returned early: nothing measurable
            return ComponentResults(
                [np.full(size, self.unknown_score, dtype=float)], metadata=metadata
            )

        scores, term_metadata = self.molecule_scores(metadata, size)
        metadata.update(term_metadata)
        metadata["population_score_not_used"] = population.scores[0].tolist()
        metadata["reward_mode"] = ["molecule"] * size
        return ComponentResults([scores], metadata=metadata)
