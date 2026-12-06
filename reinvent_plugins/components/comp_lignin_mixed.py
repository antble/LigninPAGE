"""Mixed lignin score: a convex combination of the molecule and population rewards.

``LigninMixedTarget`` takes the same TOML parameters as
``LigninPopulationTarget`` plus one more, ``population_fraction`` (lambda):

    score_i = (1 - lambda) * molecule_score_i + lambda * population_score_i

* ``population_fraction = 0`` reproduces ``LigninMoleculeTarget`` exactly.
* ``population_fraction = 1`` reproduces ``LigninPopulationTarget`` exactly.
* Values in between interpolate linearly, so a sweep over lambda is a
  progressive step from individual-chain guidance to population guidance with
  everything else unchanged.

Both rewards are weighted means over the same terms with the same weights, so
mixing the two totals equals mixing them term by term (composition with
composition, linkages with linkages, molecular weight with molecular weight).

With the DAP strategy the agent's target log-likelihood is
``prior + sigma * score``, which is linear in the score. Lambda therefore also
interpolates linearly between the two target log-likelihoods.

What is shared with the other two components:

* Feature counting, batch statistics and tolerance checks come from the
  population component unchanged, so ``termination = "tolerance"`` stops every
  value of lambda under the same rule.
* All metadata columns of the population component, the ``molecule_*_score``
  columns of the molecule component, and both unmixed scores
  (``molecule_score``, ``population_score``) for monitoring.
"""

from __future__ import annotations

__all__ = ["LigninMixedTarget"]

from dataclasses import dataclass

from typing import List

import numpy as np

# Import the modules, not the classes: the plugin importer registers every
# tagged class found in this module's namespace.
from . import comp_lignin_molecule as _molecule
from . import comp_lignin_population as _population
from .add_tag import add_tag
from .component_results import ComponentResults


@add_tag("__parameters")
@dataclass
class Parameters(_population.Parameters):
    """LigninPopulationTarget parameters plus the mixing fraction."""

    # 0 = molecule reward only, 1 = population reward only. Required.
    population_fraction: _population.FloatList = None


@add_tag("__component")
class LigninMixedTarget(_molecule.LigninMoleculeTarget):
    """Score each molecule by a mix of its own agreement and its batch contribution."""

    no_cache = True  # the population part depends on the rest of the batch
    number_of_endpoints = 1

    def __init__(self, params: Parameters):
        super().__init__(params)
        fraction = self._first(params.population_fraction, None)
        if fraction is None:
            raise ValueError("LigninMixedTarget requires population_fraction (0 to 1)")
        fraction = float(fraction)
        if not np.isfinite(fraction) or not 0.0 <= fraction <= 1.0:
            raise ValueError("population_fraction must be between 0 and 1")
        self.population_fraction = fraction
        _population.logger.info(
            "LigninMixedTarget: population_fraction=%s (0 = molecule only, 1 = population only)",
            fraction,
        )

    def __call__(self, smilies: List[str]) -> ComponentResults:
        # The population component computes features, batch statistics,
        # tolerance status and the population scores.
        population = _population.LigninPopulationTarget.__call__(self, smilies)
        metadata = dict(population.metadata or {})
        size = len(smilies)

        if "h_count" not in metadata:  # nothing measurable in this batch
            return ComponentResults(
                [np.full(size, self.unknown_score, dtype=float)], metadata=metadata
            )

        molecule_scores, term_metadata = self.molecule_scores(metadata, size)
        population_scores = np.asarray(population.scores[0], dtype=float)
        fraction = self.population_fraction
        scores = (1.0 - fraction) * molecule_scores + fraction * population_scores

        metadata.update(term_metadata)
        metadata["molecule_score"] = molecule_scores.tolist()
        metadata["population_score"] = population_scores.tolist()
        metadata["population_fraction"] = [fraction] * size
        metadata["reward_mode"] = ["mixed"] * size
        return ComponentResults([scores], metadata=metadata)
