"""Population-level scoring for generated lignin structures.

The component counts H-, G-, and S-like aromatic rings in every sampled
structure. It measures the composition of the complete batch and scores each
structure according to whether its features reduce the difference between the
measured and requested populations.
"""

from __future__ import annotations

__all__ = ["LigninPopulationTarget"]

from dataclasses import dataclass
from collections import Counter
from typing import List, Optional
import logging

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
from reinvent_ligningen.monomers import classified_rings
from reinvent_plugins.parallel import parallel_map

from .component_results import ComponentResults
from .add_tag import add_tag

logger = logging.getLogger("reinvent")

# SMARTS used for operational linkage counts. These are substructure-counting
# rules rather than complete assignments of lignin inter-unit linkages.
LINKAGE_SMARTS = {
    "beta-O-4": "c1ccc(CCOc2ccccc2)cc1",
    "beta-5": "C1Oc2ccccc2C1CO",
    "beta-beta": "c1ccc(C2OCC3C(c4ccccc4)OCC23)cc1",
    "5-5": "c1ccc(-c2ccccc2)cc1",
    "4-O-5": "c1ccc(Oc2ccccc2)cc1",
    "beta-1": "CC(Cc1ccc(O)cc1)c1ccc(O)cc1",
    "alpha-O-4": "c1ccc(COc2ccccc2)cc1",
}

LINKAGES = {
    name: Chem.MolFromSmarts(smarts)
    for name, smarts in LINKAGE_SMARTS.items()
}

FloatList = Optional[List[float]]


@add_tag("__parameters")
@dataclass
class Parameters:
    """TOML parameters for the lignin population score.

    REINVENT passes endpoint parameters as lists, even when each endpoint has
    only one value.  The component reads the first value from each list.
    """

    # H/G/S composition targets
    target_h_fraction: FloatList = None
    target_g_fraction: FloatList = None
    target_s_fraction: FloatList = None

    # Linkage distribution targets
    target_beta_o_4_fraction: FloatList = None
    target_beta_5_fraction: FloatList = None
    target_beta_beta_fraction: FloatList = None
    target_5_5_fraction: FloatList = None
    target_4_o_5_fraction: FloatList = None
    target_beta_1_fraction: FloatList = None
    target_alpha_o_4_fraction: FloatList = None

    # Molecular-weight targets
    target_mn: FloatList = None
    target_mw: FloatList = None
    target_light_mw: FloatList = None
    target_heavy_mw: FloatList = None
    light_fraction: FloatList = None
    heavy_fraction: FloatList = None

    # Opt-in absolute population reward; legacy remains the default.
    molecular_weight_scoring: Optional[List[str]] = None
    mw_reward_scale_floor: FloatList = None
    mw_reward_scale_fraction: FloatList = None
    mw_individual_weight: FloatList = None

    # Branching target
    target_branching_index: FloatList = None

    # Score weights
    composition_weight: FloatList = None
    linkage_weight: FloatList = None
    molecular_weight_weight: FloatList = None
    mixture_weight: FloatList = None
    branching_weight: FloatList = None

    # Score tolerances
    tolerance: FloatList = None
    linkage_tolerance: FloatList = None
    molecular_weight_tolerance: FloatList = None
    branching_tolerance: FloatList = None

    # Fallback for molecules whose features cannot be measured
    unknown_score: FloatList = None


@add_tag("__component")
class LigninPopulationTarget:
    """Score molecules by their contribution to a target H/G/S population."""

    no_cache = True
    number_of_endpoints = 1

    def __init__(self, params: Parameters):
        self.target = np.array(
            [
                self._first(params.target_h_fraction, 0.0),
                self._first(params.target_g_fraction, 0.0),
                self._first(params.target_s_fraction, 0.0),
            ],
            dtype=float,
        )

        target_sum = self.target.sum()
        if target_sum <= 0:
            raise ValueError("At least one target H/G/S fraction must be positive")
        self.target /= target_sum

        self.composition_weight = self._first(params.composition_weight, 1.0)
        self.linkage_weight = self._first(params.linkage_weight, 0.0)
        self.molecular_weight_weight = self._first(params.molecular_weight_weight, 0.0)
        self.mixture_weight = self._first(params.mixture_weight, self.molecular_weight_weight)
        self.branching_weight = self._first(params.branching_weight, 0.0)
        self.tolerance = max(self._first(params.tolerance, 0.05), 1e-6)
        self.linkage_tolerance = max(
            self._first(params.linkage_tolerance, self.tolerance), 1e-6
        )
        self.molecular_weight_tolerance = max(
            self._first(params.molecular_weight_tolerance, 250.0), 1e-6
        )
        self.branching_tolerance = max(
            self._first(params.branching_tolerance, 0.05), 1e-6
        )
        self.unknown_score = self._clip01(self._first(params.unknown_score, 0.0))
        self.target_mn = self._first(params.target_mn, None)
        self.target_mw = self._first(params.target_mw, None)
        self.target_light_mw = self._first(params.target_light_mw, None)
        self.target_heavy_mw = self._first(params.target_heavy_mw, None)
        self.light_fraction = float(np.clip(self._first(params.light_fraction, 0.25), 0.05, 0.90))
        self.heavy_fraction = float(np.clip(self._first(params.heavy_fraction, 0.25), 0.05, 0.90))
        self.target_branching_index = self._first(params.target_branching_index, None)
        self.use_molecular_weight_target = (
            self.molecular_weight_weight > 0.0
            and (self.target_mn is not None or self.target_mw is not None)
        )
        self.use_mixture_roles = (
            self.use_molecular_weight_target
            and self.target_light_mw is not None
            and self.target_heavy_mw is not None
            and (self.light_fraction + self.heavy_fraction) < 1.0
        )
        self.molecular_weight_scoring = self._first(params.molecular_weight_scoring, "legacy")
        if self.molecular_weight_scoring not in {"legacy", "absolute"}:
            raise ValueError("molecular_weight_scoring must be 'legacy' or 'absolute'")
        self.mw_reward_scale_floor = self._first(params.mw_reward_scale_floor, 640.0)
        self.mw_reward_scale_fraction = self._first(params.mw_reward_scale_fraction, 0.2)
        self.mw_individual_weight = self._first(params.mw_individual_weight, 0.5)
        if self.molecular_weight_scoring == "absolute":
            self._validate_absolute_mw(params)
        self.use_branching_target = (
            self.branching_weight > 0.0 and self.target_branching_index is not None
        )
        self.last_tolerance_status = {}
        self.last_all_tolerances_met = False

        self.linkage_names = list(LINKAGES)
        self.linkage_target = np.array(
            [
                self._first(params.target_beta_o_4_fraction, 0.0),
                self._first(params.target_beta_5_fraction, 0.0),
                self._first(params.target_beta_beta_fraction, 0.0),
                self._first(params.target_5_5_fraction, 0.0),
                self._first(params.target_4_o_5_fraction, 0.0),
                self._first(params.target_beta_1_fraction, 0.0),
                self._first(params.target_alpha_o_4_fraction, 0.0),
            ],
            dtype=float,
        )
        self.use_linkage_target = self.linkage_weight > 0.0 and self.linkage_target.sum() > 0.0

        if self.use_linkage_target:
            self.linkage_target /= self.linkage_target.sum()

        logger.info(
            "LigninPopulationTarget H/G/S target: "
            f"{self.target[0]:.3f}/{self.target[1]:.3f}/{self.target[2]:.3f}"
        )
        if self.use_linkage_target:
            logger.info(
                "LigninPopulationTarget linkage target: "
                + ", ".join(
                    f"{name}={value:.3f}"
                    for name, value in zip(self.linkage_names, self.linkage_target)
                )
            )
        if self.use_molecular_weight_target:
            logger.info(
                "LigninPopulationTarget molecular-weight target: "
                f"Mn={self.target_mn}, Mw={self.target_mw}"
            )
            logger.info("LigninPopulationTarget MW scoring: %s", self.molecular_weight_scoring)
            if self.molecular_weight_scoring == "absolute":
                logger.info(
                    "Absolute MW reward: weight=%s, scale=max(%s Da, %s * target), "
                    "individual weight=%s; mixture_weight is ignored",
                    self.molecular_weight_weight, self.mw_reward_scale_floor,
                    self.mw_reward_scale_fraction, self.mw_individual_weight,
                )
        if self.use_branching_target:
            logger.info(
                "LigninPopulationTarget branching-index target: "
                f"{self.target_branching_index}"
            )

    @staticmethod
    def _first(values, default):
        if values is None or len(values) == 0 or values[0] is None:
            return default
        return values[0]

    @staticmethod
    def _clip01(value: float) -> float:
        return float(np.clip(value, 0.0, 1.0))

    def _validate_absolute_mw(self, params: Parameters) -> None:
        """Reject incomplete opt-in configurations instead of silently falling back."""
        for name in ("target_mn", "target_mw", "target_light_mw", "target_heavy_mw",
                     "molecular_weight_weight", "mw_reward_scale_floor"):
            value = getattr(self, name)
            if value is None or not np.isfinite(value) or value <= 0:
                raise ValueError(f"absolute MW scoring requires a finite positive {name}")
        if self.target_mw < self.target_mn:
            raise ValueError("absolute MW scoring requires target_mw >= target_mn")
        if self.target_light_mw >= self.target_heavy_mw:
            raise ValueError("absolute MW scoring requires target_light_mw < target_heavy_mw")
        if (not np.isfinite(self.mw_reward_scale_fraction)
                or self.mw_reward_scale_fraction < 0):
            raise ValueError("mw_reward_scale_fraction must be finite and nonnegative")
        if not np.isfinite(self.mw_individual_weight) or not 0 <= self.mw_individual_weight <= 1:
            raise ValueError("mw_individual_weight must be between 0 and 1")
        # Do not apply the legacy fraction clipping to the new mode.
        self.light_fraction = self._first(params.light_fraction, 0.25)
        self.heavy_fraction = self._first(params.heavy_fraction, 0.25)
        if (not np.isfinite(self.light_fraction) or not np.isfinite(self.heavy_fraction)
                or self.light_fraction <= 0 or self.heavy_fraction <= 0
                or self.light_fraction + self.heavy_fraction >= 1):
            raise ValueError("absolute MW fractions must be positive and sum to less than 1")
        self.use_mixture_roles = True

    def _absolute_molecular_weight_scores(self, molecular_weights: np.ndarray) -> tuple:
        """Score the batch once, retaining a bounded molecule-specific contribution.

        Only finite, positive weights participate. At least three are needed for
        disjoint light/middle/heavy groups. Ties crossing rank boundaries share
        their average individual reward, making scores independent of input order.
        """
        weights = np.asarray(molecular_weights, dtype=float)
        size = len(weights)
        scores = np.full(size, self.unknown_score, dtype=float)
        metadata = {
            "mw_scoring_mode": ["absolute"] * size,
            "mw_effective_weight": [self.molecular_weight_weight] * size,
            "mw_batch_reward": [None] * size,
            "mw_individual_reward": [None] * size,
            "mw_reward": scores.tolist(),
            "mw_valid_count": [int(np.sum(np.isfinite(weights) & (weights > 0)))] * size,
            "batch_light_mw": [None] * size,
            "batch_heavy_mw": [None] * size,
        }
        for name in ("mn", "mw", "light", "heavy"):
            for suffix in ("absolute_error", "normalized_error", "reward"):
                metadata[f"mw_{name}_{suffix}"] = [None] * size

        positions = np.flatnonzero(np.isfinite(weights) & (weights > 0))
        n = len(positions)
        if n < 3:
            return scores, metadata
        positions = positions[np.argsort(weights[positions], kind="stable")]
        ranked = weights[positions]
        heavy_k = min(max(1, int(round(n * self.heavy_fraction))), n - 2)
        light_k = min(max(1, int(round(n * self.light_fraction))), n - heavy_k - 1)
        light_mean = float(np.mean(ranked[:light_k]))
        heavy_mean = float(np.mean(ranked[-heavy_k:]))
        mn, mw = self._mn_mw(ranked)
        observed = np.array([mn, mw, light_mean, heavy_mean])
        targets = np.array([self.target_mn, self.target_mw,
                            self.target_light_mw, self.target_heavy_mw])
        scales = np.maximum(self.mw_reward_scale_floor, self.mw_reward_scale_fraction * targets)
        errors = np.abs(observed - targets)
        normalized = errors / scales
        batch_reward = float(1.0 / (1.0 + np.mean(normalized)))

        individual_targets = np.full(n, self.target_mn, dtype=float)
        individual_targets[:light_k] = self.target_light_mw
        individual_targets[-heavy_k:] = self.target_heavy_mw
        individual_scales = np.maximum(
            self.mw_reward_scale_floor, self.mw_reward_scale_fraction * individual_targets
        )
        individual = 1.0 / (1.0 + np.abs(ranked - individual_targets) / individual_scales)
        # Equal masses must not receive different rewards because of arbitrary sorting.
        _, inverse, counts = np.unique(ranked, return_inverse=True, return_counts=True)
        individual = (np.bincount(inverse, weights=individual) / counts)[inverse]
        scores[positions] = batch_reward * (
            1.0 - self.mw_individual_weight + self.mw_individual_weight * individual
        )
        metadata["mw_batch_reward"] = [batch_reward] * size
        metadata["mw_reward"] = scores.tolist()
        for pos, value in zip(positions, individual):
            metadata["mw_individual_reward"][pos] = float(value)
        metadata["batch_light_mw"] = [light_mean] * size
        metadata["batch_heavy_mw"] = [heavy_mean] * size
        for name, error, norm in zip(("mn", "mw", "light", "heavy"), errors, normalized):
            metadata[f"mw_{name}_absolute_error"] = [float(error)] * size
            metadata[f"mw_{name}_normalized_error"] = [float(norm)] * size
            metadata[f"mw_{name}_reward"] = [float(1.0 / (1.0 + norm))] * size
        return scores, metadata

    def __call__(self, smilies: List[str]) -> ComponentResults:
        # Per-molecule counting is independent and dominates scoring time, so
        # it runs in worker processes; the batch-level scoring below does not.
        parsed_features = parallel_map(count_features, smilies)
        # MONOMER COUNTS COMPUTATION
        # Monomer counts are not guaranteed to be present in every molecule, so the
        # batch fraction is computed only from molecules with at least one known monomer.
        monomer_features = np.array(
            [
                (
                    item["monomers"]["H"],
                    item["monomers"]["G"],
                    item["monomers"]["S"],
                )
                if item is not None
                else (0, 0, 0)
                for item in parsed_features
            ],
            dtype=float,
        )
        monomer_features = monomer_features.reshape(-1, 3)
        known_monomers = monomer_features.sum(axis=1) > 0

        if not np.any(known_monomers):
            self.last_tolerance_status = {"composition": False}
            self.last_all_tolerances_met = False
            metadata = None
            if self.molecular_weight_scoring == "absolute":
                _, metadata = self._absolute_molecular_weight_scores(np.full(len(smilies), np.nan))
            return ComponentResults(
                [np.full(len(smilies), self.unknown_score, dtype=float)], metadata=metadata
            )

        batch_counts = monomer_features[known_monomers].sum(axis=0)
        batch_fraction = batch_counts / batch_counts.sum()
        deficit = self.target - batch_fraction
        # LINKAGE COUNTS COMPUTATION
        # Linkage counts are not guaranteed to be present in every molecule, so the
        # batch fraction is computed only from molecules with at least one known linkage.
        linkage_features = self._linkage_feature_array(parsed_features)
        known_linkages = linkage_features.sum(axis=1) > 0
        linkage_batch_fraction = None
        linkage_deficit = None

        if self.use_linkage_target:
            if np.any(known_linkages):
                linkage_batch_counts = linkage_features[known_linkages].sum(axis=0)
                linkage_batch_fraction = linkage_batch_counts / linkage_batch_counts.sum()
            else:
                linkage_batch_fraction = np.zeros(len(self.linkage_names), dtype=float)

            linkage_deficit = self.linkage_target - linkage_batch_fraction
            
        # MOLECULAR WEIGHT COMPUTATION
        # Molecular weights are not guaranteed to be present in every molecule, so the
        # batch Mn and Mw are computed only from molecules with known weights.
        molecular_weights = self._molecular_weight_array(parsed_features)
        if self.molecular_weight_scoring == "absolute":
            usable = known_monomers & np.isfinite(molecular_weights) & (molecular_weights > 0)
            molecular_weights = np.where(usable, molecular_weights, np.nan)
        known_molecular_weights = ~np.isnan(molecular_weights)
        batch_mn = None
        batch_mw = None

        if self.use_molecular_weight_target and np.any(known_molecular_weights):
            batch_mn, batch_mw = self._mn_mw(molecular_weights[known_molecular_weights])

        absolute_mw_scores = None
        mw_metadata = {}
        if self.molecular_weight_scoring == "absolute":
            absolute_mw_scores, mw_metadata = self._absolute_molecular_weight_scores(molecular_weights)

        # BRANCHING INDEX COMPUTATION
        # Branching indices are not guaranteed to be present in every molecule, so the
        # batch branching index is computed only from molecules with known indices.
        branching_values = self._branching_index_array(parsed_features)
        known_branching_values = ~np.isnan(branching_values)
        batch_branching_index = None

        if self.use_branching_target and np.any(known_branching_values):
            batch_branching_index = float(np.mean(branching_values[known_branching_values]))

        tolerance_status = {
            "composition": bool(
                np.all(np.abs(batch_fraction - self.target) <= self.tolerance)
            )
        }
        # Linkage and molecular-weight tolerances are only checked if the user has
        # requested them. Otherwise, the component does not penalize molecules for
        # failing to meet those targets.
        if self.use_linkage_target:
            tolerance_status["linkage"] = bool(
                linkage_batch_fraction is not None
                and np.all(
                    np.abs(linkage_batch_fraction - self.linkage_target)
                    <= self.linkage_tolerance
                )
            )
        if self.use_molecular_weight_target:
            molecular_weight_met = batch_mn is not None and batch_mw is not None
            if molecular_weight_met and self.target_mn is not None:
                molecular_weight_met = (
                    abs(batch_mn - self.target_mn)
                    <= self.molecular_weight_tolerance
                )
            if molecular_weight_met and self.target_mw is not None:
                molecular_weight_met = (
                    abs(batch_mw - self.target_mw)
                    <= self.molecular_weight_tolerance
                )
            tolerance_status["molecular_weight"] = bool(molecular_weight_met)
            if absolute_mw_scores is not None and np.sum(known_molecular_weights) < 3:
                tolerance_status["molecular_weight"] = False
        if self.use_branching_target:
            tolerance_status["branching"] = bool(
                batch_branching_index is not None
                and abs(batch_branching_index - self.target_branching_index)
                <= self.branching_tolerance
            )

        self.last_tolerance_status = tolerance_status
        self.last_all_tolerances_met = all(tolerance_status.values())

        # SCORE COMPUTATION
        # The final score for each molecule is a weighted average of the composition, 
        # linkage, molecular-weight, and branching scores. Molecules that cannot be     
        # measured receive the unknown_score. The final score is returned along with metadata
        # describing the batch and individual molecule features.
        raw_scores = np.full(len(smilies), self.unknown_score, dtype=float)
        for idx, counts in enumerate(monomer_features):
            count_sum = counts.sum()
            if count_sum <= 0:
                continue

            molecule_fraction = counts / count_sum
            contribution = float(np.dot(molecule_fraction, deficit))

            contribution_score = self._clip01(0.5 + contribution / (2.0 * self.tolerance))
            score_terms = [(contribution_score, self.composition_weight)]

            if linkage_deficit is not None:
                linkage_count_sum = linkage_features[idx].sum()
                if linkage_count_sum > 0:
                    linkage_fraction = linkage_features[idx] / linkage_count_sum
                    linkage_contribution = float(np.dot(linkage_fraction, linkage_deficit))
                    linkage_contribution_score = self._clip01(
                        0.5 + linkage_contribution / (2.0 * self.linkage_tolerance)
                    )
                    linkage_score = linkage_contribution_score
                else:
                    linkage_score = self.unknown_score

                score_terms.append((linkage_score, self.linkage_weight))

            if (
                self.use_molecular_weight_target
                and (absolute_mw_scores is not None or (
                    batch_mn is not None and not np.isnan(molecular_weights[idx])
                ))
            ):
                if absolute_mw_scores is not None:
                    mw_score = absolute_mw_scores[idx]
                    mw_weight = self.molecular_weight_weight
                else:
                    mw_score = self._molecular_weight_score(
                        molecular_weights, idx, batch_mn, batch_mw
                    )
                    mw_weight = self.mixture_weight if self.use_mixture_roles else self.molecular_weight_weight
                score_terms.append((mw_score, mw_weight))

            if (
                self.use_branching_target
                and batch_branching_index is not None
                and not np.isnan(branching_values[idx])
            ):
                branching_score = self._branching_score(
                    branching_values, idx, batch_branching_index
                )
                score_terms.append((branching_score, self.branching_weight))

            weights = np.array([weight for _, weight in score_terms], dtype=float)
            scores = np.array([score for score, _ in score_terms], dtype=float)
            raw_scores[idx] = float(np.average(scores, weights=weights))

        return ComponentResults(
            [raw_scores],
            metadata={
                **mw_metadata,
                "batch_h_fraction": [float(batch_fraction[0])] * len(smilies),
                "batch_g_fraction": [float(batch_fraction[1])] * len(smilies),
                "batch_s_fraction": [float(batch_fraction[2])] * len(smilies),
                "h_count": monomer_features[:, 0].tolist(),
                "g_count": monomer_features[:, 1].tolist(),
                "s_count": monomer_features[:, 2].tolist(),
                **self._linkage_metadata(parsed_features, smilies),
                **self._linkage_fraction_metadata(linkage_batch_fraction, len(smilies)),
                "mol_weight": [
                    None if np.isnan(weight) else float(weight)
                    for weight in molecular_weights
                ],
                "batch_mn": [None if batch_mn is None else float(batch_mn)] * len(smilies),
                "batch_mw": [None if batch_mw is None else float(batch_mw)] * len(smilies),
                "branching_index": [
                    None if np.isnan(value) else float(value)
                    for value in branching_values
                ],
                "branching_monomer_rings": [
                    item["branching_monomer_rings"] if item is not None else None
                    for item in parsed_features
                ],
                "batch_branching_index": [
                    None if batch_branching_index is None else float(batch_branching_index)
                ]
                * len(smilies),
                "all_tolerances_met": [self.last_all_tolerances_met] * len(smilies),
            },
        )

    @staticmethod
    def _linkage_metadata(parsed_features: list[dict | None], smilies: List[str]) -> dict:
        metadata = {}

        for linkage_name in LINKAGES:
            metadata[f"{linkage_name}_count"] = [
                item["linkages"][linkage_name] if item is not None else 0
                for item in parsed_features
            ]

        return metadata

    @staticmethod
    def _linkage_feature_array(parsed_features: list[dict | None]) -> np.ndarray:
        return np.array(
            [
                [
                    item["linkages"][linkage_name] if item is not None else 0
                    for linkage_name in LINKAGES
                ]
                for item in parsed_features
            ],
            dtype=float,
        )

    @staticmethod
    def _linkage_fraction_metadata(
        linkage_batch_fraction: np.ndarray | None, num_smilies: int
    ) -> dict:
        if linkage_batch_fraction is None:
            linkage_batch_fraction = np.zeros(len(LINKAGES), dtype=float)

        return {
            f"batch_{linkage_name}_fraction": [float(fraction)] * num_smilies
            for linkage_name, fraction in zip(LINKAGES, linkage_batch_fraction)
        }

    @staticmethod
    def _molecular_weight_array(parsed_features: list[dict | None]) -> np.ndarray:
        return np.array(
            [
                item["mol_weight"] if item is not None else np.nan
                for item in parsed_features
            ],
            dtype=float,
        )

    @staticmethod
    def _mn_mw(molecular_weights: np.ndarray) -> tuple[float, float]:
        mn = float(np.mean(molecular_weights))
        mw = float(np.sum(np.square(molecular_weights)) / np.sum(molecular_weights))
        return mn, mw

    def _molecular_weight_score(
        self,
        molecular_weights: np.ndarray,
        idx: int,
        batch_mn: float,
        batch_mw: float,
    ) -> float:
        mi = molecular_weights[idx]
        if np.isnan(mi):
            return self.unknown_score

        known = molecular_weights[~np.isnan(molecular_weights)]
        n = len(known)
        valid_positions = np.where(~np.isnan(molecular_weights))[0]
        pos_in_known = int(np.where(valid_positions == idx)[0][0])

        if not self.use_mixture_roles:
            # Mn and Mw can require different parts of the distribution to move
            # in opposite directions. Use the better directional contribution
            # so the two objectives do not cancel before the batch develops a
            # useful molecular-weight range.
            scores = []

            if self.target_mn is not None:
                scores.append(
                    self._directional_statistic_score(mi, batch_mn, self.target_mn)
                )

            if self.target_mw is not None:
                scores.append(
                    self._directional_statistic_score(mi, batch_mw, self.target_mw)
                )

            if not scores:
                return self.unknown_score

            return float(max(scores))

        # Split the ranked batch into light, middle, and heavy groups. Compare
        # the tails with their respective targets and the middle group with
        # target_mn. This avoids driving every structure toward one common
        # molecular weight.
        sorted_positions = np.argsort(known)
        ranks = np.empty(n, dtype=int)
        ranks[sorted_positions] = np.arange(n)
        rank = int(ranks[pos_in_known])

        light_k = max(1, int(round(n * self.light_fraction)))
        heavy_k = max(1, int(round(n * self.heavy_fraction)))
        light_k = min(light_k, n - heavy_k - 1)

        if rank < light_k:
            bin_mean = float(np.mean(known[sorted_positions[:light_k]]))
            ref_target = self.target_light_mw
        elif rank >= n - heavy_k:
            bin_mean = float(np.mean(known[sorted_positions[-heavy_k:]]))
            ref_target = self.target_heavy_mw
        else:
            if self.target_mn is None:
                return 0.5
            bin_mean = float(np.mean(known[sorted_positions[light_k: n - heavy_k]]))
            ref_target = self.target_mn

        direction = np.sign(ref_target - bin_mean)
        contribution = direction * (mi - bin_mean)
        return self._clip01(0.5 + contribution / (2.0 * self.molecular_weight_tolerance))

    def _directional_statistic_score(
        self,
        molecule_weight: float,
        batch_value: float,
        target_value: float,
    ) -> float:
        """Score whether one molecule pulls a batch MW statistic toward target."""
        direction = np.sign(target_value - batch_value)
        contribution = direction * (molecule_weight - batch_value)
        return self._clip01(0.5 + contribution / (2.0 * self.molecular_weight_tolerance))

    @staticmethod
    def _branching_index_array(parsed_features: list[dict | None]) -> np.ndarray:
        return np.array(
            [
                item["branching_index"] if item is not None else np.nan
                for item in parsed_features
            ],
            dtype=float,
        )

    def _branching_score(
        self,
        branching_values: np.ndarray,
        idx: int,
        batch_branching_index: float,
    ) -> float:
        bi_i = branching_values[idx]
        if np.isnan(bi_i):
            return self.unknown_score
            
        direction = np.sign(self.target_branching_index - batch_branching_index)
        contribution = direction * (bi_i - batch_branching_index)
        return self._clip01(0.5 + contribution / (2.0 * self.branching_tolerance))

    def _count_features(self, smiles: str) -> dict | None:
        return count_features(smiles)

    @staticmethod
    def _count_features_impl(smiles: str) -> dict | None:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        if not Chem.MolToSmiles(mol):
            return None

        monomers, branching_monomer_rings, branching_index = (
            LigninPopulationTarget._count_monomer_rings(mol)
        )

        linkage_counts = {
            name: len(mol.GetSubstructMatches(pattern, maxMatches=1000000))
            for name, pattern in LINKAGES.items()
        }
        # Every beta-5 match also satisfies the current alpha-O-4 pattern.
        # Remove that known overlap so the local motif is not counted twice.
        linkage_counts["alpha-O-4"] = max(
            0, linkage_counts["alpha-O-4"] - linkage_counts["beta-5"]
        )
        return {
            "monomers": {
                "G": monomers.get("G", 0),
                "S": monomers.get("S", 0),
                "H": monomers.get("H", 0),
            },
            "linkages": linkage_counts,
            "mol_weight": Descriptors.MolWt(mol),
            "branching_monomer_rings": branching_monomer_rings,
            "branching_index": branching_index,
        }

    @staticmethod
    def _count_monomer_rings(mol: Chem.Mol) -> tuple[Counter, int, float]:
        counts = Counter()
        monomer_rings = []

        for kind, ring_atoms in classified_rings(mol):
            counts[kind] += 1
            monomer_rings.append(ring_atoms)

        branching_monomer_rings = LigninPopulationTarget._count_branching_monomer_rings(
            mol, monomer_rings
        )
        branching_index = (
            float(branching_monomer_rings / len(monomer_rings))
            if monomer_rings
            else np.nan
        )

        return counts, branching_monomer_rings, branching_index

    @staticmethod
    def _count_branching_monomer_rings(mol: Chem.Mol, monomer_rings: list[set[int]]) -> int:
        atom_to_ring_idx = {}

        for ring_idx, ring_atoms in enumerate(monomer_rings):
            for atom_idx in ring_atoms:
                atom_to_ring_idx[atom_idx] = ring_idx

        ring_connections = [set() for _ in monomer_rings]

        for ring_idx, ring_atoms in enumerate(monomer_rings):
            visited = set(ring_atoms)
            queue = [(atom_idx, 0) for atom_idx in ring_atoms]

            while queue:
                atom_idx, depth = queue.pop(0)
                atom = mol.GetAtomWithIdx(atom_idx)

                for neighbor in atom.GetNeighbors():
                    neighbor_idx = neighbor.GetIdx()

                    if neighbor_idx in ring_atoms:
                        continue

                    other_ring_idx = atom_to_ring_idx.get(neighbor_idx)
                    if other_ring_idx is not None and other_ring_idx != ring_idx:
                        ring_connections[ring_idx].add(other_ring_idx)
                        continue

                    if neighbor_idx in visited:
                        continue

                    # Inter-unit connections can contain several atoms between
                    # aromatic rings. Follow at most eight bonds so distant,
                    # unrelated parts of a large graph are not counted as
                    # local ring connections.
                    if depth >= 8:
                        continue

                    visited.add(neighbor_idx)
                    queue.append((neighbor_idx, depth + 1))

        return sum(1 for connections in ring_connections if len(connections) > 2)


def count_features(smiles: str) -> dict | None:
    """Per-molecule feature counts; module level so worker processes can run it."""
    return LigninPopulationTarget._count_features_impl(smiles)
