"""Lignin population score with a size-curve target and accumulated weights.

``LigninCurveTarget`` takes the TOML parameters of ``LigninPopulationTarget`` and counts
features with the same code. It differs from the population score in three ways.

1. Size is steered towards a whole distribution, not towards three masses. The target is a
   Schulz-Zimm (gamma) distribution of chain length, on whole units from two upwards, whose
   parameters are solved so that the discretised distribution has exactly the target Mn and Mw. Masses are binned by the number of
   units (mass / ``unit_mass``); a molecule is rewarded when its bin is under-filled in the
   recent batches and penalised when it is over-filled.

2. Credit is linear in a molecule's counts. For composition a molecule gets
   ``sum_k w_k * (count_k - target_k * units) / mean units``, and likewise for linkages. This is
   the exact effect of the molecule on the pooled fractions, so a long chain counts for more
   than a short one. (The population score uses the molecule's own fractions.)

3. The weights ``w`` remember. For every target, ``w = gain * (error + accumulated error)``,
   where ``error`` is target minus the batch value, averaged over the last ``batch_memory``
   batches, and the accumulated part grows by ``error / integral_steps`` per step (bounded by
   ``integral_limit``). The population score uses the error of the current batch only, so the
   reward vanishes as the error does and the agent settles at an offset. Gains are
   ``1 / (2 * tolerance)``, as in the population score.

The four terms (composition, linkages, size, branching) are each bounded to [-0.5, 0.5],
combined as a weighted mean with the weights of the configuration, and added to 0.5.

Batch statistics, tolerance checks and metadata come from the population component unchanged.
Extra metadata: ``curve_misfit`` (total-variation distance between the recent size
distribution and the target curve), ``molecule_*_term`` for each term.
"""

from __future__ import annotations

__all__ = ["LigninCurveTarget"]

from dataclasses import dataclass
from typing import List

import numpy as np
from rdkit import Chem
from scipy.optimize import least_squares
from scipy.stats import gamma

# Import the module, not the class: the plugin importer registers every tagged class found in
# this module's namespace.
from . import comp_lignin_population as _population
from .add_tag import add_tag
from .component_results import ComponentResults

UNIT_BINS = (2, 3, 4, 5, 6, 7, 8, 10, 13, 17, 24)  # upper unit count of each bin; a last bin is open


MISCANTHUS_UNITS = 1240.0 / 196.0  # mean chain length UNIT_BINS was laid out for


PHENOLIC_OH = Chem.MolFromSmarts("[OX2H1]-c")  # as ensemble_checks.py of the experiments repo


def phenolic_oh(smiles: str) -> int:
    """Number of free phenolic OH groups in a molecule; 0 for unparsable SMILES (scored as unknown anyway)."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return len(mol.GetSubstructMatches(PHENOLIC_OH)) if mol is not None else 0


def scaled_bins(mn: float, unit_mass: float) -> tuple:
    """UNIT_BINS stretched in proportion to the target mean chain length (unchanged for Miscanthus)."""
    scale = (mn / unit_mass) / MISCANTHUS_UNITS
    return tuple(sorted({max(2, int(round(b * scale))) for b in UNIT_BINS}))


def schulz_zimm_bins(mn: float, mw: float, unit_mass: float, bins: tuple = UNIT_BINS, min_units: int = 2) -> np.ndarray:
    """Target share of chains per bin (upper unit counts in ``bins``, plus one open bin).

    p(n) is proportional to a gamma density at n units, n = 2..longest (a chain has at least one
    linkage); shape and scale are solved so that the discrete distribution has number-average
    mn and weight-average mw. With min_units > 2 the shares of shorter chains are then set to
    zero and the rest rescaled: the target is the same curve, for the longer chains only.
    """
    longest = max(400, int(60 * mn / unit_mass))
    n = np.arange(2, longest + 1, dtype=float)
    mass = n * unit_mass

    def probabilities(params):
        k, scale = np.exp(params)
        p = gamma.pdf(mass, a=k, scale=scale) + 1e-300
        return p / p.sum()

    def residual(params):
        p = probabilities(params)
        mean = (p * mass).sum()
        return [mean / mn - 1.0, (p * mass ** 2).sum() / mean / mw - 1.0]

    k0 = mn / max(mw - mn, 1e-9)
    fit = least_squares(residual, np.log([k0, mn / k0]))
    if np.abs(fit.fun).max() > 1e-4:
        raise ValueError(f"no Schulz-Zimm curve with Mn={mn}, Mw={mw} on whole units of {unit_mass} Da")
    p = probabilities(fit.x)
    if min_units > 2:  # chains below min_units come from elsewhere: keep the rest of the curve
        p = np.where(n >= min_units, p, 0.0)
        p = p / p.sum()
    index = np.searchsorted(np.array(bins, dtype=float), n, side="left")
    return np.bincount(index, weights=p, minlength=len(bins) + 1)


@add_tag("__parameters")
@dataclass
class Parameters(_population.Parameters):
    """LigninPopulationTarget parameters plus the settings of the curve score."""

    unit_mass: _population.FloatList = None  # Da per monomer unit, default 196
    size_bin_tolerance: _population.FloatList = None  # default 0.05 (share of chains in a bin)
    batch_memory: _population.FloatList = None  # batches averaged for the error, default 10
    integral_steps: _population.FloatList = None  # steps for the accumulated error to equal the error, default 300
    integral_limit: _population.FloatList = None  # bound of the accumulated error, default 0.15; 0 = no accumulation
    count_credit: _population.FloatList = None  # 1 (default): credit by counts; 0: by the molecule's own fractions
    repeat_penalty: _population.FloatList = None  # score multiplier for a chain already seen in this stage; 1 (default) = off
    repeat_min_units: _population.FloatList = None  # only chains of at least this many units are penalised, default 4
    size_min_units: _population.FloatList = None  # the size target covers chains of at least this many units, default 2
    gain_scale: _population.FloatList = None  # multiplies the gains 1 / (2 * tolerance) of all four terms, default 1
    repeat_within_size: _population.FloatList = None  # 1: balance the repeat penalty inside each size bin; 0 (default): plain
    # Higher-resolution terms (Paper 2, LOG.md §8.46). Both off by default.
    target_phenolic_per_unit: _population.FloatList = None  # free phenolic OH per aromatic unit (31P NMR); None = off
    phenolic_tolerance: _population.FloatList = None  # default 0.03 per unit
    phenolic_weight: _population.FloatList = None  # default 1.0
    composition_by_length: _population.FloatList = None  # upper unit counts of length bands, e.g. [8]: the composition
    # target then holds in each band (4-8 and 9+ units) instead of only pooled; None = pooled only


@add_tag("__component")
class LigninCurveTarget(_population.LigninPopulationTarget):
    """Pooled composition and linkage targets, a size-curve target, weights that accumulate."""

    no_cache = True  # the score depends on the batch and on earlier batches
    number_of_endpoints = 1

    def __init__(self, params: Parameters):
        super().__init__(params)
        if self.target_mn is None or self.target_mw is None:
            raise ValueError("LigninCurveTarget needs target_mn and target_mw")
        self.unit_mass = float(self._first(params.unit_mass, 196.0))
        self.bin_tolerance = float(self._first(params.size_bin_tolerance, 0.05))
        self.memory = max(float(self._first(params.batch_memory, 10.0)), 1.0)
        self.integral_steps = float(self._first(params.integral_steps, 300.0))
        self.integral_limit = float(self._first(params.integral_limit, 0.15))
        self.count_credit = float(self._first(params.count_credit, 1.0)) > 0.0
        self.repeat_penalty = float(self._first(params.repeat_penalty, 1.0))
        self.repeat_min_units = float(self._first(params.repeat_min_units, 4.0))
        self.repeat_within_size = float(self._first(params.repeat_within_size, 0.0)) > 0.0
        self.seen = set()  # SMILES of the chains scored so far in this stage
        self.bins = scaled_bins(self.target_mn, self.unit_mass)
        self.size_min_units = int(self._first(params.size_min_units, 2.0))
        self.size_target = schulz_zimm_bins(self.target_mn, self.target_mw, self.unit_mass, self.bins, self.size_min_units)
        self.size_weight = self.mixture_weight if self.use_mixture_roles else self.molecular_weight_weight
        self.gains = {"composition": 1.0 / (2.0 * self.tolerance),
                      "linkage": 1.0 / (2.0 * self.linkage_tolerance),
                      "size": 1.0 / (2.0 * self.bin_tolerance),
                      "branching": 1.0 / (2.0 * self.branching_tolerance)}
        # At full gain a term is at its bound of 0.5 for errors of a few percent, so the reward
        # switches rather than steers and the population oscillates (period 53-64 steps). A
        # smaller gain_scale makes the response proportional near the target; to keep what the
        # accumulated error contributes, divide integral_steps and multiply integral_limit by it.
        scale = float(self._first(params.gain_scale, 1.0))
        self.gains = {name: gain * scale for name, gain in self.gains.items()}
        self.phenolic_target = self._first(params.target_phenolic_per_unit, None)
        if self.phenolic_target is not None:
            self.phenolic_target = float(self.phenolic_target)
            self.phenolic_weight = float(self._first(params.phenolic_weight, 1.0))
            self.gains["phenolic"] = scale / (2.0 * float(self._first(params.phenolic_tolerance, 0.03)))
        # per endpoint the TOML value arrives as [8] or [[3, 8]]: flatten either form to the band edges
        edges = params.composition_by_length
        self.length_edges = np.sort(np.ravel(np.array(edges, dtype=float))) if edges is not None else None
        self.errors = {}  # error averaged over recent batches, per term
        self.accumulated = {}
        _population.logger.info(
            "LigninCurveTarget: size target per bin (upper units %s, then open) = %s; "
            "count credit %s, accumulation limit %s",
            list(self.bins), np.round(self.size_target, 4).tolist(), self.count_credit, self.integral_limit,
        )

    def _weights(self, term: str, error: np.ndarray, gain: str = None) -> np.ndarray:
        """gain * (recent error + accumulated error) for one term; updates the memory."""
        if term not in self.errors:
            self.errors[term] = error.astype(float)
            self.accumulated[term] = np.zeros_like(error, dtype=float)
        else:
            self.errors[term] += (error - self.errors[term]) / self.memory
        self.accumulated[term] = np.clip(
            self.accumulated[term] + self.errors[term] / self.integral_steps,
            -self.integral_limit, self.integral_limit,
        )
        return self.gains[gain or term] * (self.errors[term] + self.accumulated[term])

    def _bin(self, masses: np.ndarray) -> np.ndarray:
        units = np.maximum(np.rint(masses / self.unit_mass), 1.0)
        return np.searchsorted(np.array(self.bins, dtype=float), units, side="left")

    def __call__(self, smilies: List[str]) -> ComponentResults:
        population = super().__call__(smilies)
        metadata = dict(population.metadata or {})
        size = len(smilies)
        if "h_count" not in metadata:  # nothing measurable in this batch
            return ComponentResults([np.full(size, self.unknown_score, dtype=float)], metadata=metadata)

        hgs = np.column_stack([metadata["h_count"], metadata["g_count"], metadata["s_count"]]).astype(float)
        links = np.column_stack([metadata[f"{name}_count"] for name in self.linkage_names]).astype(float)
        mass = np.array([np.nan if w is None else w for w in metadata["mol_weight"]], dtype=float)
        branching = np.array([np.nan if b is None else b for b in metadata["branching_index"]], dtype=float)
        phenolic = None
        if self.phenolic_target is not None:
            phenolic = np.array([phenolic_oh(s) for s in smilies], dtype=float)
            metadata["phenolic_oh"] = phenolic.tolist()
        scores, known, terms, misfit = self.score_features(hgs, links, mass, branching, phenolic)
        if self.repeat_penalty < 1.0:
            # A chain that was produced before (earlier steps or earlier in this batch) is worth
            # less, so the agent spreads over more chains. Short chains are exempt: there are only
            # a few hundred distinct dimers and trimers, and the size target needs many of them.
            units = hgs.sum(axis=1)
            repeat = np.zeros(size, dtype=bool)
            for i, smiles in enumerate(smilies):
                if known[i] and units[i] >= self.repeat_min_units:
                    repeat[i] = smiles in self.seen
                    self.seen.add(smiles)
            factor = np.where(repeat, self.repeat_penalty, 1.0)
            if self.repeat_within_size:
                # Balanced inside each size bin, the penalty leaves the bin's summed score as it
                # was: a repeat loses to a new chain of the same length, but a length at which
                # most chains have been seen does not lose to longer chains, where new ones are
                # easy to find. The plain penalty moved the size distribution upwards.
                bins = self._bin(np.where(known, mass, self.unit_mass))
                for b in np.unique(bins[repeat]):
                    members = known & (bins == b)
                    factor[members] *= scores[members].sum() / max((scores[members] * factor[members]).sum(), 1e-9)
            scores = np.clip(scores * factor, 0.0, 1.0)
            metadata["repeat"] = repeat.tolist()
        if misfit is not None:
            metadata["curve_misfit"] = [misfit] * size
        for name, values in terms.items():
            metadata[f"molecule_{name}_term"] = [float(v) if k else None for v, k in zip(values, known)]
        metadata["population_score_not_used"] = population.scores[0].tolist()
        metadata["reward_mode"] = ["curve"] * size
        return ComponentResults([scores], metadata=metadata)

    def score_features(self, hgs, links, mass, branching, phenolic=None):
        """Scores from per-molecule counts (one row per molecule); updates the memory.

        Returns (scores, known molecules, the four terms, size misfit of recent batches).
        """
        size = len(mass)
        misfit = None
        units = hgs.sum(axis=1)
        known = (units > 0) & np.isfinite(mass)
        terms = {name: np.zeros(size) for name in ("composition", "linkage", "size", "branching")}
        parts = []  # (term values, weight in the mean)

        # composition: error of the pooled fractions; credit by counts
        if self.length_edges is None:
            pooled = hgs[known].sum(axis=0) / hgs[known].sum()
            w = self._weights("composition", self.target - pooled)
            if self.count_credit:
                terms["composition"] = (hgs - np.outer(units, self.target)) @ w / units[known].mean()
            else:
                terms["composition"] = (hgs / np.maximum(units, 1.0)[:, None] - self.target) @ w
        else:
            # The same target in every length band: no sorting of units by chain length (neither
            # mechanistic simulator produces strong sorting, LOG.md §8.40). Credit by counts within the band.
            band = np.searchsorted(self.length_edges, units, side="left")
            for b in np.unique(band[known]):
                inside = known & (band == b)
                pooled = hgs[inside].sum(axis=0) / hgs[inside].sum()
                w = self._weights(f"composition_{b}", self.target - pooled, gain="composition")
                terms["composition"][inside] = (hgs[inside] - np.outer(units[inside], self.target)) @ w / units[inside].mean()
        parts.append(("composition", self.composition_weight))

        if phenolic is not None and self.phenolic_target is not None:
            # free phenolic OH per aromatic unit, pooled; a molecule is credited by its own excess or deficit
            pooled = phenolic[known].sum() / units[known].sum()
            w = self._weights("phenolic", np.array([self.phenolic_target - pooled]))
            terms["phenolic"] = np.where(known, (phenolic - self.phenolic_target * units) * w[0] / units[known].mean(), 0.0)
            parts.append(("phenolic", self.phenolic_weight))

        if self.use_linkage_target:
            totals = links.sum(axis=1)
            if links[known].sum() > 0:
                pooled = links[known].sum(axis=0) / links[known].sum()
                w = self._weights("linkage", self.linkage_target - pooled)
                if self.count_credit:
                    terms["linkage"] = (links - np.outer(totals, self.linkage_target)) @ w / max(totals[known].mean(), 1e-9)
                else:
                    own = links / np.maximum(totals, 1.0)[:, None] - self.linkage_target
                    terms["linkage"] = np.where(totals > 0, own @ w, 0.0)
            parts.append(("linkage", self.linkage_weight))

        if self.use_molecular_weight_target:
            bins = self._bin(np.where(known, mass, self.unit_mass))
            share = np.bincount(bins[known], minlength=len(self.size_target)) / known.sum()
            w = self._weights("size", self.size_target - share)
            terms["size"] = w[bins] - float(w @ self.size_target)
            parts.append(("size", self.size_weight))
            misfit = float(0.5 * np.abs(self.errors["size"]).sum())

        if self.use_branching_target and np.isfinite(branching[known]).any():
            usable = known & np.isfinite(branching)
            w = self._weights("branching", np.array([self.target_branching_index - branching[usable].mean()]))
            terms["branching"] = np.where(usable, (branching - self.target_branching_index) * w[0], 0.0)
            parts.append(("branching", self.branching_weight))

        total = sum(weight for _, weight in parts)
        combined = sum(weight * np.clip(terms[name], -0.5, 0.5) for name, weight in parts) / total
        scores = np.where(known, np.clip(0.5 + combined, 0.0, 1.0), self.unknown_score)
        return scores, known, terms, misfit
