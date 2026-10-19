"""Hard filter for unwanted lignin monomer and linkage types."""

from __future__ import annotations

__all__ = ["BanLigninFeatures"]

from dataclasses import dataclass
from typing import List, Optional

import numpy as np
from rdkit import Chem
from reinvent_ligningen.monomers import classified_rings

from .add_tag import add_tag
from .component_results import ComponentResults
from .comp_lignin_population import (
    LINKAGES,
    LigninPopulationTarget,
)
from reinvent_plugins.parallel import parallel_map


StringLists = Optional[List[List[str]]]
BoolList = Optional[List[bool]]


def find_monomer_types(mol: Chem.Mol, wanted: set[str]) -> set[str]:
    """Find H/G/S types using the population scorer's shared ring classifier."""
    found = set()
    for kind, _ in classified_rings(mol):
        if kind in wanted:
            found.add(kind)
            if found == wanted:
                break
    return found


@add_tag("__parameters")
@dataclass
class Parameters:
    """Names to reject; REINVENT collects each endpoint value into a list."""

    ban_monomers: StringLists = None
    ban_linkages: StringLists = None
    ban_branching: BoolList = None


@add_tag("__component", "filter")
class BanLigninFeatures:
    """Return zero when a configured H/G/S unit or linkage is detected."""

    number_of_endpoints = 1

    def __init__(self, params: Parameters):
        self.ban_monomers = {
            name.upper() for name in self._first(params.ban_monomers)
        }
        self.ban_linkages = set(self._first(params.ban_linkages))
        self.ban_branching = bool(params.ban_branching and params.ban_branching[0])

        unknown_monomers = self.ban_monomers - {"H", "G", "S"}
        unknown_linkages = self.ban_linkages - set(LINKAGES)
        if unknown_monomers:
            raise ValueError(
                f"Unknown lignin monomer type(s): {sorted(unknown_monomers)}; "
                "choose from H, G, S"
            )
        if unknown_linkages:
            raise ValueError(
                f"Unknown lignin linkage type(s): {sorted(unknown_linkages)}; "
                f"choose from {sorted(LINKAGES)}"
            )
        if not self.ban_monomers and not self.ban_linkages and not self.ban_branching:
            raise ValueError(
                "Configure at least one ban_monomers, ban_linkages, or "
                "ban_branching value"
            )

    @staticmethod
    def _first(values: StringLists) -> List[str]:
        return values[0] if values and values[0] else []

    @staticmethod
    def _has_linkage(mol: Chem.Mol, name: str) -> bool:
        """Return whether a linkage remains after known SMARTS overlaps.

        A phenylcoumaran (beta-5) contains the substructure used by the
        operational alpha-O-4 SMARTS.  Treat one alpha-O-4 match per beta-5
        match as overlap, consistent with ``LigninPopulationTarget`` linkage
        counting, so banning alpha-O-4 does not also ban beta-5.
        """
        if name == "alpha-O-4":
            alpha_o_4_count = len(
                mol.GetSubstructMatches(LINKAGES["alpha-O-4"])
            )
            beta_5_count = len(mol.GetSubstructMatches(LINKAGES["beta-5"]))
            return alpha_o_4_count - beta_5_count > 0

        return mol.HasSubstructMatch(LINKAGES[name])

    def __call__(self, smilies: List[str]) -> ComponentResults:
        # Each molecule is checked independently, so the checks run in worker
        # processes (see reinvent_plugins.parallel).
        settings = (
            tuple(sorted(self.ban_linkages)), frozenset(self.ban_monomers), self.ban_branching
        )
        results = parallel_map(ban_matches, [(smiles, *settings) for smiles in smilies])

        scores = []
        matched_monomers = []
        matched_linkages = []
        branching_monomer_rings = []

        for monomer_matches, linkage_matches, branching_count in results:
            matched_monomers.append(monomer_matches)
            matched_linkages.append(linkage_matches)
            branching_monomer_rings.append(branching_count)
            is_banned = (
                bool(monomer_matches)
                or bool(linkage_matches)
                or (self.ban_branching and branching_count > 0)
            )
            scores.append(0.0 if is_banned else 1.0)

        return ComponentResults(
            [np.asarray(scores, dtype=float)],
            metadata={
                "matched_monomers": matched_monomers,
                "matched_linkages": matched_linkages,
                "branching_monomer_rings": branching_monomer_rings,
            },
        )


def ban_matches(args: tuple) -> tuple[list[str], list[str], int]:
    """Banned monomers, banned linkages and branching count for one SMILES.

    Module level so worker processes can run it.
    """
    smiles, ban_linkages, ban_monomers, ban_branching = args
    mol = Chem.MolFromSmiles(smiles)
    monomer_matches = []
    linkage_matches = []
    branching_count = 0

    if mol is None:
        return monomer_matches, linkage_matches, branching_count

    # Linkage queries are cheap and can reject a molecule before any ring
    # classification is necessary.
    for name in ban_linkages:
        if BanLigninFeatures._has_linkage(mol, name):
            linkage_matches = [name]
            break

    if not linkage_matches and ban_branching:
        monomer_counts, branching_count, _ = LigninPopulationTarget._count_monomer_rings(mol)
        monomer_matches = sorted(
            name for name in ban_monomers if monomer_counts.get(name, 0) > 0
        )
    elif not linkage_matches and ban_monomers:
        monomer_matches = sorted(find_monomer_types(mol, set(ban_monomers)))

    return monomer_matches, linkage_matches, branching_count
