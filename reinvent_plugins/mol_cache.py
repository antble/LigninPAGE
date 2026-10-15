"""Simple cache for RDKit molecules

Implemented as a decorator.
"""

__all__ = ["molcache", "get_cached_mol", "clear_mol_cache"]

from typing import List, Callable
import logging

from rdkit import Chem

logger = logging.getLogger("reinvent")
cache = {}


def get_cached_mol(smiles: str) -> Chem.Mol | None:
    """Return a shared parsed molecule, caching invalid parses as ``None``."""
    if smiles not in cache:
        cache[smiles] = Chem.MolFromSmiles(smiles)
        if cache[smiles] is None:
            logger.warning(f"{__name__}: {smiles} could not be converted")
    return cache[smiles]


def clear_mol_cache() -> None:
    """Clear the shared molecule cache, primarily for tests."""
    cache.clear()


def molcache(func: Callable):
    """A simple decorator to tag a class"""

    def wrapper(self, smilies: List[str]):
        mols = [get_cached_mol(smiles) for smiles in smilies]

        return func(self, mols)

    return wrapper
