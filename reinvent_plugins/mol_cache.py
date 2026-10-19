"""Simple cache for RDKit molecules

Implemented as a decorator.  The cache keeps only the most recently used
molecules: in RL every step brings new SMILES, and an unbounded cache of
lignin-sized molecules grew by ~135 KB per molecule until jobs ran out of
memory.  Reuse happens within a step (several components and the CSV
reporter parse the same batch), which the bounded cache still covers.
"""

__all__ = ["molcache", "get_cached_mol", "clear_mol_cache"]

from collections import OrderedDict
from typing import List, Callable
import logging

from rdkit import Chem

logger = logging.getLogger("reinvent")
# Several RL batches' worth of molecules
MAX_CACHED_MOLS = 2048
cache = OrderedDict()


def get_cached_mol(smiles: str) -> Chem.Mol | None:
    """Return a shared parsed molecule, caching invalid parses as ``None``."""
    if smiles in cache:
        cache.move_to_end(smiles)
        return cache[smiles]

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning(f"{__name__}: {smiles} could not be converted")

    cache[smiles] = mol
    if len(cache) > MAX_CACHED_MOLS:
        cache.popitem(last=False)  # least recently used

    return mol


def clear_mol_cache() -> None:
    """Clear the shared molecule cache, primarily for tests."""
    cache.clear()


def molcache(func: Callable):
    """A simple decorator to tag a class"""

    def wrapper(self, smilies: List[str]):
        mols = [get_cached_mol(smiles) for smiles in smilies]

        return func(self, mols)

    return wrapper
