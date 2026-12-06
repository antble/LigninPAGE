"""Process pool for per-molecule work in scoring components

Scoring components that do independent RDKit work per SMILES can hand it to
``parallel_map``.  Workers are started once, from a clean forkserver process
rather than forked from the main process, which holds CUDA state and threads.

The number of workers is ``REINVENT_SCORING_WORKERS`` if set, otherwise one
less than the CPUs this process may use (e.g. Slurm's --cpus-per-task), leaving
one for the main process, capped at MAX_WORKERS.  With one worker everything
runs serially in the main process.  For a batch of 128 lignin SMILES scoring
went from ~0.9s serially to ~0.4s with 8 workers and ~0.2-0.3s with 16.
"""

__all__ = ["parallel_map"]

import atexit
import multiprocessing as mp
import os
from typing import Callable, Iterable, List

MAX_WORKERS = 16
# Below this many items the pool overhead outweighs the gain.
MIN_ITEMS = 16
# Modules the forkserver imports once so forked workers start fast.
PRELOAD = [
    "reinvent_plugins.components.comp_lignin_population",
    "reinvent_plugins.components.comp_ban_lignin_features",
]

_pool = None


def _num_workers() -> int:
    env = os.environ.get("REINVENT_SCORING_WORKERS")

    if env:
        return max(1, int(env))

    try:
        ncpus = len(os.sched_getaffinity(0))
    except AttributeError:  # not available on macOS
        ncpus = os.cpu_count() or 1

    return max(1, min(ncpus - 1, MAX_WORKERS))


def _get_pool(nworkers: int):
    global _pool

    if _pool is None:
        ctx = mp.get_context("forkserver")
        ctx.set_forkserver_preload(PRELOAD)
        _pool = ctx.Pool(nworkers)
        atexit.register(_pool.terminate)

    return _pool


def parallel_map(func: Callable, items: Iterable) -> List:
    """Map a picklable module-level function over items, keeping order"""

    items = list(items)
    nworkers = _num_workers()

    if nworkers <= 1 or len(items) < MIN_ITEMS:
        return [func(item) for item in items]

    chunksize = max(1, len(items) // (4 * nworkers))

    return _get_pool(nworkers).map(func, items, chunksize=chunksize)
