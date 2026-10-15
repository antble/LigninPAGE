"""Prior registry

Maps a key to an actual prior filename.
"""

__all__ = ["prior_registry"]
import os
import pathlib

import reinvent


if "REINVENT_PRIOR_BASE" in os.environ:
    PRIOR_BASE = pathlib.Path(os.environ["REINVENT_PRIOR_BASE"])
else:
    PRIOR_BASE = pathlib.Path(reinvent.__file__).parents[1] / "configs" / "priors"

prior_registry = {
    ".reinvent": PRIOR_BASE / "reinvent.prior",
}
