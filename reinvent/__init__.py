"""REINVENT4-LIGNIN.

The compatibility aliases retained here are only those required to load
standard REINVENT recurrent-model priors.
"""

import sys

from reinvent import models
from reinvent.version import *


# support compatibility with older model files
PATH_MAP = (
    # R3
    ("reinvent_models.reinvent_core", models.reinvent),
    ("reinvent_models.reinvent_core.models", models.reinvent.models),
    ("reinvent_models.reinvent_core.models.vocabulary", models.reinvent.models.vocabulary),
)

for module, path in PATH_MAP:
    if path is None:
        sys.modules[module] = sys.modules[__name__]
    else:
        sys.modules[module] = path
