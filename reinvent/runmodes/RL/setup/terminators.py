"""Callables to provide a termination criterion for Reinforcement Learning"""

from __future__ import annotations

__all__ = ["terminator_callable"]
import logging
from typing import Callable

import numpy as np
from numpy.polynomial import Polynomial

logger = logging.getLogger(__name__)
terminator_callable = Callable  # generic as can be either function or class


def NullTerminator(a, b, scoring_function=None):
    """Do nothing terminator"""

    def do_nothing(c, d, results=None):
        return False

    return do_nothing


class SimpleTerminator:
    """Simply terminate on reaching a maximum score"""

    def __init__(self, max_score: float, min_steps: float, scoring_function=None):
        """Parameterise terminator.

        :param max_score: terminate above this score
        :param min_steps: minimum number of steps to carry out
        """
        self.max_score = max_score
        self.min_steps = min_steps

    def __call__(self, score: int, step: int, results=None) -> bool:
        """Terminate when score is larger than maximum

        Use average score for comparison.

        :param score: current score
        :param step: current step number
        """

        if step > self.min_steps and score >= self.max_score:
            return True

        return False


MAX_GRAD = 0.001  # FIXME: arbitray


class PlateauTerminator:
    """Terminate when a plateau is detected."""

    def __init__(
        self, max_score: float, min_steps: float, scoring_function=None, mem_size: int = 10
    ):
        """Parameterise terminator.

        :param max_score: terminate above this score
        :param min_steps: minimum number of steps to carry out
        """
        self.max_score = max_score
        self.min_steps = min_steps
        self.mem_step = min_steps + mem_size

        self.memory = np.zeros(mem_size)
        self.x = np.arange(mem_size, dtype=float)
        self.mem_size = mem_size
        self.idx = 0

    def __call__(self, score: int, step: int, results=None) -> bool:
        """Terminate when score is larger than maximum

        Use average score for comparison.

        :param score: current score
        :param step: current step number
        """

        if step > self.min_steps:
            self.memory[self.idx] = score

            if self.idx < self.mem_size - 1:
                self.idx += 1
            else:
                self.idx = 0

            if step > self.mem_step:
                _, k = Polynomial.fit(self.x, self.memory, 1)

                logger.debug(f"Polyfit: {k=}")

                if abs(k) < MAX_GRAD:
                    return True

        return False


class ToleranceTerminator:
    """Stop when every enabled LigninPopulationTarget tolerance is attained.

    LigninMoleculeTarget (the molecule-centred baseline) and LigninMixedTarget
    (a mix of the two rewards) compute the same batch tolerance status, so all
    three stop under an identical rule.
    """

    TARGET_TYPES = {"ligninpopulationtarget", "ligninmoleculetarget", "ligninmixedtarget"}

    def __init__(self, max_score: float, min_steps: float, scoring_function):
        self.min_steps = min_steps
        self.target_components = [
            component.params[1]
            for component in scoring_function.components.scorers
            if component.component_type in self.TARGET_TYPES
        ]
        if not self.target_components:
            raise ValueError(
                "Tolerance termination requires a LigninPopulationTarget component"
            )

    def __call__(self, score: float, step: int, results=None) -> bool:
        if step < self.min_steps:
            return False

        converged = all(
            component.last_all_tolerances_met for component in self.target_components
        )
        if converged:
            status = {
                key: value
                for component in self.target_components
                for key, value in component.last_tolerance_status.items()
            }
            logger.info(f"All lignin target tolerances attained: {status}")
        return converged
