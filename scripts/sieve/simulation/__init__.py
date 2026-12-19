"""Synthetic deposit generation, for design analysis — never for reporting.

Nothing in this package may be used to supply an arm, a library or a cell that
a real deposit does not contain. Its outputs answer the question "what would a
deposit have to look like" and carry a ``synthetic`` flag into every artifact
so that no downstream reader can mistake one for an observation.
"""

from sieve.simulation.generate import (
    SimulationParameters,
    generate_deposit,
    true_contrast,
)
from sieve.simulation.study import STUDIES, StudySettings, run_study

__all__ = [
    "SimulationParameters",
    "generate_deposit",
    "true_contrast",
    "STUDIES",
    "StudySettings",
    "run_study",
]
