"""Manuscript outputs: figures, source tables and generated legends."""

from sieve.reporting.artifacts import ArtifactStore
from sieve.reporting.figures import build_figures
from sieve.reporting.legends import build_legends
from sieve.reporting.run import run_reporting
from sieve.reporting.tables import build_tables

__all__ = [
    "ArtifactStore",
    "build_figures",
    "build_tables",
    "build_legends",
    "run_reporting",
]
