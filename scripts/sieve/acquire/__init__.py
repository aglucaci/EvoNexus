"""Data acquisition: manifests, downloads and source inventory."""

from sieve.acquire.fetch import FetchError, fetch_registry
from sieve.acquire.inventory import inventory_directory, write_inventory
from sieve.acquire.run import run_acquire
from sieve.acquire.sources import (
    HttpClient,
    figshare_file_list,
    genbank_fetch,
    sra_runinfo,
)

__all__ = [
    "HttpClient",
    "figshare_file_list",
    "sra_runinfo",
    "genbank_fetch",
    "inventory_directory",
    "write_inventory",
    "run_acquire",
    "fetch_registry",
    "FetchError",
]
