"""Data layer: registry of public data sets, fetch with provenance, readers, data cards.

Optional dependencies (pandas for load, rdata for .rda members) are imported lazily."""
from .registry import DATASETS, DEFAULT_CACHE, DataDrift, DataMissing, DatasetSpec, ManifestRow
from .fetch import fetch, fetch_all, verify, load
from .readers import read_cran, read_rda_object, read_ghcn_by_station, read_usgs_ogc_csv

__all__ = ["DATASETS", "DEFAULT_CACHE", "DataDrift", "DataMissing", "DatasetSpec", "ManifestRow", "fetch",
           "fetch_all", "verify", "load", "read_cran", "read_rda_object", "read_ghcn_by_station", "read_usgs_ogc_csv"]
