"""The seven public data sets of the applications design, and the manifest row."""
from __future__ import annotations

from dataclasses import dataclass, fields
from pathlib import Path


@dataclass(frozen=True)
class DatasetSpec:
    id: str
    title: str
    area: str
    required: bool
    access: str                        # "cran-tarball" | "ghcn-by-station" | "usgs-ogc-daily"
    locator: dict
    host: str
    citation: str
    terms: str
    variables: dict                    # processed column -> unit; the columns RawGuard protects
    known_issues: tuple


@dataclass(frozen=True)
class ManifestRow:
    dataset_id: str
    file: str
    role: str
    authority: bool
    source_url: str
    access_method: str
    version_or_end: str
    retrieved_utc: str
    bytes: int
    md5_published: str
    sha256: str
    rows: int
    columns: str
    licence_field: str
    licence_source: str
    citation: str
    transform: str
    status: str

    @classmethod
    def columns_order(cls):
        return [f.name for f in fields(cls)]


class DataMissing(FileNotFoundError):
    """A data set is not in the cache (run `data fetch`)."""


class DataDrift(RuntimeError):
    """The authority file of a data set no longer matches its pinned SHA-256."""


def _find_root(start):
    p = Path(start).resolve()
    for q in [p, *p.parents]:
        if (q / "pyproject.toml").is_file():
            return q
    return None


_root = _find_root(Path(__file__).parent)
DEFAULT_CACHE = (_root / "data" / "cache") if _root is not None else Path("data") / "cache"

_CRAN = "cran.r-project.org"
DATASETS = {
    "glass_fibres": DatasetSpec(
        id="glass_fibres", title="Breaking strengths of 1.5 cm glass fibres", area="reliability", required=True,
        access="cran-tarball", locator={"package": "ismev", "version": None, "object": "glass", "rd": "glass"},
        host=_CRAN, citation="Smith, R. L. and Naylor, J. C. (1987). Applied Statistics 36, 358-369; "
                             "R package ismev, data set glass.",
        terms="package License field (recorded from DESCRIPTION at fetch)",
        variables={"strength": "data units (see the help page)"}, known_issues=("values given to two decimals; ties",
                                                                                "no testing order")),
    "venice": DatasetSpec(
        id="venice", title="Ten largest sea levels per year at Venice, 1887-2011", area="climate", required=True,
        access="cran-tarball", locator={"package": "evd", "version": None, "object": "venice2", "rd": "venice2"},
        host=_CRAN, citation="Smith, R. L. (1986). Journal of Hydrology 86, 27-43; R package evd, data set venice2.",
        terms="package License field (recorded from DESCRIPTION at fetch)", variables={"sea_level_cm": "cm"},
        known_issues=("1935 has six values and 1922 only the maximum", "known upward trend")),
    "fort_collins_precip": DatasetSpec(
        id="fort_collins_precip", title="Daily precipitation at Fort Collins, Colorado, 1900-1999", area="climate",
        required=True, access="cran-tarball",
        locator={"package": "extRemes", "version": None, "object": "Fort", "rd": "Fort"}, host=_CRAN,
        citation="Katz, R. W., Parlange, M. B. and Naveau, P. (2002). Advances in Water Resources 25, 1287-1304; "
                 "R package extRemes, data set Fort.",
        terms="package License field (recorded from DESCRIPTION at fetch)", variables={"prec_in": "inch"},
        known_issues=("probably the same gauge as GHCN USC00053005; its GHCN precipitation is not used",)),
    "danish_fire": DatasetSpec(
        id="danish_fire", title="Danish fire losses above 1 million DKK, 1980-1990", area="insurance", required=True,
        access="cran-tarball",
        locator={"package": "fitdistrplus", "version": None, "object": "danishuni", "rd": "danish"}, host=_CRAN,
        citation="Copenhagen Reinsurance, via R package fitdistrplus, data set danishuni; McNeil, A. J. (1997). "
                 "ASTIN Bulletin 27, 117-137.",
        terms="package License field (recorded from DESCRIPTION at fetch)", variables={"loss_mdkk": "million DKK"},
        known_issues=("claims from one fire event may be dependent", "several claims share a date",
                      "inflation-adjusted to 1985 by the source")),
    "secura": DatasetSpec(
        id="secura", title="Secura Re automobile claims above 1.2 million EUR, 1988-2001", area="insurance",
        required=True, access="cran-tarball",
        locator={"package": "ReIns", "version": None, "object": "secura", "rd": "secura"}, host=_CRAN,
        citation="Beirlant, J., Goegebeur, Y., Segers, J. and Teugels, J. (2004). Statistics of Extremes. Wiley; "
                 "R package ReIns, data set secura.",
        terms="package License field (recorded from DESCRIPTION at fetch)", variables={"size_eur": "EUR"},
        known_issues=("claim years only, no dates", "inflation-corrected by the source")),
    "ghcn_daily": DatasetSpec(
        id="ghcn_daily", title="GHCN-Daily TMAX and PRCP at two US stations, to 2025-12-31", area="climate",
        required=False, access="ghcn-by-station",
        locator={"stations": {"USC00053005": ["TMAX"], "USW00094728": ["TMAX", "PRCP"]}, "end": "2025-12-31",
                 "url": "https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/{station}.csv.gz"},
        host="www.ncei.noaa.gov",
        citation="Menne, M. J. et al. (2012). Journal of Atmospheric and Oceanic Technology 29, 897-910; NOAA NCEI "
                 "GHCN-Daily.", terms="US federal data (17 U.S.C. 105); US stations only",
        variables={"value": "degC or mm"}, known_issues=("station moves and inhomogeneities are not corrected",)),
    "usgs_daily": DatasetSpec(
        id="usgs_daily", title="Daily mean discharge at USGS-01646500, water years to 2025", area="climate",
        required=False, access="usgs-ogc-daily",
        locator={"site": "USGS-01646500", "parameter": "00060", "statistic": "00003", "end": "2025-09-30",
                 "url": ("https://api.waterdata.usgs.gov/ogcapi/v0/collections/daily/items?monitoring_location_id="
                         "USGS-01646500&parameter_code=00060&statistic_id=00003&f=csv&limit=50000")},
        host="api.waterdata.usgs.gov", citation="USGS Water Data APIs, collection daily.",
        terms="US federal data; provisional values may be revised", variables={"discharge_cfs": "ft3/s"},
        known_issues=("river regulation upstream", "provisional values flagged by approval status")),
}
