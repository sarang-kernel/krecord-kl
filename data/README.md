# Data for the applications toolkit

No third-party data are committed to this repository. The toolkit downloads each data set into
`data/cache/` (ignored by git), records one row per raw and processed file in `manifest.csv`, and
writes a data card per data set in `cards/`. The manifest and the cards are committed; they record
where every file came from, its SHA-256 and its licence.

## Fetching

```text
python -m krecord_kl.apps data fetch --all             # all seven data sets
python -m krecord_kl.apps data fetch --all --required-only
python -m krecord_kl.apps data verify                  # every cached file against its pinned SHA-256
python -m krecord_kl.apps data show glass_fibres       # the data card and manifest rows
```

Hosts that need network access: `cran.r-project.org` (the five required data sets),
`www.ncei.noaa.gov` (GHCN-Daily, optional) and `api.waterdata.usgs.gov` (USGS daily values,
optional). If the USGS service requires an API key, it is read from the environment variable
`USGS_API_KEY` and sent in a header that is never forwarded on a redirect.

## Rules

- **Pinning.** CRAN tarballs are checked against the MD5 sum that CRAN publishes in `PACKAGES` on the
  first fetch, and pinned by SHA-256 afterwards; a later fetch downloads the pinned version (from
  `src/contrib/` or the CRAN Archive). For GHCN and USGS the processed extract (cut at 2025-12-31 and
  2025-09-30) is the authority, trusted on first use and then pinned.
- **Drift.** A file whose hash no longer matches raises `DataDrift`, and the cached files stay
  untouched unless `--accept-drift` is given; the old files are then kept as `<name>.prev`.
- **Security.** Downloads use the default user agent, follow redirects only to HTTPS URLs on the data
  set's host, and stop at a byte cap. CRAN tarball members are read in memory from an allowlist
  (`DESCRIPTION`, `data/<object>.*`, `man/<topic>.Rd`) with a size cap.
- **Committed results** in `results/apps/` hold derived values only (estimates, summary statistics,
  model curves), never individual observations; a guard in the report layer refuses columns that
  match observations.

## Current manifest

| Data set | Role | File | Version or end | Rows | SHA-256 | Licence field |
|---|---|---|---|---|---|---|
| `danish_fire` | processed | `cache/processed/danish_fire.csv` | 1.2-6 | 2167 | `8e0e90da4f0698a2…` | GPL (>= 2) |
| `danish_fire` | raw | `cache/raw/danish_fire/fitdistrplus_1.2-6.tar.gz` | 1.2-6 | 0 | `e8b7d96303229f70…` | GPL (>= 2) |
| `fort_collins_precip` | processed | `cache/processed/fort_collins_precip.csv` | 2.2-1 | 36524 | `968cbb14422284fe…` | GPL (>= 2) |
| `fort_collins_precip` | raw | `cache/raw/fort_collins_precip/extRemes_2.2-1.tar.gz` | 2.2-1 | 0 | `268f5d2b607437c4…` | GPL (>= 2) |
| `ghcn_daily` | processed | `cache/processed/ghcn_daily.csv` | 2025-12-31 | 162435 | `76c0ac99f575a4de…` | US federal data (17 U.S.C. 105); US stations only |
| `ghcn_daily` | raw | `cache/raw/ghcn_daily/USC00053005.csv.gz` | 2025-12-31 | 0 | `2368c38eb14875c3…` | US federal data (17 U.S.C. 105); US stations only |
| `ghcn_daily` | raw | `cache/raw/ghcn_daily/USW00094728.csv.gz` | 2025-12-31 | 0 | `c53693a27f151297…` | US federal data (17 U.S.C. 105); US stations only |
| `glass_fibres` | processed | `cache/processed/glass_fibres.csv` | 1.43 | 63 | `719b37fe25cffd13…` | GPL (>= 2) |
| `glass_fibres` | raw | `cache/raw/glass_fibres/ismev_1.43.tar.gz` | 1.43 | 0 | `b2b7ddaed7994a4e…` | GPL (>= 2) |
| `secura` | processed | `cache/processed/secura.csv` | 1.0.16 | 371 | `50af78f5606f6fff…` | GPL (>= 2) |
| `secura` | raw | `cache/raw/secura/ReIns_1.0.16.tar.gz` | 1.0.16 | 0 | `b06f7f0784e3c5fd…` | GPL (>= 2) |
| `usgs_daily` | processed | `cache/processed/usgs_daily.csv` | 2025-09-30 | 34913 | `305484dd6e4400b1…` | US federal data; provisional values may be revised |
| `usgs_daily` | raw | `cache/raw/usgs_daily/page_000.csv` | 2025-09-30 | 0 | `978e01e6174fffec…` | US federal data; provisional values may be revised |
| `venice` | processed | `cache/processed/venice.csv` | 2.3-7.1 | 1237 | `811fc4a42d5d68fa…` | GPL-3 |
| `venice` | raw | `cache/raw/venice/evd_2.3-7.1.tar.gz` | 2.3-7.1 | 0 | `1ad134cc33b53d12…` | GPL-3 |

The full rows, including source URLs, retrieval times and transforms, are in `manifest.csv`.
