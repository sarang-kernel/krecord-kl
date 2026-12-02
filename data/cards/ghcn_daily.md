# GHCN-Daily TMAX and PRCP at two US stations, to 2025-12-31

- **Identifier:** `ghcn_daily` (optional)
- **Source and citation:** Menne, M. J. et al. (2012). Journal of Atmospheric and Oceanic Technology 29, 897-910; NOAA NCEI GHCN-Daily.
- **Access:** ghcn-by-station; host `www.ncei.noaa.gov`; URL `https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/USC00053005.csv.gz`
- **Licence and terms:** US federal data (17 U.S.C. 105); US stations only (read from 17 U.S.C. 105)
- **Variables:** `value` (degC or mm)
- **Size:** 162435 rows; columns station date element value
- **Known issues:** station moves and inhomogeneities are not corrected
- **Transform:** rows with a quality flag dropped; tenths scaled to degC and mm; cut at 2025-12-31
- **Version or end date:** 2025-12-31
- **Retrieved (UTC):** 2026-12-02T03:03:28Z
