# Daily mean discharge at USGS-01646500, water years to 2025

- **Identifier:** `usgs_daily` (optional)
- **Source and citation:** USGS Water Data APIs, collection daily.
- **Access:** usgs-ogc-daily; host `api.waterdata.usgs.gov`; URL `https://api.waterdata.usgs.gov/ogcapi/v0/collections/daily/items?monitoring_location_id=USGS-01646500&parameter_code=00060&statistic_id=00003&f=csv&limit=50000`
- **Licence and terms:** US federal data; provisional values may be revised (read from 17 U.S.C. 105)
- **Variables:** `discharge_cfs` (ft3/s)
- **Size:** 34913 rows; columns date discharge_cfs approval_status
- **Known issues:** river regulation upstream; provisional values flagged by approval status
- **Transform:** pages concatenated; date, discharge_cfs, approval_status; cut at 2025-09-30
- **Version or end date:** 2025-09-30
- **Retrieved (UTC):** 2026-12-02T03:04:31Z
