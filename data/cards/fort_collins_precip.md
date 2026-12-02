# Daily precipitation at Fort Collins, Colorado, 1900-1999

- **Identifier:** `fort_collins_precip` (required)
- **Source and citation:** Katz, R. W., Parlange, M. B. and Naveau, P. (2002). Advances in Water Resources 25, 1287-1304; R package extRemes, data set Fort.
- **Access:** cran-tarball; host `cran.r-project.org`; URL `https://cran.r-project.org/src/contrib/extRemes_2.2-1.tar.gz`
- **Licence and terms:** GPL (>= 2) (read from DESCRIPTION)
- **Variables:** `prec_in` (inch)
- **Size:** 36524 rows; columns year month day prec_in
- **Known issues:** probably the same gauge as GHCN USC00053005; its GHCN precipitation is not used
- **Transform:** Fort: columns year, month, day, Prec -> prec_in (inches)
- **Version or end date:** 2.2-1
- **Retrieved (UTC):** 2026-12-02T02:42:16Z

## Help page (man/Fort.Rd)

**title.** Daily precipitation amounts in Fort Collins, Colorado.

**description.** Daily precipitation amounts (inches) from a single rain gauge in Fort Collins, Colorado. See Katz et al. (2002) Sec. 2.3.1 for more information and analyses.

**format.** A data frame with dimension 36524 by 5. Columns are: "obs", "tobs", "month", "day", "year" and "Prec"; where "Prec" is the daily precipitation amount (inches).

**source.** Originally from the Colorado Climate Center at Colorado State University. The Colorado state climatologist office no longer provides this data without charge. The data can be obtained from the NOAA/NCDC web site, but there are slight differences (i.e., some missing values for temperature).

**references.** Katz, R. W., Parlange, M. B. and Naveau, P. (2002) Statistics of extremes in hydrology. Advances in Water Resources, 25, 1287--1304.
