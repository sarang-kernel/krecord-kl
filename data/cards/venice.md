# Ten largest sea levels per year at Venice, 1887-2011

- **Identifier:** `venice` (required)
- **Source and citation:** Smith, R. L. (1986). Journal of Hydrology 86, 27-43; R package evd, data set venice2.
- **Access:** cran-tarball; host `cran.r-project.org`; URL `https://cran.r-project.org/src/contrib/evd_2.3-7.1.tar.gz`
- **Licence and terms:** GPL-3 (read from DESCRIPTION)
- **Variables:** `sea_level_cm` (cm)
- **Size:** 1237 rows; columns year rank sea_level_cm
- **Known issues:** 1935 has six values and 1922 only the maximum; known upward trend
- **Transform:** venice2 (years x 10, missing as NA) -> long table year, rank, sea_level_cm; NA cells dropped
- **Version or end date:** 2.3-7.1
- **Retrieved (UTC):** 2026-12-02T02:42:12Z

## Help page (man/venice2.Rd)

**title.** Largest Sea Levels in Venice

**description.** The venice2 data frame has 125 rows and 10 columns. The data was kindly provided by Anthony Davison. The jth column contains the jth largest sea levels in Venice, for the years 1887--2011. This is a larger version of the dataset venice. Only the largest six measurements are available for the year 1935, and only the largest is available for 1922; the corresponding rows contain missing values. The years for each set of measurements are given as row names.

**format.** A data frame with 125 rows and 10 columns.

**source.** Smith, R. L. (1986) Extreme value theory based on the r largest annual events. Journal of Hydrology, 86, 27--43.

**references.** Coles, S. G. (2001) An Introduction to Statistical Modeling of Extreme Values. London: Springer-Verlag.
