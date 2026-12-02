# Secura Re automobile claims above 1.2 million EUR, 1988-2001

- **Identifier:** `secura` (required)
- **Source and citation:** Beirlant, J., Goegebeur, Y., Segers, J. and Teugels, J. (2004). Statistics of Extremes. Wiley; R package ReIns, data set secura.
- **Access:** cran-tarball; host `cran.r-project.org`; URL `https://cran.r-project.org/src/contrib/ReIns_1.0.16.tar.gz`
- **Licence and terms:** GPL (>= 2) (read from DESCRIPTION)
- **Variables:** `size_eur` (EUR)
- **Size:** 371 rows; columns year size_eur
- **Known issues:** claim years only, no dates; inflation-corrected by the source
- **Transform:** secura: year, size -> year, size_eur
- **Version or end date:** 1.0.16
- **Retrieved (UTC):** 2026-12-02T02:42:33Z

## Help page (man/secura.Rd)

**title.** Secura dataset

**description.** Automobile claims from 1988 to 2001, gathered from several European insurance companies, exceeding 1 200 000 Euro. Note that the data were, among others, corrected for inflation.

**format.** A data frame with 371 observations on the following 2 variables: describe{ item{year}{Year of claim occurence.} item{size}{Size of automobile insurance claim (in EUR).} }

**references.** Beirlant J., Goegebeur Y., Segers, J. and Teugels, J. (2004). Statistics of Extremes: Theory and Applications, Wiley Series in Probability, Wiley, Chichester.
