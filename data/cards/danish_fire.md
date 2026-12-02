# Danish fire losses above 1 million DKK, 1980-1990

- **Identifier:** `danish_fire` (required)
- **Source and citation:** Copenhagen Reinsurance, via R package fitdistrplus, data set danishuni; McNeil, A. J. (1997). ASTIN Bulletin 27, 117-137.
- **Access:** cran-tarball; host `cran.r-project.org`; URL `https://cran.r-project.org/src/contrib/fitdistrplus_1.2-6.tar.gz`
- **Licence and terms:** GPL (>= 2) (read from DESCRIPTION)
- **Variables:** `loss_mdkk` (million DKK)
- **Size:** 2167 rows; columns date loss_mdkk
- **Known issues:** claims from one fire event may be dependent; several claims share a date; inflation-adjusted to 1985 by the source
- **Transform:** danishuni: Date (days since 1970-01-01) -> ISO date; Loss -> loss_mdkk
- **Version or end date:** 1.2-6
- **Retrieved (UTC):** 2026-12-02T02:42:28Z

## Help page (man/danish.Rd)

**title.** Danish reinsurance claim dataset

**description.** The univariate dataset was collected at Copenhagen Reinsurance and comprise 2167 fire losses over the period 1980 to 1990. They have been adjusted for inflation to reflect 1985 values and are expressed in millions of Danish Krone. The multivariate data set is the same data as above but the total claim has been divided into a building loss, a loss of contents and a loss of profits.

**format.** danishuni contains two columns: describe{ item{Date}{The day of claim occurence.} item{Loss}{The total loss amount in millions of Danish Krone (DKK).} } danishmulti contains five columns: describe{ item{Date}{The day of claim occurence.} item{Building}{The loss amount (mDKK) of the building coverage.} item{Contents}{The loss amount (mDKK) of the contents coverage.} item{Profits}{The loss amount (mDKK) of the profit coverage.} item{Total}{The total loss amount (mDKK).} } All columns are numeric except Date columns of class Date.

**source.** Embrechts, P., Kluppelberg, C. and Mikosch, T. (1997) Modelling Extremal Events for Insurance and Finance. Berlin: Springer.

**references.** Dataset used in McNeil (1996), Estimating the Tails of Loss Severity Distributions using Extreme Value Theory, ASTIN Bull. Davison, A. C. (2003) Statistical Models. Cambridge University Press. Page 278.
