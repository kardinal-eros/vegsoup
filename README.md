vegsoup
========

[![R-CMD-check](https://github.com/kardinal-eros/vegsoup/actions/workflows/R-CMD-check.yaml/badge.svg?branch=master)](https://github.com/kardinal-eros/vegsoup/actions/workflows/R-CMD-check.yaml)

R package with S4 classes and methods for phytosociology (vegetation-plot data).

Development takes place in this repository. It was moved from
[R-Forge](https://r-forge.r-project.org/projects/vegsoup/) in December 2026,
including the complete history (SVN revisions 1 to 910).

Installation
------------

Ready-made binaries for macOS and Windows are provided by
[R-universe](https://kardinal-eros.r-universe.dev/vegsoup). They need no
compiler, and the packages vegsoup depends on are installed as well.

```R
install.packages("vegsoup", repos = c(
	"https://kardinal-eros.r-universe.dev",
	"https://cloud.r-project.org"))

library(vegsoup)
```

R-universe builds the binaries from the current state of this repository, for
the current and the previous minor version of R (e.g. 4.6 and 4.5).

### Installation from source

You may also install the package directly from GitHub using the below set of
commands.

```R
# if not already installed
install.packages("devtools")

library(devtools)

install_github("kardinal-eros/vegsoup/pkg")

library(vegsoup)
```

The package contains Fortran code. Building it from source needs a Fortran
compiler: on macOS the GNU Fortran compiler from
[mac.r-project.org/tools](https://mac.r-project.org/tools/), on Windows
[Rtools](https://cran.r-project.org/bin/windows/Rtools/).

Authors and origin of code
--------------------------

vegsoup is written and maintained by Roland Kaiser
([ORCID 0000-0002-2487-9289](https://orcid.org/0000-0002-2487-9289)) and
distributed under the GPL (version 2 or later).

The package contains code of other authors:

| Code | Used for | Origin | License |
|---|---|---|---|
| `src/twinspan.f`, parts of `R/twinspan.R` | `twinspan()`, `VegsoupPartition(method = "twinspan")` | Fortran program TWINSPAN by Mark O. Hill (1979), taken from package [twinspan](https://github.com/jarioksa/twinspan) 0.9-9 by Jari Oksanen ([ORCID 0000-0001-7102-9626](https://orcid.org/0000-0001-7102-9626)) | MIT |
| `src/optpart.f90`, `src/tabdev.f90`, `src/permute.f90`, `R/optpart.R` | `VegsoupPartition(method = "optpart")`, `partana()`, `tabdev()`, `disdiam()`, `murdoch()`, `typical()` | package [optpart](https://github.com/cran/optpart) 3.0-3 by David W. Roberts ([ORCID 0000-0001-7128-6243](https://orcid.org/0000-0001-7128-6243)), archived on CRAN | GPL (>= 2) |
| `src/optsil.f90`, `src/optindval.f90` | `optsil()`, `optindval()` | algorithms of package optpart 3.0-3 by David W. Roberts, rewritten for vegsoup | GPL (>= 2) |
| `R/fidelity-measures.R` | `fidelity()` | rewritten for vegsoup, originally based on function `strassoc()` of package [indicspecies](https://cran.r-project.org/package=indicspecies) by Miquel De Cáceres ([ORCID 0000-0001-7132-2080](https://orcid.org/0000-0001-7132-2080)) | GPL (>= 2) |
| `R/SigFidelity.R` | `SigFidelity()` | function `signassoc()` of package indicspecies by Miquel De Cáceres | GPL (>= 2) |
| `R/fisher.test.R` | Fisher test in `fidelity()` and `FisherTest()` | rewritten for vegsoup, originally based on function `isotab()` of package [isopam](https://cran.r-project.org/package=isopam) by Sebastian Schmidtlein ([ORCID 0000-0003-1888-1865](https://orcid.org/0000-0003-1888-1865)) and others | GPL (>= 2) |
| parts of `R/accuracy.R` | `accuracy()` | function `crosstable.statistics()` of package [polytomous](https://github.com/cran/polytomous) by Antti Arppe | GPL (>= 2) |
| `R/coldiss.R` | `coldiss()` | function `coldiss()` by François Gillet, supplied with the book Numerical Ecology with R (Borcard, Gillet & Legendre 2011) | not stated |
| `R/stable.R` | `stable()` | script Classification Stability supplied for the program JUICE by Lubomír Tichý, see Tichý, Chytrý & Šmarda (2011) | not stated |

Changes to the original code are described at the top of the source files. The
MIT license of package twinspan is reproduced in
[COPYRIGHTS](pkg/inst/COPYRIGHTS), which is also part of the installed package.

To cite vegsoup see `citation("vegsoup")`. If you use TWINSPAN please also cite
the original work, and for `VegsoupPartition(method = "twinspan")` the modified
method:

- Hill, M.O. (1979). TWINSPAN - a FORTRAN program for arranging multivariate
  data in an ordered two-way table by classification of the individuals and
  attributes. Cornell University, Ithaca, New York.
- Roleček, J., Tichý, L., Zelený, D. and Chytrý, M. (2009). Modified TWINSPAN
  classification in which the hierarchy respects cluster heterogeneity.
  *Journal of Vegetation Science* 20: 596-602.
  [doi:10.1111/j.1654-1103.2009.01062.x](https://doi.org/10.1111/j.1654-1103.2009.01062.x)
