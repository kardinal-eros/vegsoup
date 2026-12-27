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