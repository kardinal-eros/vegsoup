vegsoup
========

[![R-CMD-check](https://github.com/kardinal-eros/vegsoup/actions/workflows/R-CMD-check.yaml/badge.svg?branch=master)](https://github.com/kardinal-eros/vegsoup/actions/workflows/R-CMD-check.yaml)

R package with S4 classes and methods for phytosociology (vegetation-plot data).

Development takes place in this repository. It was moved from
[R-Forge](https://r-forge.r-project.org/projects/vegsoup/) in December 2026,
including the complete history (SVN revisions 1 to 910).

Installation
------------

You may directly install the package from GitHub using the below set of commands.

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