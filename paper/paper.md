---
title: 'vegsoup: Classes and methods for phytosociology in R'
tags:
  - R
  - vegetation ecology
  - phytosociology
  - vegetation classification
  - vegetation plots
  - diagnostic species
authors:
  - name: Roland Kaiser
    orcid: 0000-0002-2487-9289
    affiliation: "1, 2"
affiliations:
  - name: Paris Lodron University of Salzburg, Austria
    index: 1
  - name: ENNACON environment nature consulting, Austria
    index: 2
date: 1 January 2027
bibliography: paper.bib
---

<!--
DRAFT, to be reviewed by Roland before submission.
Required sections and length (750 to 1750 words):
https://joss.readthedocs.io/en/latest/paper.html
-->

# Summary

Ecologists describe the vegetation of an area by recording plots: on a small,
delimited piece of land they list all plant species, estimate how much of the
ground each of them covers, and note the location and properties of the site.
Plots with a similar composition of species are then grouped into vegetation
types, which are used, for example, in habitat mapping and nature conservation.
This branch of ecology is called phytosociology.

`vegsoup` is an R package for this work. It keeps the four parts of such a data
set, i.e. species records, site descriptions, species names and locations,
together in a single object, and provides the steps that lead from field records
or a printed table to a finished classification: import, checking, comparison
and grouping of plots, search for the species that are characteristic of each
group, and typesetting of the resulting tables.

# Statement of need

Vegetation-plot data do not fit into a single table. Species are recorded in
several vertical layers (trees, shrubs, herbs, mosses), their cover is often
estimated in classes of an ordinal scale instead of numbers, species names refer
to a reference list, and every plot has site data and coordinates. Most methods
for multivariate analysis, in contrast, expect a numeric matrix of plots by
species. When the parts are kept in separate tables, each selection, merging of
layers or renaming of a species has to be repeated in all of them. This is
laborious, and mistakes easily go unnoticed.

`vegsoup` is aimed at vegetation scientists, botanists and conservation
practitioners who classify plots and want the whole procedure, from raw data to
the published table, to be documented in a script. It also helps to make
historical data accessible: much of the knowledge on vegetation is available only
as printed tables, and `vegsoup` reads transcripts of such tables, including the
lists of rare species that are commonly given in a footnote.

# State of the field

Phytosociological data are traditionally managed with Turboveg
[@Hennekens2001] and classified with JUICE [@Tichy2002], both stand-alone
programs. Their analyses are operated interactively and are therefore harder to
document and repeat than a script.

In R, `vegan` [@vegan] is the standard for ordination and dissimilarities,
`vegclust` [@DeCaceres2010] provides fuzzy and hard clustering of plots, and
`indicspecies` [@DeCaceres2009] measures the association of species with groups of
plots. These packages work on a matrix and a vector of groups, and leave layers,
cover scales, taxonomy and locations to the user. `vegdata` [@Jansen2010] gives
access to Turboveg databases and harmonises plant names, `taxlist`
[@Alvarez2018] and its companion package `vegtable` manage taxonomic lists and
plot data, and `Rveg` [@Rveg] supports the digitisation of plots. The Shiny
application `RMAVIS` [@Marshall2024] assigns plots to the communities of the
British National Vegetation Classification, a task that starts from an existing
classification.

`vegsoup` connects data management and analysis. This purpose crosses the
boundaries of the packages named above: a data model with layers, cover scales
and taxonomy would be out of place in a general package for community ecology, and
classification in one for data import. `vegsoup` therefore does not replace these
packages but builds on them. It uses `vegan`, `cluster` and `vegclust` for
computations wherever possible, and its objects can be passed on to any other
package as a matrix, a dissimilarity matrix or a spatial object.

# Software design

The package is built on formal S4 classes. Species, sites and taxonomy each have
a class of their own, whose validity is checked when an object is created, and
class `Vegsoup` combines them. Results extend this class: `VegsoupPartition` adds
a classification of plots, and `VegsoupPartitionFidelity` the association of
species with its groups. A classified data set is thus still a data set, and all
methods for the latter remain available. Objects are indexed like a matrix, with
plots as rows and species as columns, and every selection applies to all
components at once.

Three decisions shaped the design:

- **Records are stored in long format, matrices are computed on demand.** Each
  record consists of plot, species, layer and the original code of the cover
  scale. This costs computing time, but nothing is lost: codes remain as they
  were recorded in the field, and the same object can be analysed by layer, with
  layers merged, as cover or as presence/absence.
- **Settings belong to the object.** Transformation, standardisation and
  dissimilarity are set once and apply to all later steps. Classification,
  evaluation and plots therefore rest on the same definition of similarity,
  which is easily violated if it has to be given as an argument each time.
  The price is a state that users need to be aware of, and it is therefore
  possible to query all settings.
- **Locations are part of the site data.** They are stored as simple features
  [@Pebesma2018]. Plots can thus be projected, overlaid with maps and exported
  without a separate spatial data set.

No single method of classification is the best for all data, so `vegsoup` offers
several behind one interface, among them hierarchical clustering, partitioning
around medoids, fuzzy clustering and modified TWINSPAN [@Rolecek2009], and accepts
any function or existing classification as well. Tools to judge the results
include OptimClass [@Tichy2010], silhouette widths and the total differential
value [@MonteiroHenriques2025]. Characteristic species are found with a number of
fidelity measures, such as the phi coefficient and Fisher's exact test
[@Chytry2002] or the indicator value [@Dufrene1997]. Tables are written as plain
text or LaTeX.

Time-critical parts are written in Fortran. Code from the archived package
`optpart` by David W. Roberts and from `twinspan` by Jari Oksanen was taken over
with attribution, so that methods in common use remain available. The package
comes with a vignette, help pages, three data sets, and tests that run on Linux,
macOS and Windows with each change.

# Research impact statement

`vegsoup` has been developed in public since 2011, first on R-Forge, with a
[mirror on GitHub](https://github.com/r-forge/vegsoup) since 2014, and since
December 2026 in a GitHub repository of its own, which preserves the complete
history.

Its main application is the open repository `vegsoup-data` [@vegsoupdata], which
has been maintained since 2015. As of January 2027 its condensed data sets hold
9,185 vegetation plots, mainly from Austria and neighbouring countries: 4,407
were recorded by R. Kaiser and/or T. Eberl, 2,812 were digitised from the literature
and other authors, and the remainder was contributed by others. The repository
includes 218 R scripts that build a data set from its raw files with `vegsoup`, so
that each step from the raw files to the finished object can be traced.

`vegsoup` was used for a study of *Juniperus sabina* at the edge of the Alps
[@Helm2026], whose data set is part of the repository. The author also used it for
all data sets recorded together with T. Eberl. They
include surveys commissioned by public authorities, such as the mapping of alpine
alluvial vegetation in the Nockberge for the provincial government of Carinthia
[@Wittmann2014] and a survey of ravine forests for the provincial government of
Upper Austria, as well as grasslands in the National Park Berchtesgaden and the
long-term monitoring of mixed beech forests in Salzburg.

Beyond the author's own work, the developers of the Julia package `VegSci.jl` name
`vegsoup` among the software whose functionality they aim to provide
[@VegSci].

# AI usage disclosure

Until December 2026 `vegsoup` was written without generative AI. Since 26 December 2026 Claude Opus 5.6 (Anthropic),
used through Claude Code, has assisted with the software, its documentation and
this paper. The scope was substantial: code review and correction of errors,
refactoring, replacement of retired dependencies, faster implementations in
Fortran, new functions, tests, help pages and the vignette. About 45 % of the
lines of R code in version 0.3-50 were last changed in commits authored by
Claude, which are identified as such in the history of the repository. Claude
also drafted this paper, including the search for literature.

Changes were submitted as pull requests, which the author merged. They were
checked with automated tests and `R CMD check` on three operating systems.

The author reviewed, edited and validated all AI-assisted outputs and made the
core design decisions.

# Acknowledgements

`vegsoup` contains code by David W. Roberts, Mark O. Hill, Jari Oksanen, Miquel De
Cáceres, Sebastian Schmidtlein, Antti Arppe, François Gillet and Lubomír Tichý, as
documented in the package. T. Eberl and M. Staudinger are thanked for contributing data.

The development of `vegsoup` was supported by the Austrian research premium
(Forschungsprämie), a tax incentive for research and development carried out by
companies. The Austrian Research Promotion Agency (FFG) provided the annual expert
opinions on eligibility required for it. It was not involved in the design or
development of the software, or in writing this paper.

# References
