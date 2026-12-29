#	arguments passed on, results and edge cases that used to be wrong
library(vegsoup)
data(windsfeld)

x <- windsfeld
p <- VegsoupPartition(x, k = 4)

#	silence functions that print or draw
quiet <- function (expr) {
	pdf(NULL)
	on.exit(dev.off())
	utils::capture.output(res <- suppressWarnings(suppressMessages(expr)))
	invisible(res)
}

#	hcr: selected subset is more heterogeneous than an average random one
set.seed(1)
md <- function (x) mean(as.vector(as.dist(x)))
h <- hcr(x, size = 10, nperm = 200)
r <- replicate(50, md(sample(x, size = 10)))
stopifnot(nrow(h) == 10, md(h) > mean(r))

#	outlier: mean dissimilarity above mean + 2 * standard deviation
y <- x
vegdist(y) <- "bray"
d <- as.matrix(as.dist(y))
m <- rowSums(d) / (nrow(d) - 1)
stopifnot(identical(unname(quiet(outlier(x, type = "mccune"))),
	unname(m > mean(m) + 2 * sd(m))))

#	nndist: distances may exceed 1
vegdist(x) <- "euclidean"
d <- as.matrix(as.dist(x))
diag(d) <- Inf
stopifnot(all.equal(as.vector(nndist(x)), unname(apply(d, 1, min))))
x <- windsfeld

#	str2latlng: both styles, precision at 60 degrees is half of the equator
g <- str2latlng("x=35144&s=&y=22834&z=16")
stopifnot(
	all.equal(g, str2latlng("16/35144/22834", style = "osm")),
	all.equal(g, str2latlng("https://tile.openstreetmap.org/16/35144/22834.png",
		style = "osm")),
	abs(g["precision"] - 156543.034 * cos(47.80393 * pi / 180) / 2^16 * 128 * sqrt(2)) < 1)

#	castFooter: all combinations of order
ff <- function (x, ...) {
	f <- tempfile()
	writeLines(x, f)
	r <- castFooter(f, ...)
	as.data.frame(lapply(species(r), as.character))
}
a <- ff(c("1: + Poa alpina, 1 Carex nigra", "2: r Poa alpina"))
b <- ff(c("1: Poa alpina +, Carex nigra 1", "2: Poa alpina r"), abundance.first = FALSE)
s <- ff(c("Poa alpina: + 1, r 2", "Carex nigra: 1 1"), species.first = TRUE)
o <- ff("1: + Poa alpina, 1 Carex nigra")
key <- function (x) sort(do.call(paste, x[c("plot", "abbr", "cov")]))
stopifnot(nrow(a) == 3, identical(key(a), key(b)), identical(key(a), key(s)), nrow(o) == 2)

#	instantsoup: uses the taxonomy file of the folder
data(barmstein)
d <- tempfile()
dir.create(d)
w <- function (x, file) {
	write.csv2(x, file.path(d, file), row.names = FALSE, quote = FALSE)
}
w(species(species(barmstein)), "species.csv")
w(cbind(plot = rownames(barmstein), sites(barmstein)), "sites wide.csv")
w(taxonomy(taxonomy(barmstein)), "taxonomy.csv")
y <- quiet(instantsoup(d))
stopifnot(identical(dim(y), dim(barmstein)))
file.remove(file.path(d, "taxonomy.csv"))
r <- tryCatch(quiet(instantsoup(d)), error = conditionMessage)
stopifnot(identical(r, "need a file for taxonomy"))

#	cover scales: from one ordinal scale to another
y <- barmstein
coverscale(y) <- "ordinal"
stopifnot(identical(as.matrix(y) > 0, as.matrix(barmstein) > 0),
	all(species(y)$cov %in% coverscale(y)@codes))

z <- Coverscale("londo2")
stopifnot(!anyDuplicated(z@codes), length(z@codes) == length(z@lims),
	z@lims[z@codes == "2"] == 20)

#	single plot
stopifnot(nrow(shapeSpecies(x[1, ])) == nrow(species(x[1, ])))

#	murdoch: rare species are not evaluated
m <- murdoch(p, minplt = 5)
rare <- colSums(as.logical(p)) < 5
stopifnot(all(is.na(m$murdoch[rare, ])), !anyNA(m$pval[!rare, ]))

#	isolate: partitions remain numbered 1 to k
i <- isolate(p, plot = rownames(p)[1])
i <- isolate(i, plot = rownames(p)[1])
stopifnot(getK(i) == 5, setequal(partitioning(i), 1:5),
	inherits(try(isolate(p, 1), silent = TRUE), "try-error"))

#	seriation: method and mode are used for partitions
s1 <- seriation(p, method = "packed")
s2 <- seriation(p, method = "packed", mode = "R")
stopifnot(
	!is.unsorted(partitioning(s1)),
	all(tapply(rowSums(as.logical(s1)), partitioning(s1), length) > 0),
	setequal(rownames(s1), rownames(p)),
	!identical(rownames(s1), rownames(s2)))

#	arguments that had no effect
stopifnot(
	!identical(quantile(x), quantile(x, type = 1)),
	identical(as.matrix(x, "character"), as.matrix(x, typeof = "character")),
	identical(partition(p, c(TRUE, FALSE, TRUE, FALSE)), partition(p, c(1, 3))),
	nrow(head(p, 2)) == 2,
	identical(as.vector(x), as.vector(x, mode = "numeric")))

f <- tempfile(fileext = ".kml")
quiet(KML(x, f, add.label = FALSE))
n <- sum(grepl("<name>", readLines(f)))
quiet(KML(x, f, add.label = TRUE))
stopifnot(sum(grepl("<name>", readLines(f))) - n >= nrow(x))

quiet(coldiss(x[1:10, ], colors = heat.colors(4), byrank = FALSE, diag = TRUE))
quiet(coldiss(x[1:10, ], ordered.only = TRUE))
quiet(coldiss(x[1:10, ], mode = "R", translate = TRUE))

k <- 4
o <- quiet(OptimStride(x, k = k, method = "ward"))
stopifnot(getK(o) == 4, identical(quiet(summary(o, oc.threshold = 5))$optimclass2,
	optimclass2(o, threshold = 5)))

#	memberships are not duplicated if partitions are computed again
f <- VegsoupPartition(x, k = 2, method = "fanny")
decostand(f) <- "pa"
stopifnot(!anyDuplicated(names(f)))

#	bootstrap with few replicates
quiet(fidelity(p, nboot = 10, verbose = FALSE))

#	one file for each partition
if (requireNamespace("Hmisc", quietly = TRUE)) {
	d <- tempfile()
	dir.create(d)
	quiet(Latex(p, recursive = TRUE, file = file.path(d, "a")))
	stopifnot(setequal(dir(d), c("aspecies.tex", paste0("aspecies", 1:4, ".tex"))))
}

#	ellipsoidhull: hulls of partitions, matrices as in package cluster
h <- quiet({
	plot(coordinates(p))
	ellipsoidhull(p)
})
stopifnot(length(h) == 4,
	inherits(ellipsoidhull(coordinates(p)[, 1:2]), "ellipsoid"))

#	SpeciesTaxonomy: argument skip drops additional columns
s <- data.frame(plot = "a", abbr = c("x", "y"), layer = "hl", cov = "1", note = "n")
z <- data.frame(abbr = c("x", "y"), taxon = c("X", "Y"), family = "F")
st <- function (...) {
	r <- SpeciesTaxonomy(s, z, ...)
	c(ncol(species(species(r))), ncol(taxonomy(taxonomy(r))))
}
stopifnot(st() == c(5, 3), st(skip = TRUE) == c(4, 2))

#	a cluster with a single plot is not taken for the name of a sites column
data(barmstein)
x <- VegsoupPartition(barmstein, k = 2)
stopifnot(any(table(partitioning(x)) == 1))
i <- which(table(partitioning(x)) == 1)[1]
y <- partition(x, i)
stopifnot(nrow(y) == 1, nrow(abundant(y)) > 0)
stopifnot(getK(VegsoupPartition(barmstein[1, ], clustering = 1)) == 1)
