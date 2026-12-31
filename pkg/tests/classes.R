#	regression tests for classes, validity and internal functions
require(vegsoup)

fails <- function (x, pattern) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(pattern, r)
}

species <- data.frame(plot = c("p1", "p1", "p2"), abbr = c("s1", "s2", "s1"),
	layer = "hl", cov = c("1", "2a", "+"))
sites <- data.frame(plot = c("p1", "p2"), variable = "expo", value = c("N", "S"))
taxonomy <- data.frame(abbr = c("s1", "s2"), taxon = c("S one", "S two"))

#	prototypes
for (i in c("Species", "Sites", "Taxonomy", "SpeciesTaxonomy", "Vegsoup")) {
	stopifnot(is(new(i), i))
}

#	valid objects
x <- new("Species", data = species)
y <- new("Sites", data = sites)
z <- new("Taxonomy", data = taxonomy)
stopifnot(validObject(x), validObject(y), validObject(z))

#	validity is checked when objects are created
species$layer[2] <- NA
stopifnot(fails(new("Species", data = species), "missing values are not allowed"))

#	validity methods return messages
x@data <- x@data[, 1:3]
stopifnot(fails(validObject(x), "first four columns"))
names(y@data)[3] <- "foo"
stopifnot(fails(validObject(y), "first three columns"))
names(z@data)[2] <- "foo"
stopifnot(fails(validObject(z), "first two columns"))
x <- Coverscale("braun.blanquet")
x@codes <- x@codes[-1]
stopifnot(fails(validObject(x), "same length"))

data(barmstein)
prt <- VegsoupPartition(barmstein, k = 2, method = "flexible")
stopifnot(validObject(barmstein), validObject(prt))
x <- prt
names(x@part) <- rev(names(x@part))
stopifnot(fails(validObject(x), "partitioning vector"))

#	rownames<- for all classes
fid <- fidelity(prt, verbose = FALSE)
for (x in list(barmstein, prt, fid)) {
	y <- x
	rownames(y) <- paste0("q", 6:1)
	stopifnot(identical(rownames(y), paste0("q", 6:1)), validObject(y))
	if (inherits(x, "VegsoupPartition")) {
		stopifnot(identical(names(partitioning(y)), rownames(y)))
		stopifnot(identical(unname(partitioning(y)), unname(partitioning(x))))
	}
}

#	fidelity objects are partitions
stopifnot(identical(write.verbatim(fid, tempfile(), select = 1),
	write.verbatim(prt, tempfile(), select = 1)))

#	strings
trim <- vegsoup:::.trim
pad <- vegsoup:::.pad
stopifnot(identical(trim(c(a = " x y\t", b = NA)), c(a = "x y", b = NA)))
stopifnot(identical(trim(" x ", "left"), "x "), identical(trim(" x ", "right"), " x"))
stopifnot(identical(pad(c("x", "xyz", NA), 2, "right"), c("x ", "xyz", NA)))
stopifnot(identical(pad("x", 3, "left"), "  x"))

#	lines have equal length, also with a times sign in taxon names
x <- barmstein
x@taxonomy@data$taxon[1] <- paste("Aus", "\u2715", "bus")
r <- write.verbatim(x, tempfile(), select = 1)
stopifnot(length(unique(nchar(r[-grep("^(BEGIN|END)", r)]))) == 1)

#	deprecated name
stopifnot(is.occurrence(Coverscale("pa")))
stopifnot(suppressWarnings(is.occurence(Coverscale("pa"))))

#	global settings are left alone
pdf(NULL)
op <- par(c("mfrow", "mar", "xpd", "pty"))
opt <- options("warn")
plot(barmstein)
capture.output(plot(prt))
coldiss(barmstein)
rectangles(prt)
stopifnot(identical(op, par(c("mfrow", "mar", "xpd", "pty"))))
stopifnot(identical(opt, options("warn")))
invisible(dev.off())

#	print method of class VegsoupVerbatim is registered
x <- read.verbatim(system.file("extdata", "Erschbamer1992Tab4.txt",
	package = "vegsoup"), colnames = "Aufnahme Nr.")
stopifnot(identical(capture.output(print(x)),
	capture.output(print(as.data.frame(x)))))

#	classes derived from class VegsoupPartition in other packages
setClass("Derived", representation(foo = "character"), contains = "VegsoupPartition")
x <- VegsoupPartition(windsfeld, k = 4)
y <- new("Derived", x, foo = "bar")
stopifnot(identical(VegsoupPartition(y, k = 3), VegsoupPartition(x, k = 3)))
stopifnot(identical(VegsoupPartition(y, clustering = "alliance"), VegsoupPartition(x, clustering = "alliance")))
