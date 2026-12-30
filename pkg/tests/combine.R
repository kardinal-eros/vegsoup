#	combine taxa and restore them

require(vegsoup)

quiet <- function (x) suppressMessages(suppressWarnings(x))
fails <- function (x, text) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(text, r)
}
#	same data, regardless of the order of columns
same <- function (x, y) {
	a <- as.character(x)
	b <- as.character(y)
	i <- taxonomy(taxonomy(x))
	j <- taxonomy(taxonomy(y))
	stopifnot(identical(rownames(x), rownames(sites(x))))
	stopifnot(identical(class(x), class(y)), identical(rownames(a), rownames(b)))
	stopifnot(setequal(colnames(a), colnames(b)), a == b[, colnames(a)])
	stopifnot(isTRUE(all.equal(i, j)), identical(layers(x), layers(y)))
	stopifnot(identical(coverscale(x), coverscale(y)), identical(sites(x), sites(y)))
	TRUE
}

data(windsfeld)
data(barmstein)
x <- windsfeld
stopifnot(nrow(combined(x)) == 0, identical(uncombine(x), x))

#	pool the most frequent taxa, they often occur in the same plots
f <- names(sort(table(species(x)$abbr), decreasing = TRUE))
f <- taxonomy(x)$taxon[match(f, taxonomy(x)$abbr)]
pool <- function (x) {
	x <- quiet(combine(x, list(f[1:4], "A"), list("a", "A")))
	x <- quiet(combine(x, list(f[5:8], f[5])))
	#	combine again
	quiet(combine(x, list(c(f[9:11], "A"), "B"), list("b", "B")))
}
y <- pool(x)
stopifnot(validObject(y), !f[c(1:4, 6:11)] %in% taxon(y), !"A" %in% taxon(y))
stopifnot(nrow(combined(y)) == 12, setequal(combined(y)$from, c(f[1:11], "A")))
stopifnot(same(uncombine(y), x), nrow(combined(uncombine(y))) == 0)

#	selected taxa
z <- uncombine(y, "B")
stopifnot("A" %in% taxon(z), !"B" %in% taxon(z), setequal(combined(z)$taxon, c("A", f[5])))
stopifnot(same(uncombine(uncombine(z, f[5]), "A"), x))
stopifnot(same(uncombine(y, c("A", "B", f[5])), x))
stopifnot(fails(uncombine(y, "A"), "A was combined to B"))
stopifnot(fails(uncombine(y, "C"), "not a combined taxon: C"))

#	the same operation before combining, or in between
op <- list(
	plots = function (x) x[c(30:11, 50), ],
	species = function (x) x[, !grepl("ml$", colnames(x))],
	names = function (x) { rownames(x) <- paste0("p", rev(rownames(x))); x },
	collapse = function (x) layers(x, collapse = "0l"),
	drop = function (x) layers(x, collapse = ifelse(layers(x) == "hl", "x", NA)),
	max = function (x) layers(x, collapse = "0l", aggregate = "max"),
	bb = function (x) BraunBlanquetReduce(x),
	pa = function (x) { coverscale(x) <- "pa"; x },
	ordinal = function (x) { coverscale(x) <- "domin"; x },
	compress = function (x) compress(x),
	partition = function (x) partition(VegsoupPartition(x, clustering = rep(1:3, length.out = nrow(x))), 2:3),
	bind = function (x) bind(x[1:20, ], x[41:60, ]),
	twice = function (x) layers(BraunBlanquetReduce(x[5:40, ]), collapse = "0l")
)
for (i in names(op)) {
	cat(i, "")
	stopifnot(same(quiet(uncombine(op[[i]](y))), quiet(op[[i]](x))))
}

#	combined in one of two objects only
z <- x[1:20, ]
z <- quiet(combine(z, list(f[f %in% taxon(z)][1:4], "A"), list("a", "A")))
z <- quiet(bind(z, x[21:40, ]))
stopifnot(same(uncombine(z), x[1:40, ]))

#	order of plots is retained
z <- x[c(9, 3, 7), ]
stopifnot(identical(rownames(quiet(combine(z, list(taxon(z)[1:9], "A"), list("a", "A")))), rownames(z)))

#	covers
soup <- function (cov, scale) {
	s <- data.frame(plot = c("p1", "p1", "p2", "p2"), abbr = c("s1", "s2", "s1", "s3"),
		layer = "hl", cov = cov)
	y <- data.frame(plot = c("p1", "p2"), variable = "v", value = c("1", "2"))
	z <- data.frame(abbr = paste0("s", 1:4), taxon = paste("S", 1:4), family = letters[1:4])
	quiet(Vegsoup(s, y, z, coverscale = scale))
}
cov <- function (x, from = c("S 1", "S 2")) {
	x <- quiet(combine(x, list(from, "S 5"), list("s5", "S 5")))
	unname(as.character(x)[, "s5@hl"])
}
stopifnot(cov(soup(c("4", "2a", "+", "1"), "braun.blanquet")) == c("5", "+"))
#	between the highest class and 100
stopifnot(cov(soup(c("5", "1", "+", "1"), "braun.blanquet")) == c("5", "+"))
#	classes with the same mean cover
stopifnot(cov(soup(c("+p", "2a", "+a", "1p"), "doing2")) == c("2b", "+a"))
stopifnot(cov(soup(c("70", "50", "0.5", "1"), "percentage")) == c("100", "0.5"))
stopifnot(cov(soup(c("70", "50", "3", "1"), "counts")) == c("120", "3"))
stopifnot(cov(soup(rep("1", 4), "pa")) == "1")

#	an existing taxon takes part and keeps its variables
z <- soup(c("10", "20", "30", "40"), "percentage")
r <- combine(z, list("S 1", "S 2"))
stopifnot(as.character(r)[, "s2@hl"] == c("30", "30"), same(uncombine(r), z))
stopifnot(taxonomy(r)$family[taxonomy(r)$abbr == "s2"] == "b")
#	abbreviation belongs to another taxon
stopifnot(fails(combine(z, list(c("S 1", "S 2"), "S 5"), list("s3", "S 5")), "already used"))
stopifnot(fails(combine(z, list("S 1", "S 5")), "need argument z"))
#	abbreviation was used for another taxon in the meantime
r <- combine(z, list(c("S 1", "S 2"), "S 5"), list("s5", "S 5"))
r <- combine(r, list("S 3", "S 6"), list("s1", "S 6"))
stopifnot(fails(uncombine(r, "S 5"), "same abbr"), same(uncombine(r), z))

#	objects without records, saved with earlier versions
z <- barmstein
stopifnot(!.hasSlot(taxonomy(z), "combined"), nrow(combined(z)) == 0)
z <- VegsoupPartition(z, k = 2)
r <- combine(z, list(taxon(z)[1:3], "A"), list("a", "A"))
stopifnot(same(uncombine(r), z), identical(partitioning(r), partitioning(z)))
capture.output(summary(r))
