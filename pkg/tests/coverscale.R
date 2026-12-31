#	conversion of cover scales

library(vegsoup)
quiet <- function (x) suppressWarnings(suppressMessages(x))
data(barmstein)

scales <- names(Filter(function (x) !is.null(x$codes), vegsoup:::.COVERSCALES))
codes <- function (from, to) {
	r <- crosswalk(from, to)
	setNames(r$to, r$from)
}
convert <- function (v, to) {
	vegsoup:::.convertCover(v, Coverscale("percentage"), Coverscale(to))
}

for (i in scales) {
	x <- Coverscale(i)
	#	mean covers are inside the limits of their class
	u <- vegsoup:::.upperCoverscale(x)
	k <- !is.na(u)
	l <- sort(u[k])
	stopifnot(max(l) == 100, !anyDuplicated(l),
		x@lims[k] <= u[k], x@lims[k] > c(0, l)[match(u[k], l)])
	#	codes survive conversion to percentage and back
	r <- vegsoup:::.convertCover(crosswalk(x, "percentage")$to, Coverscale("percentage"), x)
	stopifnot(identical(r[k], x@codes[k]))
	#	the same scale
	stopifnot(identical(crosswalk(x, x)$to, x@codes))
	#	all pairs of scales
	for (j in scales) {
		r <- crosswalk(i, j)
		stopifnot(!anyNA(r), r$to %in% Coverscale(j)@codes)
	}
}

#	names of limits and grades are codes
for (x in list(vegsoup:::.COVERLIMITS, vegsoup:::.COVERGRADES)) {
	for (i in names(x)) stopifnot(names(x[[i]]) %in% Coverscale(i)@codes)
}

#	percentages, a class includes its upper limit
stopifnot(identical(
	convert(c(0.1, 1, 3, 5, 5.1, 12.5, 20, 25, 30, 50, 60, 75, 80, 100), "braun.blanquet"),
	c("r", "+", "1", "2m", "2a", "2a", "2b", "2b", "3", "3", "4", "4", "5", "5")))
stopifnot(identical(convert(c(5, 6, 30), "braun.blanquet2"), c("1", "2", "3")))

#	Braun-Blanquet
bb <- "braun.blanquet"
stopifnot(
	codes(bb, "braun.blanquet2") == c("r", "+", "1", "1", "2", "2", "3", "4", "5"),
	codes(bb, "ordinal") == 1:9,
	codes("ordinal", bb) == Coverscale(bb)@codes,
	codes(bb, "dengler") == c("r", "+", "1", "1", "A", "B", "3", "4", "5"),
	codes("dengler", bb) == c("r", "+", "1", "2a", "2b", "3", "4", "5"),
	codes(bb, "hult") == c("1", "1", "1", "1", "2", "3", "4", "5", "5"),
	codes(bb, "doing")[1:4] == c("r", "p", "a", "m"))
#	mean covers of rare species do not matter, as in data from Turboveg
tv <- Coverscale("Turboveg", c("r", "+", "1", "2", "3", "4", "5"), c(1, 2, 3, 13, 38, 68, 88))
stopifnot(codes(tv, "braun.blanquet2") == tv@codes)

#	class 4 is 62.5 percent, objects of older versions have 68
for (i in c(bb, "braun.blanquet2", "ordinal")) {
	x <- y <- Coverscale(i)
	stopifnot(sum(x@lims == 62.5) == 1, !any(x@lims == 68))
	y@lims[y@lims == 62.5] <- 68
	stopifnot(codes(y, x) == x@codes, codes(x, y) == x@codes,
		codes(y, "dengler") == codes(x, "dengler"))
}
stopifnot(codes(bb, "londo")["4"] == "6")
y <- barmstein
y@coverscale@lims[8] <- 68
coverscale(y) <- bb
stopifnot(identical(coverscale(y), Coverscale(bb)), identical(species(y)$cov, species(barmstein)$cov))

#	methods for objects
x <- barmstein
y <- quiet(BraunBlanquetReduce(x))
stopifnot(identical(species(y)$cov, unname(codes(x, "braun.blanquet2")[species(x)$cov])))

y <- x
coverscale(y) <- "percentage"
stopifnot(is.continuous(y), identical(as.numeric(y), as.numeric(x)))
coverscale(y) <- "braun.blanquet"
stopifnot(identical(species(y)$cov, species(x)$cov))
#	barmstein has other mean covers for r and +
y <- x
coverscale(y) <- "braun.blanquet"
stopifnot(identical(species(y)$cov, species(x)$cov),
	identical(coverscale(y)@lims, Coverscale(bb)@lims))

y <- x
coverscale(y) <- "ordinal"
coverscale(y) <- "as.is"
stopifnot(identical(sort(unique(as.numeric(species(y)$cov))),
	as.numeric(sort(match(unique(species(x)$cov), Coverscale(bb)@codes)))))

err <- function (x, value) tryCatch({ coverscale(x) <- value; "" }, error = conditionMessage)
stopifnot(
	grepl("counts", err(x, "counts")),
	grepl("not numbers", err(x, "as.is")),
	inherits(try(crosswalk("percentage", bb), silent = TRUE), "try-error"))

#	there is no cover in presence/absence
y <- x
coverscale(y) <- "pa"
stopifnot(grepl("presence/absence",
	tryCatch({ coverscale(y) <- "domin"; "" }, warning = conditionMessage)))
