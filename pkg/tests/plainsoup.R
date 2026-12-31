#	plainsoup() with and without argument coverscale
require(vegsoup)
data(dune, package = "vegan")
data(varespec, package = "vegan")
data(mite, package = "vegan")

fails <- function (x, pattern) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(pattern, r)
}
soup <- function (...) plainsoup(..., verbose = FALSE)
scale <- function (x) coverscale(soup(x))
is <- function (x, name) identical(scale(x), Coverscale(name))
#	a matrix with given values, all of them present
m <- function (x) {
	matrix(c(x, rev(x)), nrow = 2, byrow = TRUE,
		dimnames = list(c("p1", "p2"), paste0("s", seq_along(x))))
}

#	numbers
stopifnot(is(dune, "ordinal"), is(varespec, "percentage"), is(mite, "counts"))
stopifnot(is(m(c(1, 20, 100)), "percentage"), is(m(c(0.5, 200)), "as.is"))
#	presence/absence
stopifnot(is(dune > 0, "pa"), is((dune > 0) * 1, "pa"))
stopifnot(identical(unname(as.logical(soup(dune > 0))), unname(as.logical(soup(dune)))))
#	codes of ordinal scales
for (i in c("braun.blanquet", "braun.blanquet2", "ordinal", "domin",
	"doing", "doing2", "londo", "londo2", "dengler", "pfadenhauer")) {
	stopifnot(is(m(Coverscale(i)@codes), i))
}
#	the first scale is used if several match, others are reported
stopifnot(is(m(Coverscale("carolina")@codes), "domin"))
r <- tryCatch(plainsoup(m(Coverscale("carolina")@codes)), message = conditionMessage)
stopifnot(grepl("carolina", r))
stopifnot(is(m(c("r", "+", "1", "3")), "braun.blanquet"))
stopifnot(is(m(c("+", "2", "0", ".")), "braun.blanquet2"))
#	numbers as character
stopifnot(is(m(c("0,5", "12", "0.0")), "percentage"))

#	values are retained, also if there are more occurrences than absences
x <- m(c(5, 5, 5, 0, 20.123456789))
#	columns are in order of first occurrence
for (y in list(as.numeric(soup(x)), as.numeric(soup(x, "percentage")))) {
	stopifnot(identical(dim(y), dim(x)), all(y[, paste0(colnames(x), "@0l")] == x))
}
x <- as.matrix(varespec)
y <- as.numeric(soup(varespec))
stopifnot(all.equal(unname(y), unname(x[, sub("@0l", "", colnames(y))])))
#	symbols of absence
x <- m(c("+", "", ".", "-", NA, "0"))
stopifnot(identical(species(soup(x))$abbr, c("s1", "s6")))
#	argument coverscale and layer
x <- soup(dune, "domin", layer = "hl")
stopifnot(identical(coverscale(x), Coverscale("domin")), layers(x) == "hl")
stopifnot(identical(coverscale(soup(dune, Coverscale("domin"))), Coverscale("domin")))

#	messages, warnings and errors
r <- tryCatch(plainsoup(dune), message = conditionMessage)
stopifnot(grepl("derived from data: ordinal", r), grepl("counts", r))
r <- tryCatch(soup(m(c(0.5, 0.2))), warning = conditionMessage)
stopifnot(grepl("proportions", r))
r <- tryCatch(soup(rbind(m(1:3), p3 = 0)), warning = conditionMessage)
stopifnot(grepl("without species: p3", r))
stopifnot(fails(soup(m(c("a", "zz"))), "can't derive cover scale"))
stopifnot(fails(soup(m(c(-1, 2))), "not negative"))
stopifnot(fails(soup(m(c(0, 0))), "no occurrences"))
stopifnot(fails(soup(unname(m(1:3))), "column names"))
stopifnot(fails(soup(dune, "braun.blanquet"), "coverscale does not match data"))
