#	hidden function to guess a cover scale
#	v: character vector of cover values, without absences
#	returns the names of matching scales, the first one is the best guess
".guessCoverscale" <- function (v) {
	u <- unique(v)
	if (all(u == "1")) return("pa")

	#	ordinal scales with codes for all values, in order of definition
	fit <- sapply(.COVERSCALES, function (x) all(u %in% x$codes))
	fit <- names(.COVERSCALES)[fit]

	n <- suppressWarnings(as.numeric(u))
	#	codes such as "01" (Doing) and ".2" (Londo) only look like numbers
	codes <- any(grepl("^(0[0-9]|[.][0-9])", u)) & length(fit) > 0

	if (any(is.na(n)) | codes) {
		if (length(fit) == 0) {
			stop("can't derive cover scale, no scale has codes for all values: ",
				paste(head(sort(u), 20), collapse = " "),
				if (length(u) > 20) " ...",
				"\nplease supply argument coverscale", call. = FALSE)
		}
		return(fit)
	}
	if (any(!is.finite(n) | n < 0)) {
		stop("cover values must be finite and not negative", call. = FALSE)
	}
	if (all(n == round(n))) {
		if (max(n) <= 9) {
			return(unique(c("ordinal", fit, "percentage", "counts")))
		}
		if (max(n) <= 100) return(c("percentage", "counts"))
		return("counts")
	}
	if (max(n) <= 100) "percentage" else "as.is"
}

plainsoup <- function (m, coverscale, layer = "0l", verbose = TRUE) {
	if (!missing(coverscale)) {
		if (is.character(coverscale)) {
			coverscale <- Coverscale(coverscale)
		} else {
			stopifnot(inherits(coverscale, "Coverscale"))
		}
	}

	x <- as.matrix(m)
	if (is.null(colnames(x))) {
		stop("matrix needs column names, the abbreviations of species", call. = FALSE)
	}
	abbr <- colnames(x)
	#	valid and unique names, the same as those of a data.frame
	plot <- rownames(x)
	if (is.null(plot)) plot <- seq_len(nrow(x))
	plot <- make.names(plot, unique = TRUE)

	#	all values as character, plot by plot
	if (is.logical(x)) x <- x * 1
	cov <- as.character(t(x))
	cov <- gsub("[[:blank:]]", "", cov)
	cov <- gsub(",", ".", cov, fixed = TRUE)

	#	absences are missing values, zeros and the usual symbols of tables
	zero <- suppressWarnings(as.numeric(cov)) == 0
	i <- !(is.na(cov) | cov %in% c("", ".", "-") | (!is.na(zero) & zero))
	if (!any(i)) stop("there are no occurrences of species", call. = FALSE)

	x <- data.frame(
		plot = rep(plot, each = length(abbr)),
		abbr = rep(abbr, length(plot)),
		layer = layer,
		cov = cov,
		stringsAsFactors = FALSE)[i, ]
	rownames(x) <- NULL

	test <- setdiff(plot, x$plot)
	if (length(test) > 0) {
		warning("had to drop plot(s) without species: ",
			paste(test, collapse = ", "), call. = FALSE)
	}

	if (missing(coverscale)) {
		guess <- .guessCoverscale(x$cov)
		if (verbose) {
			message("cover scale derived from data: ", guess[1],
				if (length(guess) > 1)
					paste0("\nvalues also match: ", paste(guess[-1], collapse = ", "),
						"\nuse argument coverscale if one of these applies"))
		}
		if (guess[1] == "percentage" && max(as.numeric(x$cov)) <= 1) {
			warning("no cover value is above 1, but values are treated as percentages, ",
				"multiply proportions by 100", call. = FALSE)
		}
		coverscale <- Coverscale(guess[1])
	}

	x <- species(x)
	z <- taxonomy(data.frame(abbr = unique(abbr(x)), taxon = unique(abbr(x))))
	y <- sites(data.frame(plot = unique(x$plot), variable = "X1", value = 0))

	return(Vegsoup(x, y, z, coverscale))
}
