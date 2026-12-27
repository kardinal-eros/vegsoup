#	regression tests for LaTex tables
require(vegsoup)

if (requireNamespace("Hmisc", quietly = TRUE)) {
	data(windsfeld)
	prt <- VegsoupPartition(windsfeld, k = 4, method = "flexible")
	fid <- fidelity(prt, verbose = FALSE)
	file <- tempfile(fileext = ".tex")

	#	partition summary, sites data have numeric and character columns
	res <- Latex(fid, mode = 2, file = file)
	stopifnot(length(res$table) == 4, file.exists(file))

	#	columns that are not constant at zero are all present
	x <- sites(fid)
	zero <- vapply(x, function (x) is.numeric(x) && isTRUE(sum(x) == 0), logical(1))
	columns <- setdiff(names(x)[!zero], grep("precision", names(x), value = TRUE))
	for (i in res$footer.sites) {
		stopifnot(setequal(i$parameter, columns))
	}

	#	no times glyph is left, there is a hybrid in the data set
	stopifnot(any(grepl("\u2715", taxon(fid), fixed = TRUE)))
	tex <- readLines(file, encoding = "UTF-8")
	stopifnot(!any(grepl("\u2715", tex, fixed = TRUE)))
	stopifnot(any(grepl("$\\times$", tex, fixed = TRUE)))
	#	the same for mode 1, where the hybrid can be in the footer
	Latex(fid, file = file, footer.threshold = 3)
	tex <- readLines(file, encoding = "UTF-8")
	stopifnot(!any(grepl("\u2715", tex, fixed = TRUE)))

	#	values of a character and a numeric column
	x <- x[partitioning(fid) == 1, ]
	y <- res$footer.sites[[1]]
	y <- setNames(y$values, y$parameter)
	n <- sort(table(x$expo), decreasing = TRUE)[1]
	stopifnot(grepl(paste0(names(n), ": ", n), y["expo"], fixed = TRUE))
	stopifnot(grepl(paste("{", median(x$altitude), "}"), y["altitude"], fixed = TRUE))

	#	a single column and no column at all
	res <- Latex(fid, mode = 2, file = file, sites.columns = "expo")
	stopifnot(res$footer.sites[[1]]$parameter == "expo")
	res <- Latex(fid, mode = 2, file = file, sites.columns = character())
	stopifnot(nrow(res$footer.sites[[1]]) == 0)
}
