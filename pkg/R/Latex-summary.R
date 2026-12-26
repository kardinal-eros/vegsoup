#	Partition summary, one table for each partition (mode 2)

#	table of species in partition i
.latexSummarySpecies <- function (i, stat, cs, ct, fn, fn.m, sprd, typ, txn) {
	sel <- which(cs[, i] > 0)

	#	main table
	tmp <- data.frame(
	#	abbr.layer = rownames(cs[sel, ]),
		typical = "",
		stat = round(stat[sel ,i], 3),
		cons = cs[sel, i],
		cont = ct[sel, i],
		occu = 0,
		out = 0,
		spread = 0,
		fn[sel, i, ],
		summary = paste(cut(cs[sel, i],
		breaks = seq(0, 100, by = 20),
			labels = c("I","II", "III", "IV", "V")),
			" (", fn.m[sel, i], ", n = ", ct[sel, i], ")", sep = ""),
		stringsAsFactors = FALSE)
	
	tmp$typical[match(typ[[i]], rownames(tmp))] <- "yes"
	tmp <- tmp[order(-tmp$stat, tmp$cons),]
	tmp$occu <- sapply(sprd[match(rownames(tmp), names(sprd))],
		function (x) length(x))
	tmp$spread <- sapply(sprd[match(rownames(tmp), names(sprd))],
		function (x) length(unique(x)))
	tmp$out <- tmp$occu - tmp$cont
		
	tmp <- cbind(txn[match(rownames(tmp), rownames(txn)), c("taxon", "layer")], tmp,
			row.names = rownames(tmp))

	return(tmp)
}

#	summary of sites variables
.latexSummarySites <- function (tmp) {
	#	columns can be of any class, numbers might be stored as character
	tmp <- lapply(tmp, function (x) type.convert(as.character(x), as.is = TRUE))
	num <- vapply(tmp, is.numeric, logical(1))

	#	string varibales
	tmp.str <- lapply(tmp[!num], function (x) {
		x <- table(as.character(x))
		x <- x[order(x, decreasing = TRUE)]
		paste(names(x), x, sep = ": ", collapse = "; ")
	})

	#	numerical variables
	#	fivenum can be critical!
	tmp.num <- lapply(tmp[num], fivenum, na.rm = TRUE)
	#	reduce constant varibales
	sel <- sapply(tmp.num, function (x) length(unique(x))) <= 1
	tmp.num[names(sel)[sel]] <- "."
	tmp.num <- sapply(tmp.num, function (x) {
		if (length(x) == 5) {# median of fivenum bold
			x[3] <- paste("\\textbf{", x[3], "}")
		}	
		paste(x, collapse = "/")
		}, simplify = FALSE)
	
	tmp <- c(tmp.num, tmp.str)
	tmp <- data.frame(parameter = as.character(names(tmp)),
		values = vapply(tmp, as.character, character(1)), stringsAsFactors = FALSE)
	
	#	& glyph that might be used in sites(obj)
	sel <- which(apply(tmp, 2, function (x) (length(grep("&", x)) > 0)))
	if (length(sel) > 0) {
		for (j in sel) {
			tmp[, j] <- gsub("&", "\\&", tmp[,j ], fixed = TRUE)
		}
	}

	return(tmp)
}

#	insert footers at the bottom of the last table in file
.latexSummaryFooter <- function (file, footer.species, footer.sites, ncol, footer.width, newpage) {
	con <- file(file)
		tmp <- readLines(con)
		hook <- max(grep("bottomrule", tmp))

		tmp.bgn <- 1: c(hook -1)	# begin
		tmp.end <- hook:length(tmp) # end
		
		tmp.ins <- function (x) {
			apply(x, 1, function (x) {
				paste(x[1], "& \\multicolumn{",
					ncol - 1, "}",
					"{p{", footer.width, "}}",
					"{", x[2], "}", "\\tabularnewline", sep = "")
			})
		}
		
		tmp <- c(tmp[tmp.bgn],
			"\\midrule", tmp.ins(footer.species),
			"\\midrule", tmp.ins(footer.sites),
			tmp[tmp.end])
		
		if (newpage) tmp <- c(tmp, "\n\\newpage")

		writeLines(tmp, con)
	close(con)		
}

.latexPartitionSummary <- function (obj, tex, txn, typ, stat, cs, ct, file, constancy.min, footer.width, footer.threshold, caption.text, quantile.select, coverscale, sep, sites.columns, newpage, verbose) {
	if (verbose) message("\nrun mode ", 2)

	#	species summary
	fn <- quantile(obj, coverscale = coverscale)
	fn <- fn[match(rownames(tex), rownames(fn)), ,]
	#	groome names

	fn.m <- t(apply(fn, c(2, 1),
		function (x) {
			res <- x[quantile.select]
			res <- paste(res, collapse = sep)
			res
		}))
	
	
	#	sites summary
	sts <- sites(obj)
	sts$part <- partitioning(obj)
	sts <- sts[, c("part", sites.columns), drop = FALSE]

	#	resort to match order of intermediate result table
	fn <- fn[match(rownames(tex), rownames(fn)), , ]
	fn.m <- fn.m[match(rownames(tex), rownames(fn.m)), ]
	cs <- cs[match(rownames(tex), rownames(cs)), ]
	ct <- ct[match(rownames(tex), rownames(ct)), ]
	stat <- stat[match(rownames(tex), rownames(stat)), ]
	sprd <- spread(obj) # speed issue, method is slow!
	sprd <- sprd[match(rownames(tex), names(sprd))]

	#	identical(rownames(fn), rownames(fn.m))
	#	identical(rownames(fn), rownames(cs))
	#	identical(rownames(fn), rownames(ct))
	#	identical(rownames(fn), rownames(stat))
	#	identical(rownames(fn), names(sprd))
	
	tex <- footer.sites <- footer.species <- vector("list", length = getK(obj))
	names(tex) <- names(footer.sites) <- names(footer.species) <- seq_len(getK(obj))
	
	for (i in seq_len(getK(obj))) {
		tmp <- .latexSummarySpecies(i, stat, cs, ct, fn, fn.m, sprd, typ, txn)
		tex[[i]] <- tmp[tmp$cont > footer.threshold | tmp$typical == "yes", ]
		
		#	rare species footer
		tmp <- tmp[tmp$cont <= footer.threshold & tmp$typical != "yes", ]
		tmp <- data.frame(parameter = paste("Occuring only ",
			c("once", "twice", "thrice")[footer.threshold], sep = ""),
			values = paste(sort(tmp$taxon), collapse = ", "), stringsAsFactors = FALSE)
		footer.species[[i]] <- tmp
		
		#	sites summary footer
		footer.sites[[i]] <- .latexSummarySites(sts[sts$part == i, -1, drop = FALSE])
	}
	
	#	check species characters
	#	times glyph in hybrid combinations	
	tex <- sapply(tex, function (x) {
			tmp <- x
			#	replace \u00D7
			tmp[, 1] <- gsub("\u00D7", "$\\times$", tmp[, 1], fixed = TRUE)
			#	make taxa having cons >= a user defined constancy threshold
			#	check first if we have a singleton
			if (any(tmp[, 5] < 100)) {
			tmp[tmp[, 5] >= constancy.min, 1] <- 
				paste("\\textbf{", tmp[tmp[, 5] >= constancy.min, 1], "}")
			}	
			tmp
			}, simplify = FALSE)
	
	footer.species <- sapply(footer.species, function (x) {
			tmp <- x
			#	replace \u00D7
			tmp[, 2] <- gsub("\u00D7", "$\\times$", tmp[, 2], fixed = TRUE)
			tmp
			}, simplify = FALSE)
		
	#	create file for appending	
	con <- file(file)
		writeLines("%start", con)
	close(con)	
	
	for (i in seq_len(getK(obj))) {
		Hmisc::latex(as.matrix(tex[[i]]),
			file = file,
			append = TRUE,
			caption = paste("Partion summary for cluster ", i,
				" consisting out of ", table(partitioning(obj))[i], " plots.",
				ifelse(length(caption.text) > 0, paste(" ", caption.text, ".", sep = ""), ""),
				sep = ""),
			rowname = NULL,
			booktabs = TRUE,
			longtable = TRUE,
			lines.page = nrow(tex[[i]]),
#			numeric.dollar = FALSE, # raises errors in format.df
			here = TRUE
		)
		
		.latexSummaryFooter(file, footer.species[[i]], footer.sites[[i]],
			ncol = ncol(tex[[i]]), footer.width = footer.width, newpage = newpage)
	}
	
	return(list(table = tex, footer.sites = footer.sites, footer.species = footer.species))
}
