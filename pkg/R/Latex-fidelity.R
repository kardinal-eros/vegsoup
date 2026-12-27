#	Fidelity table, all species in one table (mode 1)

#	add blank lines and pointer to separate diagnostic species
.latexSeparateTypical <- function (tex, typ) {
	nc <- length(typ)
	
	#	test if any group has no typical species
	#	test for partitions without typical species
	untyp <- unlist(typ) == "Nothing particularly typical"
	tex.typical <- tex[match(unlist(typ)[!untyp], rownames(tex)), ]
	tex.others <- tex[-match(unlist(typ)[!untyp], rownames(tex)), ]

	#	block of typical species
	tex.typical.separated <- c()
	for (i in seq_len(nc)) {
		#[!typ == "Nothing particularly typical"]
		#	i = 6
		sel <- match(typ[[i]], rownames(tex.typical))
		if (!any(is.na(sel))) {
			tmp <- tex.typical[sel[rep(1,2)], ]
			rownames(tmp) <- c(i, paste("typical", i, sep =""))
			tmp[1, 1] <- ""
			tmp[2, 1] <- paste("\\textbf{typical for ", i, "}", sep = "")
			tmp[1:2, 2:ncol(tmp)] <- ""
			tmp <- rbind(tmp, tex.typical[sel, ])
		} else {
			tmp <- tex.typical[rep(1,2),]
			rownames(tmp) <- c(i, paste("typical", i, sep =""))
			tmp[1, 1] <- ""
			tmp[2, 1] <-
				paste("\\textbf{Nothing particularly typical for ", i, "}",sep = "")
			tmp[1:2, 2:ncol(tmp)] <- ""
		}
		tex.typical.separated <- rbind(tex.typical.separated, tmp)
	}

	#	block of remaining species, not typical for a particular cluster
	tex.others.separated <- tex.others[1,]
	rownames(tex.others.separated) <- "others"
	tex.others.separated[1, 1] <- "\\textbf{not particular typical}"
	tex.others.separated[1, 2:ncol(tex.others.separated)] <- ""

	empty.line <- tex.others.separated[0,]
	empty.line[1, ] <- ""
	rownames(empty.line) <- "0"

	tex.others.separated <- rbind(empty.line, tex.others.separated, tex.others)

	tex <- rbind(tex.typical.separated, tex.others.separated)
	
	return(tex)
}

#	move rare species to table footer
#	returns the remaining table, the footer and the names of species in the footer
.latexRareSpecies <- function (obj, tex, typ, ct, footer.threshold, molticols.footer) {
	nc <- getK(obj)
	
	footer.species <- row.names(ct)[rowSums(ct) < footer.threshold]

	#	check if we loose the only typical species in a partition
	candidates <- footer.species[match(unlist(typ), footer.species, nomatch = 0)]
	
	#	for data set with very low species diversity try to reduce footer threshold
	#	omit footer and raise a warning

	if (length(candidates) > 0) {
		#	drop candidates from vector of footer species
		for (i in seq(along = typ)[!typ == "Nothing particularly typical"]) {
			if (length(typ[[i]]) == 1 & any(!is.na(match(typ[[i]], footer.species)))) {
				footer.species <- footer.species[-match(candidates[match(typ[[i]], candidates)], footer.species)]
			} 
		}

		#	prune footer species and collapse to string 
		tex.footer <- tex[match(footer.species, row.names(tex)), ]
		tex <- tex[-match(footer.species, row.names(tex)), ]
		footer <- ct[match(row.names(tex.footer), row.names(ct)), ]

		txn <- splitAbbr(obj)
		txn <- txn[match(rownames(footer), rownames(txn)), ]
		footer <- as.data.frame(footer, stringsAsFactors = FALSE)
		footer$taxon <- txn$taxon
		tmp <- c()

		for (i in seq_len(nc)) {
			tmp.i <- data.frame(footer[, i], footer$taxon)
			if (sum(tmp.i[,1]) > 0) {
				tmp.i <- paste("\\textbf{", i, "}: ",
					paste(tmp.i[tmp.i[, 1] != 0,][, 2], collapse = ", "),
					sep = "")	
					tmp <- c(tmp, tmp.i)
				}
		}

		#	good language for low thresholds
		if (footer.threshold < 4) {
			footer <- paste("\\textbf{Occurring only ",
				c("once", "twice", "thrice")[footer.threshold], " }",
				paste(tmp, collapse = "\n\n "), sep = "")
			}
			else {
			footer <- paste("\\textbf{Occurring only ",
				footer.threshold, " times:}",
				paste(tmp, collapse = "\n\n "), sep = "")
		}
		footer <- paste("\\begin{multicols}{", molticols.footer, "}",
			footer, "\\end{multicols}")
	}
	else {
		#! message("\nfooter is empty with given threshold: ",
		#!	footer.threshold, "!")
		footer <- ""
	}
	
	return(list(tex = tex, footer = footer, footer.species = footer.species))
}

#	times glyph in hybrid combinations
.latexTimes <- function (x) {
	#	MULTIPLICATION X
	x <- gsub("\u2715", "$\\times$", x, fixed = TRUE)
	#	MULTIPLICATION SIGN
	gsub("\u00D7", "$\\times$", x, fixed = TRUE)
}

#	replace special characters
#	taxon is always in first position in the table
.latexEscapeTable <- function (tex) {
	tex[, 1] <- .latexTimes(tex[, 1])
	tex[, 1] <- gsub("_", ".", tex[, 1], fixed = TRUE)
	tex <- gsub("%", "\\%", tex, fixed = TRUE)
	tex <- gsub("&", "\\&", tex, fixed = TRUE)
	tex <- gsub("\u00D7", "$\\times$", tex, fixed = TRUE)
	
	return(tex)
}

.latexEscapeFooter <- function (footer) {
	footer <- .latexTimes(footer)
	#	& glyph used in sites(obj)
	footer <- gsub("&", "\\&", footer, fixed = TRUE)
	
	return(footer)
}

.latexFidelityTable <- function (obj, tex, typ, ct, file, stat.min, taxa.width, col.width, footer.threshold, molticols.footer, use.letters, caption.text, verbose) {
	nc <- getK(obj)
	
	tex <- .latexSeparateTypical(tex, typ)

	#	column widths and column names
	p.col <- paste("p{", col.width, "}", sep = "")
	col.just <- c(paste("p{", taxa.width, "}", sep = ""), "p{10mm}",
		rep(p.col, getK(obj)))
	col.names <- c("Taxon", "Layer", seq_len(getK(obj)))

	if (length(layers(obj)) < 2) {
		tex <- tex[, -2]
		col.just <- col.just[-2]
		col.names <- col.names[-2]
		add2caption  <- paste("All species in the same layer ",
			layers(obj),
			". ",
			"Fidelity measure: ", obj@fidelity.method, ". ",
			sep = "")
	} else {
		add2caption  <- ""
	}

	#	table caption
	caption <- paste("Fidelity table for ",
		getK(obj),
		" partitions. ",
		add2caption,
		"Statistics threshold: ", stat.min, ". ",
		"Relevees per partition: ",
		paste(names(table(partitioning(obj))),
			table(partitioning(obj)), sep = ":", collapse = ", "),
		". ",
		sep = "")
	# additional user supplied text
	caption <- paste(caption, caption.text, collapse = " ")

	#	prepare intermediate result for formatting
	names(tex) <- col.names
	tex <- as.matrix(tex)
	tex[tex == 0] <- "."
	
	rare <- .latexRareSpecies(obj, tex, typ, ct, footer.threshold, molticols.footer)
	tex <- rare$tex
	footer <- rare$footer
	footer.species <- rare$footer.species
	
	#	remove rare species from list of typical species, if any
	for (i in seq(along = typ)) {	
		tmp <- match(footer.species, typ[[i]])
		if (any(!is.na(tmp))) {
			tmp <- tmp[!is.na(tmp)]
			if (length(typ[[i]][-tmp]) < 1) {
				message("list of typical species would be empty",
					" if this rare species gets dropped!")
				footer.species <- footer.species[-match(typ[[i]], footer.species)]
			} else {
				typ[[i]] <- typ[[i]][-tmp]
			}
		}
	}
	#	add boxes around diagnostic species
	lab.cols <- max(grep("[[:alpha:]]", dimnames(tex)[[2]]))
	cellTexCmds <- matrix(rep("", NROW(tex) * NCOL(tex)), nrow = NROW(tex))

	for (i in c(1:nc) + lab.cols) {
		#	i = 5
		sel <- match(typ[[i - lab.cols]], rownames(tex))
		#	if no species is significant 
		if (!any(is.na(sel))) {
			cellTexCmds[sel, i] <- "\\multicolumn{1}{|l|}"
			tex[sel, i]  <- paste(cellTexCmds[sel, i], "{", tex[sel, i], "}", sep = "")
		}
	}
	
	#	returned without replacement of special characters
	res <- list(table = tex, footer.sites = NULL, footer.species = footer)
	
	if (verbose) message("run mode", 1)
	tex <- .latexEscapeTable(tex)
	footer <- .latexEscapeFooter(footer)
	
	if (use.letters) {
		sel <- match(sort(unique(partitioning(obj))), dimnames(tex)[[2]])
		dimnames(tex)[[2]][sel] <- paste(dimnames(tex)[[2]][sel],
			" (", LETTERS[sort(unique(partitioning(obj)))], ")", sep = "")
	}
	if (verbose) cat("\nprint LaTex table to", file)

	Hmisc::latex(tex,
		file = file,
		caption = caption,
		rowname = NULL,
		booktabs = TRUE,
		longtable = TRUE,
		lines.page = nrow(tex),
		here = TRUE,
		col.just = col.just)

	# append footer to LaTex table in file	
	con <- file(file, open = "a")
		writeLines(footer, con)
	close(con)
	
	return(res)
}
