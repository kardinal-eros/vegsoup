#	\dots passed to seriation()
.latexVegsoupPartitionSpeciesRecursive <- function (obj, choice = "species", recursive = TRUE, file, col.width, taxa.width, caption.text, verbose, ...) {

	if (missing(file)) {
		message("no path supplied for LaTex files")
	}	
	if (missing(verbose)) {
		verbose = FALSE
	}
	if (missing(col.width)) {
		col.width <- "10mm"
		if (verbose) {
			message("col.width missing, set to ", col.width)
		}	
	}	
	if (missing(taxa.width)) {
		taxa.width <- "60mm"
		if (verbose) {
			message("col.width missing, set to ", taxa.width)
		}	
	}
	if (missing(caption.text)) {
		caption.text <- ""
		if (verbose) {
			message("caption.text missing, set to", caption.text)
		}
	}
	
	res <- vector("list", length = getK(obj))
	files <- c()
	
	for (i in seq_len(getK(obj))) {
		#	obj = prt; i = 2
		i.part <- obj[partitioning(obj) == i, ]
		i.part <- seriation(i.part, ...)
		#	table will be order according to layers(obj)
		
		res[[i]] <- i.part
		
		i.tex <- t(as.character(i.part))
		i.tex <- gsub("0", ".", i.tex, fixed = TRUE)
	
		i.tex <- cbind(splitAbbr(i.part)[c("taxon", "layer")], i.tex)
		#	tex valid files
		file <- paste(file, "species", i, ".tex", sep = "")
		files <- c(files, file)
		caption <- paste("Sample table of Cluster", i)
	
		p.col <- paste("p{", col.width, "}", sep = "")
		col.just <- c(paste("p{", taxa.width, "}", sep = ""), "p{10mm}",
			rep(p.col, dim(i.part)[1]))
		
		col.heads = c("Taxon", "Layer", paste("\\rotatebox{90}{", dimnames(i.tex)[[2]][-c(1,2)], "}"))
		
		Hmisc::latex(i.tex,
		file = file,
		caption = paste(caption, caption.text, collapse = " "),
		rowname = NULL,
		booktabs = TRUE,
		longtable = TRUE,
		lines.page = nrow(i.tex),
		here = TRUE,
		col.just = col.just,
		colheads = col.heads) 
	}
	
	con <- file(paste(file, "species.tex", sep = ""))
		writeLines(paste("\\input{",
				gsub(file, "", files, fixed = TRUE),
				"}", sep = ""), con)
	close(con)
	
	return(invisible(res))
}
