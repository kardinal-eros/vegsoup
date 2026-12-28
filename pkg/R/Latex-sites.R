#	Sites table
.latexVegsoupPartitionSites <- function (obj, choice = "sites", recursive = TRUE, file, ...) {
#	obj  <- fid

	sites <- sites(obj)
	
	#	variables to drop for summary table	
	drop <- grep("date", names(sites), fixed = TRUE)
	drop <- c(drop, grep("longitude", names(sites), fixed = TRUE))
	drop <- c(drop, grep("latitude", names(sites), fixed = TRUE))
	
	file <- .texfile(file)
		
	if (length(drop) > 0) {
		#if (verbose) {
			message("dropped variables ",
			paste(names(sites)[drop], collapse = ", "),
			". not meaningful for summary")
		#}	
		sites <- sites[ ,-drop]
	}
#	if (missing(col.width)) {
		col.width <- "10mm"
#	}
	
	part <- partitioning(obj)
	
	num.cols <- sapply(sites, is.numeric)
	str.cols <- sapply(sites, is.character)
	
	num.cols.agg <- matrix(NA,
		ncol = length(which(num.cols)),
		nrow = getK(obj))
		
	for (i in seq(along = which(num.cols))) {
		i.median <- aggregate(sites[, which(num.cols)[i]], by = list(part), median)[ ,2]
		i.mad <- aggregate(sites[, which(num.cols)[i]], by = list(part), mad)[ ,2]
		num.cols.agg[,i] <- paste(i.median, " (", round(i.mad, 3), ")", sep = "")
	}
	
	num.cols.agg <- as.data.frame(num.cols.agg, stringsAsFactors = FALSE)
	names(num.cols.agg) <- names(sites)[num.cols]
	
	str.cols.agg <- matrix(NA,
		ncol = length(which(str.cols)),
		nrow = getK(obj))
		
	for (i in seq(along = which(str.cols))) {
		#	i = 1
		i.table <- data.frame(variable = sites[,which(str.cols)[i]], part)
		j.res <- c()
		for (j in seq_len(getK(obj))) {
			j.tmp <- table(i.table[i.table$part == j,]$variable)
			j.tmp <- sort(j.tmp[j.tmp > 0], decreasing = TRUE)
			j.res <- c(j.res, paste(names(j.tmp), j.tmp, sep = ":", collapse = ", "))
		}	
		str.cols.agg[,i] <- j.res
	}
	
	str.cols.agg <- as.data.frame(str.cols.agg, stringsAsFactors = FALSE)
	names(str.cols.agg) <- names(sites)[str.cols]
	
	#	add plots to partition column
	part.plot <- data.frame(part, names(part))
	names(part.plot) <- c("partition", "plots")
	part.plot <- part.plot[order(part.plot$partition),]
	
	part.plot <- sapply(unique(part.plot$partition),
		function (x) {
			paste(x, paste(part.plot[part.plot$partition == x, 2], collapse = ", "), sep = ": ")
		}
	)
	
	tex <- res <- data.frame(
		partition = part.plot,
		num.cols.agg, str.cols.agg,
		stringsAsFactors = FALSE)
		
	caption <- paste("Summary table for sites variables grouped in",
			getK(obj),
			"partitions.",
			"Median and median absolute deviation in parentheses.",
			"Relevees per partition: ",
			paste(names(table(partitioning(obj))),
				table(partitioning(obj)), sep = ":", collapse = ", ")
			)
	p.col <- paste("|p{", col.width, "}", sep = "")
	col.just <- c(rep(p.col, ncol(tex)))
	#col.just[ncol(num.cols.agg) + 1] <- paste("|", col.just[ncol(num.cols.agg) + 1], sep = "")
	
	Hmisc::latex(tex,
		file = file,
		caption = caption,
		rowname = NULL,
		booktabs = TRUE,
		longtable = TRUE,
		lines.page = nrow(tex),
		here = TRUE,
		col.just = col.just,
		...)
	
	return(invisible(res))
	}
	
.latexVegsoupPartitionSitesRecursive <- function (obj, choice = "sites", recursive = TRUE, file, ...) {
	stop("not implemented for choice = \"sites\", use recursive = FALSE", call. = FALSE)
}
