#	Species table
#	mode 1, see Latex-fidelity.R; mode 2, see Latex-summary.R

#	order species by fidelity measure and constancy, diagnostic species on top
.latexSpeciesOrder <- function (obj, cs, p.max, stat.min) {
	nc <- getK(obj)
	ft <- obj@fisher.test
	frq <- colSums(obj)
	
	###	init steps for mode 1 and 2
	#	significance symbols
	test <- apply(ft, 2, function (x) any(x <= 0.05))
	
	if (!all(test)) {
		message(paste("Not a single species beeing significant for cluster",
			as.vector(which(!test))))
	}
	
	symb <- ft
	symb[ft >  0.050] <- ""
	symb[ft <= 0.050] <- "*"
	symb[ft <= 0.010] <- "**"
	symb[ft <= 0.001] <- "***"
	
	#	combine frequency table with significance symbols
	frq.ft <- matrix(paste(cs, symb, sep = ""), 
		nrow = nrow(cs), ncol = ncol(cs))
	frq.ft <- data.frame(frq.ft)
	colnames(frq.ft) <- 1:nc
	rownames(frq.ft) <- colnames(obj)
	
	#	fidelity measure
	stat <- getStat(obj)
	
	#	sort table
	#	which cluster has highest fidelity
	stat.idx <- apply(stat, 1, which.max)
	frq.ord <- stat.idx
	
	for (i in seq_along(frq.ord)) {
		frq.ord[i] <- cs[i, stat.idx[i]]
	}
	
	#	sort frequency table
	#	first by fidelity measure and then by constancy
	frq.top <- as.matrix(frq)[order(stat.idx, -frq.ord), ]
	ord.top <- names(frq.top)
	frq.ft.top <- frq.ft[ord.top, ]
	ft <- ft[ord.top, ]
	stat <- stat[ord.top, ]
	
	#	filter diagnostic species
	dia <- which(c(apply(ft, 1, min) <= p.max)[c(apply(stat, 1, max) >= stat.min)] == TRUE)
	
	if (length(dia) == 0) {
		diag <- "No diagnostic species with given thresholds." 
	}	
	
	if (length(dia) > 0) {
		diag <- frq.ft.top[names(dia), ]
	}
	
	#	for later use in the bottom part of the tables
	ord.bot <- names(as.matrix(frq)[order(-frq), ])
	frq.ft.b <- frq.ft[ord.bot, ]
	
	#	move diagnostic species to top
	if (length(dia) > 0) {
		tmp <- rbind(diag,
			frq.ft.b[rownames(frq.ft.b) %in% rownames(diag) == FALSE, ])
	} else {
		tmp <- frq.ft.b
	}
	
	#	info about diagnostic species
	dig1 <- stat.idx[names(stat.idx) %in% names(dia)]
	dig2 <- dig1[rownames(diag)]
	typ <- list ()
	
	for (i in seq_len(nc)) {
		if (length(names(dig2)[dig2 == i]) > 0) {
			typ[[i]] <- c(names(dig2)[dig2 == i])
		} else {
			typ[[i]] <- "Nothing particularly typical"
		}
	}
	names(typ) <- colnames(cs)
	
	tmp <- list(tab = tmp, typical = typ)
	
	#	top and bottom of table
	if (length(dia) > 0) {
		#	top of table, diagnostic/typical species
		txn <- splitAbbr(obj)
		txn <- txn[match(rownames(tmp$tab), rownames(txn)), ]
		#	txn <- txn[rownames(tmp$tab), ]
		#	rownames(txn) <- txn$abbr.layer
		txn.top <- txn[rownames(diag), ]
		tmp.i <- c()
		for (i in layers(obj)) {
			tmp.i <- rbind(tmp.i, txn.top[txn.top$layer == i, ])
		}
		txn.top <- tmp.i
		top <- tmp$tab[rownames(txn.top), ]
		
		#	bottom of table, remaining species
		txn.bottom <- txn[-match(rownames(diag), rownames(tmp$tab)), ]
		tmp.i <- c()
		for (i in layers(obj)) {
			tmp.i <- rbind(tmp.i, txn.bottom[txn.bottom$layer == i, ])
		}
		txn.bottom <- tmp.i
		bottom <- tmp$tab[rownames(txn.bottom), ]
		tmp$tab <- rbind(top, bottom)
	} else {
		txn <- splitAbbr(obj)
		txn <- txn[match(rownames(tmp$tab), rownames(txn)), ]
		#rownames(txn) <- txn$abbr.layer
		txn <- txn[order(txn$layer), ]
		tmp$tab <- tmp$tab[rownames(txn), ]
	}
	
	#	create intermediate results
	tex <- as.data.frame(as.matrix(tmp$tab),
		stringsAsFactors = FALSE)
	
	txn <- splitAbbr(obj) 
	txn <- txn[match(rownames(tex), rownames(txn)), ]
	
	tex <- data.frame(taxon = txn$taxon, layer = txn$layer, tex,
		stringsAsFactors = FALSE, check.names = FALSE)
	
	return(list(tex = tex, txn = txn, typical = typ, stat = stat))
}

#	enclose content of file with document template
.latexTemplate <- function (file) {
	con <- file(file)
		tmp <- readLines(con)
		pre <- template()
		bgn <- grep("begin{document}", pre, fixed = TRUE)
		end <- grep("end{document}", pre, fixed = TRUE)			
		tmp <- c(pre[1:bgn], "", tmp, "", pre[end])
		writeLines(tmp, con)
	close(con)
}

.latexVegsoupPartitionSpecies <- function (obj, file, mode, p.max, stat.min, constancy.min, taxa.width, col.width, footer.width, footer.threshold, molticols.footer, use.letters, caption.text, quantile.select, coverscale, sep, sites.columns, newpage, template, verbose, ...) {
	CALL <- match.call()
	if (!inherits(obj, "VegsoupPartitionFidelity")) {
			cat("apply default indicator species statistic")
		obj <- fidelity(obj, ...)
	}
	
	#	inspired by Sebastian Schmidtlein's isotab() in package isopam
	
	ct <- contingency(obj)
	cs <- constancy(obj)
	nc <- getK(obj)
	sp <- ncol(obj)
	N  <- nrow(obj)

	file <- .texfile(file)
	
	if (getK(obj) > 10)
		use.letters = TRUE

	if (is.null(stat.min)) {
		if (obj@fidelity.method == "r.g") {
			#	automatic guess adapted from isopam()
			stat.min = round(0.483709 + nc * -0.003272 + N * -0.000489 + sp * 0.000384 + sqrt (nc) * -0.01475, 2) 
		}
	}
	#	drop coordinates
	drp <- c(
		grep("longitude", sites.columns), # already dropped in Vegsoup.R
		grep("latitude", sites.columns),  # already dropped in Vegsoup.R
		grep("precision", sites.columns)
	)
	#	drop all columns constant at zero
	drp.zeros <- which(apply(sites(obj)[, sapply(sites(obj), is.numeric), drop = FALSE], 2, sum) == 0)
	drp <- c(drp, drp.zeros)
	sites.columns <- sites.columns[ -drp ]

	#	intermediate results
	ord <- .latexSpeciesOrder(obj, cs, p.max, stat.min)
	
	#	standard mode, all species in one table
	if (mode == 1) {
		res <- .latexFidelityTable(obj, ord$tex, ord$typical, ct,
			file = file, stat.min = stat.min, taxa.width = taxa.width,
			col.width = col.width, footer.threshold = footer.threshold,
			molticols.footer = molticols.footer, use.letters = use.letters,
			caption.text = caption.text, verbose = verbose)
	}
	
	#	partition summary
	if (mode == 2) {
		res <- .latexPartitionSummary(obj, ord$tex, ord$txn, ord$typical, ord$stat, cs, ct,
			file = file, constancy.min = constancy.min,
			footer.width = footer.width, footer.threshold = footer.threshold,
			caption.text = caption.text, quantile.select = quantile.select,
			coverscale = coverscale, sep = sep, sites.columns = sites.columns,
			newpage = newpage, verbose = verbose)
	}
	
	if (template) .latexTemplate(file)
	
	return(invisible(res))
}
