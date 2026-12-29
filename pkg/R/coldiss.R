# adapted for vegsoup from function coldiss() by Francois Gillet
# Color plots of a dissimilarity matrix, without and with ordering
# argument nc renamed to colors with extended meaning

".coldiss" <- function (obj, colors, byrank = TRUE, diag = FALSE, method = "packed", ordered.only = FALSE, translate = FALSE, ...) { 

	#	R-mode compares species
	mode <- match.arg(toupper(c(list(...)$mode, "Q")[1]), c("Q", "R"))

	if (missing(colors)) {
		cr <- cm.colors(4)
	} else {
		if (is.numeric(colors) & length(colors) == 1) {
			cr <- cm.colors(colors)		
		} else {
			cr <- colors
		}
	}	
	if (missing(method)) {
		use.seriation = FALSE
	} else {
		use.seriation = TRUE
	}
	
	D <- vegan::vegdist(as.matrix(obj, mode = mode), method = vegdist(obj))
	D.labels <- attributes(D)$Labels
	
	if (translate & mode == "R") {
		D.labels <- splitAbbr(obj)[D.labels, ]$taxon
		op1 <- par(xpd = NA)
		on.exit(par(op1), add = TRUE)
	}

	D.cr <- dmat.color(1 - D,
		byrank = ifelse(byrank, TRUE, FALSE),
		colors = cr)
	
	if (use.seriation) {
		if (mode == "Q") {
			D.order <- match(rownames(seriation(obj, method = method, mode = "Q")), rownames(obj))
		} else {
			D.order <- match(.seriationOrder(obj, method = method)$j, colnames(obj))
		}
	} else {
		D.order <- order.single(1 - D)	
	}
	
	D.cr.order <- D.cr[D.order, D.order]
	
	if (!ordered.only) {
		op2 <- par(mfrow = c(1,2), pty = "s")
		on.exit(par(op2), add = TRUE)
	}

	#	sub title
	sub <- paste("vegdist:", vegdist(obj), "\n",
		"decostand:", decostand(obj))
	if (!is.null(vegtrans(obj))) {
		sub <- paste(sub, "\n", "vegtrans:", paste(vegtrans(obj), collapse = ", "))
	}
	
	if (diag) {
		if (!ordered.only) {
			plotcolors(D.cr,
				rlabels = D.labels, dlabels = D.labels,
				main = "Dissimilarity Matrix")
			title(sub = sub)
		}
		if (translate) {
			plotcolors(D.cr.order,
				#rlabels = NULL,
				dlabels = D.labels[D.order],
				main = "Ordered Dissimilarity Matrix")
		} else {
			plotcolors(D.cr.order,
				rlabels = D.labels[D.order], dlabels = D.labels[D.order],
				main = "Ordered Dissimilarity Matrix")
		}	
		title(sub = sub)
	}
	else {
		if (!ordered.only) {
			plotcolors(D.cr, rlabels = D.labels, 
				main = "Dissimilarity Matrix")
			title(sub = sub)
		}
		plotcolors(D.cr.order, rlabels = D.labels[D.order], 
			main = "Ordered Dissimilarity Matrix")
		title(sub = sub)
	}

}

#if (!isGeneric("heatmap")) {
setGeneric("coldiss",
	function (obj, ...)
		standardGeneric("coldiss")
)
#}
setMethod("coldiss",
	signature(obj = "Vegsoup"),
	function (obj, colors, byrank = TRUE, diag = FALSE, method = "dca", ordered.only = FALSE, translate = FALSE, ...) {
		.coldiss(obj, colors = colors, byrank = byrank, diag = diag, method = method,
			ordered.only = ordered.only, translate = translate, ...)
	}
)
