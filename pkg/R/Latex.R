#	if(!isGeneric("Latex")) {
setGeneric("Latex",
	function (obj, choice = "species", recursive = FALSE, file, mode = 1, p.max = .05, stat.min = NULL, constancy.min = 95, taxa.width = "60mm", col.width = "5mm", footer.width = "150mm", footer.threshold = 1, molticols.footer = 2, use.letters = FALSE, caption.text = NULL, quantile.select = c(1,3,5), coverscale = FALSE, sep = "/", sites.columns = names(obj), newpage = TRUE, template = FALSE, verbose = FALSE, ...)
		standardGeneric("Latex")
)
#}

#	all defaults inhertited from generic!
setMethod("Latex",
	signature(obj = "VegsoupPartition"),
	function (obj, ...) {
			.needs("Hmisc")
			CALL <- match.call()

			CHOICES <- c("species", "sites")
			choice <- CHOICES[pmatch(choice, CHOICES)]
			if (is.na(choice)) stop("choice must be either species or sites")
						
			stopifnot(is.logical(recursive))

			if (choice == "sites" & !recursive) {
				if (missing(file)) file = "SitesPartitionTable"
				res <- .latexVegsoupPartitionSites(obj, file = file, ...)
			}
			if (choice == "species" & !recursive) {
				if (missing(file) & mode == 1) file = "FidelityTable"
				if (missing(file) & mode == 2) file = "PartitionSummary"
				res <- .latexVegsoupPartitionSpecies(obj, file = file,
					mode = mode, p.max = p.max, stat.min = stat.min,
					constancy.min = constancy.min, taxa.width = taxa.width,
					col.width = col.width, footer.width = footer.width, footer.threshold = footer.threshold,
					molticols.footer = molticols.footer, use.letters = use.letters,
					caption.text = caption.text, quantile.select = quantile.select,
					coverscale = coverscale, sep = sep, sites.columns = sites.columns,
					newpage = newpage, template = template, verbose = verbose, ...) # understands template
			}
			if (choice == "sites" & recursive) {
				if (missing(file)) file = "SitesTables"
				res <- .latexVegsoupPartitionSitesRecursive(obj, file = file, ...)
			}
			if (choice == "species" & recursive) {
				if (missing(file)) file = "SpeciesTables"				
				res <- .latexVegsoupPartitionSpeciesRecursive(obj, file = file, ...)
			}			
	return(invisible(res))
	}
)
