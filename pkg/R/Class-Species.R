setClass("Species",
	representation(
	data = "data.frame")
)

setValidity("Species",
	method = function (object) {
		schema <- c("plot", "abbr", "layer", "cov")
		if (!identical(names(object@data)[1:4], schema)) {
			return("first four columns must be plot, abbr, layer and cov")
		}
		if (any(is.na(object@data[, 1:4]))) {
			return("missing values are not allowed in columns plot, abbr, layer and cov")
		}
		TRUE
	}
)

setMethod("initialize",
	"Species",
	function(.Object, ..., data) {
		.Object <- callNextMethod(.Object, ...)
		#	prototype
		if (missing(data)) return(.Object)
		
		#	for safety and to get rid of factors
		#	improve speed, efficiency
		#	as.matrix has effect if abbr is numeric
		data <- as.data.frame(as.matrix(data), stringsAsFactors = FALSE)
		names(data)[1:4] <- c("plot", "abbr", "layer", "cov")
		#	valid strings
		#	strings are repeated many times, it is enough to treat each of them once
		u <- unique(data$abbr)
		data$abbr <- make.names(u)[match(data$abbr, u)]
		u <- unique(data$plot)
		data$plot <- gsub("[[:blank:]]", "", u)[match(data$plot, u)]
		#	test for duplicated species
		#	robust test, disregard 'cov'
		#	there can't be any other duplicates, if there are none in these columns
		dups <- duplicated(.rowKey(data[c(1,2,3)]))
		if (any(dups)) {
			test <- data[dups, ][c("plot", "abbr")]
			test <- paste(paste(test[,1], test[,2]), collapse = "\n")

			message("found duplicated species and dropped all duplicates",
				"\nplease review your data for observations:\n", test)
			
			data <- data[!dups, ]
		}
		#	test for missing cover
		test1 <- data$cov == ""
		test2 <- is.na(data$cov)
		if (any(test1) | any(test2)) {
			message("missing cover for plots")
			if (nrow(data[test1, ]) > 0) {
				print(data[test1, ])	
			}
			if (nrow(data[test2, ]) > 0) {
				print(data[test2, ])
			}	
			stop("please review your data!", call. = FALSE)
		}
		#	ensure valid data frame row names					
		rownames(data) <- seq_len(nrow(data))
		
		.Object@data <- data
		validObject(.Object)
		return(.Object)
	}
)