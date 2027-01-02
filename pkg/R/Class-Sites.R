setClass("Sites",
	representation(
	data = "data.frame")
)

setMethod("initialize",
	"Sites",
	function(.Object, ..., data) {
		.Object <- callNextMethod(.Object, ...)
		#	prototype
		if (missing(data)) return(.Object)
		
		#	for safety and to ensure validity
		data <- as.data.frame(as.matrix(data), stringsAsFactors = FALSE)
		names(data)[1:3] <- c("plot", "variable", "value")
		#	only one plot variable possible
		data <- data[!duplicated(.rowKey(data[1:2])), ]
		#	ensure characters
		data$plot <- as.character(data$plot)
		#	order
		data <- data[order(data$plot, data$variable), ]

		.Object@data <- data
		validObject(.Object)
		return(.Object)
	}
)

setValidity("Sites",
	method = function (object) {
		schema <- c("plot", "variable", "value")
		if (!identical(names(object@data)[1:3], schema)) {
			return("first three columns must be plot, variable and value")
		}
		TRUE
	}
)
