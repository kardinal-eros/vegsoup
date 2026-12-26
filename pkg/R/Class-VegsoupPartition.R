setClass("VegsoupPartition",
	representation(
	#	add specific slot for classes returned by method
	part = "numeric", # rename to partition
	partitioning.method = "character",
	k = "numeric"),   # drop slot and replace with getter method!
	validity = function (object) {
		#	slot part is empty when the object is created from class Vegsoup
		if (length(object@part) == 0) return(TRUE)
		if (isTRUE(all(names(object@part) == rownames(object)))) {
			TRUE
		} else {
			"names of partitioning vector must match rownames"
		}
	},
	contains = c("Vegsoup")
)

