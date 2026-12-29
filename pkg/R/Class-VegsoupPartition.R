setClass("VegsoupPartition",
	representation(
	#	add specific slot for classes returned by method
	part = "numeric", # rename to partition
	partitioning.method = "character",
	k = "numeric",   # drop slot and replace with getter method!
	#	names of partitions, element i belongs to partition number i,
	#	empty if there are no names, see partitionNames()
	labels = "character"),
	validity = function (object) {
		#	slot part is empty when the object is created from class Vegsoup
		if (length(object@part) == 0) return(TRUE)
		l <- .partitionLabels(object)
		if (length(l) > 0) {
			l <- l[sort(unique(object@part))]
			if (anyNA(l) || any(l == "") || anyDuplicated(l)) {
				return("names of partitions must be complete and unique")
			}
		}
		if (isTRUE(all(names(object@part) == rownames(object)))) {
			TRUE
		} else {
			"names of partitioning vector must match rownames"
		}
	},
	contains = c("Vegsoup")
)

