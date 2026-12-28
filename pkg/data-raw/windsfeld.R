#	build data set windsfeld from repository vegsoup-data
#	run in the package directory: Rscript data-raw/windsfeld.R
#	see MakeVegsoup.R in the folder of the data set for the import of the raw data

library(vegsoup)

URL <- paste0("https://raw.githubusercontent.com/",
	"kardinal-eros/vegsoup-data/master/",
	"windsfeld%20dta/wf.rda")
file <- tempfile(fileext = ".rda")
download.file(URL, file, mode = "wb")
load(file)
windsfeld <- wf

#	the reference list has further columns, not needed here
windsfeld@taxonomy@data <- windsfeld@taxonomy@data[, c("abbr", "taxon", "family")]

#	strings are encoded in UTF-8, but not marked as such
utf8 <- function (x) {
	i <- vapply(x, is.character, logical(1))
	x[i] <- lapply(x[i], function (x) {
		stopifnot(all(validUTF8(x)))
		Encoding(x) <- "UTF-8"
		return(x)
	})
	return(x)
}
windsfeld@taxonomy@data <- utf8(windsfeld@taxonomy@data)
for (i in names(windsfeld)) {
	windsfeld@sites[[i]] <- utf8(list(windsfeld@sites[[i]]))[[1]]
}

#	the object in vegsoup-data was saved with the former default
vegdist(windsfeld) <- "bray"

stopifnot(validObject(windsfeld, complete = TRUE))
save(windsfeld, file = file.path("data", "windsfeld.rda"), compress = "xz", version = 2)
