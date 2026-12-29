#	private class not exposed to the user
#	used to allow slot 'decostand' to contain NULL 
setClassUnion("decostand.method", c("character", "NULL"))

#	slot 'trans' has the steps of vegtrans(x)
setClass("decostand", representation(method = "decostand.method", trans = "character"))

#	S3 class defined in package sf
setOldClass("sf")

#	class definition
setClass("Vegsoup",
	representation(
	species = "Species",
	sites = "sf",
	taxonomy = "Taxonomy",
	coverscale = "Coverscale",
	decostand = "decostand",
	dist = "character",
	layers = "character",
	group = "integer")
)