setMethod("vect",
  signature(x = "Vegsoup"),
  function(x, ...) {
    terra::vect(x@sp.points)
  }
)

setMethod("project",
  signature(x = "Vegsoup"),
  function(x, y, partial = FALSE, ...) {

    # points
    pt <- vegsoup::vect(x@sp.points)
    pt <- terra::project(pt, y, ...)
    x@sp.points <- methods::as(pt, "Spatial")

    # polygons
    pg <- terra::vect(x@sp.polygons)
    pg <- terra::project(pg, y, ...)
    x@sp.polygons <- methods::as(pg, "Spatial")

    return(x)
  }
)

#	allow y = terra CRS object too
#setMethod("project",
#  signature(x = "Vegsoup", y = "crs"),
#  function(x, y, ...) {
#    project(x, as.character(y), ...)
#  }
#)
