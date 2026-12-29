
setMethod("geomtype", signature(x="SpatVector"),
	function(x){
		x@pntr$type()
	}
)
setMethod("geomtype", signature(x="SpatVectorProxy"),
	function(x){
		x@pntr$v$type()
	}
)


setMethod("datatype", signature(x="SpatVector"),
	function(x){
		x@pntr$df$get_datatypes()
	}
)


setMethod("is.lines", signature(x="SpatVector"),
	function(x) {
		geomtype(x) == "lines"
	}
)

setMethod("is.polygons", signature(x="SpatVector"),
	function(x) {
		geomtype(x) == "polygons"
	}
)
setMethod("is.points", signature(x="SpatVector"),
	function(x) {
		grepl("points", geomtype(x))
	}
)


setMethod("has.z", signature(x="SpatVector"),
	function(x) {
		x@pntr$has_z()
	}
)


setMethod("geomtype", signature(x="Spatial"),
	function(x){
		type <- sub("spatial", "", as.vector(tolower(class(x)[1])))
		type <- sub("dataframe", "", type)
		if (type %in% c("grid", "pixels")) type <- "raster"
		type
	}
)

setMethod("geom", signature(x="SpatVector"),
	function(x, wkt=FALSE, hex=FALSE, wkb=FALSE, df=FALSE, list=FALSE, xnm="x", ynm="y"){
		if (hex) {
			x@pntr$hex()
		} else if (wkt) {
			x@pntr$wkt()
		} else if (list) {
			x@pntr$get_geometryList(xnm, ynm)
		} else if (wkb) {
			x@pntr$wkb_raw()
		}	else {
			g <- x@pntr$get_geometry()
			g <- do.call(cbind, g)
			colnames(g) <- c("geom", "part", "x", "y", "hole", "z")[1:ncol(g)]
			if (df) {
				data.frame(g)
			} else {
				g
			}
		}
	}
)

setMethod("crds", signature(x="SpatVector"),
	function(x, df=FALSE, list=FALSE, na.rm=FALSE){
		if (list) {
			if (isTRUE(na.rm)) {
				error("crds", "you cannot use 'na.rm=TRUE' with 'list=TRUE'")
			}
			gt <- geomtype(x) 
			if (gt == "lines") {
				x@pntr$linesNA()
			} else if (gt == "polygons") {
				x@pntr$polygonsList()			
			} else {
				x@pntr$coordinates()
			}
		} else {
			g <- x@pntr$coordinates()
			g <- do.call(cbind, g)
			colnames(g) <- c("x", "y", "z")[1:ncol(g)]
			if (isTRUE(na.rm)) {
				g <- g[!(is.na(g[,1]) | is.na(g[,2])), , drop=FALSE]
			}
			if (df) {
				data.frame(g)
			} else {
				g
			}
		}
	}
)


setMethod("crds", signature(x="SpatRaster"),
	function(x, df=FALSE, na.rm=TRUE, na.all=FALSE){
#		crds( as.points(x, values=(hasValues(x) || (na.rm)), na.rm=na.rm, na.all=na.all), df=df)
		opt <- spatOptions()
		out <- x@pntr$crds(na.rm, na.all, opt)
		messages(x)
		if (df) {
			out <- data.frame(out)
		} else {
			out <- do.call(cbind, out)
		}
		colnames(out) <- c("x", "y")
		out
	}
)


setMethod("dim", signature(x="SpatVector"),
	function(x){
		c(nrow(x), ncol(x))
	}
)

setMethod("dim", signature(x="SpatVectorProxy"),
	function(x){
		c(x@pntr$v$geom_count, x@pntr$v$ncol())
	}
)


as.data.frame.SpatVector <- function(x, row.names=NULL, optional=FALSE, geom=NULL, ...) {
	d <- .getSpatDF(x@pntr$df, ...)
	# fix empty names
	colnames(d)[1:ncol(x)] <- x@pntr$names
	if (!is.null(geom)) {
		geom <- match.arg(toupper(geom), c("WKT", "HEX", "XY"))
		if (geom == "XY") {
			if (!grepl("points", geomtype(x))) {
				error("as.data.frame", 'geom="XY" is only valid for point geometries')
			}
			if (nrow(d) > 0) {
				d <- cbind(d, crds(x))
			} else {
				d <- data.frame(crds(x), ...)
			}
		} else {
			g <- geom(x, wkt=geom=="WKT", hex=geom=="HEX")
			if (nrow(d) > 0) {
				d$geometry <- g
			} else {
				d <- data.frame(geometry=g, stringsAsFactors=FALSE, ...)
			}
		}
	}
	d
}
setMethod("as.data.frame", signature(x="SpatVector"), as.data.frame.SpatVector)


get.data.frame <- function(x) {
	v <- vect()
	v@pntr <- x@pntr$v
	d <- as.data.frame(v)
	d[0,,drop=FALSE]
}


as.list.SpatVector <- function(x, geom=NULL, ...) {
	as.list(as.data.frame(x, geom=geom))
}
setMethod("as.list", signature(x="SpatVector"), as.list.SpatVector)



setMethod ("expanse", "SpatVector",
	function(x, unit="m", transform=TRUE) {
		a <- x@pntr$area(unit, transform, double());
		x <- messages(x, "expanse");
		return(abs(a))
	}
)


setMethod("perim", signature(x="SpatVector"),
	function(x) {
		p <- x@pntr$length();
		x <- messages(x, "perim");
		p
	}
)

setMethod("nseg", signature(x="SpatVector"),
	function(x) {
		p <- x@pntr$nsegments();
		x <- messages(x, "nseg");
		p
	}
)

setMethod("length", signature(x="SpatVector"),
	function(x) {
		x@pntr$size()
	}
)


setMethod("fillHoles", signature(x="SpatVector"),
	function(x, inverse=FALSE) {
		if (inverse) {
			x@pntr <- x@pntr$get_holes()
		} else {
			x@pntr <- x@pntr$remove_holes()
		}
		messages(x, "fillHoles")
	}
)

setMethod("fillHoles", signature(x="SpatRaster"),
	function(x, nearest=FALSE) {
		fh <- function(r) {
			p <- as.polygons(r)
			h <- fillHoles(p, TRUE)
			if (nrow(h) > 0) {
				r <- rasterize(h, r, names(h)[1], update=TRUE)
			}
			if (nearest) {
				a <- aggregate(fillHoles(p))
				ah <- fillHoles(a, TRUE)
				if (nrow(ah) > 0) {
					for (i in 1:nrow(ah)) {
						cls <- cells(x, ah[i])[,2]
						xy <- vect(xyFromCell(x, cls), crs=crs(x))
						r[cls] <- unlist(p[[1]])[nearest(xy, p, centroids=FALSE)$to_id]
					}
				}	
			}	
			messages(r, "fillHoles")
		}
		if (nlyr(x) > 1) {
			rast(lapply(1:nlyr(x), function(i) fh(x[[i]])))
		} else {
			fh(x)
		}
	}
)


#setMethod("eliminate", signature(x="SpatVector"),
#	function(x, y) {
#		x@pntr <- x@pntr$eliminate(y@pntr)
#		messages(x)
#	}
#)



setMethod("centroids", signature(x="SpatVector"),
	function(x, inside=FALSE, correct=FALSE, geoms=TRUE, lonlat=FALSE, data.frame=FALSE) {
		if (!isTRUE(geoms)) {
			x <- aggregate(x, dissolve=FALSE)
		}
		if (correct) {
			x@pntr <- x@pntr$corrected_centroid(TRUE, isTRUE(inside))
		} else if (inside) {
			x@pntr <- x@pntr$point_on_surface(TRUE)
		} else {
			x@pntr <- x@pntr$centroid(TRUE)
		}
		messages(x, "centroids")
		if (lonlat) {
			geo <- is.lonlat(x)
			if (isTRUE(crs(x) == "") | is.na(geo)) {
				warn("centroids", "cannot determine if the crs of x is longitude/latitude, centroids are not transformed to lon/lat")
			} else if (!isTRUE(geo)) {
				x <- project(x, "epsg:4326")
			}
		}
		if (isTRUE(data.frame)) {
			x <- data.frame(crds(x))
		} 
		x
	}
)



setMethod("densify", signature(x="SpatVector"),
	function(x, interval, equalize=TRUE, flat=FALSE) {
		x@pntr <- x@pntr$densify(interval, equalize, flat)
		messages(x, "densify")
	}
)

setMethod("normalize.longitude", signature(x="SpatVector"),
	function(x) {
		if (nrow(x) == 0) return(deepcopy(x))
		nc <- ncol(x)
		fname <- "uuu-_123_uqq_-agg_-id123"
		x[[fname]] <- 1:nrow(x)
		d <- values(x)
		out <- x[,fname]
		out@pntr <- out@pntr$normalize_longitude()
		out <- messages(out)
		a <- aggregate(out, fname, count=FALSE)
		if (nc > 0) {
			a <- merge(a, d, by=fname)
		}
		a[[fname]] <- NULL
		a
	}
)



setMethod("selectSize", signature(x="SpatVector"),
function(x, n = Inf, largest = TRUE, threshold = NULL, dissolve = FALSE, singleparts = TRUE) {

	stopifnot(geomtype(x) %in% c("polygons", "lines"))

	if (dissolve) {
		x <- aggregate(x)
	}

	if (singleparts) {
		x <- disagg(x)
	}

	if (is.polygons(x)) {
		size <- expanse(x)
	} else if (is.lines(x)) {
		size <- perim(x)
	}

	if (!is.null(threshold)) {
		if (largest) {
			keep <- unname(size >= threshold)
		} else {
			keep <- unname(size <= threshold)
		}

		x <- x[keep, ]
		size <- size[keep]
	}

	size_rank <- order(size)

	if (is.finite(n)) {
		if (largest) {
			x <- x[rev(size_rank)[1:n], ]
		} else {
			x <- x[size_rank[1:n], ]
		}
	}

	x
})


