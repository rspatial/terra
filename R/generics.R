# Author: Robert J. Hijmans
# Date : October 2018
# Version 1.0
# License GPL v3



setMethod("selectHighest", signature(x="SpatRaster"),
	function(x, n, low=FALSE, ties="first", filename="", ...) {
		n <- as.numeric(n[1])
		if (!is.finite(n) || (n < 1)) {
			error("selectHighest", "n must be a positive number")
		}
		ties <- match.arg(ties[1], c("all", "first"))
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$selectHighest(n, isTRUE(low[1]), ties == "all", opt)
		messages(x, "selectHighest")
	}
)



setMethod("centroids", signature(x="SpatRaster"),
	function(x, weighted=FALSE, na.rm=TRUE, lonlat=FALSE, data.frame=FALSE) {
		if ((!isTRUE(na.rm)) && isTRUE(weighted)) {
			error("centroids", "you cannot combine weighted=TRUE with na.rm=FALSE")
		}
		if (!isTRUE(na.rm)) {
			out <- crds(centroids(as.polygons(ext(x))))
			out <- data.frame(out[rep(1, nlyr(x)), , drop=FALSE])
		} else {
			opt <- spatOptions()
			if (nlyr(x) > 1) {
				out <- lapply(1:nlyr(x), function(i) centroids(x[[i]], weighted=weighted, data.frame=TRUE))
				out <- do.call(rbind, out)
			} else {
				out <- x@pntr$centroid(weighted[1], opt)
				messages(x, "centroids")
				out <- data.frame(x=out[1], y=out[2])
			}
		}
		colnames(out) <- c("x", "y")
		rownames(out) <- NULL
		out <- vect(out, geom=c("x", "y"), crs=crs(x))
		if (lonlat) {
			geo <- is.lonlat(x)
			if (isTRUE(crs(x) == "") | is.na(geo)) {
				warn("centroids", "cannot determine if the crs of x is longitude/latitude, centroids are not transformed to lon/lat")
			} else if (!isTRUE(geo)) {
				out <- project(out, "epsg:4326")
			}
		} 
		if (isTRUE(data.frame)) {
			out <- data.frame(crds(out))
		} 
		out
	}
)


setMethod("is.rotated", signature(x="SpatRaster"),
	function(x) {
		x@pntr$is_rotated()
	}
)


setMethod("is.flipped", signature(x="SpatRaster"),
	function(x)  {
		x@pntr$is_flipped()
	}
)


setMethod("has.geoloc", signature(x="SpatRaster"),
	function(x) {
		x@pntr$has_geoloc()
	}
)


setMethod("geoloc", signature(x="SpatRaster"),
	function(x) {
		data.frame(
			geolocation = x@pntr$has_geoloc(),
			gcps = x@pntr$has_gcps(),
			srs = x@pntr$geoloc_srs(),
			x = x@pntr$geoloc_x(),
			y = x@pntr$geoloc_y(),
			stringsAsFactors = FALSE
		)
	}
)


setMethod("rangeFill", signature(x="SpatRaster"),
	function(x, limit, circular=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$fill_range(limit, circular, opt)
		messages(x, "rangeFill")
	}
)


setMethod("weighted.mean", signature(x="SpatRaster", w="numeric"),
	function(x, w, na.rm=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$wmean_vect(w, na.rm, opt)
		messages(x, "weighted.mean")
	}
)


setMethod("weighted.mean", signature(x="SpatRaster", w="SpatRaster"),
	function(x, w, na.rm=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <-x@pntr$wmean_rast(w@pntr, na.rm, opt)
		messages(x, "weighted.mean")
	}
)

setMethod("patches", signature(x="SpatRaster"),
	function(x, directions=4, values=FALSE, zeroAsNA=FALSE, allowGaps=TRUE, filename="", ...) {
		if (values) {
			opt <- spatOptions(filename, ...)
			x@pntr <- x@pntr$patches2(directions, opt)
			return(messages(x, "patches"))			
		}
		if (allowGaps) {
			opt <- spatOptions(filename, ...)
			x@pntr <- x@pntr$patches(directions[1], zeroAsNA[1], opt)
			messages(x, "patches")
		} else {
			opt <- spatOptions()
			x@pntr <- x@pntr$patches(directions[1], zeroAsNA[1], opt)
			x <- messages(x, "patches")
			f <- freq(x)
			fr <- cbind(f[,2], 1:nrow(f))
			fr <- fr[fr[,1] != fr[,2], ,drop=FALSE]
			if (nrow(fr) > 0) {
				x <- classify(x, fr, filename=filename, ...)
			} else if (filename != "") {
				x <- writeRaster(x, filename=filename, ...)
			}
			x
		}
	}
)


setMethod("origin", signature(x="SpatRaster"),
	function(x) {
		x@pntr$origin
	}
)


setMethod("origin<-", signature("SpatRaster"),
	function(x, value) {
		value <- rep(value, length.out=2)
		dif <- value - origin(x)
		res <- res(x)
		dif[1] <- dif[1] %% res[1]
		dif[2] <- dif[2] %% res[2]
		for (i in 1:2) {
			if (dif[i] < 0) {
				if ((dif[i] + res[i]) < abs(dif[i])) {
					dif[i] <- dif[i] + res[i]
				}
			} else {
				if (abs(dif[i] - res[i]) < dif[i]) {
					dif[i] <- dif[i] - res[i]
				}
			}
		}
		e <- as.vector(ext(x))
		e["xmin"] <- e["xmin"] + dif[1]
		e["xmax"] <- e["xmax"] + dif[1]
		e["ymin"] <- e["ymin"] + dif[2]
		e["ymax"] <- e["ymax"] + dif[2]
		ext(x) <- e
		return(x)
	}
)




setMethod("align", signature(x="SpatExtent", y="SpatRaster"),
	function(x, y, snap="near") {
		x@pntr <- y@pntr$align(x@pntr, tolower(snap))
		#messages(x, "align")
		x
	}
)

setMethod("align", signature(x="SpatExtent", y="numeric"),
	function(x, y) {
		x@pntr <- x@pntr$align(y, "")
		x
	}
)


setMethod("intersect", signature(x="SpatRaster", y="SpatRaster"),
	function(x, y) {
		opt <- spatOptions() 
		x@pntr <- x@pntr$intersect(y@pntr, opt)
		messages(x)
	}
)


setMethod("cellSize", signature(x="SpatRaster"),
	function(x, mask=FALSE, lyrs=FALSE, unit="m", transform=TRUE, rcx=100, filename="", ...) {
		opt <- spatOptions(filename, ...)
		if (!lyrs) x <- x[[1]]
		x@pntr <- x@pntr$rst_area(mask, unit, transform, rcx, opt)
		messages(x, "cellSize")
	}
)


setMethod("surfArea", signature(x="SpatRaster"),
	function(x, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$surface_area(opt)
		messages(x, "surfArea")
	}
)


setMethod("atan2", signature(y="SpatRaster", x="SpatRaster"),
	function(y, x) {
		opt <- spatOptions(filename="", overwrite=TRUE)
		y@pntr <- y@pntr$atan2(x@pntr, opt)
		messages(y, "atan2")
	}
)

setMethod("atan_2", signature(y="SpatRaster", x="SpatRaster"),
	function(y, x, filename="", ...) {
		opt <- spatOptions(filename=filename, ...)
		y@pntr <- y@pntr$atan2(x@pntr, opt)
		messages(y, "atan_2")
	}
)



setMethod("boundaries", signature(x="SpatRaster"),
	function(x, classes=FALSE, inner=TRUE, directions=8, falseval=0, ignoreNA=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		type <- ifelse(inner[1], "inner", "outer")
		x@pntr <- x@pntr$boundaries(classes[1], ignoreNA, type, directions[1], falseval[1], opt)
		messages(x, "boundaries")
	}
)


.collapseSources <- function(x) {
	x@pntr <- x@pntr$collapse_sources()
	messages(x, "tighten")
}

setMethod("deepcopy", signature("SpatRaster"),
	function(x) {
		x@pntr <- x@pntr$deepcopy()
		x
	}
)



setMethod("split", signature(x="SpatRaster"),
	function(x, f) {
		stopifnot(length(f) == nlyr(x))
		stopifnot(!any(is.na(f)))
		u <- unique(f)
		lapply(u, function(i) x[[f==i]])
	}
)


setMethod("add<-", signature("SpatRaster", "SpatRaster"),
	function(x, value) {
		if (x@pntr$same(value@pntr)) {
			x@pntr <- x@pntr$deepcopy()
		}
		opt <- spatOptions()
		x@pntr$addSource(value@pntr, FALSE, opt)
		messages(x, "add")
	}
)

setMethod("tighten", signature("SpatRaster"),
	function(x) {
		x@pntr <- x@pntr$collapse_sources()
		messages(x, "tighten")
	}
)

setMethod("tighten", signature("SpatRasterDataset"),
	function(x) {
		y <- new("SpatRaster")
		y@pntr <- x@pntr$collapse()
		messages(y, "tighten")
	}
)


#setMethod("c", signature(x="SpatRaster"),
#	function(x, ...) {
#		s <- sds(list(x, ...))
#		x@pntr <- s@pntr$collapse()
#		x <- messages(x, "c")
#		try( x@pntr <- x@pntr$collapse_sources() )
#		messages(x, "c")
#	}
#)



#cbind.SpatVector <- function(x, y, ...) {
#	if (inherits(y, "SpatVector")) {
#		y <- y@pntr$df
#	} else {
#		stopifnot(inherits(y, "data.frame"))
#		y <- terra:::.makeSpatDF(y)
#	}
#	x@pntr <- x@pntr$cbind(y)
#	messages(x, "cbind")
#}

cbind.SpatVector <- function(x, y, ...) {
	dots <- list(y, ...)
	for (y in dots) {
		if (inherits(y, "SpatVector")) {
			y <- y@pntr$df
		} else {
			# stopifnot(inherits(y, "data.frame"))
			y <- as.data.frame(y)
			y <- .makeSpatDF(y)
		}
		x@pntr <- x@pntr$cbind(y)
		x <- messages(x, "cbind")
	}
	x
}

rbind.SpatVector <- function(x, y, ...) {
	skipped <- FALSE
	if (missing(y) || is.null(y)) return(x)
	stopifnot(inherits(y, "SpatVector"))
	s <- svc(x, y, ...)
	x@pntr <- s@pntr$append()
	messages(x, "rbind")

#	dots <- list(...)
#	if (is.null(dots)) {
#		x@pntr <- x@pntr$rbind(y@pntr, FALSE)
#	} else {

	#if (!is.null(dots)) {
	#	for (y in dots) {
	#		stopifnot(inherits(y, "SpatVector"))
	#		x@pntr <- x@pntr$rbind(y@pntr, FALSE)
	#		x <- messages(x, "rbind")
	#	}
	#}
	#x
}


# this way names of named arguments are used
setMethod("c", signature(x="SpatRaster"),
	function(x, ..., warn=TRUE) {
		if (missing(x)) {
			rast(list(...), warn=warn)
		} else {
			rast(list(x, ...), warn=warn)
		}
	}
)


setMethod("rep", signature(x="SpatRaster"),
	function(x, ...) {
		i <- rep(1:nlyr(x), ...)
		x[[i]]
	}
)


setMethod("clamp", signature(x="SpatRaster"),
	function(x, lower=-Inf, upper=Inf, values=TRUE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		rlow <- inherits(lower, "SpatRaster")
		rupp <- inherits(upper, "SpatRaster")
		r <- rast()
		if (rlow & rupp) {
			x@pntr <- x@pntr$clamp_raster(lower@pntr, upper@pntr, NA, NA, values[1], opt)
		} else if (rlow) {
			if (any(is.na(upper))) error("clamp", "upper limit cannot be NA")
			x@pntr <- x@pntr$clamp_raster(lower@pntr, r@pntr, NA, upper, values[1], opt)
		} else if (rupp) {
			if (any(is.na(lower))) error("clamp", "lower limit cannot be NA")
			x@pntr <- x@pntr$clamp_raster(r@pntr, upper@pntr, lower, NA, values[1], opt)
		} else {
			if (any(is.na(lower))) error("clamp", "lower limit cannot be NA")
			if (any(is.na(upper))) error("clamp", "upper limit cannot be NA")
			x@pntr <- x@pntr$clamp_raster(r@pntr, r@pntr, lower, upper, values[1], opt)
			#x@pntr <- x@pntr$clamp(lower, upper, values[1], opt)
		}
		messages(x, "clamp")
	}
)



setMethod("clamp_ts", signature(x="SpatRaster"),
	function(x, min=FALSE, max=TRUE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$clamp_ts(min, max, opt)
		messages(x, "clamp_ts")
	}
)

setMethod("clamp", signature(x="numeric"),
function(x, lower=-Inf, upper=Inf, values=TRUE, ...) {
	stopifnot(lower <= upper)
	if (values) {
		x[x < lower] <- lower
		x[x > upper] <- upper
	} else {
		x[x < lower] <- NA
		x[x > upper] <- NA
	}
	x
}
)

setMethod("classify", signature(x="SpatRaster"),
function(x, rcl, include.lowest=FALSE, right=TRUE, others=NULL, brackets=TRUE, filename="", ...) {

	bylayer = FALSE

	if (is.data.frame(rcl)) {
		rcl <- as.matrix(rcl)
	}

	if (NCOL(rcl) == 2) {
		if (is.null(others)) {
			othersValue <- NA_real_
			useOthers <- FALSE
		} else {
			othersValue <- as.numeric(others[1])
			useOthers <- TRUE
		}
		opt <- spatOptions(filename, ...)
		from_vec <- as.numeric(rcl[,1])
		to_vec <- as.numeric(rcl[,2])
		x@pntr <- x@pntr$lookup_classify(from_vec, to_vec, useOthers, othersValue, opt)
		messages(x, "classify")
		return(x)
	}

	right <- ifelse(is.na(right), 2, ifelse(isTRUE(right), 1, 0))
	include.lowest <- as.logical(include.lowest[1])

	opt <- spatOptions(filename, ...)
	if (is.null(others)) {
		others <- FALSE
		othersValue <- 0
	} else {
		othersValue <- others[1]
		others <- TRUE
	}
	keepcats <- FALSE
    x@pntr <- x@pntr$classify(as.vector(rcl), NCOL(rcl), right, include.lowest, others, othersValue, bylayer[1], brackets[1], keepcats, opt)
	messages(x, "classify")
}
)

setMethod("subst", signature(x="SpatRaster"),
function(x, from, to, others=NULL, raw=FALSE, filename="", ...) {
	opt <- spatOptions(filename, ...)

	if (inherits(from, "data.frame")) {
		from <- as.matrix(from)
	}
	if (inherits(to, "data.frame")) {
		to <- as.matrix(to)
	}
	tom <- inherits(to, "matrix")
	frm <- inherits(from, "matrix")
	if (tom && frm) {
		error("subst", "either 'to' or 'from' can be a matrix, not both")
	}

	if (NROW(from) < NROW(to)) {
		error("subst", "from is shorter than to")
	}
	fromc <- inherits(from[1], "character")
	toc <- inherits(to[1], "character")
		if (raw && fromc) {
			error("subst", "if 'raw=TRUE', 'from' cannot have character values")
		}

		if (!any(is.factor(x)) && !tom && !frm && !fromc && !toc && !is.factor(to) && !raw) {
			if (is.null(others)) {
				othersValue <- NA_real_
				useOthers <- FALSE
			} else {
				othersValue <- as.numeric(others[1])
				useOthers <- TRUE
			}
			from_vec <- as.numeric(from)
			to_vec <- as.numeric(to)
			x@pntr <- x@pntr$lookup_subst(from_vec, to_vec, useOthers, othersValue, opt)
			messages(x, "subst")
			return(x)
		}

		keepcats <- FALSE
	if (any(is.factor(x))) {
		if (nlyr(x) > 1) {
			error("subst", "you can only use 'subst' with categorical layers if x has a single layer")
		}
		if (inherits(to, "matrix")) {
			if (ncol(to) > 1) {
				warn("subst", "only the first column of 'to' is used with factors")
			}
			to <- as.vector(to[,1])
		}
		levs <- cats(x)[[1]]
		active <- max(1, activeCat(x, 1))
		if (!raw) {
			if (is.factor(to)) to <- as.character(to)
			from <- levs[,1][match(from, levs[,active+1])]
			if (all(is.na(from))) {
				warn("subst", "all 'from' values are missing, returning a copy of 'x'")
				return(deepcopy(x))
			}
		}
		i <- is.na(from)
		if (any(i)) {
			to <- rep_len(to, length(from))
			from <- from[!i]
			to <- to[!i]
		}
		if (!raw) {
			toto <- levs[,1][match(to, levs[,active+1])]
			newlevs <- unique(to[is.na(toto) & !is.na(to)])
			if (length(newlevs) > 0) { # add new levels
				m <- levs[rep(NA_integer_, length(newlevs)), , drop=FALSE]
				m[,1] <- max(levs[,1]) + 1:length(newlevs)
				m[,active+1] <- newlevs
				levs <- rbind(levs, m)
				rownames(levs) <- NULL
				to <- levs[,1][match(to, levs[,active+1])]
				x <- categories(x, 1, levs, active=active)
			} else {
				to <- toto
			}
		}
		keepcats <- TRUE
	} else {
		if (fromc) {
			error("subst", "from has character values but x is not categorical")
		}
		if (!tom) {
			if (toc) {
				to <- as.factor(to)
				levels(x) <- data.frame(ID=1:length(levels(to)), value=levels(to))
				keepcats <- TRUE
			} else if (is.factor(to)) {
				levels(x) <- data.frame(ID=1:length(levels(to)), value=levels(to))
				keepcats <- TRUE			
			}
		}
	}
	
	if (is.null(others)) {
		setothers <- FALSE
		others <- NA
	} else {
		setothers <- TRUE
		others <- others[1]
	}
	
	if (tom) {
		nms <- colnames(to)
		if (!is.null(nms)) 	opt$names = nms
		x@pntr <- x@pntr$replaceValues(from, to, ncol(to), setothers, others, keepcats, opt)
	} else if (frm) {
		x@pntr <- x@pntr$replaceValues(as.vector(t(from)), to, -ncol(from), setothers, others, keepcats, opt)
	} else {
		x@pntr <- x@pntr$replaceValues(from, to, 0, setothers, others, keepcats, opt)
	}
	messages(x, "subst")
}
)


.getExt <- function(y, method="crop") {
	if (!inherits(y, "SpatExtent")) {
		e <- try(ext(y), silent=TRUE)
		if (inherits(e, "try-error")) {
			e <- try(ext(vect(y)), silent=TRUE)
			if (inherits(e, "try-error")) {
				error(method, "cannot get a SpatExtent from y")
			}
		}
		y <- e
	}
	y
}


setMethod("crop", signature(x="SpatRaster", y="ANY"),
	function(x, y, snap="near", mask=FALSE, touches=TRUE, extend=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		if (mask) {
			if (inherits(y, "SpatVector")) {
				x@pntr <- x@pntr$crop_mask(y@pntr, snap[1], touches[1], extend[1], opt)
			} else if (inherits(y, "sf")) {
				y <- vect(y)
				x@pntr <- x@pntr$crop_mask(y@pntr, snap[1], touches[1], extend[1], opt)
			} else if (inherits(y, "SpatRaster")) {
				mopt <- spatOptions(filename="", ...)
				e <- ext(y)
				x@pntr <- x@pntr$crop(e@pntr, snap[1], extend[1], mopt)
				x <- messages(x, "crop")
				if (compareGeom(x, y, lyrs=FALSE, crs=FALSE, warncrs=FALSE, ext=TRUE, rowcol=TRUE, res=FALSE, stopOnError=FALSE, messages=FALSE)) {
					return(mask(x, y, filename=filename, ...))
				} else {
					warn("crop", "cannot mask with a raster that is not aligned to x")
					# should check earlier if masking will be possible to avoid writing to disk twice.
					if (filename != "") {
						x <- writeRaster(x, filename, ...)
					}
					return(x)
				}
			} else {
				y <- .getExt(y, method="crop")
				warn("crop", paste("mask=TRUE is ignored for", class(y)[1], "objects"))
				x@pntr <- x@pntr$crop(y@pntr, snap[1], extend[1], opt)
			}
		} else {
			y <- .getExt(y, method="crop")
			x@pntr <- x@pntr$crop(y@pntr, snap[1], extend[1], opt)
		}
		messages(x, "crop")
	}
)


setMethod("crop", signature(x="SpatRasterDataset", y="ANY"),
	function(x, y, snap="near", extend=FALSE) {
		opt <- spatOptions()
		y <- .getExt(y, method="crop")
		x@pntr <- x@pntr$crop(y@pntr, snap[1], extend[1], opt)
		messages(x, "crop")
	}
)

setMethod("crop", signature(x="SpatRasterCollection", y="ANY"),
	function(x, y, snap="near", extend=FALSE) {
		y <- .getExt(y, method="crop")
		opt <- spatOptions()
		x@pntr <- x@pntr$crop(y@pntr, snap[1], extend[1], double(), opt)
		messages(x, "crop")
	}
)


setMethod("selectRange", signature(x="SpatRaster"),
	function(x, y, z=1, repint=0, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$selRange(y@pntr, z, repint, opt)
		messages(x, "selectRange")
	}
)

setMethod("cover", signature(x="SpatRaster", y="SpatRaster"),
	function(x, y, values=NA, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$cover(y@pntr, values, opt)
		messages(x, "cover")
	}
)

setMethod("cover", signature(x="SpatRaster", y="missing"),
	function(x, y, values=NA, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$cover_self(values, opt)
		messages(x, "cover")
	}
)


setMethod("diff", signature(x="SpatRaster"),
	function(x, lag=1, filename="", ...) {
		n <- nlyr(x)
		lag <- round(lag)
		if ((lag < 1) | (lag >= n)) {
			error("diff", "lag must be > 0 and < nlyr(x)")
		}
		y <- x[[-((n-lag+1):n)]]
		x <- x[[-(1:lag)]]
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$arith_rast(y@pntr, "-", FALSE, opt)
		messages(x, "diff")
	}
)


setMethod("disagg", signature(x="SpatRaster"),
	function(x, fact, method="near", filename="", ...) {
		method <- match.arg(tolower(method), c("near", "bilinear"))
		if (method == "bilinear") {
			y <- disagg(rast(x), fact)
			r <- resample(x, y, "bilinear", filename=filename, ...)
			return(r)
		}
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$disaggregate(fact, opt)
		messages(x, "disagg")
	}
)


setMethod("flip", signature(x="SpatRaster"),
	function(x, direction="vertical", filename="", ...) {
		d <- match.arg(direction, c("vertical", "horizontal"))
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$flip(d == "vertical", opt)
		messages(x, "flip")
	}
)



setMethod("mask", signature(x="SpatRaster", mask="SpatRaster"),
	function(x, mask, inverse=FALSE, maskvalues=NA, updatevalue=NA, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$mask_raster(mask@pntr, inverse[1], maskvalues, updatevalue[1], opt)
		messages(x, "mask")
	}
)

setMethod("mask", signature(x="SpatRaster", mask="SpatVector"),
	function(x, mask, inverse=FALSE, updatevalue=NA, touches=TRUE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$mask_vector(mask@pntr, inverse[1], updatevalue[1], touches[1], opt)
		messages(x, "mask")
	}
)

setMethod("mask", signature(x="SpatRaster", mask="SpatExtent"),
	function(x, mask, inverse=FALSE, updatevalue=NA, touches=TRUE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		mask <- vect(mask, crs=crs(x))
		x@pntr <- x@pntr$mask_vector(mask@pntr, inverse[1], updatevalue[1], touches[1], opt)
		messages(x, "mask")
	}
)


setMethod("mask", signature(x="SpatRaster", mask="sf"),
   function(x, mask, inverse=FALSE, updatevalue=NA, touches=TRUE, filename="", ...) {
		mask <- vect(mask)
		mask(x, mask, inverse=inverse, updatevalue=updatevalue, touches=touches, filename=filename, ...)
	}
)

setMethod("project", signature(x="SpatRaster"),
	function(x, y, method, mask=FALSE, align_only=FALSE, res=NULL, origin=NULL, threads=FALSE, use_gdal=TRUE, by_util=FALSE, pipeline="", warpOpts=NULL, transOpts=NULL, filename="", ...)  {

		xscale=0
		yscale=0
		
		if (missing(method)) {
			if (is.factor(x)[1] || isTRUE(x@pntr$rgb)) {
				method <- "near"
			} else {
				method <- "bilinear"
			}
		} else {
			method <- .makeTextFun(method)
			if (!inherits(method, "character")) {
				error("project", "not a valid method argument")
			}
			method <- match.arg(tolower(method[1]), c("near", "bilinear", "cubic", "cubicspline", "lanczos", "mean", "average", "sum", "mode", "min", "q1", "median", "q3", "max", "rms"))
			method[method == "mean"] <- "average"
		}

		opt <- spatOptions(filename, threads=threads, ...)

		norm_opts <- function(v) {
			if (is.null(v)) return(""[0])
			v <- trimws(v)
			v[nzchar(v)]
		}
		warpOpts <- norm_opts(warpOpts)
		transOpts <- norm_opts(transOpts)

		if (is.list(pipeline)) {
			px <- attr(pipeline, "from")			
			py <- attr(pipeline, "to")
			if ((!is.null(px)) && crs(px) != crs(x)) {
				warn("project", "pipeline input crs does not match (crs(x))")			
			}

			pipeline <- pipeline$definition 
			if (missing(y)) {
				y <- py
			} else {
				if ((!is.null(py)) && (crs(py) != crs(y))) {
					warn("project", "pipeline output crs does not match (crs(y))")
				}
			}
		} else if (!inherits(pipeline, "character")) {
			error("project", "pipeline should be data.frame, list, or character value")
		}
		if (length(pipeline) != 1) {
			error("project", "privode a single pipeline")
		}

		if (missing(y)) {
			error("project", "y (SpatRaster or output crs) cannot be missing")
		}
		if (inherits(y, "numeric")) {
			error("project", "argument y cannot be a number. For EPSG codes use format 'epsg:1234'")			
		}

		# AREA_OF_INTEREST from template y (lon/lat), unless already in transOpts
		has_aoi <- any(grepl("^AREA_OF_INTEREST", transOpts, ignore.case=TRUE))
		if (!has_aoi && inherits(y, "SpatRaster") && (crs(y) != "")) {
			e <- ext(y)
			if (!isTRUE(is.lonlat(y, perhaps=FALSE, warn=FALSE))) {
				e <- try(project(e, from=crs(y), to="OGC:CRS84"), silent=TRUE)
			}
			if (!inherits(e, "try-error")) {
				v <- as.vector(e) # xmin, xmax, ymin, ymax
				transOpts <- c(transOpts,
					paste0("AREA_OF_INTEREST=", paste(c(v[1], v[3], v[2], v[4]), collapse=",")))
			}
		}

		if (inherits(y, "SpatRaster")) {
			if (use_gdal) {
				if (by_util) {
					x@pntr <- x@pntr$warp_by_util(y@pntr, "", method, mask[1], align_only[1], FALSE, pipeline, xscale, yscale, warpOpts, transOpts, opt)
				} else {
					x@pntr <- x@pntr$warp(y@pntr, "", method, mask[1], align_only[1], FALSE, pipeline, xscale, yscale, warpOpts, transOpts, opt)
				}
			} else {
				if (align_only) {
					y <- project(rast(x), y, align_only=TRUE)
				}
				x@pntr <- x@pntr$resample(y@pntr, method, mask[1], TRUE, opt)
			}
		} else {
			if (!is.character(y)) {
				y <- as.character(crs(y))
			} else {
				y <- character_crs(y, "project")
			}
			if (!is.null(res) || !is.null(origin)) {
				tmp <- project(rast(x), y)
				if (!is.null(res)) res(tmp) <- res
				if (!is.null(origin)) origin(tmp) <- origin
				return(project(x, tmp, method=method, mask=mask, align_only=align_only, threads=threads, filename=filename, use_gdal=use_gdal, by_util=by_util, pipeline=pipeline, warpOpts=warpOpts, transOpts=transOpts, ...))
			}
			if (use_gdal) {
				if (by_util) {
					x@pntr <- x@pntr$warp_by_util(SpatRaster$new(), y, method, mask, FALSE, FALSE, pipeline, xscale, yscale, warpOpts, transOpts, opt)
				} else {
					x@pntr <- x@pntr$warp(SpatRaster$new(), y, method, mask, FALSE, FALSE, pipeline, xscale, yscale, warpOpts, transOpts, opt)
				}
			} else {
				y <- project(rast(x), y)
				x@pntr <- x@pntr$resample(y@pntr, method, mask[1], TRUE, opt)
			}
		}
		messages(x, "project")
	}
)


warp_scale <- function(x, y, n=21) {
	stopifnot(inherits(x, "SpatRaster"))
	if (!inherits(y, "SpatRaster")) {
		y <- project(rast(x), as.character(y))
	}
	n <- as.integer(n)[1]
	if (is.na(n) || n < 3) n <- 3L
	v <- x@pntr$warp_scale(y@pntr, n)
	messages(x, "warp_scale")
	probs <- c("0%", "25%", "50%", "75%", "100%")
	list(
		xscale = setNames(v[1:5],  probs),
		yscale = setNames(v[6:10], probs)
	)
}


setMethod("project", signature(x="SpatVector"),
	function(x, y, partial=FALSE, pipeline="", transOpts=NULL)  {

		if (is.list(pipeline)) {
			px <- attr(pipeline, "from")			
			py <- attr(pipeline, "to")
			pipeline <- pipeline$definition 
			if (missing(y)) {
				y <- py
				if (is.null(y)) {
					y <- ""
				}
			} else {
				if ((!is.null(py)) && (crs(py) != crs(y))) {
					warn("project", "pipeline output crs does not match (crs(y))")
				}
			}
			if ((!is.null(px)) && (crs(px) != crs(x))) {
				warn("project", "pipeline input crs does not match (crs(x))")			
			}
		} else if (!inherits(pipeline, "character")) {
			error("project", "pipeline should be data.frame, list, or character value")
		}
		if (length(pipeline) != 1) {
			error("project", "privode a single pipeline")
		}
		if (missing(y)) {
			error("project", "y (output crs) cannot be missing")
		}
		if (inherits(y, "numeric")) {
			error("project", "argument y cannot be a number.\nFor EPSG codes use this format 'epsg:1234'")
		}
		if (!is.character(y)) {
			y <- as.character(crs(y))
		} else {
			y <- character_crs(y, "project")
		}

		if (is.null(transOpts)) {
			transOpts <- ""[0]
		} else {
			transOpts <- as.character(transOpts)
			transOpts <- transOpts[nzchar(transOpts)]
		}
		x@pntr <- x@pntr$project(y, partial, pipeline, transOpts)
		messages(x, "project")
	}
)


setMethod("project", signature(x="SpatVectorCollection"),
	function(x, y, partial=FALSE, pipeline="", transOpts=NULL)  {
		if (is.null(pipeline)) pipeline <- ""
		nms <- names(x)
		x <- lapply(as.list(x), function(v) project(v, y, partial=partial, pipeline=pipeline, transOpts=transOpts))
		x <- svc(x)
		names(x) <- nms
		x
	}
)



setMethod("project", signature(x="SpatExtent"),
	function(x, from, to)  {
		if (missing(from)) error("project", "'from' cannot be missing")
		if (missing(to)) error("project", "'to' cannot be missing")
		x <- as.polygons(x, crs=from)
		x <- densify(x, 10000)
		ext(project(x, to))
	}
)

setMethod("project", signature(x="matrix"),
    function(x, from, to)  {
        if (ncol(x) != 2) {
			error("project", "x must have two columns")
		}
        if (missing(from)) {
			error("project", "'from' cannot be missing")
		}
        if (missing(to)) {
			error("project", "'to' cannot be missing")
		}
        if (!is.character(from)) {
           from <- as.character(crs(from))
        }
        if (!is.character(to)) {
           to <- as.character(crs(to))
        }
		#v <- vect(x, type="line", crs=from)
        #v@pntr <- v@pntr$project(to)
        v <- vect()
		xy <- v@pntr$project_xy(x[,1], x[,2], from, to)
		messages(v, "project")
		matrix(xy, ncol=2)
    }
)


setMethod("quantile", signature(x="SpatRaster"),
	function(x, probs=seq(0, 1, 0.25), na.rm=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$quantile(probs, na.rm[1], opt)
		messages(x, "quantile")
	}
)


setMethod("quantile", signature(x="SpatVector"),
	function(x, probs=seq(0, 1, 0.25), ...) {
		x <- values(x)
		i <- sapply(x, is.numeric)
		if (!any(i)) error("quantile", "no numeric variables")
		x <- x[, i, drop=FALSE]
		apply(x, 2, function(i) quantile(i, probs=probs, ...))
	}
)


setMethod("rectify", signature(x="SpatRaster"),
	function(x, method="bilinear", aoi=NULL, snap=TRUE, threads=FALSE, filename="", ...) {
		opt <- spatOptions(filename, threads=threads, ...)
		if (!is.null(aoi)) {
			if (inherits(aoi, "SpatExtent")) {
				aoi <- rast(aoi)
				useaoi <- 1
			} else if (inherits(aoi, "SpatRaster")) {
				aoi <- rast(aoi)
				useaoi <- 2
			} else {
				error("rectify", "ext must be a SpatExtent or SpatRaster")
			}
		} else {
			aoi <- rast()
			useaoi <- 0
		}
		snap <- as.logical(snap)
		x@pntr <- x@pntr$rectify(method, aoi@pntr, useaoi, snap, opt)
		messages(x, "rectify")
	}
)


resample_method <- function(x, method) {
	if (missing(method)) {
		if (is.factor(x)[1] || isTRUE(x@pntr$rgb)) {
			method <- "near"
		} else {
			method <- "bilinear"
		}
	} else {
		mts <- c("near", "bilinear", "cubic", "cubicspline", "lanczos", "mean", "sum", "modal", "min", "q1", "median", "q3", "max", "rms")
		if (!inherits(method, "character")) {
			method <- .makeTextFun(method)
			if (!inherits(method, "character")) {
				error("resample", paste("Not a valid method. Use one of:", paste(mts, collapse=", ")))
			}
		}
		method <- match.arg(tolower(method[1]), c(mts, "average", "mode"))
		method[method == "mean"] <- "average"
		method[method == "modal"] <- "mode"
	}
	method
}
	

setMethod("resample", signature(x="SpatRaster", y="numeric"),
	function(x, y, method, threads=FALSE, by_util=FALSE, filename="", ...)  {

		stopifnot(all(y > 0))
		stopifnot(length(y) <= 2)
		fact <- rep_len(y, 2)
		r <- rast(x)
		res(r) <- res(r) * fact
		r <- crop(extend(r, c(0,1,0,1)), ext(x), snap="out") 
		if (!hasValues(x)) { 
			return(r)
		}	
		method <- resample_method(x, method)
		resample(x, r, method, threads=threads, by_util=by_util, filename=filename, ...)
	}
)


setMethod("resample", signature(x="SpatRaster", y="SpatRaster"),
	function(x, y, method, threads=FALSE, by_util=FALSE, filename="", ...)  {

		method <- resample_method(x, method)
		xcrs = crs(x)
		ycrs = crs(y)
		if (xcrs != ycrs) {
			if (xcrs == "") {
				crs(x) <- ycrs
			} else if (ycrs == "") {
				crs(y) <- xcrs
			} else if (!same.crs(xcrs, ycrs)) {
				warn("resample", "the input and target CRS differ. Use project() to transform between coordinate reference systems")
			}
		}
		opt <- spatOptions(filename, threads=threads, ...)

		if (by_util) {
			x@pntr <- x@pntr$warp_by_util(y@pntr, "", method, FALSE, FALSE, TRUE, "", 0, 0, ""[0], ""[0], opt)
		} else {
			x@pntr <- x@pntr$warp(y@pntr, "", method, FALSE, FALSE, TRUE, "", 0, 0, ""[0], ""[0], opt)
		}
		messages(x, "resample")
	}
)



setMethod("impose", signature(x="SpatRasterCollection"),
	function(x, y, filename="", ...)  {
		stopifnot(inherits(y, "SpatRaster"))
		opt <- spatOptions(filename, ...)
		r <- rast()
		r@pntr <- x@pntr$morph(y@pntr, opt)
		messages(r, "impose")
	}
)



setMethod("rev", signature(x="SpatRaster"),
	function(x) {
		opt <- spatOptions("", FALSE, list())
		x@pntr <- x@pntr$reverse(opt)
		messages(x, "rev")
	}
)

setMethod("rotate", signature(x="SpatRaster"),
	function(x, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$rotate(TRUE, opt)
		messages(x, "rotate")
	}
)

setMethod("rotate", signature(x="SpatVector"),
	function(x, longitude=0, split=TRUE, left=TRUE, normalize=FALSE) {
		# points cannot be split
		if (split && (geomtype(x) != "points")) {
			e <- ext(x)
			if ((longitude <= e$xmin) || (longitude >= e$xmax)) {
				# all geometries are on the same side
				if (left && (longitude <= e$xmin)) {
					x <- shift(x, -360)
				} else if ((!left) && (longitude >= e$xmax)) {
					x <- shift(x, 360)
				}
				if (normalize) {
					x <- normalize.longitude(x)
				}
				return(x)
			}
			e <- as.vector(floor(e) + 1)
			ew <- ext(c(e[1], longitude, e[3:4]))
			ee <- ext(c(longitude, e[2:4]))
			x$unique_id_for_aggregation <- 1:nrow(x)
			xcrs <- crs(x)
			crs(x) <- NULL  # avoid wrapping
			xw <- crop(x, ew)
			xe <- crop(x, ee)
			if (left) {
				xe <- shift(xe, -360)
			} else {
				xw <- shift(xw, 360)
			}
			out <- rbind(xe, xw)
			if (nrow(out) > nrow(x)) {
				out <- aggregate(out, "unique_id_for_aggregation", id=F)
				i <- match(out$unique_id_for_aggregation, x$unique_id_for_aggregation)
				values(out) <- values(x)[i,,drop=FALSE]
			} 
			# back to the original order
			x <- out[order(out$unique_id_for_aggregation), ]
			x$unique_id_for_aggregation <- NULL
			crs(x) <- xcrs
		} else {
			x@pntr <- x@pntr$rotate_longitude(longitude, left)
			x <- messages(x, "rotate")
		}
		if (normalize) {
			x <- normalize.longitude(x)
		}
		x
	}
)

setMethod("segregate", signature(x="SpatRaster"),
	function(x, classes=NULL, keep=FALSE, other=0, round=FALSE, digits=0, filename="", ...) {
		opt <- spatOptions(filename, ...)
		if (is.null(classes)) classes <- 1[0]
		x@pntr <- x@pntr$separate(classes, keep[1], other[1], round[1], digits[1], opt)
		messages(x, "segregate")
	}
)


.extent_center <- function(x) {
	e <- as.vector(ext(x))
	c(mean(e[1:2]), mean(e[3:4]))
}


.shift_from_to <- function(x, to) {
	from <- .extent_center(x)
	if (is.numeric(to)) {
		to <- as.vector(to)
		n <- length(to)
		if (n == 2) {
			dx <- if (is.na(to[1])) 0 else to[1] - from[1]
			dy <- if (is.na(to[2])) 0 else to[2] - from[2]
			return(c(dx, dy))
		}
		if (n != 4) {
			error("shift", "'to' must be two coordinates (x, y), or a SpatExtent (or an object that has an extent)")
		}
	}
	e <- try(ext(to), silent=TRUE)
	if (inherits(e, "try-error")) {
		error("shift", "'to' must be a SpatExtent (or an object that has an extent), or two coordinates (x, y)")
	}
	toxy <- .extent_center(e)
	c(toxy[1] - from[1], toxy[2] - from[2])
}


setMethod("shift", signature(x="SpatRaster"),
	function(x, dx=0, dy=0, filename="", to, ...) {
		if (!missing(to)) {
			if (!missing(dx) || !missing(dy)) {
				error("shift", "cannot use both 'to' and 'dx'/'dy'")
			}
			d <- .shift_from_to(x, to)
			dx <- d[1]
			dy <- d[2]
		}
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$shift(dx, dy, opt)
		messages(x, "shift")
	}
)


setMethod("shift", signature(x="SpatExtent"),
	function(x, dx=0, dy=0, to) {
		if (!missing(to)) {
			if (!missing(dx) || !missing(dy)) {
				error("shift", "cannot use both 'to' and 'dx'/'dy'")
			}
			d <- .shift_from_to(x, to)
			dx <- d[1]
			dy <- d[2]
		}
		s <- c(dx[1], dx[1], dy[1], dy[1])
		ext(as.vector(x) + s)
	}
)


setMethod("shift", signature(x="SpatVector"),
	function(x, dx=0, dy=0, to) {
		if (!missing(to)) {
			if (!missing(dx) || !missing(dy)) {
				error("shift", "cannot use both 'to' and 'dx'/'dy'")
			}
			d <- .shift_from_to(x, to)
			dx <- d[1]
			dy <- d[2]
		}
		x@pntr <- x@pntr$shift(dx, dy)
		messages(x, "shift")
	}
)

setMethod("rescale", signature(x="SpatRaster"),
	function(x, fx=0.5, fy=fx, x0, y0) {
		stopifnot(fx > 0)
		stopifnot(fy > 0)
		e <- as.vector(ext(x))
		if (missing(x0)) {
			x0 <- mean(e[1:2])
		}
		if (missing(y0)) {
			y0 <- mean(e[3:4])
		}
		ex = x0 + fx * (e[1:2] - x0);
		ey = y0 + fy * (e[3:4] - y0);
		x@pntr <- x@pntr$deepcopy()
		ext(x) <- ext(c(ex, ey))
		messages(x, "rescale")
	}
)

setMethod("rescale", signature(x="SpatVector"),
	function(x, fx=0.5, fy=fx, x0, y0) {
		stopifnot(fx > 0)
		stopifnot(fy > 0)
		e <- as.vector(ext(x))
		if (missing(x0)) {
			x0 <- mean(e[1:2])
		}
		if (missing(y0)) {
			y0 <- mean(e[3:4])
		}
		x@pntr <- x@pntr$rescale(fx, fy, x0[1], y0[1])
		messages(x, "rescale")
	}
)

setMethod("scale_linear", signature(x="SpatRaster"),
	function(x, min=0, max=1, filename="", ...) {
		opt <- spatOptions(filename=filename, ...)
		x@pntr <- x@pntr$scale_linear(min, max, opt)
		messages(x, "scale_linear")
	}
)

setMethod("scale", signature(x="SpatRaster"),
	function(x, center=TRUE, scale=TRUE) {

		opt <- spatOptions()

		if (is.logical(center)) {
			docenter = center[1];
			center = 1[0]
		} else {
			docenter = TRUE
		}
		if (is.logical(scale)) {
			doscale = scale[1]
			scale = 1[0]
		} else {
			doscale = TRUE;
		}
		x@pntr <- x@pntr$scale(center, docenter, scale, doscale, opt)
		x <- messages(x, "scale")
		v <- x@pntr$get_misc()
		if (docenter) {
			n <- if (length(center) == 0) nlyr(x) else length(center)
			attr(x, "scaled:center") <- v[seq_len(n)]
			v <- v[-seq_len(n)]
		}
		if (doscale) {
			attr(x, "scaled:scale") <- v
		}
		x
	}
)



setMethod("stretch", signature(x="SpatRaster"),
	function(x, minv=0, maxv=255, minq=0, maxq=1, smin=NA, smax=NA, histeq=FALSE, scale=1, maxcell=500000, bylayer=TRUE, filename="", ...) {
		if (histeq) {
			nms <- names(x)
			wopt <- list(...)
			if (!is.null(wopt$wopt)) {
				wopt <- c(wopt[names(wopt) != "wopt"], wopt$wopt)
			}
			overwrite <- isTRUE(wopt$overwrite)
			wopt$overwrite <- NULL
			if (is.null(wopt$names)) {
				wopt$names <- nms
			}

			if (bylayer) {	
				if (nlyr(x) > 1) {
					x <- lapply(1:nlyr(x), function(i) stretch(x[[i]], histeq=TRUE, scale=scale, maxcell=maxcell, bylayer=TRUE))
					x <- rast(x)
					names(x) <- nms 
					if (filename != "") {
						x <- writeRaster(x, filename=filename, ...)
					}
					return(x)
				}
				scale <- scale[1]
				if (scale == 1) {
					ecdfun <- stats::ecdf(na.omit(spatSample(x, maxcell, "regular")[,1]))
				} else {
					ecdfun <- function(y) {
						f <- stats::ecdf(na.omit(spatSample(x, maxcell, "regular")[,1]))
						f(y) * scale
					}
				}
				app(x, ecdfun, filename=filename, overwrite=overwrite, wopt=wopt)
			} else {
				scale <- scale[1]
				ecdfun <- stats::ecdf(na.omit(unlist(spatSample(x, maxcell, "regular"))))
				if (scale == 1) {
					app(x, ecdfun, filename=filename, overwrite=overwrite, wopt=wopt)
				} else {
					out <- app(x, ecdfun) * scale
					names(out) <- nms
					if (filename != "") {
						out <- writeRaster(out, filename=filename, ...)
					}
					out
				}
			}
		} else {
			opt <- spatOptions(filename, ...)
			x@pntr <- x@pntr$stretch(minv, maxv, minq, maxq, smin, smax, bylayer, maxcell, opt)
			messages(x, "stretch")
		}
	}
)



setMethod("summary", signature(object="SpatRaster"),
	function(object, size=100000, warn=TRUE, ...)  {
		if (!hasValues(object)) {
			warn("summary", "SpatRaster has no values")
			return(invisible())
		}
		if (warn && (ncell(object) > size)) {
			warn("summary", "used a sample")
		}
		s <- spatSample(object, size, method="regular", warn=FALSE)
		summary(s, ...)
	}
)


setMethod("summary", signature(object="SpatVector"),
	function(object, ...)  {
		summary(as.data.frame(object), ...)
	}
)


setMethod("t", signature(x="SpatRaster"),
	function(x) {
		opt <- spatOptions()
		x@pntr <- x@pntr$transpose(opt)
		messages(x, "t")
	}
)

setMethod("t", signature(x="SpatVector"),
	function(x) {
		x@pntr <- x@pntr$transpose()
		messages(x, "t")
	}
)


setMethod("terrain", signature(x="SpatRaster"),
	function(x, v="slope", neighbors=8, unit="degrees", filename="", ...) {
		unit <- match.arg(unit, c("degrees", "radians"))
		opt <- spatOptions(filename, ...)
		seed <- ifelse("flowdir" %in% v, .seed(), 0)
		x@pntr <- x@pntr$terrain(v, neighbors[1], unit=="degrees", seed, opt)
		messages(x, "terrain")
	}
)


setMethod("viewshed", signature(x="SpatRaster"),
	function(x, loc, observer=1.80, target=0, curvcoef=6/7, output="yes/no", filename="", ...) {
		opt <- spatOptions(filename, ...)
		z <- rast()
		if (length(loc) == 1) {
			loc <- xyFromCell(x, loc)
		}
		outops <- c("yes/no", "sea", "land")
		output <- match.arg(tolower(output), outops)
		output <- match(output, outops)
		z@pntr <- x@pntr$view(c(loc[1:2], observer[1], target[1]), c(1,0,2,3), curvcoef, 2, 0, output, opt)
		messages(z, "viewshed")
	}
)

setMethod("sieve", signature(x="SpatRaster"),
	function(x, threshold, directions=8, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$sieve(threshold[1], directions[1], opt)
		messages(x, "sieve")
	}
)


setMethod("trim", signature(x="SpatRaster"),
	function(x, padding=0, value=NA, filename="", ...) {
		opt <- spatOptions(filename, ...)
		padding <- round(padding[1])
		if (padding < 0) {
			error("trim", "padding must be a non-negative integer")
		}
		x@pntr <- x@pntr$trim(value[1], padding, opt)
		messages(x, "trim")
	}
)

setMethod("trans", signature(x="SpatRaster"),
	function(x, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$transpose(opt)
		messages(x, "trans")
	}
)


setMethod("unique", signature(x="SpatRaster", incomparables="ANY"),
	function(x, incomparables=FALSE, digits=NA, na.rm=TRUE, as.raster=FALSE) {

		opt <- spatOptions()

		if (as.raster) {
			if (nlyr(x) == 1) return(x)
			incomparables = FALSE
		}
		
		u <- x@pntr$unique(incomparables, digits, na.rm[1], opt)

		if (!as.raster) {
			u <- get_labels(x, u)
		}
		
		if (!incomparables) {
			#if (!length(u)) return(u)
			u <- do.call(data.frame, u)
			colnames(u) <- names(x)
			if (nrow(u) == 0) {
				if (as.raster) {
					return(deepcopy(x))
				} else {
					return(NULL)
				}
			}
		}

		if ((!incomparables) && (na.rm || as.raster)) {
			i <- rowSums(is.na(u)) < ncol(u)
			u <- u[i, , drop=FALSE]
		}

		if (as.raster) {
			lab <- apply(get_labels(x, u), 1, function(i) paste(i, collapse="_"))
			if (!is.na(digits)) {
				x <- round(x, digits)
			} else {
				levels(x) <- NULL
			}
			uid <- 1:nrow(u)		
			x <- subst(x, u, uid-1)
			set.cats(x, 1, data.frame(ID=uid-1, label=lab, u))
			return(x)
		}
		u
	}
)


setMethod("unique", signature(x="SpatVector", incomparables="ANY"),
	function(x, incomparables=FALSE, geom=TRUE, atts=TRUE, ...) {
		if (geom && atts) {
			u <- unique(as.data.frame(x, geom="WKT"), incomparables=incomparables, ...)
			vect(u, geom="geometry", crs(x))
		} else if (geom) {
			g <- geom(x, hex=TRUE)
			i <- !duplicated(g, ...)
			x[i,]
		} else if (atts) {
			d <- data.frame(x)
			i <- !duplicated(d, ...)
			x[i,]
		} else {
			warn("unique", "geom and atts are both FALSE")
			x
		}
	}
)


setMethod("labels", signature(object="SpatRaster"),
	function(object, ...)  {
		names(object)
	}
)


setMethod("scoff", signature(x="SpatRaster"),
	function(x) {
		out <- x@pntr$getScaleOffset()
		names(out) <- c("scale", "offset")
		do.call(cbind, out)
	}
)

setMethod("scoff<-", signature("SpatRaster"),
	function(x, value) {
		if (is.null(value)) {
			x@pntr <- x@pntr$deepcopy()
			x@pntr$setScaleOffset(1, 0)
		} else {
			if (NCOL(value) != 2) {
				error("scoff<-", "value must be a 2-column matrix")
			}
			x@pntr <- x@pntr$deepcopy()
			value[is.na(value[,1]),1] <- 1
			value[is.na(value[,2]),2] <- 0
			x@pntr$setScaleOffset(value[,1], value[,2])
			x@pntr$setValueType(0)
		}
		messages(x, "scoff<-")
	}
)

setMethod("sort", signature(x="SpatRaster"),
	function (x, decreasing=FALSE, order=FALSE, filename="", ...) {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$sort(decreasing[1], order[1], opt)
		messages(x, "sort")
	}
)


setMethod("sort", signature(x="SpatVector"),
	function (x, v, decreasing=FALSE) {
		if (is.logical(v)) {
			tmp <- v
			v <- decreasing 
			decreasing <- tmp
		}
		if (length(v) > 1) {
			v <- as.data.frame(x)[, v]
			i <- do.call(order, c(unname(as.list(v)), list(decreasing=decreasing)))
		} else {
			i <- order(x[[v]][[1]], decreasing=decreasing)
		}
		x[i, ]
	}
)


setMethod("sort", signature(x="data.frame"),
	function (x, v, decreasing=FALSE) {
		if (is.logical(v)) {
			tmp <- v
			v <- decreasing 
			decreasing <- tmp
		}
		if (length(v) > 1) {
			v <- x[, v]
			i <- do.call(order, c(unname(as.list(v)), list(decreasing=decreasing)))
		} else {
			i <- order(x[[v]], decreasing=decreasing)
		}
		x[i, , drop=FALSE]
	}
)


setMethod("merge", signature(x="SpatVector", y="data.frame"),
	function(x, y, ...) {
		v <- values(x)
		v$unique_nique_ique_que_e <- 1:nrow(v)
		m <- merge(v, y, ...)
		m <- m[order(m$unique_nique_ique_que_e), ]
		x <- x[stats::na.omit(m$unique_nique_ique_que_e), ]
		m$unique_nique_ique_que_e <- NULL
		if (nrow(m) > nrow(x)) {
			error("merge", "using 'all.y=TRUE' is not allowed. Should it be?")
		}
		values(x) <- m
		x
	}
)

setMethod("merge", signature(x="SpatVector", y="SpatVector"),
	function(x, y, ...) {
		merge(x, data.frame(y), ...)
	}
)


setMethod("merge", signature(x="SpatRasterCollection", "missing"),
	function(x, first=TRUE, na.rm=TRUE, algo=1, resample=FALSE, method="", filename="", ...) {
		opt <- spatOptions(filename, ...)
		out <- rast()
		if (is.null(method)) method = ""
		out@pntr <- x@pntr$merge(first[1], na.rm, algo, resample, method, opt)
		if (algo == 3) {
			messages(opt, "merge")
		}
		messages(x, "merge")
		messages(out, "merge")
	}
)

setMethod("merge", signature(x="SpatRaster", y="SpatRaster"),
	function(x, y, ..., first=TRUE, na.rm=TRUE, algo=1, resample=FALSE, method="", filename="", overwrite=FALSE, wopt=list()) {
		rc <- sprc(x, y, ...)
		merge(rc, first=first, na.rm=na.rm, algo=algo, resample=resample, method=method, filename=filename, overwrite=overwrite, wopt=wopt)
	}
)



setMethod("mosaic", signature(x="SpatRasterCollection", "missing"),
	function(x, fun="mean", resample=FALSE, method="", filename="", ...) {
		opt <- spatOptions(filename, ...)
		out <- rast()
		fun <- .makeTextFun(fun, ...)
		if (!inherits(fun, "character")) {
			error("mosaic", "function 'fun' is not valid")
		}
		if (is.null(method)) method = ""
			out@pntr <- x@pntr$mosaic(fun, resample, method, opt)
		messages(out, "mosaic")
	}
)

setMethod("mosaic", signature(x="SpatRaster", y="SpatRaster"),
	function(x, y, ..., fun="mean", resample=FALSE, method="", filename="", overwrite=FALSE, wopt=list()) {
		rc <- sprc(x, y, ...)
		mosaic(rc, fun=fun, resample=resample, method=method, filename=filename, overwrite=overwrite, wopt=wopt)
	}
)



setMethod("tessellate", signature(x="ANY"),
	function(x, size, n, type="hexagon", flat_top=FALSE, align="fit", geo=NULL) {

		type <- match.arg(tolower(type), c("hexagons", "rectangles", "polyhedron"))
		globe <- missing(x)		
		if (globe) {
			e <- ext(-180, 180, -90, 90)
			crs <- "lonlat"		
		} else {
			if (inherits(x, "SpatExtent")) {
				if (isTRUE(geo)) {
					crs <- "lonlat"
				} else if (is.null(geo)) {
					if (is.lonlat(rast(x), perhaps=TRUE, warn=TRUE)) {
						crs <- "lonlat"
					} else {
						crs <- "local"					
					}
				} else {
					crs <- "local"
				}
				e <- x
			} else {
				crs <- try(crs(x), silent=TRUE)
				if (inherits(crs, "try-error")) crs <- ""
				e <- try(ext(x), silent=TRUE)
				if (inherits(e, "try-error")) {
					error("tessellate", "cannot extract a SpatExtent from x")
				}
			}
		}

		if ((type=="polyhedron") && (!missing(n))) {
			if (!isTRUE(n >= 1)) {
				error("tessellate", "n must be >= 1")			
			}
		} else if (missing(size) || length(size) != 1 || !is.finite(size) || size <= 0) {
			error("tessellate", "size must be a single positive number")
		}
		crs <- character_crs(crs, "tessellate")
		if ((crs=="") && isTRUE(geo)) crs <- "lonlat"

		v <- methods::new("SpatVector")
		v@pntr <- SpatVector$new()
		
		if (isTRUE((crs != "") && is.lonlat(crs, perhaps=TRUE))) {
			if (type=="polyhedron") {
				if (missing(n)) {
					# total cells = 10 n^2 + 2; mean cell area = 4 pi R^2 / total;
					# regular hex has area sqrt(3)/2 * size^2.
					R <- 6378137
					C_target <- 8 * pi * R^2 / (sqrt(3) * size^2)
					n <- round(sqrt(max(1, (C_target - 2) / 10)))
				} 
				n <- max(1, n)
				v@pntr <- v@pntr$polyhedron(e@pntr, as.integer(n), isTRUE(globe))
			} else if (type == "rectangles") {
				align_mode <- match.arg(tolower(align), c("fit", "equal", "cube"))
				align_int <- match(align_mode, c("fit", "equal", "cube")) - 1L
				v@pntr <- v@pntr$rectangles_lonlat(e@pntr, size, align_int)		
			} else {
				v@pntr <- v@pntr$hexagons_lonlat(e@pntr, size, isTRUE(flat_top))
			}
		} else {
			if (type == "polyhedron") {
				error("tessellate", "polyhedron is only available for lon/lat data")
			} else if (type == "rectangles") {
				align <- match.arg(tolower(align), c("fit", "equal", "cube"))
				e <- as.vector(e)
				nc <- (e[2] - e[1]) / size
				nr <- (e[4] - e[3]) / size
				if (align == "fit") {
					nc <- max(1, round(nc))
					nr <- max(1, round(nr))
				} else {
					# avoid adding a row or column because of numerical imprecision
					nc <- max(1, ceiling(nc - 1e-8))
					nr <- max(1, ceiling(nr - 1e-8))
					e[2] <- e[1] + nc * size
					e[3] <- e[4] - nr * size
				}
				r <- rast(nrows=nr, ncols=nc, xmin=e[1], xmax=e[2], ymin=e[3], ymax=e[4], crs=crs)
				return(as.polygons(r))
			} else {
				v@pntr <- v@pntr$hexagons(e@pntr, size, crs, isTRUE(flat_top), NaN, NaN)
			}
		}
		messages(v, "tessellate")
	}
)

