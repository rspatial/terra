
setClass("Packed", contains="VIRTUAL")

setMethod("show", signature(object="Packed"),
	function(object) {
		print(paste("This is a", class(object), "object. Use 'terra::unwrap()' to unpack it"))
	}
)


setClass("PackedSpatExtent", contains="Packed",
	representation (
		extent = "numeric"
	),
	prototype (
		extent = numeric()
	)
)


setClass("PackedSpatVector", contains="Packed",
	representation (
		type = "character",
		crs = "character",
		coordinates = "matrix",
		index = "matrix",
		attributes = "data.frame"
	),
	prototype (
		type= "",
		crs = ""
	)
)


setClass("PackedSpatRaster", contains="Packed",
	representation (
		definition = "character",
		values = "matrix",
		attributes = "list"
	),
	prototype (
		attributes = list()
	)
)



setClass("PackedSpatRasterDC", contains="Packed",
	representation (
		type = "character",
		rasters = "list"
	),
	prototype (
		rasters = list()
	)
)



setMethod("wrap", signature(x="SpatVector"),
	function(x) {
		vd <- methods::new("PackedSpatVector")
		vd@type <- geomtype(x)
		vd@crs <- as.character(crs(x))
		#stopifnot(vd@type %in% c("points", "lines", "polygons"))
		g <- geom(x)
		if ("z" %in% colnames(g)) {
			vd@coordinates <- g[, c("x", "y", "z"), drop=FALSE]
		} else {
			vd@coordinates <- g[, c("x", "y"), drop=FALSE]
		}
		j <- c(1, 2, grep("hole", colnames(g)))
		g <- g[ , j, drop=FALSE]
		i <- which(!duplicated(g))
		vd@index <- cbind(g[i, ,drop=FALSE], start=i)
		vd@attributes <- as.data.frame(x)
		.pack_user_attributes(x, vd)
	}
)


setMethod("unwrap", signature(x="PackedSpatVector"),
	function(x) {
		p <- methods::new("SpatVector")
		p@pntr <- SpatVector$new()
		if (!is.na(x@crs)) {
			crs(p, warn=FALSE) <- x@crs
		}
		if (nrow(x@coordinates) == 0) {
			return(.unpack_user_attributes(x, p))
		}

		n <- ncol(x@index)
		reps <- diff(c(x@index[,n], nrow(x@coordinates)+1))
		i <- rep(1:nrow(x@index), reps)
		z <- if (ncol(x@coordinates) > 2) as.double(x@coordinates[,3]) else double(0)
		if (n == 2) {
			p@pntr$setGeometry(x@type, x@index[i,1], x@index[i,2], x@coordinates[,1], x@coordinates[,2], rep(0, nrow(x@coordinates)), z)
		} else {
			p@pntr$setGeometry(x@type, x@index[i,1], x@index[i,2], x@coordinates[,1], x@coordinates[,2], x@index[i,3], z)
		}
		if (nrow(x@attributes) > 0) {
			values(p) <- x@attributes
		}
		p <- messages(p, "pack")
		.unpack_user_attributes(x, p)
	}
)

setMethod("vect", signature(x="PackedSpatVector"),
	function(x) {
		unwrap(x)
	}
)




setMethod("as.character", signature(x="SpatRaster"),
	function(x) {
		e <- as.vector(ext(x))
		d <- crs(x, describe=TRUE)
		if (!(is.na(d$authority) || is.na(d$code))) {
			crs <- paste0(", crs='", d$authority, ":", d$code, "'")
		} else {
			d <- crs(x)
			crs <- ifelse(d=="", ", crs=''", paste0(", crs=", quoted(d)))
			crs <- gsub("\n[ ]+", "", crs)
		}
		quoted <- function(s) paste0("'", gsub("'", "\\'", gsub("\\", "\\\\", s, fixed=TRUE), fixed=TRUE), "'")
		nms <- paste0(", names=c(", paste(quoted(names(x)), collapse=", "), ")")
		paste0("rast(",
				"ncols=", ncol(x),
				", nrows=", nrow(x),
				", nlyrs=", nlyr(x),
				", xmin=",e[1],
				", xmax=",e[2],
				", ymin=",e[3],
				", ymax=",e[4],
				nms,
				crs, ")"
		)
	}
)
#eval(parse(text=as.character(s)))

# write or copy each source. Returns the filename for each source, and whether it was
# written (such that it only has the layers used) or copied.
writeSources <- function(x, ftarget, overwrite, ...) {
	fsource <- sources(x)
	fex <- file.exists(ftarget)
	if (isFALSE(overwrite) && (any(fex))) {
		error("wrap", "file(s) exist(s) and 'overwrite=FALSE'")
	}
	# not in memory, and not something like a NetCDF subdataset
	docopy <- file.exists(fsource) & (!dir.exists(fsource))
	for (i in 1:length(fsource)) {
		r <- subsetSource(x, i)
		# the cells outside a window should not be used
		if (any(window(r))) docopy[i] <- FALSE
		if (fex[i] && (!isTRUE(overwrite))) next
		if (docopy[i]) {
			ff <- r@pntr$getAllFiles()
			if (length(ff) > 1) {
				target_noex <- tools::file_path_sans_ext(basename(ftarget[i]))
				source_noex <- tools::file_path_sans_ext(basename(fsource[i]))
				bff <- basename(ff)
				j <- startsWith(bff, source_noex)
				bff[j] <- paste0(target_noex, substring(bff[j], nchar(source_noex)+1))
				fftarget <- file.path(dirname(ftarget[i]), bff)
			} else {
				ff <- fsource[i]
				fftarget <- ftarget[i]
			}
			j <- normalizePath(ff, mustWork=FALSE) != normalizePath(fftarget, mustWork=FALSE)
			if (!all(file.copy(ff[j], fftarget[j], overwrite=TRUE))) {
				error("wrap", paste("cannot copy", fsource[i]))
			}
		} else {
			writeRaster(r, ftarget[i], overwrite=TRUE, ...)
		}
	}
	docopy
}


# User-defined R attributes (not S4 slots). Stored on Packed* as attr "user_attributes".
.user_attributes <- function(x) {
	a <- attributes(x)
	drop <- c("class", "user_attributes", tryCatch(methods::slotNames(class(x)), error=function(e) character()))
	a[setdiff(names(a), drop)]
}

.set_user_attributes <- function(x, a) {
	if (length(a) > 0) {
		for (nm in names(a)) {
			attr(x, nm) <- a[[nm]]
		}
	}
	x
}

.pack_user_attributes <- function(from, to) {
	ua <- .user_attributes(from)
	if (length(ua) > 0) {
		attr(to, "user_attributes") <- ua
	}
	to
}

.unpack_user_attributes <- function(packed, x) {
	.set_user_attributes(x, attr(packed, "user_attributes"))
}

# single: there is one source for all layers
finalizeWrap <- function(x, r, single) {

	# Keep extent as doubles so wrap/unwrap does not round-trip them through
	# as.character (15 significant digits). Old PackedSpatRaster objects without
	# this key still unwrap via @definition.
	r@attributes$extent <- as.vector(ext(x))

	if (any(is.factor(x))) {
		r@attributes$levels <- cats(x)
		r@attributes$levindex <- activeCat(x, 0)
	}
	if (any(has.colors(x))) {
		r@attributes$colors <- coltab(x)
	}
	
	cal <- x@pntr$calendar
	v <- if (cal == "") time(x) else suppressWarnings(time(x))
	if (any(!is.na(v))) {
		r@attributes$time <- v
		r@attributes$tinfo <- timeInfo(x)
		if (cal != "") {
			# "time" is for older versions of terra
			r@attributes$calendar <- cal
			r@attributes$caltime <- time(x, "raw")
		}
	}
	v <- units(x)
	if (any(v != "")) {
		r@attributes$units <- v
	}
	v <- depth(x)
	if (!all(v == 0)) {
		r@attributes$depth <- v
		r@attributes$depthname <- depthName(x)
		r@attributes$depthunit <- depthUnit(x)
	}
	
	v <- varnames(x)
	if (!all(v == "")) {
		if (single) {
			v <- unique(v)
			if (length(v) == 1) {
				r@attributes$varnames <- v		
			}
		} else {
			r@attributes$varnames <- v		
		}
	}

	v <- longnames(x)
	if (!all(v == "")) {
		if (single) {
			v <- unique(v)
			if (length(v) == 1) {
				r@attributes$longnames <- v		
			}
		} else {
			r@attributes$longnames <- v		
		}
	}

	.pack_user_attributes(x, r)
}

# the source and band for each layer after calling writeSources
.cached_sources <- function(xs, filename, copied) {
	xs$source <- filename[xs$sid]
	for (i in which(!copied)) {
		j <- which(xs$sid == i)
		xs$bands[j] <- seq_along(j)
	}
	xs
}


setMethod("wrapCache", signature(x="SpatRaster"),
	function(x, filename=NULL, path=NULL, overwrite=FALSE, ...) {
		r <- methods::new("PackedSpatRaster")
		r@definition <- as.character(x)

		xs <- sources(x, TRUE, TRUE)
		s <- sources(x)
		single <- FALSE
		if (!is.null(filename)) {
			if ((length(filename) != 1) && (length(s) != length(filename))) {
				error("wrap", "length(files) does not match the number of sources")
			}
			if (any(filename == "")) {
				error("wrap", "filenames cannot be empty")
			}
			if (anyDuplicated(filename)) {
				error("wrap", "filenames must be unique")
			}
			filename <- file.path(normalizePath(dirname(filename), mustWork=TRUE), basename(filename))
			if (length(filename) == 1) {
				if (is.logical(overwrite) && (!is.na(overwrite))) {
					writeRaster(x, filename, overwrite=overwrite, ...)
				} else if (!file.exists(filename)) {
					writeRaster(x, filename, overwrite=FALSE, ...)
				}
				# all layers are now in a single source
				single <- TRUE
				xs <- data.frame(sid=1, source=filename, bands=1:nlyr(x), nlyr=nlyr(x), stringsAsFactors=FALSE)
			} else {
				xs <- .cached_sources(xs, filename, writeSources(x, filename, overwrite, ...))
			}
		} else if (!is.null(path)) {
			path <- normalizePath(path, mustWork=TRUE)
			fnames <- basename(s)
			i <- !file.exists(s)
			if (any(i)) {
				fnames[i] <- paste0(basename(tempfile()), "_", 1:sum(i), ".tif")
			}
			# files in different folders can have the same name, and so can sources with a
			# different window or band selection
			i <- duplicated(fnames)
			if (any(i)) {
				fnames[i] <- paste0(which(i), "_", fnames[i])
			}
			fnames <- file.path(path, fnames)
			xs <- .cached_sources(xs, fnames, writeSources(x, fnames, overwrite, ...))
		} else {
			error("wrapCache", "both path and files are NULL")
		}
		r@attributes$sources <- xs
		finalizeWrap(x, r, single)		
	}
)

setMethod("wrap", signature(x="SpatExtent"),
	function(x) {
		r <- methods::new("PackedSpatExtent")
		r@extent <- as.vector(x)
		.pack_user_attributes(x, r)
	}
)

setMethod("unwrap", signature(x="PackedSpatExtent"),
	function(x) {
		.unpack_user_attributes(x, ext(x@extent))
	}
)

setMethod("ext", signature(x="PackedSpatExtent"),
	function(x) {
		ext(x@extent)
	}
)

	

setMethod("wrap", signature(x="SpatRaster"),
	function(x, proxy=FALSE) {
		r <- methods::new("PackedSpatRaster")
		r@definition <- as.character(x)

		opt <- spatOptions(ncopies=2)
		can <- (!proxy) && x@pntr$canProcessInMemory(opt)

		s <- sources(x)
		mem <- (can || all(s == ""))
		if (mem) {
			r@values <- values(x)
		} else if (all(s != "") && (!any(window(x)))) {
			xs <- sources(x, TRUE, TRUE)
			r@attributes$sources <- xs
		} else {
			fname <- paste0(tempfile(), ".tif")
			writeRaster(x, fname)
			r@attributes$filename <- fname
			mem <- TRUE # a single source
		}
	
		finalizeWrap(x, r, mem)
	}
)


setMethod("unwrap", signature(x="PackedSpatRaster"),
	function(x) {

		r <- eval(parse(text=x@definition))
		# Prefer exact doubles when present (new wraps); else keep definition extent
		if (!is.null(x@attributes$extent)) {
			ext(r) <- x@attributes$extent
		}
		if (!is.null(x@attributes$filename)) { # single file, all layers
			rr <- rast(x@attributes$filename)
			ext(rr) <- ext(r)
			crs(rr, warn=FALSE) <- crs(r)
			names(rr) <- names(r)
			r <- rr
		} else if (!is.null(x@attributes$sources)) {
			s <- x@attributes$sources
			u <- unique(s$sid)
			rr <- lapply(1:length(u), function(i) {
					ss <- s[s$sid == i, ]
					r <- rast(ss[1,2])
					r[[ss[,3]]]
				})
			rr <- rast(rr)
			ext(rr) <- ext(r)
			crs(rr, warn=FALSE) <- crs(r)
			names(rr) <- names(r)
			r <- rr
		} else {
			values(r) <- x@values
		}

		if (length(x@attributes) > 0) {
			nms <- names(x@attributes)
			if ("time" %in% nms) {
				tinfo <- x@attributes$tinfo
				if (!is.null(x@attributes$calendar)) {
					r <- set_time_axis(r, x@attributes$caltime, tinfo$step, x@attributes$calendar)
				} else if (!is.null(tinfo)) {
					tm <- x@attributes$time
					if (tinfo$step == "yearmonths") {
						# from decimal years to yyyymm
						y <- floor(tm + 0.01)
						tm <- y * 100 + round((tm - y) * 12) + 1
					}
					time(r, tinfo$step) <- tm
				} else {
					time(r) <- x@attributes$time
				}
			}
			if (any(nms %in% c("levels", "units", "depth"))) {
				units(r) <- x@attributes$units	
				depth(r) <- x@attributes$depth
				if (!is.null(x@attributes$depthname)) depthName(r) <- x@attributes$depthname
				if (!is.null(x@attributes$depthunit)) depthUnit(r) <- x@attributes$depthunit
				if (!is.null(x@attributes$levels)) {
					lyrnms <- names(r)
					if (is.null(x@attributes$levindex)) x@attributes$levindex <- 1
					set.cats(r, layer=0, x@attributes$levels, active=x@attributes$levindex)
					names(r) <- lyrnms
				}
			}
			if (any(nms=="colors")) {
				for (i in seq_along(x@attributes$colors)) {
					if (!is.null(x@attributes$colors[[i]])) {
						d <- .makeSpatDF(x@attributes$colors[[i]])
						if (!r@pntr$setColors(i-1, d)) messages("cols<-", r)
					}
				}
			}
			if (!is.null(x@attributes$varnames)) {
				varnames(r) <- x@attributes$varnames
			}
			if (!is.null(x@attributes$longnames)) {
				longnames(r) <- x@attributes$longnames
			}
		}
		.unpack_user_attributes(x, r)
	}
)


setMethod("wrap", signature(x="SpatRasterDataset"),
	function(x, proxy=FALSE) {
		r <- methods::new("PackedSpatRasterDC")
		r@type <- "SpatRasterDataset"
		r@rasters <- lapply(x, wrap, proxy=proxy)
		.pack_user_attributes(x, r)
	}
)

setMethod("wrap", signature(x="SpatRasterCollection"),
	function(x, proxy=FALSE) {
		r <- methods::new("PackedSpatRasterDC")
		r@type <- "SpatRasterCollection"
		r@rasters <- lapply(x, wrap, proxy=proxy)
		.pack_user_attributes(x, r)
	}
)

setMethod("unwrap", signature(x="PackedSpatRasterDC"),
	function(x) {
		type <- x@type
		ua <- attr(x, "user_attributes")
		r <- lapply(x@rasters, unwrap)
		if (type == "SpatRasterCollection") {
			r <- sprc(r)
		} else {
			r <- sds(r)
		}
		.set_user_attributes(r, ua)
	}
)



setMethod("rast", signature(x="PackedSpatRaster"),
	function(x) {
		unwrap(x)
	}
)

setMethod("unwrap", signature(x="ANY"),
	function(x) {
		x
	}
)


setMethod("serialize", signature(object="SpatExtent"),
	function(object, connection, ascii = FALSE, xdr = TRUE, version = NULL, refhook = NULL) {
		serialize(wrap(object), connection=connection, ascii = ascii, xdr = xdr, version = version, refhook = refhook)
	}
)


setMethod("saveRDS", signature(object="SpatExtent"),
	function(object, file="", ascii = FALSE, version = NULL, compress=TRUE, refhook = NULL) {
		saveRDS(wrap(object), file=file, ascii = ascii, version = version, compress=compress, refhook = refhook)
	}
)


setMethod("serialize", signature(object="SpatVector"),
	function(object, connection, ascii = FALSE, xdr = TRUE, version = NULL, refhook = NULL) {
		object = wrap(object)
		serialize(object, connection=connection, ascii = ascii, xdr = xdr, version = version, refhook = refhook)
	}
)


setMethod("saveRDS", signature(object="SpatVector"),
	function(object, file="", ascii = FALSE, version = NULL, compress=TRUE, refhook = NULL) {
		object = wrap(object)
		saveRDS(object, file=file, ascii = ascii, version = version, compress=compress, refhook = refhook)
	}
)


setMethod("serialize", signature(object="SpatRaster"),
	function(object, connection, ascii = FALSE, xdr = TRUE, version = NULL, refhook = NULL) {
		object <- wrap(object, proxy=TRUE)
		serialize(object, connection=connection, ascii = ascii, xdr = xdr, version = version, refhook = refhook)
	}
)

setMethod("serialize", signature(object="SpatRasterDataset"),
	function(object, connection, ascii = FALSE, xdr = TRUE, version = NULL, refhook = NULL) {
		object <- wrap(object, proxy=TRUE)
		serialize(object, connection=connection, ascii = ascii, xdr = xdr, version = version, refhook = refhook)
	}
)

setMethod("serialize", signature(object="SpatRasterCollection"),
	function(object, connection, ascii = FALSE, xdr = TRUE, version = NULL, refhook = NULL) {
		object <- wrap(object, proxy=TRUE)
		serialize(object, connection=connection, ascii = ascii, xdr = xdr, version = version, refhook = refhook)
	}
)


setMethod("unserialize", signature(connection="ANY"),
	function(connection, refhook = NULL) {
		x <- base::unserialize(connection, refhook)
		unwrap(x)
	}
)



setMethod("saveRDS", signature(object="SpatRaster"),
	function(object, file="", ascii = FALSE, version = NULL, compress=TRUE, refhook = NULL) {
		object <- wrap(object)
		saveRDS(object, file=file, ascii = ascii, version = version, compress=compress, refhook = refhook)
	}
)

setMethod("saveRDS", signature(object="SpatRasterDataset"),
	function(object, file="", ascii = FALSE, version = NULL, compress=TRUE, refhook = NULL) {
		object <- wrap(object)
		saveRDS(object, file=file, ascii = ascii, version = version, compress=compress, refhook = refhook)
	}
)

setMethod("saveRDS", signature(object="SpatRasterCollection"),
	function(object, file="", ascii = FALSE, version = NULL, compress=TRUE, refhook = NULL) {
		object <- wrap(object)
		saveRDS(object, file=file, ascii = ascii, version = version, compress=compress, refhook = refhook)
	}
)


setMethod("readRDS", signature(file="character"),
	function (file = "", refhook = NULL) {
		x <- base::readRDS(file=file, refhook=refhook)
		unwrap(x)
	}
)



#setMethod("wrap", signature(x="Spatial"),
#	function(x) {
#		pv <- .packVector(x)
#		if (methods::.hasSlot(x, "data")) {
#			pv@attributes <- x@data
#		}
#		pv
#	}
#)
