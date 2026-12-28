# Author: Robert J. Hijmans
# Date : October 2022
# Version 1.0
# License GPL v3


check_ngb_pars <- function(algo, pars, fill, caller="rasterizeWin") {
	#p <- c("Power", "Smoothing", "Radius", "Radius1", "Radius2", "Angle", "nMaxPoints", "nMinPoints")
	n <- tolower(names(pars))
	if (length(n) == 0) error(caller, "parameters are not named") 
	if (algo %in%  c("min", "max", "range", "mean", "count", "distto", "distbetween")) {
		pex <- c("Radius1", "Radius2", "Angle", "MinPoints")
	} else if (algo == "invdistpow") {
		pex <- c("Power", "Smoothing", "Radius1", "Radius2", "Angle", "MaxPoints", "MinPoints")
	} else if (algo == "invdistpownear") {
		pex <- c("Power", "Smoothing", "Radius", "MaxPoints", "MinPoints")
	} else if (algo == "nearest") {
		pex <- c("Radius1", "Radius2", "Angle")
	} else if (algo == "linear") {
		pex <- c("Radius")
	} else {
		error(caller, "invalid algorithm name")
	}
	if (length(n) != length(pex)) error(caller, paste("expected 4 parameters for", algo, "got",  length(n)))
	if (!all(n %in% tolower(pex)))error(caller, paste("parameters needed for", algo, ":\n  ", paste(pex, collapse=",")))
	c(pars[match(n, tolower(pex))], fill)
}


get_z <- function(y, field, caller="rasterizeWin") {
	if (inherits(field, "character")) {
		if (length(field) == 0) {
			error(caller, "field name missing")
		}
		if (!all(field %in% names(y))) {
			f <- paste(field[!(field %in% names(y))], collapse=", ")
			error(caller, paste(f, " is not a name in y"))
		}
		z <- y[, field, drop=TRUE]
		#if (any(!sapply(z, is.numeric))) {
		#	error(caller, paste("fields must be numeric"))
		#}
	} else {
		#if (!is.numeric(field)) {
		#	error(caller, paste(field, "is not numeric"))
		#}
		z <- data.frame(field=rep_len(field, nrow(y)))
	}
	z
}

get_rad <- function(r, caller="rasterizeWin") {
	if (length(r) == 1) {
		c(r, r, 0)
	} else if (length(r) == 2) {
		c(r, 0)
	} else if (length(r) == 3) {
		r[3] = r[3] %% 360
		if (r[3] < 0) r[3] = r[3] + 360;
		r
	} else {
		error(caller, "radius argument should have length 1, 2, or 3")
	}
}


# for functions that are not available in C++
rastWinR <- function(x, y, win, pars, fun, nl, cvars, filename, wopt, ...) {

	out <- rast(x, nlyr=nl)
	rb <- rast(out)
	e <- ext(out)
	hy <- yres(out)/2
	z <- y[, -c(1:2), drop=FALSE]
	id <- 1:nrow(y)
	lonbuf <- (win == "buffer") && is.lonlat(x)
	if (lonbuf) {
		v <- vect(y[,1:2,drop=FALSE], geom=c("x", "y"))
	}

	opt <- spatOptions()
	b <- writeStart(out, filename, n=12, sources="", wopt=wopt)
	for (i in 1:b$n) {
		e$ymax <- yFromRow(out, b$row[i]) + hy
		e$ymin <- yFromRow(out, b$row[i]  + b$nrows[i] - 1) - hy
		rbe <- crop(rb, e)
		# p has the cells, and the points in the window of these cells
		if (lonbuf) {
			buf <- buffer(as.polygons(rbe, dissolve=FALSE), pars[1])
			p <- relate(buf, v, "intersects", pairs=TRUE)
			p <- list(p[,1], p[,2])
			if (pars[4] > 1) {
				k <- p[[1]] %in% which(tabulate(p[[1]]) >= pars[4])
				p <- lapply(p, function(i) i[k])
			}
		} else {
			if (win == "rectangle") {
				p <- rbe@pntr$winrect(y[,1], y[,2], id, pars, opt)
			} else if (win == "buffer") {
				p <- rbe@pntr$winbuffer(y[,1], y[,2], id, pars, opt)
			} else {
				p <- rbe@pntr$wincircle(y[,1], y[,2], id, pars, opt)
			}
			p[[1]] <- p[[1]] + 1
		}

		v_out <- matrix(pars[5], ncell(rbe), nl)
		if (length(p[[1]]) > 0) {
			py <- lapply(z, function(i) i[p[[2]]])
			py <- structure(py, class="data.frame", row.names=seq_along(p[[2]]))
			if (cvars) {
				a <- sapply(split(py, p[[1]]), fun, ...)
				if (!is.null(dim(a))) {
					a <- t(as.matrix(a))
					u <- rownames(a)
				} else {
					u <- names(a)
				}
				v_out[as.numeric(u), ] <- a
			} else {
				a <- aggregate(py, p[1], fun, ...)
				v_out[a[,1], ] <- as.matrix(a[,-1])
			}
		}
		writeValues(out, v_out, b$row[i], b$nrows[i])
	}
	writeStop(out)
}


setMethod("rasterizeWin", signature(x="data.frame", y="SpatRaster"),
	function(x, y, win="circle", pars, fun, ..., cvars=FALSE, minPoints=1, fill=NA, filename="", wopt=list()) {

		pars <- c(get_rad(pars), minPoints[1], fill[1])
		if (ncol(x) < 3) {
			error("rasterizeNGB", "expecting a matrix with at least three columns")
		}
		win <- match.arg(tolower(win), c("circle", "ellipse", "rectangle", "buffer"))

#		usedots <- length(list(...)) > 0
		if (ncol(x) == 3) cvars = FALSE
		if (inherits(fun, "character")) {
			if (fun[1] == "count") {
				fun <- length
				pars[5] = 0
			}
			nl <- ncol(x)-2
		} else {
			if (cvars) {
				i <- min(10, nrow(x))
				v <- x[1:i, -c(1:2)]
				test <- sapply(list(v), fun, ...)
				nl <- length(test)
			} else {
				test <- sapply(list(1:5), fun, ...)
				nl <- length(test) * (ncol(x)-2)
			}
		}

		if (win == "circle") {
			pars[2] <- pars[1]
			pars[3] <- 0
		}
		algo <- .makeTextFun(fun, ...)
		if (inherits(algo, "character") && (algo %in% c("distto", "distbetween"))) {
			if (!(win %in% c("circle", "ellipse"))) {
				error("rasterizeWin", paste0(algo, " is not available for 'win=", win, "'"))
			}
			opt <- spatOptions(filename, wopt=wopt)
			y@pntr <- y@pntr$rasterizeWindow(x[,1], x[,2], x[,3], algo, pars, opt)
			return(messages(y, "rasterizeWin"))
		}
		if (identical(fun, length)) algo <- "count"
		builtin <- inherits(algo, "character") && (algo[1] %in% c("count", setdiff(.cpp_funs, c("which", "any", "all", "none"))))
		numeric <- all(sapply(x[-c(1:2)], function(i) is.numeric(i) || is.logical(i)))
		dots <- list(...)
		if (builtin && numeric && (!cvars) && all(names(dots) == "na.rm") && (!((win == "buffer") && is.lonlat(y)))) {
			opt <- spatOptions(filename, wopt=wopt)
			y@pntr <- y@pntr$rasterizeWin(x[,1], x[,2], lapply(x[-c(1:2)], as.numeric), win, pars, algo[1], isTRUE(dots$na.rm), opt)
			return(messages(y, "rasterizeWin"))
		}
		rastWinR(x=y, y=x, win=win, pars=pars, fun=fun, nl=nl, cvars=cvars, filename=filename, wopt=wopt, ...)
	}
)

setMethod("rasterizeWin", signature(x="SpatVector", y="SpatRaster"),
	function(x, y, field, win="circle", pars, fun, ..., cvars=FALSE, minPoints=1, fill=NA, filename="", wopt=list()) {
		if (geomtype(x) != "points") {
			error("rasterizeWin", "SpatVector y must have a point geometry")
		}
		x <- cbind(crds(x), get_z(x, field, "rasterizeWin"))
		rasterizeWin(x, y, win=win, pars=pars, fun=fun, minPoints=minPoints, fill=fill, cvars=cvars, filename=filename, wopt=wopt, ...)
	}
)




setMethod("interpNear", signature(x="SpatRaster", y="matrix"),
	function(x, y, radius, interpolate=FALSE, fill=NA, filename="", ...) {

		if (ncol(y) != 3) {
			error("interpNear", "expecting a matrix with three columns")
		}
		if (!is.numeric(y)) {
			error("interpNear", "values must be numeric")
		}

		if (interpolate) {
			algo <- "linear"
			pars <- c(radius[1], fill)
		} else {
			algo <- "nearest"	
			pars <- c(get_rad(radius, "interpNear"), fill)
		}

		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$rasterizeWindow(y[,1], y[,2], y[,3], algo, pars, opt)
		messages(x, "interpNear")
	}
)


setMethod("interpNear", signature(x="SpatRaster", y="SpatVector"),
	function(x, y, field, radius, interpolate=FALSE, fill=NA, filename="", ...) {
		if (geomtype(y) != "points") {
			error("interpNear", "SpatVector y must have a point geometry")
		}
		y <- cbind(crds(y), get_z(y, field, "interpNear"))
		y <- as.matrix(y)
		interpNear(x, y, radius=radius, interpolate=interpolate, fill=fill, filename=filename, ...)
	}
)


setMethod("interpIDW", signature(x="SpatRaster", y="matrix"),
	function(x, y, radius, power=2, smooth=0, maxPoints=Inf, minPoints=1, near=TRUE, fill=NA, filename="", ...) {

		if (ncol(y) != 3) {
			error("interpIDW", "expecting a matrix with three columns")
		}
		if (!is.numeric(y)) {
			error("interpIDW", "values must be numeric")
		}

		if (near) {
			algo <- "invdistpownear"
			pars <- c(power, smooth, radius[1], maxPoints, minPoints, fill)
		} else {
			algo <- "invdistpow"
			pars <- c(power, smooth, get_rad(radius, "interpIDW"), maxPoints, minPoints, fill)
		}

		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$rasterizeWindow(y[,1], y[,2], y[,3], algo, pars, opt)
		messages(x, "interpIDW")
	}
)


setMethod("interpIDW", signature(x="SpatRaster", y="SpatVector"),
	function(x, y, field, radius, power=2, smooth=0, maxPoints=Inf, minPoints=1, near=TRUE, fill=NA, filename="", ...) {
		if (geomtype(y) != "points") {
			error("interpIDW", "SpatVector y must have a point geometry")
		}
		y <- cbind(crds(y), get_z(y, field, "interpIDW"))
		y <- as.matrix(y)
		interpIDW(x, y, radius, power=power, smooth=smooth, maxPoints=maxPoints, minPoints=minPoints, near=near, fill=fill, filename=filename, ...)
	}
)

