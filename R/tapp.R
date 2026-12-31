


setMethod("tapp", signature(x="SpatRaster"),
function(x, index, fun, ..., cores=1, filename="", overwrite=FALSE, wopt=list()) {

	stopifnot(!any(is.na(index)))

	out_time <- double()
	out_tstep <- ""
	out_tz <- "UTC"
	out_cal <- ""
	if (length(index) == 1) {
		if (is.character(index)) {
			choices <- c("years", "months", "dekads", "weeks", "days", "doy", "yearmonths", "yeardekads", "yearweeks", "7days", "10days", "15days")
			i <- pmatch(tolower(index), choices)
			if (is.na(i)) {
				error("tapp", paste("invalid time step. Use one of:", paste(choices, collapse=", ")))
			}
			choice <- choices[i]
			index <- x@pntr$timeIndex(choice, raster_time_offset(x))
			messages(x, "tapp")
			if (choice %in% c("years", "months", "days", "yearmonths")) {
				out_time <- x@pntr$time[!duplicated(index)]
				out_tstep <- choice
				out_tz <- x@pntr$timezone
				if (choice != "months") out_cal <- x@pntr$calendar
			}
		} else if (is.function(index)) {
			index <- as.character(index(time(x)))
		} 
	}

	nl <- nlyr(x)
	if (length(index) > nl) {
		error("tapp", "length(index) > nlyr(x)")
	} 
	# else if (length(unique(index)) == 1) {
	#	warn("tapp", "it is not sensible to a single value as index (use app instead)")	
	#}
	index <- rep_len(index, nl)
	if (!is.factor(index)) {
		index <- factor(index, levels=unique(index))
	}
	# Match C++ apply()/vunique: process groups in sorted integer-code order
	# and name layers from the corresponding factor levels (#2255).
	ind <- as.integer(index)
	uin <- sort(unique(ind))
	nms <- make.names(levels(index)[uin])
	txtfun <- .makeTextFun(fun, ...)
	if (inherits(txtfun, "character")) {
		if (txtfun %in% .cpp_funs) {
			opt <- spatOptions(filename, overwrite, wopt=wopt)
			narm <- isTRUE(list(...)$na.rm)
			x@pntr <- x@pntr$apply(index, txtfun, narm, nms, out_time, out_tstep, out_tz, out_cal, opt)
			return(messages(x, "tapp"))
		}
	}
	fun <- match.fun(fun)

	readStart(x)
	on.exit(readStop(x), add=TRUE)

	testnc <- min(ncol(x), 11)
	v <- readValues(x, 1, 1, 1, testnc, TRUE)

	if (any(is.factor(x))) {
		warn("app", "factors are coerced to numeric")
	}
	

	test <- apply(v[, ind==uin[1], drop=FALSE], 1, FUN=fun, ...)
	transpose = FALSE
	nlout <- 1
	# apply returns a matrix with a column for each cell if fun returns multiple values 
	# do not use NCOL as there may be a single test cell
	if (is.matrix(test)) {
		transpose = TRUE
		nlout <- nrow(test)
		addnms <- rownames(test)
		if (is.null(addnms)) {
			addnms <- 1:nrow(test)
		}
		nms <- paste(rep(nms, each=length(addnms)), rep(addnms, length(nms)), sep="_")
	}

	out <- rast(x)
	nlyr(out) <- nlout * length(uin)
	if (length(nms) == nlyr(out)) {
		names(out) <- nms
	}
	if (out_tstep != "") {
		if (length(out_time) == nlyr(out)) {
			out <- set_time_axis(out, out_time, out_tstep, out_cal, out_tz)
		}
	}
	doclust <- FALSE
	if (inherits(cores, "cluster")) {
		doclust <- TRUE
	} else if (cores > 1) {
		doclust <- TRUE
		cores <- parallel::makeCluster(cores)
		on.exit(parallel::stopCluster(cores), add=TRUE)
	}


	b <- writeStart(out, filename, overwrite, sources=sources(x), wopt=wopt)

	if (doclust) {
		export_args(cores, ..., caller="tapp")
		pfun <- function(x, ...) apply(x, 1, FUN=fun, ...)
		parallel::clusterExport(cores, "pfun", environment())
		for (i in 1:b$n) {
			v <- readValues(x, b$row[i], b$nrows[i], 1, ncol(out), TRUE)
			v <- lapply(uin, function(i) v[, ind==i, drop=FALSE])
			v <- parallel::parLapply(cores, v, pfun, ...)
			if (transpose) {
				v <- t(do.call(rbind, v))
			} else {
				v <- do.call(cbind, v)
			}
			writeValues(out, v, b$row[i], b$nrows[i])
		}
	} else {
		for (i in 1:b$n) {
			v <- readValues(x, b$row[i], b$nrows[i], 1, ncol(out), TRUE)
			# like this, na.rm is not passed to FUN
			# v <- lapply(uin, function(j, ...) apply(v[, ind==j, drop=FALSE], 1, FUN=fun, ...))
			v <- lapply(uin, function(j) apply(v[, ind==j, drop=FALSE], 1, FUN=fun, ...))
			if (transpose) {
				v <- t(do.call(rbind, v))
			} else {
				v <- do.call(cbind, v)
			}
			writeValues(out, v, b$row[i], b$nrows[i])
		}
	}
	out <- writeStop(out)
	return(out)
}
)


