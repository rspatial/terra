# Author: Robert Hijmans
# November 2009
# License GPL3


movingFun <- function(x, n, fun=mean, type="around", circular=FALSE, na.rm=FALSE, ...)  { 
	n <- round(abs(n))
    if (n == 0) { stop("n == 0")  }
    x = as.vector(x)
	lng <- length(x)
	if (type == "around") {
		hn <- floor(n/2)
		if (circular) {
			x <- c(x[(lng-hn+1):lng], x, x[1:hn])
		} else { 
			x <- c(rep(NA, hn), x, rep(NA, hn)) 
		}
	} else if (type == "to") {
		if (circular) { 
			x <- c(x[(lng-n+2):lng], x)
		} else { 
			x <- c(rep(NA, n-1), x) 
		}
	} else if (type == "from") {
		if (circular) { 
			x <- c(x,  x[1:n])
		} else { 
			x <- c(x, rep(NA, n))	
		}
	} else {
		stop('unknown type; should be "around", "to", or "from"')
	}
	m <- matrix(ncol=n, nrow=lng)
    for (i in 1:n) { m[,i] <- x[i:(lng+i-1)] }
	if (na.rm) {
		apply(m, MARGIN=1, FUN=fun, na.rm=na.rm, ...)
	} else {
		apply(m, MARGIN=1, FUN=fun, ...)	
	}
}


.roll <- function(x, n) {
# by Josh O'Brien
    x[(seq_along(x) - (n+1)) %% length(x) + 1]
}


setMethod("roll", signature(x="numeric"),
	function(x, n, fun=mean, type="around", circular=FALSE, na.rm=FALSE, ...) {
		movingFun(x, n, fun, type=type, circular=circular, na.rm=na.rm, ...)
	}
)



setMethod("roll", signature(x="SpatRaster"),
	function(x, n, fun="mean", type="around", circular=FALSE, na.rm=FALSE, filename="", ..., wopt=list()) {
		txtfun <- .makeTextFun(match.fun(fun), ...)
		if (inherits(txtfun, "character") && (txtfun %in% .cpp_funs)) {
			# allow for writing options in "..."
			dots <- list(...)
			dots <- dots[names(dots) %in% c("overwrite", "gdal", "metadata", .option_names())]
			opt <- do.call(spatOptions, c(list(filename), utils::modifyList(dots, wopt)))
			x@pntr <- x@pntr$roll(n, txtfun, type, circular, na.rm, opt)
			return (messages(x, "roll"))
		}
		fun <- match.fun(fun)
		f <- function(i, ...) {
			movingFun(i, n, fun, type=type, circular=circular, na.rm=na.rm, ...)
		}
		overwrite <- isTRUE(wopt$overwrite)
		wopt$overwrite <- NULL
		dots <- list(...)
		if (!is.null(dots$overwrite)) {
			overwrite <- isTRUE(dots$overwrite)
			dots$overwrite <- NULL
		}
		do.call(app, c(list(x, f), dots, list(filename=filename, overwrite=overwrite, wopt=wopt)))
	}
)
