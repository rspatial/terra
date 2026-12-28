# Author: Robert J. Hijmans
# Date : April 2023
# Version 1.0
# License GPL v3


# the powers of x if a formula only has terms such as x and I(x^2), or NULL
.formula_powers <- function(formula) {
	tm <- try(stats::terms(formula), silent=TRUE)
	if (inherits(tm, "try-error")) return(NULL)
	v <- attr(tm, "variables")
	if ((attr(tm, "response") != 1) || (!identical(v[[2]], quote(y))) || (!is.null(attr(tm, "offset")))) return(NULL)
	labs <- gsub(" ", "", attr(tm, "term.labels"))
	i <- grepl("^I\\(x\\^[1-9]\\)$", labs)
	if (!all(i | (labs == "x"))) return(NULL)
	p <- rep(1L, length(labs))
	p[i] <- as.integer(substr(labs[i], 5, 5))
	if (attr(tm, "intercept") == 1) p <- c(0L, p)
	p
}


.regress_mm <- function(y, mm, na.rm, minobs, filename, overwrite, ...) {
	if (nrow(mm) != nlyr(y)) {
		error("regress", paste0("model.matrix produced ", nrow(mm),
			" rows; expected ", nlyr(y), " (one per layer). Check `formula` and `x`."))
	}
	opt <- spatOptions(filename, overwrite, ...)
	y@pntr <- y@pntr$regress(as.vector(mm), isTRUE(na.rm), minobs, colnames(mm), opt)
	messages(y, "regress")
}


setMethod("regress", signature(y="SpatRaster", x="numeric"),
function(y, x, formula=y~x, na.rm=FALSE, cores=1, filename="", overwrite=FALSE, ...) {

	if (any(is.na(x))) {
		error("regress", "y cannot have NAs")
	}
	if (length(x) != nlyr(y)) {
		error("regress", "length(x) != nlyr(y)")
	}
	formula <- stats::as.formula(formula)
	mm <- stats::model.matrix(formula, data=data.frame(x=x, y=x))
	.regress_mm(y, mm, na.rm, 1, filename, overwrite, ...)
})



# for a formula with other terms than x, x^2, etc.
.reg_mod <- function(formula, na.rm=FALSE, nl) {
	formula <- eval(stats::as.formula(formula))
	nas <- eval(rep(NA, nl))
	# .lm.fit returns the coefficients in pivoted order. That matters if a variable 
	# is constant, or otherwise a linear combination of other variables. The 
	# coefficient of such a variable is zero.
	ols_fit <- function(x, y) {
		m <- stats::.lm.fit(x, y)
		b <- m$coefficients
		b[m$pivot] <- m$coefficients
		b
	}
	function(v, ...) {
		if ((!na.rm) && any(is.na(v))) {
			return(nas)
		}
		d  <- data.frame(matrix(v, ncol=2, dimnames=list(NULL, c("y", "x"))))
		mm <- stats::model.matrix(formula, data=stats::model.frame(formula, d, na.action=stats::na.pass))
		m  <- stats::na.omit(cbind(d$y, mm))
		if (nrow(m) == 0) {
			return(nas)
		}
		ols_fit(m[,-1,drop=FALSE], m[,1])
	}
}


setMethod("regress", signature(x="SpatRaster", y="SpatRaster"),
function(y, x, formula=y~x, na.rm=FALSE, cores=1, filename="", overwrite=FALSE, ...) {

	if (nlyr(y) != nlyr(x)) {
		error("regress", "nlyr(x) != nlyr(y)")
	}
	formula <- stats::as.formula(formula)
	dat <- data.frame(x=1:nlyr(x), y=1)
	mm <- stats::model.matrix(formula, data=dat)

	powers <- .formula_powers(formula)
	if (!is.null(powers)) {
		opt <- spatOptions(filename, overwrite, ...)
		y@pntr <- y@pntr$regress_raster(x@pntr, powers, isTRUE(na.rm), colnames(mm), opt)
		return(messages(y, "regress"))
	}

	outnl <- ncol(mm)		
	regfun <- .reg_mod(formula, na.rm=isTRUE(na.rm), nl=outnl)
	
	out <- rast(y)
	nlyr(out) <- outnl
	names(out) <- colnames(mm)
	nc <- ncol(y)
	y <- c(y, x)
	readStart(y)
	on.exit(readStop(y))

	doclust <- FALSE
	if (inherits(cores, "cluster")) {
		doclust <- TRUE
	} else if (cores > 1) {
		doclust <- TRUE
		cores <- parallel::makeCluster(cores)
		on.exit(parallel::stopCluster(cores), add=TRUE)
	}

	ncops <- nlyr(y) / nlyr(out)
	ncops <- ifelse(ncops > 1, ceiling(ncops), 1) * 4
	b <- writeStart(out, filename, overwrite, n=ncops, sources=sources(y), ...)

	if (doclust) {
		ncores <- length(cores)
		#export_args(cores, ...)
		for (i in 1:b$n) {
			v <- readValues(y, b$row[i], b$nrows[i], 1, nc, TRUE)
			icsz <- max(min(100, ceiling(b$nrows[i] / ncores)), b$nrows[i])
			r <- parallel::parRapply(cores, v, regfun, chunk.size=icsz)
			if (nlyr(out) > 1) {
				r <- matrix(r, ncol=nlyr(out), byrow=TRUE)
			}
			writeValues(out, r, b$row[i], b$nrows[i])
		}
	} else {
		for (i in 1:b$n) {
			v <- readValues(y, b$row[i], b$nrows[i], 1, nc, TRUE)
			r <- apply(v, 1, regfun)
			if (nlyr(out) > 1) r <- t(r)
			writeValues(out, r, b$row[i], b$nrows[i])
		}
	}
	writeStop(out)
})



setMethod("regress", signature(y="SpatRaster", x="data.frame"),
function(y, x, formula=NULL, na.rm=FALSE, cores=1, filename="", overwrite=FALSE, ...) {

	if (nrow(x) != nlyr(y)) {
		error("regress", "nrow(x) must equal nlyr(y)")
	}
	if (ncol(x) == 0) {
		error("regress", "x must have at least one column")
	}
	if (anyNA(x)) {
		error("regress", "x cannot have NAs")
	}

	# Default formula: regress against every column of x.
	if (is.null(formula)) {
		formula <- stats::as.formula(
			paste("y ~", paste(names(x), collapse=" + "))
		)
	} else {
		formula <- stats::as.formula(formula)
	}

	# Drop the LHS to make the formula one-sided.
	if (length(formula) == 3L) {
		formula <- formula[-2L]
	}
	mm <- stats::model.matrix(formula, data=x)
	.regress_mm(y, mm, na.rm, ncol(mm), filename, overwrite, ...)
})

