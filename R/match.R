# Author: Robert J. Hijmans
# License GPL v3

getCatIDs <- function(x, table, sender="%in%") {
	if (!is.factor(x)) {
		error(sender, "Can only match character values if x is categorical")
	}
	if (nlyr(x) != 1) {
		error(sender, "cannot match with multiple layers --- this should not happen, please report")
	}
	# the active category; several IDs can have the same label
	d <- levels(x)[[1]]
	d[d[,2] %in% stats::na.omit(table), 1]
}


setMethod("match", signature(x="SpatRaster"),
	function(x, table, nomatch=NA, incomparables=NULL) {
		if (is.character(table)) {
			if (nlyr(x) > 1) {
				return(rast(lapply(x, function(i) match(i, table, nomatch, incomparables))))
			}
			if (!is.factor(x)) {
				error("match", "Can only match character values if x is categorical")
			}
			d <- levels(x)[[1]]
			pos <- match(d[,2], table, nomatch, incomparables)
			ids <- d[,1]
			levels(x) <- NULL
			return(app(x, function(i) {
				j <- match(i, ids)
				ifelse(is.na(j), as.integer(nomatch), pos[j])
			}))
		}
		app(x, function(i) match(i, table, nomatch, incomparables))
	}
)


setMethod("%in%", signature(x="SpatRaster"),
	function(x, table) {

		table <- unique(table)
		if (is.character(table)) {
			if (nlyr(x) > 1) {
				return(rast(lapply(x, function(i) i %in% table)))
			}
			table <- getCatIDs(x, table)
			if (length(table) == 0) {
				return(as.logical(x*0))
			}
		}
		opt <- spatOptions("", FALSE, list())
		x@pntr <- x@pntr$is_in(table, opt)
		messages(x, "%in%")
	}
)

#setMethod("%in%", signature(x="SpatRaster", table="ANY"),
#	function(x, table) {
#		out <- rast(x)
#		readStart(x)
#		on.exit(readStop(x))
#		nc <- ncol(out)
#		b <- writeStart(out, filename="", overwrite=FALSE, sources=sources(x), wopt=list())
#		for (i in 1:b$n) {
#			v <- readValues(x, b$row[i], b$nrows[i], 1, nc, TRUE)
#			v <- v %in% table
#			writeValues(out, v, b$row[i], b$nrows[i])
#		}
#		writeStop(out)
#	}
#)


