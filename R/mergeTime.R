
if (!isGeneric("fillTime")) {setGeneric("fillTime", function(x, ...) standardGeneric("fillTime"))}

setMethod("fillTime", signature(x="SpatRaster"),
	function(x, filename="", ...)  {
		opt <- spatOptions(filename, ...)
		x@pntr <- x@pntr$fillTime(opt)
		messages(x, "fillTime")
	}
)


if (!isGeneric("mergeTime")) {setGeneric("mergeTime", function(x, ...) standardGeneric("mergeTime"))}

setMethod("mergeTime", signature(x="SpatRasterDataset"),
	function(x, fun="mean", filename="", ...)  {
		txtfun <- .makeTextFun(fun)
		if (inherits(txtfun, "character") && (txtfun %in% .cpp_funs)) {
			opt <- spatOptions(filename, ...)
			out <- rast()
			out@pntr <- x@pntr$mergeTime(txtfun, FALSE, opt)
			return(messages(out, "mergeTime"))
		}

		# the layer to use for each unique time stamp, for each SpatRaster (zero if there is none)
		tab <- x@pntr$timeTable()
		messages(x, "mergeTime")
		tab <- do.call(cbind, tab[-1])
		runs <- rle(apply(tab > 0, 1, function(i) paste(which(i), collapse=" ")))$lengths
		runs <- split(1:nrow(tab), rep(seq_along(runs), runs))
		out <- lapply(runs, function(i) {
				s <- which(tab[i[1], ] > 0)
				r <- lapply(s, function(j) x[j][[ tab[i, j] ]])
				if (length(r) == 1) r[[1]] else app(sds(r), fun)
			})
		out <- rast(unname(out))
		out@pntr <- x@pntr$setMergedTime(out@pntr)
		out <- messages(out, "mergeTime")
		if (filename != "") {
			out <- writeRaster(out, filename, ...)
		}
		out
	}
)

