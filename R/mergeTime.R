
if (!isGeneric("fillTime")) {setGeneric("fillTime", function(x, ...) standardGeneric("fillTime"))}

setMethod("fillTime", signature(x="SpatRaster"),
	function(x, filename="", ...)  {
		tm <- time_axis(x)
		step <- x@pntr$timestep
		cal <- x@pntr$calendar
		if (any(is.na(tm))) {
			error("fillTime", "NA in time values")
		}
		if (any(table(tm)>1)) {
			error("fillTime", "duplicate time values")
		}
		if (length(tm) < 2) { # nothing to fill
			if (filename != "") {
				return(writeRaster(x, filename, ...))
			}
			return(x)
		}
		if (is.unsorted(tm)) {
			warn("mergeTimelines", "sorting layers")
			ord <- order(tm)
			x <- x[[ ord ]]
			tm <- tm[ord]
		}
		d <- data.frame(time=seq(min(tm), max(tm), min(diff(tm))))
		d <- merge(d, data.frame(time=tm, tm=tm), by=1, all.x=TRUE)
		b <- (!is.na(d[,2])) + 0
		b <- cumsum(b) * b
		if (any(b==0)) {
			mx <- max(b)
			b[b==0] <- mx+1
			r <- init(rast(x, nlyr=1), NA)
			x <- c(x, r)
			x <- x[[b]]
		}
		if ((cal != "") && (step %in% c("seconds", "days"))) {
			x <- set_time_axis(x, d[,1], step, cal)
		} else {
			time(x) <- d[,1]
		}
		if (filename != "") {
			writeRaster(x, filename, ...)
		} else {
			x
		}
	}
)


if (!isGeneric("mergeTime")) {setGeneric("mergeTime", function(x, ...) standardGeneric("mergeTime"))}

setMethod("mergeTime", signature(x="SpatRasterDataset"),
	function(x, fun="mean", filename="", ...)  {
		cals <- sapply(1:length(x), function(i) x[i]@pntr$calendar)
		steps <- sapply(1:length(x), function(i) x[i]@pntr$timestep)
		cal <- cals[1]
		# stored numbers can be used if they mean the same thing for each SpatRaster
		exact <- (cal != "") && all(cals == cal) && all(steps == steps[1]) && (steps[1] %in% c("seconds", "days"))
		if (exact) {
			tim <- lapply(1:length(x), function(i) time_axis(x[i]))
		} else {
			if (any(cals != cal)) {
				warn("mergeTime", "the time data use different calendars and were converted to the standard calendar")
			}
			tim <- lapply(1:length(x), function(i) time(x[i]))
		}
		if (any(sapply(tim, function(i) any(is.na(i))))) {
			error("mergeTime", "NA in time values")
		}
		if (any(sapply(tim, function(i) any(table(i)>1)))) {
			error("mergeTime", "duplicate time values")
		}
		us <- sapply(tim, is.unsorted)
		if (any(us)) {
			warn("mergeTime", paste("sorting layers of SpatRaster:", paste(us, collapse=", ")))
			us <- which(us)
			for (i in us) {
				ord <- order(tim[[i]])
				x[i] <- x[i][[ ord ]]
				tim[[i]] <- tim[[i]][ord]
			}
		}
		z <- data.frame(time=sort(unique(do.call(c, tim))))
		for (i in 1:length(tim)) {
			d <- data.frame(tim[[i]],tim[[i]])
			names(d) <- c("time", paste0("x", i))
			z <- merge(z, d, by=1, all.x=TRUE)
		}
		b <- (!is.na(z)) + 0
		y <- apply(b, 1, function(i) paste(i, collapse=""))
		r <- rep(1, length(y))
		for (i in seq_along(y)[-1]) {
			if (y[i] == y[i-1]) {
				r[i] <- r[i-1]
			} else {
				r[i] <- r[i-1] + 1
			}
		}
		u <- unique(r)
		out <- list()
		d <- matrix(apply(b, 2, cumsum), ncol=ncol(b)) * b
		for (i in u) {
			zz <- z[r==i, ,drop=FALSE]
			dd <- d[r==i, -1, drop=FALSE]
			tim <- zz[,1]
			s <- which(colSums(is.na(zz[,-1,drop=FALSE])) == 0)
			if (length(s) == 1) {
				out[[i]] <- x[s][[ dd[,s] ]]
			} else {
				ss <- x[s]
				for (j in 1:length(s)) {
					ss[j] = ss[j][[ dd[, s[j]] ]]
				}
				out[[i]] <- app(ss, fun)
				if (exact) {
					out[[i]] <- set_time_axis(out[[i]], tim, steps[1], cal)
				} else {
					time(out[[i]]) <- tim
				}
			}
		}
		out <- rast(out)
		if (filename != "") {
			out <- writeRaster(out, filename, ...)
		}
		out
	}
)


