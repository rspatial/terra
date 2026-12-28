# Author: Robert J. Hijmans
# Date:  October 2018
# Version 1.0
# License GPL v3


format_ym <- function(x) {
	y <- floor(x)
	m <- round((x-y) * 12 + 1)
	m <- month.abb[m]
	paste(y, m, sep="-")
}

# seconds between local time and UTC. The time zone data are not available in C++
time_offset <- function(x, tz) {
	if (is.null(tz) || (tz[1] %in% c("", "UTC", "GMT"))) return(0[0])
	g <- as.POSIXlt(.POSIXct(as.numeric(x), tz[1]))$gmtoff
	g[is.na(g)] <- 0
	as.numeric(g)
}

raster_time_offset <- function(x) {
	time_offset(x@pntr$time, x@pntr$timezone)
}


setMethod("has.time", signature(x="SpatRaster"),
	function(x) {
		x@pntr$hasTime
	}
)


setMethod("timeInfo", signature(x="SpatRaster"),
	function(x) {
		time <- x@pntr$hasTime
		if (time) {
			step <- x@pntr$timestep
			cal <- x@pntr$calendar
			if (cal == "") cal <- "standard"
			if (step == "seconds") {
				data.frame(time=time, step=step, zone=x@pntr$timezone, calendar=cal)
			} else {
				data.frame(time=time, step=step, zone="", calendar=cal)
			}
		} else {
			data.frame(time=time, step="", zone="", calendar="")
		}
	}
)


setMethod("timeInfo", signature(x="SpatRasterDataset"),
	function(x) {
		t(sapply(x, timeInfo))
	}
)


# exact dates (that may not exist in the standard calendar) as text
time_as_text <- function(x, step=x@pntr$timestep) {
	if (!x@pntr$hasTime) return(rep(NA_character_, nlyr(x)))
	out <- x@pntr$timeText(step, raster_time_offset(x))
	out[out == ""] <- NA
	out
}

# numbers that are in order and evenly spaced. For a non-standard calendar these
# are the numbers as stored, because dates may be duplicated or missing
time_axis <- function(x) {
	if ((x@pntr$calendar == "") || (!(x@pntr$timestep %in% c("seconds", "days")))) {
		time(x)
	} else {
		time(x, "raw")
	}
}

# set stored numbers (see time_axis)
set_time_axis <- function(x, value, step, calendar, zone="UTC") {
	x@pntr <- x@pntr$deepcopy()
	if (!x@pntr$setTime(as.numeric(value), step, zone, calendar)) {
		error("time<-", "cannot set these values")
	}
	x
}


#setMethod("time", signature(x="SpatVector"),
#	function(x, format="") {
#		cls <- sapply(values(x[1,]), function(i) { a = class(i); a[length(a)] })
#		i <- which(cls %in% c("Date", "POSIXt"))[1]
#		if (is.na(i)) {
#			return(rep(NA, nrow(x)))
#		} else {
#			d <- x[,i,drop=TRUE][,,drop=TRUE]
#			if (format != "") {
#				steps <- c("seconds", "days", "months", "years", "yearmonths")
#				format <- match.arg(tolower(format), steps)
#				if (!(format %in% steps)) {
#					error("time", "not a valid time format")
#				}
#				tstep <- ifelse(cls[i]=="Date", "days", "seconds")
#				if (format == "seconds") {
#					if (tstep != "seconds") {
#						error("time", "cannot extract seconds from Dates")
#					}
#					d
#				} else if (format == "days") {
#					as.Date(d)
#				} else if (format == "yearmonths") {
#					y <- as.integer(format(d, "%Y"))
#					y + (as.integer(format(d, "%m"))-1)/12
#				} else if (format == "months") {
#					as.integer(format(d, "%m"))
#				} else if (format == "years") {
#					as.integer(format(d, "%Y"))
#				}
#			} else {
#				d
#			}
#		}
#	}
#)

setMethod("time", signature(x="SpatRaster"),
	function(x, format="") {
		if (!x@pntr$hasTime) {
			return(rep(NA, nlyr(x)))
		}
		if (format != "") {
			steps <- c("seconds", "days", "months", "years", "yearmonths", "raw", "text")
			format <- match.arg(tolower(format), steps)
			if (format == "text") return(time_as_text(x))
		} else {
			format <- x@pntr$timestep
		}
		d <- x@pntr$timeValues(format, raster_time_offset(x))
		messages(x, "time")
		if (format == "seconds") {
			tz <- x@pntr$timezone
			if (tz == "") tz <- "UTC"
			.POSIXct(d, tz)
		} else if (format == "days") {
			as.Date(d, origin="1970-01-01")
		} else if (format %in% c("months", "years")) {
			as.integer(d)
		} else {
			d
		}
	}
)

setMethod("time", signature(x="SpatRasterDataset"),
	function(x, format="") {
		lapply(x,time, format=format)
	}
)

setMethod("time<-", signature(x="SpatRaster"),
	function(x, tstep="", calendar="standard", value)  {
		if (missing(value)) {
			value <- tstep
			tstep <- ""
		}
		x@pntr <- x@pntr$deepcopy()
		if (is.null(value)) {
			x@pntr$setTime(0[0], "remove", "", "")
			return(x)
		}
		calendar <- match.arg(tolower(calendar), c("standard", "360_day", "noleap", "365_day"))
		if (inherits(value, "character") && (calendar == "standard")) {
			error("time<-", "value cannot be a character type")
		}
		if (length(value) != nlyr(x)) {
			error("time<-", "length(value) != nlyr(x)")
		}
		if (tstep != "") {
			tstep <- match.arg(as.character(tstep), c("seconds", "days", "months", "years", "yearmonths", "raw"))
		}
		## may not be necessary
		if (tstep == "seconds") tstep <- ""

		if (inherits(value, "character")) {
			x@pntr$setTimeText(value, tstep, calendar)
			return(messages(x, "time<-"))
		}
		tzone <- "UTC"
		type <- "number"
		if (inherits(value, "Date")) {
			type <- "days"
			value <- floor(as.numeric(value))
		} else if (inherits(value, "POSIXt")) {
			type <- "seconds"
			tzone <- attr(value, "tzone")[1]
			if (is.null(tzone)) tzone <- "UTC"
			value <- as.POSIXct(value)
		} else if (inherits(value, "yearmon")) {
			type <- "yearmon"
		}
		offset <- if (type == "seconds") time_offset(value, tzone) else 0[0]
		x@pntr$setTimeValues(as.numeric(value), type, tstep, tzone, calendar, offset)
		messages(x, "time<-")
	}
)


setMethod("time<-", signature(x="SpatRasterDataset"),
	function(x, tstep="", value)  {

		if (missing(value)) {
			value <- tstep
			tstep <- ""
		}

		tstep <- rep_len(tstep, length(x))

		if (is.list(value)) {
			if (length(x) != length(value)) {
				error("time<-", "the list should have the same length as 'x'")
			}
			for (i in seq_along(value)) {
				r <- x[i]
				time(r, tstep=tstep[i]) <- value[[i]]
				x[i] <- r
			}
		} else {
			if (length(unique(nlyr(x))) > 1) {
				error("time<-", "not all SpatRasters have the same number of layers")
			}
			for (i in 1:length(x)) {
				r <- x[i]
				time(r, tstep=tstep[i]) <- value
				x[i] <- r
			}
		}
		x
	}
)


setMethod("depth", signature(x="SpatRaster"),
	function(x) {
		x@pntr$depth
	}
)

setMethod("depthName", signature(x="SpatRaster"),
	function(x) {
		x@pntr$get_depth_name()
	}
)

setMethod("depthName<-", signature(x="SpatRaster"),
	function(x, value) {
		x <- deepcopy(x)
		x@pntr$set_depth_name(value)
		x
	}
)


setMethod("depthUnit", signature(x="SpatRaster"),
	function(x) {
		x@pntr$get_depth_unit()
	}
)

setMethod("depthUnit<-", signature(x="SpatRaster"),
	function(x, value) {
		x <- deepcopy(x)
		x@pntr$set_depth_unit(value)
		x
	}
)

setMethod("depth<-", signature(x="SpatRaster"),
	function(x, value)  {
		x@pntr <- x@pntr$deepcopy()
		if (is.null(value)) {
			x@pntr$setDepth(0[0])
			return(x)
		}
		value <- as.numeric(value)
		if (any(is.na(value))) {
			error("depth<-", "NAs are not allowed")
		}
		if (! x@pntr$setDepth(value)) {
			error("depth<-", "cannot set these  values")
		}
		return(x)
	}
)

setMethod("linearUnits", signature(x="SpatRaster"),
	function(x) {
		.getLinearUnits(crs(x))
	}
)

setMethod("linearUnits", signature(x="SpatVector"),
	function(x) {
		.getLinearUnits(crs(x))
	}
)

setMethod("units", signature(x="SpatRaster"),
	function(x) {
		x@pntr$units
	}
)

setMethod("units<-", signature(x="SpatRaster"),
	function(x, value)  {
		if (is.null(value) || all(is.na(value))) {
			value <- ""
		} else {
			value <- as.character(value)
		}
		x@pntr <- x@pntr$deepcopy()
		if (! x@pntr$set_units(value)) {
			error("units<-", "cannot set these  values")
		}
		return(x)
	}
)


setMethod("units", signature(x="SpatRasterDataset"),
	function(x) {
		x@pntr$units
	}
)

setMethod("units<-", signature(x="SpatRasterDataset"),
	function(x, value)  {
		value <- as.character(value)
		x@pntr <- x@pntr$deepcopy()
		x@pntr$units <- value
		return(x)
	}
)

