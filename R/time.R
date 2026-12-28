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

yearweek <- function(d) {
	y <- as.integer(strftime(d, format = "%Y"))
	w <- strftime(d, format = "%V")
	m <- strftime(d, format = "%m")
	i <- w > "51" & m=="01"
	y[i] <- y[i] - 1
	i <- w=="01" & m=="12"
	y[i] <- y[i] + 1
	yy <- as.character(y)
	i <- nchar(yy) < 4
	yy[i] <- formatC(y[i], width=4, flag="0")	
	paste0(yy, w)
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


# year, month, day, hour, minute, second, day of the year; in the calendar of x
time_parts <- function(x) {
	p <- matrix(x@pntr$getTimeParts(), ncol=7, byrow=TRUE)
	p[x@pntr$time == -2^63, ] <- NA
	colnames(p) <- c("year", "month", "day", "hour", "minute", "second", "doy")
	p
}

# exact dates (that may not exist in the standard calendar) as text
time_as_text <- function(x, step=x@pntr$timestep) {
	if (!x@pntr$hasTime) return(rep(NA_character_, nlyr(x)))
	if (step == "raw") return(as.character(time(x, "raw")))
	if ((x@pntr$calendar == "") && (step %in% c("seconds", "days"))) {
		d <- time(x, step)
		return(if (step == "days") format(d) else format(d, "%Y-%m-%d %H:%M:%S"))
	}
	p <- time_parts(x)
	y <- formatC(p[,1], width=4, flag="0", format="d")
	if (step == "years") {
		out <- y
	} else if (step == "months") {
		out <- sprintf("%02d", p[,2])
	} else if (step == "yearmonths") {
		out <- sprintf("%s-%02d", y, p[,2])
	} else {
		out <- sprintf("%s-%02d-%02d", y, p[,2], p[,3])
		if (step == "seconds") {
			out <- sprintf("%s %02d:%02d:%02d", out, p[,4], p[,5], p[,6])
		}
	}
	out[is.na(p[,1])] <- NA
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
set_time_axis <- function(x, value, step, calendar) {
	x@pntr <- x@pntr$deepcopy()
	if (!x@pntr$setTime(as.numeric(value), step, "UTC", calendar)) {
		error("time<-", "cannot set these values")
	}
	x
}


time_as_seconds <- function(x) {
	d <- x@pntr$getStandardTime()
	d <- strptime("1970-01-01", "%Y-%m-%d", tz="UTC") + d
	tz <- x@pntr$timezone
	if (!(tz %in% c("", "UTC"))) {
		attr(d, "tzone") = tz
	}
	d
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
		d <- x@pntr$time
		d[d == -2^63] <- NA
		tstep <- x@pntr$timestep
		
		if (format != "") {
			steps <- c("seconds", "days", "months", "years", "yearmonths", "raw", "text")
			format <- match.arg(tolower(format), steps)
			if (format == "raw") return(d)
			if (format == "text") return(time_as_text(x))
			
			if ((format == "months") && (tstep == "years")) {
				error("time", "cannot extract months from years-time")
			} else if ((format == "years") && (tstep %in% c("months"))) {
				error("time", "cannot extract years from months-time")
			} else if ((format == "yearmonths") && (tstep %in% c("months", "years"))) {
				error("time", "cannot extract yearmonths from this type of time data")
			} else if ((format == "seconds") && (tstep != "seconds")) {
				error("time", "cannot extract seconds from this type of time data")
			} else if ((format == "days") && (!(tstep %in% c("seconds", "days")))) {
				error("time", "cannot extract days from this type of time data")
			}
		} else if (tstep == "raw") {
			return(d)
		} else {
			format = tstep
		}

		if (x@pntr$calendar != "") {
			if (format %in% c("seconds", "days")) {
				p <- time_parts(x)
				d <- x@pntr$getStandardTime()
				d[d == -2^63] <- NA
				pd <- as.POSIXlt(as.POSIXct("1970-01-01", tz="UTC") + d)
				if (any(pd$mday != p[,"day"], na.rm=TRUE)) {
					warn("time", paste0("some dates of the ", x@pntr$calendar, " calendar do not exist in the standard calendar.\nThe last day of the month is used instead. See time(x, 'text') for the original dates"))
				}
			} else {
				p <- time_parts(x)
				if (format == "yearmonths") return(p[,"year"] + (p[,"month"]-1)/12)
				if (format == "months") return(p[,"month"])
				return(p[,"year"])
			}
		}
		
		
		tz <- x@pntr$timezone
		tz[tz == ""] <- "UTC"
		d <- strptime("1970-01-01", "%Y-%m-%d", tz="UTC") + d
		attr(d, "tzone") = tz
		if (format == "seconds") {
			return(d)
		}
		
		if (format == "days") {
		# first use format to avoid time zone trouble #1896
		#	as.Date(format(d, "%Y-%m-%d"))
		# above does not work with negative years. #1951	
			as.Date(d, tz=tz)
		} else if (format == "yearmonths") {
			y <- as.integer(format(d, "%Y"))
			y + (as.integer(format(d, "%m"))-1)/12
		} else if (format == "months") {
			as.integer(format(d, "%m"))
		} else if (format == "years") {
			as.integer(format(d, "%Y"))
#		} else if (format == "yearweeks") {
#			yearweek(as.Date(d))
		} else { # ???
			d
		}
	}
)

setMethod("time", signature(x="SpatRasterDataset"),
	function(x, format="") {
		lapply(x,time, format=format)
	}
)

posix_from_ym <- function(y, m) {
	y <- floor(y)
	i <- ((y < 0) | (y > 9999))
	if (any(i)) {
		d <- paste(paste(rep("1900", length(y)), m, "15", sep="-"), "12:00:00")
		d[!i] <- paste(paste(y[!i], m, "15", sep="-"), "12:00:00")
		d <- as.POSIXlt(d, format="%Y-%m-%d %H:%M:%S", tz="UTC")
		for (j in i) {
			d$year[j] = y[j] - 1900
		}
		d
	} else {
		d <- paste(paste(y, m, "15", sep="-"), "12:00:00")
		as.POSIXlt(d, format="%Y-%m-%d %H:%M:%S", tz="UTC")
	}
}


# parse text such as "2001-02-30" or "2001-02-30 12:00:00"
text_to_time <- function(x, value, calendar) {
	pat <- "^(-?[0-9]+)-([0-9]{1,2})-([0-9]{1,2})([ T]([0-9]{1,2}):([0-9]{2})(:([0-9]{2}))?)?$"
	value <- trimws(value)
	if (!isTRUE(all(grepl(pat, value)))) {
		error("time<-", "text must be formatted as 'yyyy-mm-dd' or 'yyyy-mm-dd hh:mm:ss'")
	}
	p <- sapply(c(1,2,3,5,6,8), function(i) sub(pat, paste0("\\", i), value))
	p[p == ""] <- "0"
	p <- matrix(as.integer(p), ncol=6)
	out <- x@pntr$dates_to_time(as.vector(t(p)), calendar)
	if (any(out == -2^63)) {
		i <- which(out == -2^63)[1]
		error("time<-", paste0("'", value[i], "' is not a valid date in this calendar"))
	}
	list(time=out, step=ifelse(any(grepl(":", value)), "seconds", "days"))
}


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
		if (calendar == "365_day") calendar <- "noleap"
		if (inherits(value, "character") && (calendar == "standard")) {
			error("time<-", "value cannot be a character type")
		}
		if (length(value) != nlyr(x)) {
			error("time<-", "length(value) != nlyr(x)")
		}
		if (tstep != "") {
			tstep = match.arg(as.character(tstep), c("seconds", "days", "months", "years", "yearmonths", "raw"))
		}
		## may not be necessary
		if (tstep == "seconds") tstep = ""
		
		if (calendar != "standard") {
			return(set_calendar_time(x, value, tstep, calendar))
		}

		tzone <- "UTC"
		stept <- ""
		if (inherits(value, "Date")) {
			value <- as.POSIXlt(value)
			if (tstep == "") stept <- "days"
		} else if (inherits(value, "POSIXt")) {
			if (tstep == "") stept <- "seconds"
			tzone <- attr(value[1], "tzone")[1]
			if (is.null(tzone)) tzone = "UTC"
		} else if (inherits(value, "yearmon")) {
			value <- as.numeric(value)
			year <- floor(value)
			month <- round(12 * (value - year) + 1)
			value <- posix_from_ym(value, month)
			if (tstep == "") stept <- "yearmonths"
		} 
		
		if (stept == "") {
			stept = tstep
			if (tstep == "years") {
				if (is.numeric(value)) {
					value <- posix_from_ym(value, "6")
				} else {
					value <- as.integer(strftime(value, format = "%Y", tz=tzone))
					value <- posix_from_ym(value, "6")
				}
			} else if (tstep == "months") {
				if (is.numeric(value)) {
					value <- floor(value)
				} else {
					value <- as.integer(strftime(value, format = "%m", tz=tzone))
				}
				if (!all(value %in% 1:12)) {
					error("date<-", "months should be between 1 and 12")
				}
				value <- posix_from_ym(1970, value)
			} else if (tstep == "yearmonths") {
				if (is.numeric(value)) {
					y <- as.integer(substr(value, 1, 4))
					m <- value - (y * 100)
				} else {
					y <- as.integer(strftime(value, format = "%Y", tz=tzone))
					m <- as.integer(strftime(value, format = "%m", tz=tzone))
				}
				if (!all(m %in% 1:12)) {
					error("date<-", "months should be between 1 and 12")
				}
				value <- posix_from_ym(y, m)
			#} else if (tstep == "days") {
			#	print(value)
			#	value <- as.Date(value)
			#	stept = tstep
			} else if (tstep == "") {
				stept <- "raw"
			}
		}
		if (any(is.na(value))) {
			if (!all(is.na(value))) {
				error("time<-", "NAs are not allowed in time values (unless they are all NA)")
			}
			value <- value[0]
			stept <- "remove"
		}
		
		if (!x@pntr$setTime(as.numeric(value), stept, tzone, "")) {
			error("time<-", "cannot set these values")
		}
		return(x)
	}
)


# time<- for a non-standard calendar
set_calendar_time <- function(x, value, tstep, calendar) {
	if (any(is.na(value))) {
		error("time<-", "NAs are not allowed in time values")
	}
	if (inherits(value, "character")) {
		v <- text_to_time(x, value, calendar)
		step <- ifelse(tstep == "", v$step, tstep)
		return(set_time_axis(x, v$time, step, calendar))
	}
	# use the time<- method for the standard calendar to interpret the values
	r <- rast(nrows=1, ncols=1, nlyrs=length(value))
	time(r, tstep) <- value
	step <- r@pntr$timestep
	if (step %in% c("raw", "months")) {
		error("time<-", paste0("a calendar cannot be used with time step '", step, "'"))
	}
	tz <- r@pntr$timezone
	if ((step == "seconds") && (!(tz %in% c("", "UTC", "GMT")))) {
		error("time<-", "the time zone must be UTC if a calendar is used")
	}
	p <- time_parts(r)[, 1:6, drop=FALSE]
	d <- x@pntr$dates_to_time(as.vector(t(p)), calendar)
	bad <- d == -2^63
	if (any(bad)) {
		warn("time<-", paste("some dates do not exist in the", calendar, "calendar. The last day of the month is used instead"))
		p[bad, 3] <- if (calendar == "360_day") 30 else 28
		d <- x@pntr$dates_to_time(as.vector(t(p)), calendar)
	}
	set_time_axis(x, d, step, calendar)
}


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

