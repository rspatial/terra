\name{time}

\alias{time}
\alias{time,SpatRaster-method}
\alias{time,SpatRasterDataset-method}
\alias{has.time}
\alias{has.time,SpatRaster-method}
\alias{has.time,SpatRasterDataset-method}
\alias{time<-}
\alias{time<-,SpatRaster-method}
\alias{time<-,SpatRasterDataset-method}
\alias{timeInfo}
\alias{timeInfo,SpatRaster-method}
\alias{timeInfo,SpatRasterDataset-method}

  
\title{time of SpatRaster layers}

\description{
Get or set the time of the layers of a SpatRaster. Time can be stored as \code{\link{POSIXlt}} (date and time, with  a resolution of seconds, and a time zone), \code{\link{Date}}, "months", "years", or "yearmonths". 

\code{timeInfo} and \code{has.time} are helper functions to understand what a time data a SpatRaster has.
}

\usage{
\S4method{has.time}{SpatRaster}(x)

\S4method{time}{SpatRaster}(x, format="")

\S4method{time}{SpatRaster}(x, tstep="", calendar="standard")<-value

\S4method{timeInfo}{SpatRaster}(x)
}

\seealso{\code{\link{depth}}}


\arguments{
  \item{x}{SpatRaster or SpatRasterDataset}
  \item{format}{One of "", "seconds" (POSIXlt), "days" (Date), "yearmonths" (decimal years), "years", "months", "raw" (the numbers as stored), or "text". Use "text" to get the exact dates if the calendar is not standard (see Details). If "", the returned format is (based on) the format that was used to set the time}
  \item{calendar}{character. One of "standard", "360_day" (each month has 30 days) or "noleap" (there is no February 29; "365_day" is a synonym). See Details}
  \item{value}{\code{Date}, \code{POSIXt}, \code{yearmon} (defined in package zoo), or numeric. If \code{calendar} is not "standard" it can also be text formatted as "yyyy-mm-dd" or "yyyy-mm-dd hh:mm:ss"}
  \item{tstep}{One of "years", "months", "yearmonths". Used when \code{value} is numeric. Ignored when \code{value} is of type \code{Date}, \code{POSIXt}, or \code{yearmon}}
}

\value{
\code{time}: POSIXlt, Date, or numeric
\code{timeInfo}: data.frame with time step, time zone (if available) and calendar information
\code{has.time}: logical
}


\details{
The output of climate models may use a calendar in which all years have 360 days (12 months of 30 days) or 365 days (no leap years). The calendar is read from NetCDF files, and it is kept when writing to file with \code{\link{writeCDF}} or \code{\link{writeRaster}}. It is used by \code{\link{tapp}}, \code{\link{fillTime}} and \code{\link{mergeTime}}. 

Some dates of the "360_day" calendar, such as February 30, do not exist in the standard calendar and cannot be represented by a \code{Date} or \code{POSIXlt}. For these dates, \code{time} returns the last day of the month, with a warning. This means that there can be duplicate dates. You can use \code{time(x, "text")} to get the original dates.

Note that \code{time(y) <- time(x)} sets the standard calendar. To also copy the calendar you can use \code{time(y, calendar="360_day") <- time(x, "text")}. If SpatRasters with different calendars are combined, the time is converted to the standard calendar, with a warning.
}


\examples{
s <- rast(system.file("ex/logo.tif", package="terra"))   

# Date"
d <- as.Date("2001-05-04") + 0:2
time(s) <- d
time(s)

# POSIX (date/time with a resolution of seconds)
time(s) <- as.POSIXlt(d)
time(s)

# with time zone
time(s) <- as.POSIXlt(Sys.time(), "America/New_York") + 0:2
time(s)
timeInfo(s)

# years
time(s, tstep="years") <- 2000 + 0:2
s

time(s, tstep="months") <- 1:3
s 

# calendar with 30 days in each month
time(s, calendar="360_day") <- c("2001-02-29", "2001-02-30", "2001-03-01")
s
time(s, "text")
time(s, "months")
timeInfo(s)
}

\keyword{spatial}

