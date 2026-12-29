# time of SpatRaster layers

Get or set the time of the layers of a SpatRaster. Time can be stored as
[`POSIXlt`](https://rdrr.io/r/base/DateTimeClasses.html) (date and time,
with a resolution of seconds, and a time zone),
[`Date`](https://rdrr.io/r/base/Dates.html), "months", "years", or
"yearmonths".

`timeInfo` and `has.time` are helper functions to understand what a time
data a SpatRaster has.

## Usage

``` r
# S4 method for class 'SpatRaster'
has.time(x)

# S4 method for class 'SpatRaster'
time(x, format="")

# S4 method for class 'SpatRaster'
time(x, tstep = "", calendar = "standard") <- value

# S4 method for class 'SpatRaster'
timeInfo(x)
```

## See also

[`depth`](https://rspatial.github.io/terra/reference/depth.md)

## Arguments

- x:

  SpatRaster or SpatRasterDataset

- format:

  One of "", "seconds" (POSIXlt), "days" (Date), "yearmonths" (decimal
  years), "years", "months", "raw" (the numbers as stored), or "text".
  Use "text" to get the exact dates if the calendar is not standard (see
  Details). If "", the returned format is (based on) the format that was
  used to set the time

- calendar:

  character. One of "standard", "360_day" (each month has 30 days) or
  "noleap" (there is no February 29; "365_day" is a synonym). See
  Details

- value:

  `Date`, `POSIXt`, `yearmon` (defined in package zoo), or numeric. If
  `calendar` is not "standard" it can also be text formatted as
  "yyyy-mm-dd" or "yyyy-mm-dd hh:mm:ss"

- tstep:

  One of "years", "months", "yearmonths". Used when `value` is numeric.
  Ignored when `value` is of type `Date`, `POSIXt`, or `yearmon`

## Value

`time`: POSIXlt, Date, or numeric `timeInfo`: data.frame with time step,
time zone (if available) and calendar information `has.time`: logical

## Details

The output of climate models may use a calendar in which all years have
360 days (12 months of 30 days) or 365 days (no leap years). The
calendar is read from NetCDF files, and it is kept when writing to file
with
[`writeCDF`](https://rspatial.github.io/terra/reference/writeCDF.md) or
[`writeRaster`](https://rspatial.github.io/terra/reference/writeRaster.md).
It is used by
[`tapp`](https://rspatial.github.io/terra/reference/tapp.md),
[`fillTime`](https://rspatial.github.io/terra/reference/fillTime.md) and
[`mergeTime`](https://rspatial.github.io/terra/reference/mergeTime.md).

Some dates of the "360_day" calendar, such as February 30, do not exist
in the standard calendar and cannot be represented by a `Date` or
`POSIXlt`. For these dates, `time` returns the last day of the month,
with a warning. This means that there can be duplicate dates. You can
use `time(x, "text")` to get the original dates.

Note that `time(y) <- time(x)` sets the standard calendar. To also copy
the calendar you can use
`time(y, calendar="360_day") <- time(x, "text")`. If SpatRasters with
different calendars are combined, the time is converted to the standard
calendar, with a warning.

## Examples

``` r
s <- rast(system.file("ex/logo.tif", package="terra"))   

# Date"
d <- as.Date("2001-05-04") + 0:2
time(s) <- d
time(s)
#> [1] "2001-05-04" "2001-05-05" "2001-05-06"

# POSIX (date/time with a resolution of seconds)
time(s) <- as.POSIXlt(d)
time(s)
#> [1] "2001-05-04 UTC" "2001-05-05 UTC" "2001-05-06 UTC"

# with time zone
time(s) <- as.POSIXlt(Sys.time(), "America/New_York") + 0:2
time(s)
#> [1] "2026-12-29 13:44:54 EST" "2026-12-29 13:44:55 EST"
#> [3] "2026-12-29 13:44:56 EST"
timeInfo(s)
#>   time    step             zone calendar
#> 1 TRUE seconds America/New_York standard

# years
time(s, tstep="years") <- 2000 + 0:2
s
#> class       : SpatRaster
#> size        : 77, 101, 3  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 101, 0, 77  (xmin, xmax, ymin, ymax)
#> coord. ref. : Cartesian (Meter)
#> source      : logo.tif
#> colors rgb  : 1, 2, 3
#> names       : red, green, blue
#> min values  :   0,     0,    0
#> max values  : 255,   255,  255
#> time (years): 2000-00-00 to 2002-00-00 (3 steps)

time(s, tstep="months") <- 1:3
s 
#> class       : SpatRaster
#> size        : 77, 101, 3  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 101, 0, 77  (xmin, xmax, ymin, ymax)
#> coord. ref. : Cartesian (Meter)
#> source      : logo.tif
#> colors rgb  : 1, 2, 3
#> names       : red, green, blue
#> min values  :   0,     0,    0
#> max values  : 255,   255,  255
#> time (mnts) : 0000-01-00 to 0000-03-00 (3 steps)

# calendar with 30 days in each month
time(s, calendar="360_day") <- c("2001-02-29", "2001-02-30", "2001-03-01")
s
#> class       : SpatRaster
#> size        : 77, 101, 3  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 101, 0, 77  (xmin, xmax, ymin, ymax)
#> coord. ref. : Cartesian (Meter)
#> source      : logo.tif
#> colors rgb  : 1, 2, 3
#> names       : red, green, blue
#> min values  :   0,     0,    0
#> max values  : 255,   255,  255
#> time (days) : 2001-02-29 to 2001-03-01 (3 steps) [360_day calendar]
time(s, "text")
#> [1] "2001-02-29" "2001-02-30" "2001-03-01"
time(s, "months")
#> [1] 2 2 3
timeInfo(s)
#>   time step zone calendar
#> 1 TRUE days       360_day
```
