
# non-standard calendars: 360_day and noleap

ras <- function(n) rast(nrows=2, ncols=2, nlyr=n, vals=rep(1:n, each=4))

## --- setting and getting time ------------------------------------------------
r <- ras(4)
txt <- c("2001-02-28", "2001-02-29", "2001-02-30", "2001-03-01")
time(r, calendar="360_day") <- txt
expect_equal(time(r, "text"), txt)
expect_equal(timeInfo(r)$calendar, "360_day")
expect_equal(timeInfo(r)$step, "days")
expect_equal(diff(time(r, "raw")), rep(86400, 3))
expect_warning(time(r))
expect_equal(suppressWarnings(time(r)), as.Date(c("2001-02-28", "2001-02-28", "2001-02-28", "2001-03-01")))
# no warning if all dates exist
expect_silent(time(r[[c(1,4)]]))
expect_silent(time(r, "months"))
expect_equal(time(r, "months"), c(2,2,2,3))
expect_equal(time(r, "years"), rep(2001, 4))
expect_silent(show(r))
# leap year
time(r, calendar="360_day") <- sub("2001", "2000", txt)
expect_warning(time(r))
expect_silent(time(r[[c(1,2,4)]]))

# before 1970
txt <- c("1859-12-30", "1860-01-01", "1969-12-30", "1970-01-01")
time(r, calendar="360_day") <- txt
expect_equal(time(r, "text"), txt)
time(r, calendar="noleap") <- txt
expect_equal(time(r, "text"), txt)
expect_equal(time(r), as.Date(txt))

# date and time
txt <- c("2001-02-29 06:00:00", "2001-02-30 18:30:15", "2001-03-01 00:00:00", "2001-03-01 12:00:00")
time(r, calendar="360_day") <- txt
expect_equal(timeInfo(r)$step, "seconds")
expect_equal(time(r, "text"), txt)

# dates that do not exist
expect_error(time(r, calendar="360_day") <- c("2001-01-31", txt[2:4]))
expect_error(time(r, calendar="noleap") <- c("2000-02-29", txt[2:4]))
expect_error(time(r, calendar="360_day") <- 1:4)
expect_error(time(r) <- txt)
d <- as.Date(c("2001-01-29", "2001-01-30", "2001-01-31", "2001-02-01"))
expect_warning(time(r, calendar="360_day") <- d)
expect_equal(time(r, "text"), c("2001-01-29", "2001-01-30", "2001-01-30", "2001-02-01"))
time(r) <- d
expect_equal(timeInfo(r)$calendar, "standard")
expect_equal(time(r), d)
expect_equal(time(r, "text"), as.character(d))

time(r, "years", calendar="360_day") <- 2001:2004
expect_equal(time(r), 2001:2004)
expect_equal(timeInfo(r)$calendar, "360_day")

## --- subsetting and combining ------------------------------------------------
r <- ras(4)
txt <- c("2001-02-28", "2001-02-29", "2001-02-30", "2001-03-01")
time(r, calendar="360_day") <- txt
expect_equal(time(r[[3:2]], "text"), txt[3:2])
expect_equal(time(r * 2, "text"), txt)
expect_silent(x <- c(r[[1:2]], r[[3:4]]))
expect_equal(time(x, "text"), txt)
s <- ras(1)
time(s) <- as.Date("2001-03-02")
expect_warning(x <- c(r, s))
expect_equal(timeInfo(x)$calendar, "standard")
expect_equal(time(x), as.Date(c("2001-02-28", "2001-02-28", "2001-02-28", "2001-03-01", "2001-03-02")))
# the inputs do not change
expect_equal(time(r, "text"), txt)

## --- write and read ----------------------------------------------------------
sec <- c("2001-02-29 06:00:00", "2001-02-30 18:30:15", "2001-03-01 00:00:00", "2001-03-01 12:00:00")
nlp <- c("2004-02-28", "2004-03-01", "2004-03-02", "1859-12-31")
s360 <- n365 <- r
time(s360, calendar="360_day") <- sec
time(n365, calendar="noleap") <- nlp
ymn <- r
time(ymn, "yearmonths", calendar="360_day") <- as.Date(c("2000-12-15", "2001-01-15", "2001-02-15", "2001-03-15"))

for (x in list(r, s360, n365, ymn)) {
	inf <- timeInfo(x)
	f <- tempfile(fileext=".tif")
	writeRaster(x, f)
	y <- rast(f)
	expect_equal(time(y, "text"), time(x, "text"), info=inf$calendar)
	expect_equal(timeInfo(y)[,c("step", "calendar")], inf[,c("step", "calendar")])
	expect_equal(time(y[[2:3]], "text"), time(x, "text")[2:3])

	y <- unwrap(wrap(x))
	expect_equal(time(y, "text"), time(x, "text"), info=inf$calendar)
	expect_equal(timeInfo(y)[,c("step", "calendar")], inf[,c("step", "calendar")])

	if (requireNamespace("ncdf4", quietly=TRUE)) {
		f <- tempfile(fileext=".nc")
		writeCDF(x, f, varname="v")
		nc <- ncdf4::nc_open(f)
		expect_equal(ncdf4::ncatt_get(nc, "time", "calendar")$value, inf$calendar)
		ncdf4::nc_close(nc)
		for (md in c(FALSE, TRUE)) {
			y <- rast(f, md=md)
			expect_equal(time(y, "text"), time(x, "text"), info=paste(inf$calendar, md))
			expect_equal(timeInfo(y)[,c("step", "calendar")], inf[,c("step", "calendar")])
		}
	}
}

# the origin has a time of day
if (requireNamespace("ncdf4", quietly=TRUE)) {
	f <- tempfile(fileext=".nc")
	writeCDF(s360, f, varname="v")
	nc <- ncdf4::nc_open(f, write=TRUE)
	ncdf4::ncvar_put(nc, "time", 0:3)
	ncdf4::ncatt_put(nc, "time", "units", "hours since 2001-02-30 22:30:00")
	ncdf4::nc_close(nc)
	for (md in c(FALSE, TRUE)) {
		expect_equal(time(rast(f, md=md), "text"), c("2001-02-30 22:30:00", "2001-02-30 23:30:00", "2001-03-01 00:30:00", "2001-03-01 01:30:00"))
	}
}

## --- tapp --------------------------------------------------------------------
dts <- function(y) paste(rep(y, each=360), rep(sprintf("%02d", 1:12), each=30), sprintf("%02d", 1:30), sep="-")
x <- ras(720)
time(x, calendar="360_day") <- dts(2001:2002)
n <- c(days=720, doy=360, dekads=36, yeardekads=72, months=12, yearmonths=24, years=2, "7days"=52, "10days"=36, "15days"=24)
for (i in names(n)) {
	expect_silent(y <- tapp(x, i, "sum"))
	expect_equal(nlyr(y), n[[i]], info=i)
}
y <- tapp(x, "days", "sum")
expect_equal(time(y, "text"), dts(2001:2002))
y <- tapp(x, "yearmonths", "sum")
expect_equal(timeInfo(y)$calendar, "360_day")
expect_equal(as.vector(values(y)[1,1:2]), c(sum(1:30), sum(31:60)))
# with an R function
z <- tapp(x, "yearmonths", function(i) sum(i))
expect_equal(values(z), values(y), check.attributes=FALSE)
expect_equal(time(z, "text"), time(y, "text"))
expect_equal(timeInfo(z), timeInfo(y))

# weeks are not defined for 360_day
y <- ras(3)
time(y, calendar="360_day") <- c("2004-02-28", "2004-03-01", "2004-03-07")
expect_error(tapp(y, "weeks", "sum"), pattern="not defined")
expect_error(tapp(y, "yearweeks", "sum"), pattern="not defined")
# but all noleap dates exist. 2004-03-01 is a Monday
time(y, calendar="noleap") <- c("2004-02-28", "2004-03-01", "2004-03-07")
expect_silent(z <- tapp(y, "yearweeks", "sum"))
expect_equal(names(z), c("yw_200409", "yw_200410"))
expect_equal(as.vector(values(z)[1,]), c(1, 5))
expect_equal(names(tapp(y, "weeks", "sum")), c("week_09", "week_10"))

# noleap: day of the year does not shift in leap years
x <- ras(2)
time(x, calendar="noleap") <- c("2003-03-01", "2004-03-01")
expect_equal(nlyr(tapp(x, "doy", "sum")), 1)

## --- fillTime, mergeTime, approximate ----------------------------------------
expect_silent(y <- fillTime(r))
expect_equal(time(y, "text"), txt)
expect_silent(y <- fillTime(r[[c(1:2,4)]]))
expect_equal(time(y, "text"), txt)
expect_true(all(is.na(values(y[[3]]))))
f <- tempfile(fileext=".tif")
y <- fillTime(r[[c(1:2,4)]], filename=f)
expect_equal(time(rast(f), "text"), txt)

expect_silent(y <- mergeTime(sds(r[[1:3]], r[[2:4]])))
expect_equal(time(y, "text"), txt)
expect_equal(timeInfo(y)$calendar, "360_day")

v <- values(r)
v[,2] <- NA
y <- setValues(r, v)
expect_equal(as.vector(values(approximate(y))[1,]), c(1, 2, 3, 4))

## --- time zone and time step are kept ----------------------------------------
x <- ras(3)
time(x) <- as.POSIXct("2000-01-02 12:12:12", tz="America/Los_Angeles") + 0:2
expect_equal(timeInfo(x[[1:2]])$zone, "America/Los_Angeles")
time(x, "years") <- 2001:2003
units(x) <- "m"
expect_equal(timeInfo(unwrap(wrap(x)))$step, "years")
time(x, "yearmonths") <- as.Date(c("2000-12-01", "2001-01-01", "2001-03-01"))
expect_equal(time(unwrap(wrap(x))), time(x))
