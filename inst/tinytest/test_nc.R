
f <- system.file("ex/nouragues.nc", package = "terra")

xy <- cbind(-52.67, 4.08)

## --- md=FALSE, single subds (t2m) -------------------------------------------
r1 <- rast(f, subds = "t2m")
expect_equal(nlyr(r1), 48)
expect_equal(dim(r1), c(3L, 3L, 48L))

v1 <- values(r1)
expect_equivalent(v1[1, 1], 296.9571, tolerance = 1e-3)
expect_equivalent(v1[9, 1], 297.0769, tolerance = 1e-3)
expect_equivalent(v1[1, 48], 296.9695, tolerance = 1e-3)

e1 <- extract(r1, xy)
expect_equivalent(as.numeric(e1[1, 1]), 297.0172, tolerance = 1e-3)


## --- md=TRUE, single subds (t2m) --------------------------------------------
r2 <- rast(f, subds = "t2m", md = TRUE)
expect_equal(nlyr(r2), 48)
expect_equal(dim(r2), c(3L, 3L, 48L))
expect_equal(grep("^dimensions ", capture.output(show(r2)), value = TRUE),
             "dimensions  : longitude, latitude, expver, time (3, 3, 2, 24)")

v2 <- values(r2)
expect_equivalent(v2[1, 1], 296.9571, tolerance = 1e-3)
expect_equivalent(v2[9, 1], 297.0769, tolerance = 1e-3)

e2 <- extract(r2, xy)
expect_equivalent(as.numeric(e2[1, 1]), 297.0172, tolerance = 1e-3)

## md=TRUE and md=FALSE must give identical values and extracts
expect_equal(v1, v2)
expect_equal(e1, e2)


## --- md=FALSE, all vars (no subds) ------------------------------------------
rall <- rast(f)
expect_equal(nlyr(rall), 336)
expect_equal(dim(rall), c(3L, 3L, 336L))
expect_true(all(c("d2m", "sp", "ssrd", "t2m", "tp", "u10", "v10") %in%
                unique(varnames(rall))))

va <- values(rall)
# Variable order follows the driver (not alphabetical); check a known scaled value by name
i_d2m <- grep("^d2m", names(rall))[1]
expect_equivalent(va[1, i_d2m], 295.4049, tolerance = 1e-3)

ea <- extract(rall, xy)
expect_equal(ncol(ea), 336)


## --- md=TRUE, all vars -------------------------------------------------------
rall2 <- rast(f, md = TRUE)
expect_equal(nlyr(rall2), 336)
expect_equal(dim(rall2), dim(rall))

va2 <- values(rall2)
expect_equal(va, va2)

ea2 <- extract(rall2, xy)
expect_equal(ea, ea2)


## --- md=FALSE vs md=TRUE: same values after aligning by layer name ----------
r_f <- rast(f, subds = "t2m", md = FALSE)
r_t <- rast(f, subds = "t2m", md = TRUE)
vf <- values(r_f)
vt <- values(r_t)
expect_equivalent(vf[, names(r_t)], vt, tolerance = 1e-6)

ef <- extract(r_f, xy)
et <- extract(r_t, xy)
expect_equivalent(ef[, names(et)], et, tolerance = 1e-6)

ra_f <- rast(f, md = FALSE)
ra_t <- rast(f, md = TRUE)
vaf <- values(ra_f)
vat <- values(ra_t)
expect_equivalent(vaf[, names(ra_t)], vat, tolerance = 1e-6)

eaf <- extract(ra_f, xy)
eat <- extract(ra_t, xy)
expect_equivalent(eaf[, names(eat)], eat, tolerance = 1e-6)


## --- SpatRasterDataset -------------------------------------------------------
d <- sds(f)
expect_equal(length(d), 7)
expect_true(all(c("u10", "v10", "d2m", "t2m", "sp", "tp", "ssrd") %in% names(d)))

du <- d["u10"]
expect_equal(nlyr(du), 48)
expect_equal(dim(du), c(3L, 3L, 48L))

dv <- values(du)
expect_equivalent(dv[1, 1], -1.2086, tolerance = 1e-3)
expect_equivalent(dv[9, 48], -1.0656, tolerance = 1e-3)

de <- extract(du, xy)
expect_equivalent(as.numeric(de[1, 1]), -1.1612, tolerance = 1e-3)


## --- factor levels round-trip (#2228) ---------------------------------------
if (requireNamespace("ncdf4", quietly=TRUE)) {
	set.seed(1337)
	r <- rast(nrows=18, ncols=36)
	r$v <- factor(sample.int(26, ncell(r), replace=TRUE), labels=LETTERS)
	fcat <- tempfile(fileext=".nc")
	writeCDF(r, fcat, overwrite=TRUE, varname="v")
	r2 <- rast(fcat)
	expect_true(is.factor(r2))
	expect_equal(levels(r2)[[1]], levels(r)[[1]])
	expect_equal(table(as.data.frame(r2)[[1]]), table(as.data.frame(r)[[1]]))
	expect_equal(as.character(as.data.frame(r2)[[1]]), as.character(as.data.frame(r)[[1]]))

	rc <- rast(nrows=2, ncols=2, vals=c(1, 2, 2, 1))
	levels(rc) <- data.frame(id=1:2, cover=c("open water", "dry forest"), stringsAsFactors=FALSE)
	fcc <- tempfile(fileext=".nc")
	writeCDF(rc, fcc, overwrite=TRUE, varname="cover")
	rc2 <- rast(fcc)
	expect_true(is.factor(rc2))
	expect_equal(levels(rc2)[[1]][, 2], c("open water", "dry forest"))
	expect_equal(as.character(as.data.frame(rc2)[[1]]), as.character(as.data.frame(rc)[[1]]))

	rn <- rast(nrows=2, ncols=2, vals=1:4)
	fn <- tempfile(fileext=".nc")
	writeCDF(rn, fn, overwrite=TRUE, varname="v")
	expect_false(is.factor(rast(fn)))

	rm <- rast(nrows=2, ncols=2, nlyr=2, vals=1)
	levels(rm) <- rep(list(data.frame(value=1, label="yes", stringsAsFactors=FALSE)), 2)
	fm <- tempfile(fileext=".nc")
	writeCDF(rm, fm, overwrite=TRUE, varname="cls")
	rm2 <- rast(fm)
	expect_equal(is.factor(rm2), c(TRUE, TRUE))
	expect_equal(levels(rm2)[[1]][, 2], "yes")
	expect_equal(levels(rm2)[[2]][, 2], "yes")

	file.remove(fcat, fcc, fn, fm)
}


## --- "months since" an origin other than 1970-01-01 --------------------------
if (requireNamespace("ncdf4", quietly=TRUE)) {
	r <- rast(nrows=2, ncols=2, nlyr=3, vals=1:12)
	# July 1997, August 1997, January 1998
	time(r, tstep="yearmonths") <- as.Date(c("1997-07-15", "1997-08-15", "1998-01-15"))
	fym <- tempfile(fileext=".nc")

	month_offset <- c("1970-01-01"=330, "1960-01-01"=450, "1901-1-1 00:00:00"=1158, "1997-10-01"=-3)
	for (origin in names(month_offset)) {
		writeCDF(r, fym, overwrite=TRUE, varname="v")
		nc <- ncdf4::nc_open(fym, write=TRUE)
		ncdf4::ncvar_put(nc, "time", month_offset[[origin]] + c(0, 1, 6) + 0.5)
		ncdf4::ncatt_put(nc, "time", "units", paste("months since", origin))
		ncdf4::nc_close(nc)
		for (md in c(FALSE, TRUE)) {
			x <- rast(fym, md=md)
			expect_equal(timeInfo(x)$step, "yearmonths")
			expect_equal(time(x), time(r), info=paste(origin, md))
		}
	}
	file.remove(fym)
}


## --- noleap calendar with sub-daily time units -------------------------------
if (requireNamespace("ncdf4", quietly=TRUE)) {
	r <- rast(nrows=2, ncols=2, nlyr=3, vals=1:12)
	time(r) <- as.POSIXct("2001-01-01", tz="UTC") + 0:2
	fnl <- tempfile(fileext=".nc")

	# 2004-02-28 plus 0 days, 12:34:00, and 1 day (there is no February 29)
	secs <- c(0, 45240, 86400)
	expected <- as.POSIXct(c("2004-02-28 00:00:00", "2004-02-28 12:34:00", "2004-03-01 00:00:00"), tz="UTC")
	unit_secs <- c(seconds=1, minutes=60, hours=3600, days=86400)
	for (unit in names(unit_secs)) {
		writeCDF(r, fnl, overwrite=TRUE, varname="v")
		nc <- ncdf4::nc_open(fnl, write=TRUE)
		ncdf4::ncvar_put(nc, "time", secs / unit_secs[[unit]])
		ncdf4::ncatt_put(nc, "time", "units", paste(unit, "since 2004-02-28 00:00:00"))
		ncdf4::ncatt_put(nc, "time", "calendar", "noleap")
		ncdf4::nc_close(nc)
		for (md in c(FALSE, TRUE)) {
			x <- rast(fnl, md=md)
			expect_equal(as.numeric(time(x)), as.numeric(expected), info=paste(unit, md))
		}
	}
	file.remove(fnl)
}


## --- 360_day calendar --------------------------------------------------------
if (requireNamespace("ncdf4", quietly=TRUE)) {
	r <- rast(nrows=2, ncols=2, nlyr=9, vals=1:36)
	time(r) <- as.POSIXct("2001-01-01", tz="UTC") + 0:8
	f360 <- tempfile(fileext=".nc")

	# all months have 30 days. February 29 and 30 are read as the last day of February
	ymd <- rbind(c(1859,11,30), c(1859,12,1), c(1999,12,30), c(2000,1,1), c(2000,2,30),
			c(2000,3,1), c(2001,2,29), c(2001,2,30), c(2080,12,30))
	days <- (ymd[,1]-1859) * 360 + (ymd[,2]-12) * 30 + ymd[,3]-1
	expected <- as.POSIXct(c("1859-11-30", "1859-12-01", "1999-12-30", "2000-01-01", "2000-02-29",
			"2000-03-01", "2001-02-28", "2001-02-28", "2080-12-30"), tz="UTC") + 12 * 3600
	for (unit in names(unit_secs)) {
		writeCDF(r, f360, overwrite=TRUE, varname="v")
		nc <- ncdf4::nc_open(f360, write=TRUE)
		ncdf4::ncvar_put(nc, "time", (days + 0.5) * 86400 / unit_secs[[unit]])
		ncdf4::ncatt_put(nc, "time", "units", paste(unit, "since 1859-12-01 00:00:00"))
		ncdf4::ncatt_put(nc, "time", "calendar", "360_day")
		ncdf4::nc_close(nc)
		for (md in c(FALSE, TRUE)) {
			x <- rast(f360, md=md)
			expect_equal(as.numeric(time(x)), as.numeric(expected), info=paste(unit, md))
		}
	}
	file.remove(f360)
}

## tests with small files
same <- function(a, b, tol=1e-8) isTRUE(all.equal(as.vector(as.matrix(a)), as.vector(as.matrix(b)), tolerance=tol))
if (requireNamespace("ncdf4", quietly=TRUE)) {

	mknc <- function(units="days since 2000-01-01", time=1:2, cal="standard", x=1:4+.5, y=1:3+.5, transposed=FALSE, vals=NULL, scale=NULL, miss=NULL) {
		f <- tempfile(fileext=".nc")
		d <- list(ncdf4::ncdim_def("lon", "degrees_east", x), ncdf4::ncdim_def("lat", "degrees_north", y))
		if (transposed) d <- d[2:1]
		d <- c(d, list(ncdf4::ncdim_def("time", units, time, calendar=cal)))
		a <- ncdf4::ncvar_def("a", "u", d, -99, prec="short")
		nc <- ncdf4::nc_create(f, a)
		if (is.null(vals)) vals <- 1:(length(x) * length(y) * length(time))
		ncdf4::ncvar_put(nc, a, vals)
		if (!is.null(scale)) ncdf4::ncatt_put(nc, a, "scale_factor", scale)
		if (!is.null(miss)) ncdf4::ncatt_put(nc, a, "missing_value", miss, prec="short")
		ncdf4::nc_close(nc)
		f
	}

	for (md in c(TRUE, FALSE)) {
		## time
		tm <- function(...) time(rast(mknc(...), md=md))
		psx <- function(x) as.POSIXct(x, tz="UTC")
		expect_equal(tm("days since 2000-01-01 12:00:00", 0:1), as.Date("2000-01-01") + 0:1)
		expect_equal(as.numeric(tm("days since 2000-01-01 12:00:00", c(.25, 1.5))), as.numeric(psx(c("2000-01-01 18:00:00", "2000-01-03 00:00:00"))))
		expect_equal(as.numeric(tm("days since 2000-01-01", c(1/3, 2/3))), as.numeric(psx(c("2000-01-01 08:00:00", "2000-01-01 16:00:00"))))
		expect_equal(as.numeric(tm("hours since 2000-01-01", c(1/3, 48.1))), as.numeric(psx(c("2000-01-01 00:20:00", "2000-01-03 00:06:00"))))
		expect_equal(tm("day since 2000-01-01", 0:1), as.Date("2000-01-01") + 0:1)
		expect_equal(as.numeric(tm("h since 2000-01-01", 0:1)), as.numeric(psx(c("2000-01-01 00:00:00", "2000-01-01 01:00:00"))))

		## scale, offset, and NA flag
		f <- mknc(scale=0.1)
		x <- rast(f, md=md)
		r <- rast(f, md=md, raw=TRUE)
		expect_equivalent(values(r), round(values(x) * 10))
		y <- x
		scoff(y) <- cbind(c(10, 100), 1)
		expect_equivalent(values(y), t(t(values(r)) * c(10, 100) + 1))
		expect_true(same(extract(y, 1:12), values(y)))
		y <- rast(mknc(), md=md)
		NAflag(y) <- 10
		expect_equal(sum(is.na(values(y))), 1)
		expect_true(is.na(extract(y, 2)[1,1]))
	}

	## missing_value and _FillValue refer to the values before scaling
	x <- rast(mknc(scale=0.1, miss=-50, vals=c(-99, -50, -500, 4:24)), md=TRUE)
	expect_equal(values(x)[9:12, 1], c(NaN, NaN, -50, 0.4))
	expect_equal(extract(x, 9:12)[,1], c(NA, NA, -50, 0.4))

	## one column or row
	expect_equivalent(as.vector(ext(rast(mknc(x=1.5), md=TRUE))), c(1, 2, 1, 4))
	expect_equivalent(as.vector(ext(rast(mknc(y=1.5), md=TRUE))), c(1, 5, 1, 2))

	## (lat, lon) order
	x <- rast(mknc(transposed=TRUE), md=TRUE)
	expect_equivalent(as.vector(ext(x)), c(1, 5, 1, 4))
	expect_equivalent(as.matrix(x[[1]], wide=TRUE), matrix(1:12, nrow=3)[3:1, ])
}
