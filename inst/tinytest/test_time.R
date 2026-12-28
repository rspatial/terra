
x <- rast(nrows=2, ncols=2, vals=1:4, names="random")
time(x) <- as.POSIXct("2000-01-02 12:12:12", tz="America/Los_Angeles")
expect_equal(timeInfo(x)$zone, "America/Los_Angeles")

# time from any source is kept if step/zone match or can be unified (#2160)
a <- rast(nrows=2, ncols=2, nlyr=1, vals=1)
b <- rast(nrows=2, ncols=2, nlyr=1, vals=2)
time(a) <- as.Date("2000-01-01")
ab <- c(a, b)
expect_true(has.time(ab))
expect_equal(as.Date(time(ab)[1]), as.Date("2000-01-01"))
expect_true(is.na(time(ab)[2]))
ba <- c(b, a)
expect_true(has.time(ba))
expect_true(is.na(time(ba)[1]))
expect_equal(as.Date(time(ba)[2]), as.Date("2000-01-01"))

# Calendar steps combine at the coarsest shared type (#2160)
time(b) <- as.POSIXct("2000-01-02 12:00:00", tz="UTC")
sd <- c(a, b)
expect_true(has.time(sd))
expect_equal(timeInfo(sd)$step, "days")

time(b, tstep="years") <- 2001
yd <- c(a, b)
expect_true(has.time(yd))
expect_equal(timeInfo(yd)$step, "years")
expect_equal(time(yd), c(2000, 2001))

time(b, tstep="yearmonths") <- as.Date("2001-06-15")
ym <- c(a, b)
expect_true(has.time(ym))
expect_equal(timeInfo(ym)$step, "yearmonths")

# months (1-12) do not share a calendar axis with days
time(b, tstep="months") <- 6
md <- suppressWarnings(c(a, b))
expect_false(has.time(md))


# time zone
s <- rast(nrows=2, ncols=2, nlyrs=5, vals=rep(1:5, each=4))
d <- as.POSIXct("2003-12-30 22:00:00", tz="America/New_York") + (0:4) * 3600 * 20
time(s) <- d
expect_equal(time(s), d)
expect_equal(time(s, "years"), as.numeric(format(d, "%Y")))
expect_equal(time(s, "months"), as.numeric(format(d, "%m")))

# fillTime with a missing year
s <- s[[1:3]]
time(s, "years") <- c(2001, 2002, 2004)
f <- fillTime(s)
expect_equal(time(f), 2001:2004)
expect_equal(timeInfo(f)$step, "years")
expect_equal(as.vector(unlist(f[1])), c(1, 2, NA, 3))

# all layers are kept if the steps are not regular
time(s) <- as.Date("2001-01-01") + c(0, 2, 5)
f <- fillTime(s)
expect_equal(nlyr(f), 6)
expect_equal(as.vector(unlist(f[1])), c(1, NA, 2, NA, NA, 3))

m <- mergeTime(sds(s, s * 3), mean)
expect_equal(time(m), time(s))
expect_equal(as.vector(unlist(m[1])), c(2, 4, 6))

## mergeTime and fillTime
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
a <- setValues(r, 1:20)
t1 <- a
time(t1) <- as.Date("2020-01-01")
t2 <- a*3L
time(t2) <- as.Date("2020-01-01")
expect_equivalent(values(mergeTime(sds(t1, t2), mean)), values(a*2))
expect_equal(nlyr(fillTime(t1)), 1)
