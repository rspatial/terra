# tapp with factor index whose levels differ from first-occurrence order (#2255)
x <- rast(
	nrows = 2, ncols = 2, nlyrs = 6,
	xmin = 0, xmax = 2, ymin = 0, ymax = 2
)
values(x) <- matrix(rep(c(20, 30, 10, 40, 60, 20), each = 4), nrow = 4)
groups <- factor(c("B", "C", "A", "B", "C", "A"), levels = c("A", "B", "C"))

expected <- c(A = 30, B = 60, C = 90)

r <- tapp(x, index = groups, fun = "sum")
expect_equal(names(r), c("A", "B", "C"))
expect_equal(unname(values(r)[1, ]), unname(expected))

# custom R function path
r2 <- tapp(x, index = groups, fun = function(v, ...) sum(v, ...))
expect_equal(names(r2), c("A", "B", "C"))
expect_equal(unname(values(r2)[1, ]), unname(expected))

# non-factor index still uses first-occurrence order as levels
r3 <- tapp(x, index = c("B", "C", "A", "B", "C", "A"), fun = "sum")
expect_equal(names(r3), c("B", "C", "A"))
expect_equal(unname(values(r3)[1, ]), c(60, 90, 30))

# dekads and yeardekads
x <- rast(nrows=2, ncols=2, nlyr=730, vals=1)
time(x) <- as.Date("2001-01-01") + 0:729
y <- tapp(x, "dekads", "length")
expect_equal(nlyr(y), 37)
y <- tapp(x, "dekads", function(i) length(i))
expect_equal(as.vector(values(y)[1,]), c(rep(20, 36), 10))
y <- tapp(x, "yeardekads", function(i) length(i))
expect_equal(names(y)[c(1, 10, 37, 38)], c("yd_200101", "yd_200110", "yd_200137", "yd_200201"))
expect_equal(as.vector(values(y)[1,]), rep(c(rep(10, 36), 5), 2))


# local days
x <- rast(nrows=2, ncols=2, nlyrs=5, vals=rep(1:5, each=4))
d <- as.POSIXct("2003-12-30 22:00:00", tz="America/New_York") + (0:4) * 3600 * 20
time(x) <- d
a <- tapp(x, "days", "mean")
expect_equal(nlyr(a), length(unique(format(d, "%Y-%m-%d"))))

## a single column, more layers than the input
r1 <- rast(nrows=6, ncols=1, nlyrs=2, xmin=0, xmax=1, ymin=0, ymax=6, crs="local", vals=1:12)
x <- tapp(r1, c(1,1), function(i) c(min(i), max(i), sum(i)))
expect_equivalent(values(x), cbind(1:6, 7:12, 1:6 + 7:12))

# a single column 
r <- rast(nrows=3, ncols=1, nlyrs=4, vals=1:12, crs="local", extent=c(0, 1, 0, 3))
x <- tapp(r, c(1, 1, 2, 2), function(i) c(i, sum(i)))
expect_equivalent(values(x)[1,], c(1, 4, 5, 7, 10, 17))
x <- xapp(r, r, function(a, b) c(a[1], b[2], 0))
expect_equivalent(values(x), cbind(1:3, 4:6, 0))
x <- rapp(r, rast(r, nlyrs=1, vals=1), rast(r, nlyrs=1, vals=2), function(i) sum(i) + 0)
expect_equivalent(values(x), cbind(c(5, 7, 9)))
