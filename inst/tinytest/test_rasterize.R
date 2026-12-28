
## points: fun="modal"
rm <- rast(xmin=0, ncols=3, nrows=3)
xy <- rbind(
	xyFromCell(rm, c(1, 1, 1)),
	xyFromCell(rm, c(2, 2, 2, 2)),
	xyFromCell(rm, 5)
)
vals <- c(1, 1, 2,  5, 3, 5, 5,  7)
mm <- rasterize(xy, rm, values=vals, fun="modal")
vm <- as.vector(values(mm))
expect_equal(vm[1], 1)
expect_equal(vm[2], 5)
expect_equal(vm[5], 7)
expect_true(is.na(vm[3]))
# ties: equal counts -> lowest value
xy2 <- xyFromCell(rm, c(1, 1, 1, 1))
mt <- rasterize(xy2, rm, values=c(2, 2, 1, 1), fun="modal")
expect_equal(as.vector(values(mt))[1], 1)
# value= is an alias for values=
set.seed(1)
r <- rast(xmin=0, ncols=18, nrows=18)
p <- spatSample(r, 1000, xy=TRUE, replace=TRUE)
y <- rasterize(p, r, value=sample(10, 1000, replace=TRUE), fun="modal")
expect_false(all(is.na(values(y))))
# is.na() covers both NA and NaN (float NoData from todisk)
vy <- as.vector(values(y))
expect_true(all(is.na(vy) | vy %in% 1:10))

# integer datatype + filename keeps NA background (#2195)
v <- vect("POLYGON((0 0,1 0,1 1,0 1,0 0))", crs="EPSG:4326")
v$z <- 5L
r <- rast(nrows=4, ncols=4, xmin=0, xmax=2, ymin=0, ymax=2, crs="EPSG:4326")
nas <- function(...) {
	f <- tempfile(fileext=".tif")
	on.exit(unlink(f))
	rasterize(v, r, field="z", filename=f, ...)
	sum(is.na(values(rast(f))))
}
expect_equal(nas(), 12)
expect_equal(nas(wopt=list(datatype="FLT4S")), 12)
expect_equal(nas(wopt=list(datatype="INT1U")), 12)
expect_equal(nas(wopt=list(datatype="INT2S")), 12)
f <- tempfile(fileext=".tif")
writeRaster(rasterize(v, r, field="z"), f, datatype="INT1U")
expect_equal(sum(is.na(values(rast(f)))), 12)
unlink(f)

v <- vect(system.file("ex/lux.shp", package = "terra"))
r <- rast(v, ncols = 75, nrows = 100)
z <- rasterize(v, r, cover = TRUE, by = "ID_2")
v <- unlist(z[30*75+28])
e <- c(0.01538462, NA, NA, NA, 0.9846154, NA, NA, NA, NA, NA, NA, NA)

expect_equivalent(v, e, tolerance=2e-07)

# polygons, fun="mean": background, update, and a constant value
r <- rast(nrows=1, ncols=5, xmin=0, xmax=5, ymin=0, ymax=1, crs="local")
v <- rbind(as.polygons(ext(0,2,0,1)), as.polygons(ext(1,3,0,1)))
v$z <- c(2, 6)
expect_equal(as.vector(values(rasterize(v, r, "z", fun="mean"))), c(2, 4, 6, NA, NA))
expect_equal(as.vector(values(rasterize(v, r, "z", fun="mean", background=0))), c(2, 4, 6, 0, 0))
expect_equal(as.vector(values(rasterize(v, r, "z", fun="mean", background=5))), c(2, 4, 6, 5, 5))
expect_equal(as.vector(values(rasterize(v, r, 3, fun="mean", background=0))), c(3, 3, 3, 0, 0))
y <- setValues(r, 11:15)
expect_equal(as.vector(values(rasterize(v, y, "z", fun="mean", update=TRUE))), c(2, 4, 6, 14, 15))
expect_equal(as.vector(values(rasterize(v, y, "z", fun="mean", background=0))), c(2, 4, 6, 0, 0))
f <- tempfile(fileext=".tif")
x <- rasterize(v, r, "z", fun="mean", background=0, filename=f)
expect_equal(as.vector(values(rast(f))), c(2, 4, 6, 0, 0))
expect_equal(names(x), "z")
unlink(f)


# rasterizeWin compared with a simple alternative
set.seed(1)
r <- rast(nrows=8, ncols=9, xmin=0, xmax=9, ymin=0, ymax=8, crs="EPSG:3857")
pt <- data.frame(x=runif(60, 0, 9), y=runif(60, 0, 8), z=runif(60))
xy <- crds(r)
brute <- function(inside, f, minp=1) {
	sapply(1:nrow(xy), function(i) {
		k <- inside(pt$x - xy[i,1], pt$y - xy[i,2])
		if (sum(k) < minp) NA else f(pt$z[k])
	})
}
circle <- function(dx, dy) dx^2 + dy^2 <= 1.5^2
expect_equivalent(values(rasterizeWin(pt, r, pars=1.5, fun="mean"))[,1], brute(circle, mean))
expect_equivalent(values(rasterizeWin(pt, r, pars=1.5, fun=function(i) mean(i)))[,1], brute(circle, mean))
cnt <- brute(circle, length, 4)
expect_equivalent(values(rasterizeWin(pt, r, pars=1.5, fun="count", minPoints=4))[,1], ifelse(is.na(cnt), 0, cnt))
expect_equivalent(values(rasterizeWin(pt, r, pars=1.5, fun="max", minPoints=4))[,1], brute(circle, max, 4))
# the distance to the cell
buf <- function(dx, dy) pmax(abs(dx) - .5, 0)^2 + pmax(abs(dy) - .5, 0)^2 <= .8^2
expect_equivalent(values(rasterizeWin(pt, r, win="buffer", pars=.8, fun="mean"))[,1], brute(buf, mean))
# 40 degrees counterclockwise
ell <- function(dx, dy) {
	a <- 40 * pi / 180
	((dx * cos(a) + dy * sin(a)) / 2)^2 + ((dy * cos(a) - dx * sin(a)) / .7)^2 <= 1
}
expect_equivalent(values(rasterizeWin(pt, r, win="ellipse", pars=c(2, .7, 40), fun="mean"))[,1], brute(ell, mean))

## rasterize
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
x <- rasterize(cbind(c(.5,1.5,2.5), 0.5), r, values=cbind(1:3, 4:6), fun="first")
expect_equivalent(as.matrix(x[16:18]), cbind(1:3, 4:6))
pp <- vect(cbind(c(.5,1.5,2.5), 0.5), crs="local")
expect_equal(rasterize(pp, r, field=5:7)[16:18][,1], 5:7)
expect_equal(rasterize(pp, r, field=9)[16:18][,1], rep(9, 3))
off <- vect(cbind(50, 50), atts=data.frame(a="x", b=1), crs="local")
expect_equal(unique(values(rasterize(off, r, "a", background=0))[,1]), 0)
x <- rasterize(cbind(c(.5,1.5,2.5), 0.5), r, values=1:3, by=c("b", "a", "b"))
expect_equal(names(x), c("a", "b"))
expect_equal(as.vector(x[["a"]][17][1,1]), 2)

## rasterizeWin
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
d <- data.frame(x=c(.5, 3.5), y=c(3.5, .5), z=1:2)
x <- rasterizeWin(d, r, fun="distto", pars=c(2,2,0))
expect_inherits(x, "SpatRaster")
expect_equal(x[1][1,1], 0)
x <- rasterizeWin(d, r, win="buffer", fun="sum", pars=0.2)
expect_equal(which(!is.na(values(x))), c(1, 19))
expect_equal(as.vector(values(x))[c(1,19)], c(1,2))
