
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
