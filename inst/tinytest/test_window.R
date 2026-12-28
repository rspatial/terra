
x <- rast(system.file("ex/logo.tif", package="terra"))
y <- rast(system.file("ex/logo.tif", package="terra")) * 1
e <- ext(c(35,55,35,55))
z <- crop(x, e)

window(x) <- e
window(y) <- e
a <- c(z, y, x) 

set.seed(1)
s <- spatSample(x, 4, cell=TRUE)
set.seed(1)
expect_equal(s, spatSample(y, 4, cell=TRUE))
set.seed(1)
expect_equal(s, spatSample(z, 4, cell=TRUE))
set.seed(1)
expect_equal(cbind(s,s[,-1], s[,-1]), spatSample(a, 4, cell=TRUE))

expect_equal(values(x), values(y))
expect_equal(values(x), values(z))

xy <- 10 * cbind(-1:6, -1:6)

e1 <- extract(x, xy)
e2 <- extract(y, xy)
e3 <- extract(z, xy)
e4 <- extract(a, xy)
e <- cbind(e1, e2, e3) 

expect_equal(e1, e2)
expect_equal(e1, e3)
expect_equivalent(e, e4)

## south-up files and windows, and several sources with a window
same <- function(a, b, tol=1e-8) isTRUE(all.equal(as.vector(as.matrix(a)), as.vector(as.matrix(b)), tolerance=tol))
f <- tempfile(fileext=".tif")
r <- writeRaster(rast(nrows=6, ncols=5, nlyrs=3, xmin=0, xmax=5, ymin=0, ymax=6, crs="EPSG:32633", vals=1:90), f)
band <- function(b) sprintf('<VRTRasterBand dataType="Float32" band="%d"><SimpleSource><SourceFilename relativeToVRT="0">%s</SourceFilename><SourceBand>%d</SourceBand></SimpleSource></VRTRasterBand>', b, f, b)
fv <- tempfile(fileext=".vrt")
writeLines(c('<VRTDataset rasterXSize="5" rasterYSize="6"><GeoTransform>0,1,0,0,0,1</GeoTransform>', sapply(1:3, band), '</VRTDataset>'), fv)
x <- rast(fv)
m <- x * 1
expect_equivalent(as.matrix(m[[1]], wide=TRUE), as.matrix(r[[1]], wide=TRUE)[6:1,])
e <- ext(1, 4, 3, 5)
w <- x
window(w) <- e
mw <- crop(m, e)
expect_true(same(values(w), values(mw)))
expect_true(same(extract(w[[3:2]], 1:6), extract(mw[[3:2]], 1:6)))
expect_true(same(values(spatSample(w, 6, "regular", as.raster=TRUE)), values(spatSample(mw, 6, "regular", as.raster=TRUE))))
s <- suppressWarnings(c(x[[1]], r[[2]], x[[3]]))
expect_true(same(extract(s, 1:30), extract(s*1, 1:30)))

## range of the values in a window
big <- rast(nrows=23, ncols=7, nlyrs=3, xmin=0, xmax=7, ymin=0, ymax=23, crs="local", names=c("a", "b", "c"))
set.seed(9)
values(big) <- sample(1000, ncell(big)*3, replace=TRUE)
f <- tempfile(fileext=".tif")
writeRaster(big, f)
for (x in list(big, rast(f))) {
	mm <- minmax(x, compute=TRUE)
	e <- ext(1,4,10,15)
	y <- x
	window(y) <- e
	expect_equivalent(minmax(y, compute=TRUE), apply(values(crop(big, e)), 2, range))
	expect_equal(minmax(x), mm)
	window(y) <- NULL
	expect_equal(minmax(y, compute=TRUE), mm)
	expect_equal(dim(y), dim(big))
}
y <- deepcopy(big)
set.window(y, e)
expect_true(all(window(y)))
