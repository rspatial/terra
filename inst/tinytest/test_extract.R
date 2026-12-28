
set.seed(500)
r <- rast(ext=c(0, 3, 0, 3), ncol = 3, nrow = 3, nlyr=2, vals=runif(18))
pts <- cbind(c(0.5, 1.5), c(0.5, 1.5))
vct <- terra::vect(pts)
e <- terra::extract(r, vct, ID = FALSE)
expect_equal(e[,1], c(0.5121819, 0.81227813))
e <- terra::extract(r, vct, ID = FALSE, fun=sum)
expect_equal(e[,1], c(0.5121819, 0.81227813))


# multiple sources and band subset/order
s <- rast(system.file("ex/logo.tif", package="terra"))
e <- extract(c(s[[2:3]], s/10, s[[3:1]]), cbind(41.5, 52.5))
# tolerance: s/10 may be FLT4S on disk
expect_equal(as.vector(unlist(e)), c(146, 185, 13.7, 14.6, 18.5, 185, 146, 137), tolerance = 1e-6)
 

f <- system.file("ex/lux.shp", package="terra")
y <- vect(f)[1:2,]

elev <- rast(system.file("ex/elev.tif", package = "terra"))
e <- extract(elev, y, fun=mean, na.rm=TRUE, ID=TRUE)
expect_equal(e[,2], c(467.10517, 333.86294))

e <- extract(elev, y, fun=mean, exact=TRUE, na.rm=TRUE, ID=FALSE)
expect_equal(e[,1], c(467.379239, 334.685564))

e <- extract(elev, y, fun=mean, weights=TRUE, na.rm=TRUE, ID=TRUE)
expect_equal(e[,2], c(467.3933629, 334.65513085))

e <- extract(elev, 1, raw=TRUE)
expect_true(inherits(e, "array"))

x <- rast(y, res=.2)
values(x) <- 1:ncell(x)
expect_equal(cells(x, y), cbind(ID=c(1,2), cell=c(1,4)))
expect_equal(as.vector(cells(x, y, weights=TRUE)), c(1, 1, 1, 2, 2, 2, 1, 2, 4, 2, 3, 4, 0.521988, 0.414648, 0.043812, 0.000240, 0.072960, 0.491532), tolerance = 1e-6)

expect_equivalent(unlist(extract(x, y, ID=TRUE)), c(1,2,1,4))
expect_equivalent(unlist(extract(x, y, cells=TRUE, weights=TRUE, ID=TRUE)), c(1, 1, 1, 2, 2, 2, 1, 2, 4, 2, 3, 4, 1, 2, 4, 2, 3, 4, 0.521988, 0.414648, 0.043812, 0.000240, 0.072960, 0.491532), tolerance = 1e-6)


r <- rast(nrows=5, ncols=5, xmin=0, xmax=1, ymin=0, ymax=1, names="test")
r[c(2,7)] <- c(15, 20)
rr <- c(r, r/2)
names(rr)[2] <- "half"
xy <- cbind(x=0.3, y=c(0.9, 0.7))

v <- vect(xy)
e <- extract(r, v, ID=TRUE)
expect_equal(e, data.frame(ID=1:2, test=c(15,20)))
ee <- extract(rr, v, ID=TRUE)
expect_equal(ee, data.frame(ID=1:2, test=c(15,20), half=c(7.5, 10)))

e <- extract(r, v, cell=TRUE, ID=TRUE)
expect_equal(e, data.frame(ID=1:2, test=c(15,20), cell=c(2,7)))
ee <- extract(rr, v, cell=TRUE, ID=FALSE)
expect_equal(ee, data.frame(test=c(15,20), half=c(7.5, 10), cell=c(2,7)))

ee <- extract(rr, v, cell=TRUE, xy=TRUE, ID=TRUE)
expect_equal(ee, data.frame(ID=1:2, test=c(15,20), half=c(7.5, 10), cell=c(2,7), xy))

ee <- extract(rr, v, xy=TRUE, ID=TRUE)
expect_equal(ee, data.frame(ID=1:2, test=c(15,20), half=c(7.5, 10), xy))

f <- system.file("ex/meuse.tif", package="terra")
r <- rast(f)
xy <- cbind(179000, 330000)
xy <- rbind(xy-100, xy, xy+1000)
e <- extract(r, xy)
expect_equal(e[,1] , c(378, 251, 208))

vxy <- vect(xy)
e <- extract(r, vxy, ID=FALSE, method="bilinear")
expect_equal(e[,1] , c(378.00, 270.75, 197.25))

e <- extract(r, vxy, method="bilinear", cells=TRUE, ID=FALSE)
expect_equal(unlist(e, use.names=FALSE), c(378.00, 270.75, 197.25,8173.00,8016.00,6041.00))
 
r <- rast(nrows = 10, ncols = 10, nlyrs = 1, vals = 1:100, names = "temp")
x1 <- rbind(c(-145,-10), c(-145,-5), c(-140, -5), c(-140,-10))
x2 <- rbind(c(-10,0), c(140,60), c(160,0), c(140,-55))
z <- rbind(cbind(object=1, part=1, x1, hole=0), cbind(object=3, part=1, x2, hole=0))
colnames(z)[3:4] <- c('x', 'y')
p <- vect(z, "polygons", crs=crs(r))
rr <- c(r, r*2)
test <- terra::extract(r, p, ID=TRUE, fun = mean)
expect_equal(as.vector(as.matrix(test)), c(1,2,51.5,53))

test <- terra::extract(rr, p, fun = mean, ID=TRUE)
expect_equal(as.vector(as.matrix(test)), c(1,2,51.5,53,103,106))

test <- terra::extract(r, p, fun = mean, exact=TRUE, ID=TRUE)
expect_equal(round(as.vector(as.matrix(test)),5), c(1,2, 51.80006, 52.21312))

test <- terra::extract(rr, p, fun = mean, exact=TRUE, ID=TRUE)
expect_equal(round(as.vector(as.matrix(test)),5), c(1,2, 51.80006, 52.21312, 103.60012, 104.42623))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(100, 100, NaN, 100)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))


r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(100, NaN, 100, 100)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(100, 100, 100, NaN)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))


r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(NaN, 100, 100, 100)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(NaN, NaN, 100, 100)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(NaN, 100, NaN, 100)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(NaN, 100, 100, NaN)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(100, NaN, NaN, 100)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))

r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(100, NaN, 100, NaN)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))


r <- terra::rast(nrow = 2, ncol = 2, nlyrs = 1, xmin = -100, xmax = 100, ymin = -100, ymax = 100)
terra::values(r) <- c(100, 100, NaN, NaN)

expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 0.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = 45.0, Y = -45.0), method = "bilinear")$lyr.1), c(100.0))
expect_equal(round(terra::extract(r, data.frame(X = -45.0, Y = 45.0), method = "bilinear")$lyr.1), c(100.0))


# v <- vect(system.file("ex/lux.shp", package="terra"))[1:2,]
# z <- rast(v, resolution=.1, names="test")
# values(z) <- 1:ncell(z)
# ee <- extract(z, v, as.list=TRUE)
# expect_equal(rapply(ee, mean), c(5.20,16.75))


# x <- c(z, z*2, z/3)
# names(x) <- letters[1:3]
# ee <- extract(x, v, as.list=TRUE)
# m <- matrix(rapply(ee, mean), ncol=nlyr(x), byrow=TRUE)
# expect_equal(round(as.vector(t(m)),6), c(5.200000, 10.400000,  1.733333, 16.750000, 33.500000,  5.583333))

m = rast(nrow = 2, ncol = 2, vals=1:4)
expect_equal(cells(m), 1:4)


v <- vect(system.file("ex/lux.shp", package="terra"))
r <- rast(system.file("ex/elev.tif", package="terra"))

fun <- function(x, ...) c(min(x, ...), mean(x, ...), max(x, ...))
e <- extract(r, v, fun, na.rm=TRUE)[6,]
expect_equivalent(round(e, 4), c(6, 164, 314.9969, 403))

e <- extract(r, v, quantile, na.rm=TRUE)[12,]
expect_equivalent(round(e), c(12, 213, 274, 317, 352, 413))

fun <- c("min", "max")
e <- extract(r, v[1:2, ], fun, na.rm=TRUE)
expect_equivalent(unlist(e), c(1, 2, 339, 195, 547, 514))

x <- rast(ncol=4, nrow=4, nlyr=3, extent=ext(-2, 2, -2, 2))
values(x) <- rbind(11:13)
xy <- data.frame(x=-1:1,y=-1:1)
e <- extract(x, xy, ID=TRUE, layer=1:3)
expect_equal(e$value, 11:13)

e <- extract(x, xy, ID=TRUE, layer=1:3, cells=TRUE)
expect_equal(e$value, 11:13)
expect_equal(e$cell, cellFromXY(x, xy))

e <- extract(x, xy, ID=TRUE, layer=c(3, 1, 2), xy=TRUE)
expect_equal(e$value, c(13, 11, 12))
expect_equal(as.matrix(e[, c("x", "y")]), xyFromCell(x, cellFromXY(x, xy)), check.attributes=FALSE)

# layer + cells/xy must keep all points (#2203)
r2203 <- rast(ncols=10, nrows=5, xmin=0, xmax=10, ymin=0, ymax=5)
xcell <- init(r2203, fun="cell")
stk <- c(xcell, xcell + 10, xcell * 2)
names(stk) <- c("19610101", "19610102", "19610103")
pt2203 <- data.frame(x=c(0.8, 9.1), y=c(4.5, 0.5), time=c("19610101", "19610101"))
e <- extract(stk, data.frame(pt2203$x, pt2203$y), layer=pt2203$time)
expect_equal(e$value, c(1, 50))
e <- extract(stk, data.frame(pt2203$x, pt2203$y), layer=pt2203$time, cells=TRUE)
expect_equal(e$value, c(1, 50))
expect_equal(e$cell, c(1, 50))
e <- extract(stk, data.frame(pt2203$x, pt2203$y), layer=pt2203$time, xy=TRUE)
expect_equal(e$value, c(1, 50))
expect_equal(nrow(e), 2)

e <- extract(x, xy, ID=TRUE, layer=3:1)
expect_equal(e$value, 13:11)

e <- extract(x, xy, ID=TRUE, layer=c(3, 1, 2))
expect_equal(e$value, c(13, 11, 12))

e <- extract(x, xy, ID=TRUE, layer=c(1, 1, 1))
expect_equal(e$value, c(11, 11, 11))

e <- extract(x, xy, ID=TRUE, layer=c(2, 2, 2))
expect_equal(e$value, c(12, 12, 12))

e <- extract(x, xy, ID=TRUE, layer=c(1, 2, 2))
expect_equal(e$value, c(11, 12, 12))

e <- extract(x, xy, ID=TRUE, layer=c(2, 2, 1))
expect_equal(e$value, c(12, 12, 11))

e <- extract(x, xy, ID=TRUE, layer=c(3, 3, 2))
expect_equal(e$value, c(13, 13, 12))

e <- extract(x, xy[1,], ID=TRUE, layer=1)
expect_equal(e$value, 11)

e <- extract(x, xy[1,], ID=TRUE, layer=2)
expect_equal(e$value, 12)

expect_error(
	e <- extract(x, xy, ID=TRUE, layer=2:4),
	"\\[extract\\] layer should be between 1 and nlyr\\(x\\)"
)
expect_error(
	e <- extract(x, xy, ID=TRUE, layer=4:2),
	"\\[extract\\] layer should be between 1 and nlyr\\(x\\)"
)

# Check nameless layers
names(x) <- NULL

e <- extract(x, xy, ID=TRUE, layer=1:3)
expect_equal(e$value, 11:13)

e <- extract(x, xy, ID=TRUE, layer=3:1)
expect_equal(e$value, 13:11)

e <- extract(x, xy, ID=TRUE, layer=c(3, 1, 2))
expect_equal(e$value, c(13, 11, 12))

e <- extract(x, xy, ID=TRUE, layer=c(1, 1, 1))
expect_equal(e$value, c(11, 11, 11))

e <- extract(x, xy, ID=TRUE, layer=c(2, 2, 2))
expect_equal(e$value, c(12, 12, 12))

e <- extract(x, xy, ID=TRUE, layer=c(1, 2, 2))
expect_equal(e$value, c(11, 12, 12))

e <- extract(x, xy, ID=TRUE, layer=c(2, 2, 1))
expect_equal(e$value, c(12, 12, 11))

e <- extract(x, xy, ID=TRUE, layer=c(3, 3, 2))
# expect_equal(e$value, c(13, 13, 12))

e <- extract(x, xy[1,], ID=TRUE, layer=1)
expect_equal(e$value, 11)

e <- extract(x, xy[1,], ID=TRUE, layer=2)
# expect_equal(e$value, 12)

expect_error(
	e <- extract(x, xy, ID=TRUE, layer=2:4),
	"\\[extract\\] layer should be between 1 and nlyr\\(x\\)"
)
expect_error(
	e <- extract(x, xy, ID=TRUE, layer=4:2),
	"\\[extract\\] layer should be between 1 and nlyr\\(x\\)"
)


r_win <- terra::rast(system.file("ex/elev.tif", package = "terra"), win = v[12])
pnt <- centroids(v[12], inside = TRUE)
expect_equal(extract(r, pnt, ID=FALSE)[[1]], 307)
expect_equal(extract(r_win, pnt, ID=FALSE)[[1]], 307)

xy <- data.frame(x=c(50,80), y=c(30, 60))
e <- extractRange(s, xy, first=1:2, last=3:2, lyr_fun=sum)
expect_equal(e, c(522, 67))
e <- extractRange(s, xy, first=1:2, last=3:2, lyr_fun=sum, ID=T)
expect_equal(e, data.frame(ID=1:2, value=c(522, 67)))

# per-layer scale and offset (#2242)
r <- rast(nrows=2, ncols=2, nlyrs=3, vals=rep(c(1000, 2000, 3000), each=4))
f <- tempfile(fileext=".tif")
writeRaster(r, f, datatype="INT2S", overwrite=TRUE)
x <- rast(f)
scoff(x) <- cbind(c(0.01, 0.1, 1), c(0, 5, 0))
expect_equal(as.numeric(values(x)[1, ]), c(10, 205, 3000))
expect_equal(as.numeric(extract(x, 1)), c(10, 205, 3000))
expect_equal(as.numeric(x[1]), c(10, 205, 3000))
expect_equal(as.numeric(extract(x, vect(xyFromCell(x, 1), crs=crs(x)))[1, -1]), c(10, 205, 3000))
expect_equal(as.numeric(extract(x[[2:3]], 1)), c(205, 3000))

## extract from polygons requires x to be polygons
p <- vect(system.file("ex/lux.shp", package="terra"))
pts <- vect(cbind(6, 50), crs=crs(p))
expect_error(extract(pts, p), "x must have polygons")
expect_equal(extract(p, pts)$NAME_2, "Wiltz")


## extract from a different layer for each line or polygon
i <- c(1,1,2,2,NA,3,3,2,1,2,2,3,1,1,2,NA)
r <- rast(nrows=4, ncols=4, nlyrs=2, xmin=0, xmax=4, ymin=0, ymax=4, crs="local", vals=c(i, i+1), names=c("a", "b"))
v <- vect(c("POLYGON((0 0,2 0,2 4,0 4,0 0))", "POLYGON((1.2 2.2,4 2.2,4 4,1.2 4,1.2 2.2))"), crs="local")
v$use <- c("b", "a")
a <- extract(r, v)
e <- extract(r, v, layer=2:1)
expect_equal(names(e), c("ID", "layer", "value"))
expect_equal(e$ID, a$ID)
expect_equal(e$value, ifelse(a$ID == 1, a$b, a$a))
expect_equal(e, extract(r, v, layer="use"))
expect_equal(e, extract(r, v, layer=c("b", "a")))
e <- extract(r, v, layer=2:1, cells=TRUE, exact=TRUE)
expect_equal(e[, -c(2:3)], extract(r, v, cells=TRUE, exact=TRUE)[, -c(2:3)])
f <- function(i) diff(range(i, na.rm=TRUE))
expect_equal(extract(r, v, f, layer=2:1)$value, c(2, 2))
expect_equal(extract(r, v, mean, na.rm=TRUE, layer=2:1)$layer, c("b", "a"))
expect_error(extract(r, v, range, layer=1))
expect_error(extract(r, v, layer="z"))


## search_radius
r <- rast(system.file("ex/elev.tif", package="terra"))
p <- vect(cbind(c(5.75, 6.0, 9), c(50.18, 49.9, 50)), crs=crs(r))
e <- extract(r, p, search_radius=30000)
expect_equal(names(e), c("ID", "elevation", "distance", "cell"))
expect_equal(is.na(e$elevation), c(FALSE, FALSE, TRUE))
expect_true(e$distance[1] > 0)
x <- extract(r, p, search_radius=30000, xy=TRUE)
expect_equal(names(x), c("ID", "elevation", "distance", "cell", "x", "y"))
expect_equal(x[,1:4], e)
expect_equivalent(as.matrix(x[1:2, c("x", "y")]), xyFromCell(r, e$cell[1:2]))
expect_equal(extract(r, x[1:2, c("x", "y")])$elevation, e$elevation[1:2])
expect_equal(dim(extract(r, p, search_radius=30000, xy=TRUE, ID=FALSE, raw=TRUE)), c(3, 5))
expect_equal(dim(values(extract(r, p, search_radius=30000, xy=TRUE, bind=TRUE))), c(3, 5))


# fun="table" compared with table
set.seed(1)
r <- rast(nrows=8, ncols=9, xmin=0, xmax=9, ymin=0, ymax=8, crs="EPSG:3857")
values(r) <- round(runif(ncell(r), 0, 10), 2)
z <- init(r[[1]], "row") %/% 3
ri <- round(r / 4)
names(ri) <- "b"
tb <- as.data.frame(table(value=values(ri)[,1], zone=values(z)[,1]))
tb <- tb[tb$Freq > 0,]
p <- as.polygons(z)
e <- extract(ri, p, fun="table")
expect_equal(sort(paste(e$ID-1, e$b, e$count)), sort(paste(tb$zone, tb$value, tb$Freq)))

# search radius
set.seed(1)
r <- rast(nrows=6, ncols=8, xmin=0, xmax=8, ymin=0, ymax=6, crs="local", vals=1:48)
r[sample(48, 40)] <- NA
p <- cbind(runif(40, 0, 8), runif(40, 0, 6))
cc <- which(!is.na(values(r)))
d <- distance(xyFromCell(r, cellFromXY(r, p)), xyFromCell(r, cc), lonlat=FALSE)
for (rad in c(1.5, 20)) {
	e <- extract(r, vect(p, crs="local"), search_radius=rad)
	expect_equal(!is.na(e[,2]), apply(d, 1, min) <= rad)
}

# multipoints
r <- rast(nrows=10, ncols=10, nlyrs=2, xmin=0, xmax=10, ymin=0, ymax=10, crs="EPSG:32633", vals=1:200)
names(r) <- c("u", "v")
mp <- vect(c("MULTIPOINT((1.5 1.5),(2.5 3.5),(3.5 2.5))", "POINT(4.5 4.5)"), crs=crs(r))
xy <- crds(mp)
cells <- cellFromXY(r, xy)
expect_equivalent(as.matrix(extract(r, mp)[,-1]), as.matrix(r[cells]))
expect_equal(extract(r, mp, cells=TRUE)$cell, cells)
expect_equal(extract(r, mp, layer=c("v", "u"))$value, c(r[cells[1:3]]$v, r[cells[4]]$u))

# standard deviation of large values
r <- rast(nrows=10, ncols=10, xmin=0, xmax=10, ymin=0, ymax=10, crs="EPSG:32633", vals=1e8 + rep(0:1, 50))
v <- as.polygons(ext(0, 5, 0, 5), crs=crs(r))
expect_equal(extract(r, v, fun="sd")[1,2], sd(rep(c(0,1,0,1,0), 5)), tolerance=1e-6)

## extract table
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
k <- setValues(r, rep(1:4, 5))
levels(k) <- data.frame(id=1:4, cover=c("a","b","c","a"))
pol <- as.polygons(rast(nrows=1, ncols=2, xmin=0, xmax=2, ymin=0, ymax=1, crs="local"))
pol$id <- 1:2
x <- extract(k, pol, fun=table, ID=FALSE, bind=TRUE)
expect_equal(ncol(x), 1 + length(unique(extract(k, pol, ID=FALSE)[,1])))
