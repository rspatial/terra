
r1 <- terra::rast(xmin = 0, xmax = 1); r1$x = 1; r1$y = 2
r2 <- terra::rast(xmin = 1, xmax = 2); r2$x = 3; r2$y = 4
expect_equal(names(terra::merge(r1, r2)), c("x", "y"))

x <- rast(xmin=-110, xmax=-50, ymin=40, ymax=70, ncols=30, nrows=15)
y <- rast(xmin=-80, xmax=-20, ymax=60, ymin=30)
res(y) <- res(x)

set.seed(1)
vx <- 1:ncell(x)
vx[floor(runif(50, min = 300, max = 450))] <- NA
vy <- 1:ncell(y)
vy[floor(runif(50, min = 0, max = 150))] <- NA
values(x) <- vx
values(y) <- vy

m <- terra::merge(x, y)
a <- m[11,1:20][[1]]
w <- which(is.na(a))
expect_equal(w, c(2,3,9))
expect_equal(a[-w], c(301, 304, 305, 306, 307, 308, 310, 311, 312, 313, 314, 315, 151, 317, 153, 319, 320))


x <- rast(xmin=-110, xmax=-60, ymin=40, ymax=70, res=1, vals=1)
y <- rast(xmin=-95, xmax=-45, ymax=60, ymin=30, res=1, vals=2)
z <- rast(xmin=-80, xmax=-30, ymax=50, ymin=20, res=1, vals=3)

m0 <- mosaic(x, y, z, fun="mean")
d <- diag(as.matrix(m0, wide=T))
expect_equal(d, c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3))


m1 <- mosaic(x, y, z, fun="blend")
d <- diag(as.matrix(m1, wide=T))

# tolerance: FLT4S on-disk rounding of blend weights
expect_equal(d, c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1.03333333333333, 1.1, 1.16666666666667, 1.23333333333333, 1.3, 1.36666666666667, 1.43333333333333, 1.5, 1.56666666666667, 1.63333333333333, 1.7, 1.76666666666667, 1.83333333333333, 1.88461538461538, 1.95454545454545, 2.05, 2.15, 2.25, 2.35, 2.45, 2.55, 2.65, 2.75, 2.85, 2.95, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3), tolerance = 1e-6)


# #2264: merge(algo=2) after mask + write/read must not crash
r_full <- rast(system.file("ex/elev.tif", package="terra"))
v <- vect(system.file("ex/lux.shp", package="terra"))
vrast <- rasterize(v, y=r_full, field="AREA")
vr312 <- trim(ifel(vrast == 312, vrast, NA))
vr76 <- trim(ifel(vrast == 76, vrast, NA))
aoi_base <- v[v$AREA %in% c(312, 76)]
aoi1 <- buffer(aoi_base, width=6000)
aoi2 <- intersect(aoi1[aoi1$AREA == 312], aoi1[aoi1$AREA == 76])
aoi <- buffer(aoi2, width=-500)
r_aoi <- crop(extend(r_full, aoi), aoi)
r312 <- mask(r_aoi, crop(extend(vr312, aoi), aoi), inverse=TRUE, maskvalues=312)
r76 <- mask(r_aoi, crop(extend(vr76, aoi), aoi), inverse=TRUE, maskvalues=76)
f312 <- file.path(tempdir(), "terra2264_r312.tif")
f76 <- file.path(tempdir(), "terra2264_r76.tif")
writeRaster(r312, f312, overwrite=TRUE)
writeRaster(r76, f76, overwrite=TRUE)
m_mem <- merge(sprc(r312, r76), algo=2)
m_file <- merge(sprc(c(f312, f76)), algo=2)
expect_equal(dim(m_mem), dim(m_file))
expect_equal(minmax(m_mem)[1,], minmax(m_file)[1,])
expect_equal(minmax(m_mem)[2,], minmax(m_file)[2,])
unlink(c(f312, f76))

## resample, origin, and rasters without values
a <- rast(nrows=4, ncols=4, xmin=0, xmax=4, ymin=0, ymax=4, crs="EPSG:32631", vals=1)
b <- rast(nrows=8, ncols=8, xmin=4, xmax=8, ymin=0, ymax=4, crs="EPSG:32631", vals=3)
s <- sprc(a, b)
expect_warning(m <- mosaic(s, resample=TRUE))
expect_equal(dim(m), c(4, 8, 1))
expect_equal(global(m, "sum")[1,1], 64)
# the input is not changed
expect_equal(ncol(s[2]), 8)
expect_error(mosaic(s))
expect_warning(mosaic(a, shift(a, 4.4)))

e <- rast(shift(a, 4))
for (algo in 1:3) {
	expect_equal(global(merge(a, e, algo=algo), "sum", na.rm=TRUE)[1,1], 16)
	expect_equal(global(merge(e, a, algo=algo), "sum", na.rm=TRUE)[1,1], 16)
}

# algo 3 with rasters that are not the same as the file
f <- tempfile(fileext=".tif")
a <- writeRaster(rast(a, nlyrs=2, vals=1:32), f)
for (algo in 1:3) {
	m <- merge(a[[2]], shift(a[[2]], 4), algo=algo)
	expect_equal(as.vector(ext(m)), c(xmin=0, xmax=8, ymin=0, ymax=4))
	expect_equal(global(m, "sum")[1,1], 2 * sum(17:32))
}
w <- a
window(w) <- ext(0, 2, 0, 4)
expect_equal(values(merge(w, shift(a, 4), algo=3)), values(merge(w, shift(a, 4), algo=2)))
unlink(f)
