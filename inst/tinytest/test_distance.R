
x <- y <- seq(0, 3, 1)
d <- terra::distance(cbind(x, y), lonlat=FALSE, sequential=TRUE)
sq2 <- sqrt(2)

expect_equal(d, c(0, rep(sq2, 3)))

d <- terra::distance(cbind(x, y), lonlat=FALSE, sequential=FALSE)
expect_equal(as.vector(d), c(sq2, 2*sq2, 3*sq2, sq2, 2*sq2, sq2))

d <- terra::distance(cbind(x, y), lonlat=TRUE, sequential=TRUE)
expect_equivalent(d, c(0.0, 156899.6, 156876.1, 156829.3), .000001)

d <- terra::distance(cbind(x, y), lonlat=TRUE, sequential=FALSE)
expect_equivalent(as.vector(d), c(156899.6, 313775.7, 470605.0, 156876.1, 313705.4, 156829.3), .000001)


# distance(SpatRaster, target=...) lon/lat fast path: must agree with the
# original implementation (gated by TERRA_DIST_SLOW=1) to within FP precision.
dist_both <- function(...) {
	old <- Sys.getenv("TERRA_DIST_SLOW", unset = NA)
	on.exit({
		if (is.na(old)) Sys.unsetenv("TERRA_DIST_SLOW")
		else Sys.setenv(TERRA_DIST_SLOW = old)
	})
	Sys.setenv(TERRA_DIST_SLOW = "0"); rf <- terra::distance(...)
	Sys.setenv(TERRA_DIST_SLOW = "1"); rs <- terra::distance(...)
	list(fast = terra::values(rf), slow = terra::values(rs))
}

set.seed(1)
rr <- terra::rast(nrows = 30, ncols = 60, xmin = -180, xmax = 180,
                  ymin = -90, ymax = 90, crs = "EPSG:4326")
terra::values(rr) <- 0
rr[c(150, 600, 1200, 1500)] <- 1

for (mth in c("haversine", "cosine")) {
	r <- dist_both(rr, target = 1, method = mth)
	expect_equal(is.na(r$fast), is.na(r$slow))
	fin <- !is.na(r$fast) & !is.na(r$slow)
	expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-4))   # < 0.1 mm
}

# target = NA path
rr2 <- terra::rast(nrows = 25, ncols = 50, xmin = -120, xmax = 120,
                   ymin = -60, ymax = 60, crs = "EPSG:4326")
terra::values(rr2) <- NA
rr2[c(40, 200, 800)] <- 5
r <- dist_both(rr2, method = "haversine")
expect_equal(is.na(r$fast), is.na(r$slow))
fin <- !is.na(r$fast) & !is.na(r$slow)
expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-4))


# maxdist: the fast path prunes in-loop using the threshold. It must produce
# the same NA pattern and the same finite values as the slow path (which
# filters after the fact).
for (md in c(5e6, 1e6, 2e5)) {
	r <- dist_both(rr, target = 1, method = "haversine", maxdist = md)
	expect_equal(is.na(r$fast), is.na(r$slow))
	fin <- !is.na(r$fast) & !is.na(r$slow)
	expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-4))
}

# maxdist in km
r <- dist_both(rr, target = 1, method = "haversine", unit = "km", maxdist = 500)
expect_equal(is.na(r$fast), is.na(r$slow))
fin <- !is.na(r$fast) & !is.na(r$slow)
expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-7))


# geo fast path: at EPSG:4326 both paths use WGS84, so they must be
# bit-equivalent (up to FP noise).
r <- dist_both(rr, target = 1, method = "geo")
expect_equal(is.na(r$fast), is.na(r$slow))
fin <- !is.na(r$fast) & !is.na(r$slow)
expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-6))

# geo + maxdist in meters
for (md in c(5e6, 1e6, 2e5)) {
	r <- dist_both(rr, target = 1, method = "geo", maxdist = md)
	expect_equal(is.na(r$fast), is.na(r$slow))
	fin <- !is.na(r$fast) & !is.na(r$slow)
	expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-6))
}

# geo + maxdist in km
r <- dist_both(rr, target = 1, method = "geo", unit = "km", maxdist = 500)
expect_equal(is.na(r$fast), is.na(r$slow))
fin <- !is.na(r$fast) & !is.na(r$slow)
expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-9))

# geo with target = NA (edges of non-NA region)
rr3 <- terra::rast(nrows = 25, ncols = 50, xmin = -120, xmax = 120,
                   ymin = -60, ymax = 60, crs = "EPSG:4326")
terra::values(rr3) <- NA
rr3[c(40, 200, 800)] <- 5
r <- dist_both(rr3, method = "geo")
expect_equal(is.na(r$fast), is.na(r$slow))
fin <- !is.na(r$fast) & !is.na(r$slow)
expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-6))


# distance(SpatRaster, SpatVector) lon/lat fast path for polygons/lines.
dist_both_v <- function(...) {
	old <- Sys.getenv("TERRA_DIST_VECTOR_SLOW", unset = NA)
	on.exit({
		if (is.na(old)) Sys.unsetenv("TERRA_DIST_VECTOR_SLOW")
		else Sys.setenv(TERRA_DIST_VECTOR_SLOW = old)
	})
	Sys.setenv(TERRA_DIST_VECTOR_SLOW = "0"); rf <- terra::distance(...)
	Sys.setenv(TERRA_DIST_VECTOR_SLOW = "1"); rs <- terra::distance(...)
	list(fast = terra::values(rf), slow = terra::values(rs))
}

rv <- terra::rast(nrows = 30, ncols = 60, xmin = -180, xmax = 180,
                  ymin = -60, ymax = 60, crs = "EPSG:4326")
poly <- terra::vect(matrix(c(-60, -10,  60, -10,  60, 40,  -60, 40,  -60, -10),
                           ncol = 2, byrow = TRUE),
                    type = "polygons", crs = "EPSG:4326")
line <- terra::vect(matrix(c(-120, -30,  -60, 0,  0, 30,  60, 0,  120, -30),
                           ncol = 2, byrow = TRUE),
                    type = "lines", crs = "EPSG:4326")

for (mth in c("haversine", "cosine", "geo")) {
	r <- dist_both_v(rv, poly, method = mth)
	expect_equal(is.na(r$fast), is.na(r$slow))
	fin <- !is.na(r$fast) & !is.na(r$slow)
	expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-4))   # < 0.1 mm

	r <- dist_both_v(rv, line, method = mth)
	expect_equal(is.na(r$fast), is.na(r$slow))
	fin <- !is.na(r$fast) & !is.na(r$slow)
	expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-4))
}

# unit = "km" branch for geo vector fast path
r <- dist_both_v(rv, poly, method = "geo", unit = "km")
expect_equal(is.na(r$fast), is.na(r$slow))
fin <- !is.na(r$fast) & !is.na(r$slow)
expect_true(all(abs(r$fast[fin] - r$slow[fin]) < 1e-7))

# a repeated vertex is a point, not a meridian (#2243)
p <- terra::vect(cbind(147.96, -40.103), crs = "EPSG:4326")
a <- c(147.964615, -42.884257)
dup <- terra::vect(list(rbind(a, a, c(147.9, -42.95))), type = "lines", crs = "EPSG:4326")
nodup <- terra::vect(list(rbind(a, c(147.9, -42.95))), type = "lines", crs = "EPSG:4326")
for (mth in c("haversine", "cosine", "geo")) {
	expect_equal(terra::distance(p, dup, method = mth), terra::distance(p, nodup, method = mth))
}


# planar distance to the nearest cell. This must be the same as the shortest distance
# computed with coordinates; also if the cells are not square, and if the raster
# is processed in chunks
brute <- function(r, from=!is.na(terra::values(r)[,1])) {
	xy <- terra::xyFromCell(r, 1:terra::ncell(r))
	k <- xy[from, , drop=FALSE]
	apply(xy, 1, function(p) min(sqrt((k[,1]-p[1])^2 + (k[,2]-p[2])^2)))
}
utm <- "+proj=utm +zone=1 +datum=WGS84"
set.seed(1)
for (rs in list(c(1,1), c(90,60), c(10,100))) {
	r <- terra::rast(nrows=30, ncols=40, xmin=0, xmax=40*rs[1], ymin=0, ymax=30*rs[2], crs=utm)
	r[sample(terra::ncell(r), 12)] <- 1
	b <- brute(r)
	expect_equal(terra::values(terra::distance(r))[,1], b)
	expect_equal(terra::values(terra::distance(r, steps=4))[,1], b)
	expect_equal(terra::values(terra::distance(r, unit="km"))[,1], b/1000)
	md <- 5 * max(rs)
	b[b > md] <- NA
	expect_equal(terra::values(terra::distance(r, maxdist=md))[,1], b)
	expect_equal(terra::values(terra::buffer(r, md))[,1], !is.na(b))
	expect_equal(terra::values(terra::buffer(r, md, background=NA))[,1], ifelse(is.na(b), NA, 1))
}

# target and exclude
r <- terra::rast(nrows=30, ncols=40, xmin=0, xmax=80, ymin=0, ymax=30, crs=utm, vals=1)
r[sample(terra::ncell(r), 20)] <- 2
r[sample(terra::ncell(r), 20)] <- 3
v <- terra::values(r)[,1]
expect_equal(terra::values(terra::distance(r, target=1))[,1], brute(r, v != 1))
b <- brute(r, v == 2)
b[v == 3] <- NA
expect_equal(terra::values(terra::distance(r, target=1, exclude=3))[,1], b)

# no cells to compute the distance to
expect_true(all(is.na(terra::values(terra::distance(terra::setValues(r, NA))))))
# all cells
expect_true(all(terra::values(terra::distance(terra::setValues(r, 1))) == 0))


# lon/lat raster distance: compare with all distances
set.seed(3)
r <- rast(nrows=18, ncols=36)
pts <- cbind(c(runif(48, -180, 180), 179.9, -179.9), c(runif(48, -90, 90), 89.5, -89.5))
v <- vect(pts, crs="EPSG:4326")
for (m in c("haversine", "cosine", "geo")) {
	d <- apply(distance(crds(r), pts, lonlat=TRUE, method=m), 1, min)
	expect_equal(values(distance(r, v, method=m))[,1], d, tolerance=1e-8)
	expect_equal(values(distance(r, v, method=m, unit="km"))[,1], d/1000, tolerance=1e-8)
}

# value of the nearest cell; also across the date line
z <- rast(nrows=18, ncols=36)
cells <- c(1, 40, 217, 300, 333, 401, 555, 648)
z[cells] <- 1:8
for (m in c("haversine", "geo")) {
	d <- distance(crds(z, na.rm=FALSE), xyFromCell(z, cells), lonlat=TRUE, method=m)
	dmin <- apply(d, 1, min)
	x <- values(distance(z, values=TRUE, method=m))[,1]
	# the cells with values are NA, irrespective of the number of blocks
	expect_equal(which(is.na(x)), cells)
	expect_equal(x, values(distance(z, values=TRUE, method=m, steps=5))[,1])
	i <- (1:ncell(z))[-cells]
	expect_equal(d[cbind(i, x[i])], dmin[i], tolerance=1e-8)

	# maxdist is in the output unit
	x1 <- values(distance(z, values=TRUE, method=m, maxdist=2e6))[,1]
	x2 <- values(distance(z, values=TRUE, method=m, maxdist=2000, unit="km"))[,1]
	expect_equal(x1, x2)
	expect_equal(which(!is.na(x1)), i[dmin[i] <= 2e6])
}
