v <- vect(system.file("ex/lux.shp", package="terra"))
u <- project(v, "EPSG:32632")
nms <- c("from_id", "from_x", "from_y", "to_id", "to_x", "to_y", "distance")

## polygons, lon/lat and planar: one location for each geometry of x
for (x in list(v, u)) {
	d <- distance(x[1:3], x[9:12])
	n <- nearest(x[1:3], x[9:12], centroids=FALSE)
	expect_equal(names(n), nms)
	expect_equal(n$from_id, 1:3)
	expect_equal(n$to_id, apply(d, 1, which.min))
	expect_equal(n$distance, apply(d, 1, min), tolerance=0.01)
	expect_equal(unname(crds(n)), unname(as.matrix(values(n)[, c("to_x", "to_y")])))

	## geometries that touch
	e <- as.matrix(distance(x[c(1,5,9,12)]))
	diag(e) <- NA
	n <- nearest(x[c(1,5,9,12)], centroids=FALSE)
	expect_equal(n$from_id, 1:4)
	expect_equal(n$to_id, unname(apply(e, 1, which.min)))
	expect_equal(n$distance, rep(0, 4))

	## pairs
	n <- nearest(x[1:3], x[9:11], pairs=TRUE, centroids=FALSE)
	expect_equal(n$to_id, 1:3)
	expect_equal(n$distance, diag(d), tolerance=0.01)
	expect_error(nearest(x[1:3], x[9:12], pairs=TRUE, centroids=FALSE))

	## lines, and lines with points
	n <- nearest(as.lines(x)[1:3], as.lines(x)[9:12], lines=TRUE)
	expect_equal(geomtype(n), "lines")
	expect_equal(n$distance, apply(d, 1, min), tolerance=0.01)
	expect_equal(perim(n), n$distance, tolerance=0.01)
	p <- centroids(x[1:3])
	n <- nearest(p, as.lines(x)[9:12])
	expect_equal(n$distance, apply(distance(p, as.lines(x)[9:12]), 1, min), tolerance=0.01)
}

## points
for (x in list(centroids(v), centroids(u))) {
	d <- as.matrix(distance(x))
	diag(d) <- NA
	n <- nearest(x)
	expect_equal(names(n), nms)
	expect_equal(n$to_id, unname(apply(d, 1, which.min)))
	expect_equivalent(n$distance, apply(d, 1, min, na.rm=TRUE), tolerance=0.001)
	expect_equivalent(as.matrix(values(n)[, c("from_x", "from_y")]), crds(x))
	expect_equivalent(as.matrix(values(n)[, c("to_x", "to_y")]), crds(x)[n$to_id, ])
	n <- nearest(x[1:3], x[4:8])
	expect_equal(n$to_id, unname(apply(d[1:3, 4:8], 1, which.min)))
	expect_equal(geomtype(nearest(x, lines=TRUE)), "lines")
}


## methods that use the nearest locations
g <- vect(c("POLYGON((0 0,10 0,10 1,1 1,1 9,10 9,10 10,0 10,0 0))", "POLYGON((20 0,30 0,30 1,21 1,21 9,30 9,30 10,20 10,20 0))"))
p <- cbind(c(5,25,15,-3), c(5,5,3,2))
for (cr in c("EPSG:32632", "EPSG:4326")) {
	crs(g) <- cr
	tol <- ifelse(cr == "EPSG:4326", 0.01, 1e-6)
	pp <- vect(p, crs=cr)
	expect_equal(relate(snapTo(pp, g, FALSE), buffer(g, 0.001), "intersects", pairs=TRUE)[,1], 1:4)
	expect_equal(unname(crds(snapTo(pp, g, FALSE))[3:4,]), cbind(c(20, 0), c(3, 2)), tolerance=tol)
	expect_equal(nrow(relate(snapTo(pp[1:2], g, TRUE), buffer(g, 0.001), "intersects", pairs=TRUE)), 2)
	expect_equal(unname(crds(centroids(g, correct=TRUE))[,1]), c(1, 21), tolerance=tol)
}
