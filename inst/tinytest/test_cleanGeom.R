
sq <- function(xmin, xmax, ymin, ymax, crs="local") as.polygons(ext(xmin, xmax, ymin, ymax), crs=crs)
# planar area, also for lon/lat
area <- function(x) {
	crs(x, warn=FALSE) <- "local"
	expanse(x, transform=FALSE)
}
overlap <- function(x) sum(area(x)) - sum(area(aggregate(x)))

# crack that is open to the outside
v <- densify(rbind(sq(0,10,0,10), sq(10.1,20,0,10)), 1)
v$id <- 1:2
v$name <- c("a", "b")
expect_equal(area(cleanGeom(v, gap=0.2)), c(100, 99))
x <- cleanGeom(v, gap=0.2, outer=TRUE)
expect_equal(values(x), values(v))
expect_true(all(is.valid(x)))
expect_equal(sum(area(x)), 200)
expect_equal(overlap(x), 0)

# enclosed gap, and one that is too wide
v <- rbind(sq(0,10,0,10), sq(10.1,20,0,10), sq(0,20,10,20), sq(0,20,-10,0))
expect_equal(sum(area(cleanGeom(v, gap=0.2))), 600)
expect_equal(area(cleanGeom(v, gap=0.05)), area(v))
expect_equal(area(cleanGeom(v, gap=0)), area(v))

# overlap
v <- rbind(sq(0,10,0,10), sq(9,30,0,10))
v$id <- 1:2
expect_equal(area(cleanGeom(v)), c(90, 210))
expect_equal(area(cleanGeom(v, overlap="smallest")), c(100, 200))
expect_equal(area(cleanGeom(v, overlap="first")), c(100, 200))
expect_equal(area(cleanGeom(v, overlap="last")), c(90, 210))

# snap
v <- rbind(sq(0,10,0,10), sq(10.01,20,0,10))
expect_equal(nrow(unique(crds(cleanGeom(v, gap=0)))), 8)
expect_equal(nrow(unique(crds(cleanGeom(v, gap=0, snap=0.1)))), 6)

# polygon that is covered by another one
v <- rbind(sq(0,10,0,10), sq(2,3,2,3), sq(20,21,0,1))
v$id <- 1:3
expect_warning(x <- cleanGeom(v))
expect_equal(x$id, c(1, 3))
expect_equal(area(cleanGeom(v, overlap="smallest")), c(99, 1, 1))

# holes and multi-part geometries are kept
v <- vect(c("MULTIPOLYGON (((0 0, 0 10, 10 10, 10 0, 0 0), (2 2, 8 2, 8 8, 2 8, 2 2)), ((20 0, 20 5, 25 5, 25 0, 20 0)))",
	"POLYGON ((3 3, 3 7, 7 7, 7 3, 3 3))"), crs="local")
x <- cleanGeom(v, gap=0.5)
expect_equal(area(x), c(89, 16))
expect_equal(nrow(disagg(x)), 3)
expect_equal(area(fillHoles(x, inverse=TRUE)), 36)

# the CRS determines if coordinates are lon/lat; gap is in m for lon/lat
v <- rbind(sq(0,1,50,51), sq(1.001,2,50,51), sq(0,2,51,52), sq(0,2,49,50))
expect_equal(sum(area(cleanGeom(v, gap=0.002))), 6)
crs(v) <- "EPSG:32631"
expect_equal(sum(area(cleanGeom(v, gap=0.002))), 6)
crs(v) <- "EPSG:4326"
expect_equal(sum(area(cleanGeom(v, gap=0.002))), 5.999)
expect_equal(sum(area(cleanGeom(v, gap=100))), 6)
expect_true(same.crs(cleanGeom(v), v))

# real data
lux <- vect(system.file("ex/lux.shp", package="terra"))
expect_equal(area(cleanGeom(lux)), area(lux))
s <- simplifyGeom(lux, .02, preserveTopology=1)
expect_true(overlap(s) > 0.001)
x <- cleanGeom(s, gap=3000)
expect_equal(values(x), values(lux))
expect_true(all(is.valid(x)))
expect_equal(overlap(x), 0)
expect_equal(nrow(gaps(x)), 0)

# self-intersection
b <- cleanGeom(vect("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))", crs="local"))
expect_true(is.valid(b))
expect_equal(area(b), 50)

# empty and other input
e <- vect(c("POLYGON ((0 0, 0 1, 1 1, 0 0))", "POLYGON EMPTY"))
expect_equal(nrow(cleanGeom(e)), 2)
expect_equal(nrow(cleanGeom(lux[0])), 0)
expect_error(cleanGeom(as.lines(lux)))
expect_error(cleanGeom(lux, gap=-1))
expect_error(cleanGeom(lux, snap=c(1,2)))
expect_error(cleanGeom(lux, overlap="none"))
z <- vect("POLYGON Z ((0 0 1, 0 1 1, 1 1 1, 0 0 1))")
expect_warning(x <- cleanGeom(z))
expect_false(has.z(x))

# GEOS
v <- rbind(sq(0,10,0,10), sq(10.1,20,0,10), sq(0,20,10,20), sq(0,20,-10,0))
expect_error(cleanGeom(v, overlap="border"))
gv <- as.numeric(strsplit(libVersion("geos"), "[.]")[[1]][1:2])
if ((gv[1] == 3) && (gv[2] < 14)) {
	expect_error(cleanGeom(v, method="geos"))
} else {
	expect_equal(sum(area(cleanGeom(v, gap=0.2, method="geos"))), 600)
	expect_equal(area(cleanGeom(v, gap=0.05, method="geos")), area(v))
	expect_error(cleanGeom(v, overlap="last", method="geos"))
	expect_warning(cleanGeom(v, outer=TRUE, method="geos"))

	v <- rbind(sq(0,10,0,10), sq(9,30,0,10))
	expect_equal(area(cleanGeom(v, method="geos")), c(90, 210))
	expect_equal(area(cleanGeom(v, overlap="smallest", method="geos")), c(100, 200))
	expect_equal(area(cleanGeom(v, overlap="first", method="geos")), c(100, 200))

	v <- rbind(sq(0,10,0,10), sq(2,3,2,3), sq(20,21,0,1))
	v$id <- 1:3
	expect_warning(x <- cleanGeom(v, method="geos"))
	expect_equal(x$id, c(1, 3))
	expect_equal(nrow(cleanGeom(e, method="geos")), 2)

	x <- cleanGeom(s, gap=3000, method="geos")
	expect_equal(values(x), values(lux))
	expect_true(all(is.valid(x)))
	expect_equal(overlap(x), 0)
}
