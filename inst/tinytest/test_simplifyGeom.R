
area <- function(x) {
	crs(x, warn=FALSE) <- "local"
	expanse(x, transform=FALSE)
}
overlap <- function(x) sum(area(x)) - sum(area(aggregate(x)))
nn <- function(x) nrow(geom(x))

v <- vect(system.file("ex/lux.shp", package="terra"))

# the default
expect_equal(geom(simplifyGeom(v, .02)), geom(simplifyGeom(v, .02, preserveTopology=1)))

# each geometry separately
s <- simplifyGeom(v, .02, preserveTopology=1)
expect_equal(geom(s), geom(simplifyGeom(v, .02, preserveTopology=TRUE)))
expect_true(overlap(s) > 0.001)

# shared boundaries
for (a in c("weighted", "visvalingam", "douglas")) {
	for (tol in c(.005, .02, .1)) {
		x <- simplifyGeom(v, tol, preserveTopology=3, algorithm=a)
		expect_true(nn(x) < nn(v))
		expect_equal(values(x), values(v))
		expect_true(all(is.valid(x)))
		expect_equal(overlap(x), 0)
		expect_equal(nrow(gaps(x)), 0)
		expect_true(same.crs(x, v))
	}
}

# 2 is the same as 3 if there are no small polygons
expect_equal(geom(simplifyGeom(v, .02, preserveTopology=2)), geom(simplifyGeom(v, .02, preserveTopology=3)))

# fraction
n <- sapply(c(0, .05, .2, .5, 1), function(f) nn(simplifyGeom(v, fraction=f, preserveTopology=3)))
expect_true(all(diff(n) > 0))
expect_equal(n[5], nn(v))
expect_equal(area(simplifyGeom(v, 0, preserveTopology=3)), area(v))

# the CRS determines if coordinates are lon/lat. The tolerance is in the units of the CRS
u <- v
crs(u, warn=FALSE) <- "local"
a <- simplifyGeom(v, .02, preserveTopology=3, algorithm="douglas")
b <- simplifyGeom(u, .02, preserveTopology=3, algorithm="douglas")
expect_true(abs(nn(a) - nn(b)) < 40)
# coordinates in m
p <- project(v, "EPSG:32632")
b <- simplifyGeom(p, 2226, preserveTopology=3, algorithm="douglas")
expect_true(abs(nn(a) - nn(b)) < 10)

# small polygons, and holes
p <- vect(c("POLYGON ((0 0, 0 100, 100 100, 100 0, 0 0), (40 40, 60 40, 60 60, 40 60, 40 40))", 
	"POLYGON ((200 0, 200 1, 201 1, 201 0, 200 0))"), crs="local")
p$id <- 1:2
x <- simplifyGeom(p, 5, preserveTopology=3)
expect_equal(x$id, 1:2)
expect_equal(area(x)[1], 9600)
expect_equal(simplifyGeom(p, 5, preserveTopology=2)$id, 1)
expect_equal(simplifyGeom(p, 5, preserveTopology=1)$id, 1:2)
expect_equal(simplifyGeom(p, 5, preserveTopology=0)$id, 1)
expect_equal(simplifyGeom(p, 5, preserveTopology=FALSE)$id, 1)

# lines
y <- as.lines(v)
x <- simplifyGeom(y, .02, preserveTopology=3)
expect_equal(geomtype(x), "lines")
expect_equal(nrow(x), nrow(y))
expect_true(nn(x) < nn(y))
expect_equal(nrow(unique(crds(x))), nrow(unique(crds(simplifyGeom(v, .02, preserveTopology=3)))))

# z coordinates are kept
z <- vect("POLYGON Z ((0 0 1, 0 50 2, 0 100 3, 100 100 4, 100 0 5, 0 0 1), (40 40 6, 60 40 7, 60 60 8, 40 60 9, 40 40 6))", crs="local")
expect_silent(x <- simplifyGeom(z, 1, preserveTopology=3))
expect_true(has.z(x))
g <- geom(x)
expect_equal(nrow(g), 10)
expect_equal(sort(unique(g[,"z"])), c(1, 3:9))
expect_equal(unique(g[g[,"x"] == 100 & g[,"y"] == 0, "z"]), 5)

# empty and other input
e <- vect(c("POLYGON ((0 0, 0 1, 1 1, 0 0))", "POLYGON EMPTY"))
expect_equal(nrow(simplifyGeom(e, .01, preserveTopology=3)), 2)
expect_equal(nrow(simplifyGeom(v[0], preserveTopology=3)), 0)
p <- as.points(v)
expect_equal(crds(simplifyGeom(p)), crds(p))
expect_error(simplifyGeom(v, fraction=2, preserveTopology=3))
expect_error(simplifyGeom(v, -1, preserveTopology=3))
expect_error(simplifyGeom(v, fraction=.1))
expect_error(simplifyGeom(v, fraction=.1, preserveTopology=1))
expect_error(simplifyGeom(v, preserveTopology=4))
expect_error(simplifyGeom(v, preserveTopology=NA))
expect_error(simplifyGeom(v, preserveTopology=1:2))

## a small ring that changes direction should not disappear
expect_equal(expanse(vect("POLYGON((500000 4649776,500001 4649776,500001 4649777,500000 4649777,500000 4649776))", crs="EPSG:32631"), transform=FALSE), 1)
