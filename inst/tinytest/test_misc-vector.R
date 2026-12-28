# Value checks for SpatVector helpers documented in man/*.Rd.

f <- system.file("ex/lux.shp", package = "terra")
v <- vect(f)

## identity / size
expect_equal(unname(geomtype(v)[1]), "polygons")
expect_equal(nseg(v[1, ]), 330)
expect_equal(perim(v[1, ]), 117100.1, tolerance = 0.1)
expect_equal(expanse(v[1, ]), 312283206, tolerance = 1)
expect_equal(sum(expanse(v)), 2564810595, tolerance = 1)

## nearby — each feature has at least one neighbour within 50 km (lon/lat metres)
nb <- nearby(v, distance = 50000)
expect_true(length(nb) >= nrow(v))

## nearest — known distances (m) from first three to next set
nr <- nearest(v[1:3, ], v[4:8, ])
expect_equal(nr$distance[1], 16142.4, tolerance = 0.1)
expect_equal(nr$distance[2], 7482.58, tolerance = 0.05)

## buffer increases area
expect_true(expanse(buffer(v[1, ], width = 500))[1] > expanse(v[1, ])[1])

## simplifyGeom reduces vertices
simp <- simplifyGeom(v[1, ], tolerance = 100)
expect_true(nseg(simp) < nseg(v[1, ]))

## validity
expect_true(all(is.valid(v)))

## set operations change feature count or geometry measure predictably
e <- erase(v[1, ], v[2, ])
expect_true(expanse(e)[1] <= expanse(v[1, ])[1])
intr <- intersect(v[1:2, ], v[2:3, ])
expect_true(nrow(intr) >= 1)
un <- union(v[1:2, ])
expect_true(expanse(un)[1] >= max(expanse(v[1, ])[1], expanse(v[2, ])[1]))

## densify increases vertices
dns <- densify(v[1, ], 500)
expect_true(nseg(dns) >= nseg(v[1, ]))

## fillHoles does not increase area
fh <- fillHoles(v[1, ])
expect_true(expanse(fh)[1] <= expanse(v[1, ])[1] + 1)

## empty extent
expect_true(isTRUE(is.empty(ext(0, 0, 1, 1))))

## relate — same geometry is equal to itself
expect_true(relate(v[1, ], v[1, ], "equals"))

## .central_loc — shrink until convex hull fits; point is inside
bean <- vect("POLYGON ((5.9 50, 6.3 50, 6.5 49.8, 6.3 49.6, 5.9 49.5, 6.3 49.7, 6.3 49.9, 5.9 50))")
expect_false(is.related(bean, centroids(bean), "contains"))
lp <- terra:::.central_loc(bean)
expect_true(is.related(bean, vect(lp), "contains"))

# hole / C-shape: hull can never fit; must still return a point inside
donut <- vect("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (3 3, 7 3, 7 7, 3 7, 3 3))")
ld <- terra:::.central_loc(donut)
expect_true(is.related(donut, vect(ld), "contains"))

## aggregate by two fields keeps groups with NA in a by-column
vna <- v
vna$NAME_2[1] <- NA
ana <- aggregate(vna, c("NAME_1", "NAME_2"))
expect_equal(nrow(ana), nrow(unique(data.frame(vna$NAME_1, vna$NAME_2))))
expect_true(any(is.na(ana$NAME_2)))

## hull percent keeps the features closest to the centroid
pts <- centroids(v)
h100 <- hull(pts)
h60 <- hull(pts, percent=60)
expect_true(relate(h100, h60, "contains"))
expect_true(expanse(h60) < expanse(h100))
d <- as.vector(distance(pts, centroids(aggregate(pts))))
h60b <- hull(pts[d <= stats::quantile(d, 0.6)])
expect_true(relate(h60, h60b, "equals"))
expect_error(hull(pts, percent=0))
expect_error(hull(pts, percent=101))

## concave hulls need "param", also when using "by"
if (numeric_version(libVersion("geos")) >= "3.11") {
	expect_warning(h1 <- hull(pts, "concave_ratio"))
	expect_equal(expanse(h1), expanse(h100))
	expect_silent(h03 <- hull(pts, "concave_ratio", param=0.3))
	expect_true(expanse(h03) < expanse(h100))
	pts$g <- 1
	expect_equal(expanse(hull(pts, "concave_ratio", by="g", param=0.3)), expanse(h03))
	expect_silent(hull(pts, "circle"))
}

## planar expanse with a non-metre CRS converts native units to m2
sq <- vect("POLYGON((6620000 1960000, 6620100 1960000, 6620100 1960100, 6620000 1960100, 6620000 1960000))", crs="EPSG:2226")
m <- linearUnits(sq)
expect_equal(expanse(sq, transform=FALSE), 10000 * m * m, tolerance=1e-6)
expect_equal(expanse(sq, transform=FALSE, unit="ha"), m * m, tolerance=1e-9)


## rotate a SpatVector that is on both sides of longitude
w <- vect(c("POLYGON((200 0,210 0,210 10,200 10,200 0))", "POLYGON((10 0,20 0,20 5,10 5,10 0))",
	"POLYGON((170 0,190 0,190 10,170 10,170 0))"), crs="EPSG:4326")
w$id <- 1:3
# nothing to split
x <- rotate(w[1:2], 180)
expect_equal(x$id, 1:2)
expect_equal(as.vector(ext(x)), c(xmin=-160, xmax=20, ymin=0, ymax=10))
x <- rotate(w, 180)
expect_equal(x$id, 1:3)
expect_equal(names(x), "id")
expect_equal(as.vector(ext(x[1])), c(xmin=-160, xmax=-150, ymin=0, ymax=10))
expect_equal(nrow(disagg(x[3])), 2)
p <- vect(cbind(c(10, 180, 190), 1:3), crs="EPSG:4326")
expect_equivalent(crds(rotate(p, 180)), cbind(c(10, 180, -170), 1:3))


# combineGeoms
sq <- function(x, y, w=1, h=1) vect(ext(x, x+w, y, y+h), crs="EPSG:3857")
x <- rbind(sq(0, 0), sq(5, 0))
x$id <- c("a", "b")
y <- rbind(sq(.2, .2, .5, 2), sq(6, 0), sq(8, 0), sq(5, 20))
y$n <- 1:4
g <- combineGeoms(x, y, maxdist=5)
expect_equal(g$id, c("a", "b", NA))
expect_equal(g$n, c(NA, NA, 4))
# overlap (not counted twice), shared boundary, and nearest
expect_equal(expanse(g, transform=FALSE), c(1.6, 3, 1))
g <- combineGeoms(x, y, overlap=FALSE, distance=FALSE, append=FALSE)
expect_equal(names(g), "id")
expect_equal(expanse(g, transform=FALSE), c(1.6, 2))
expect_equal(nrow(combineGeoms(x, y, FALSE, FALSE, FALSE)), 6)
expect_equal(nrow(combineGeoms(x[0], y)), 4)
expect_equal(nrow(combineGeoms(x, y[0])), 2)
expect_error(combineGeoms(x, as.lines(y)))
