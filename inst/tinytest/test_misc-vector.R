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

## write and read attributes
v <- vect(cbind(1:3, 1:3), crs="EPSG:4326")
v$id <- 1:3
v$d <- as.Date("2020-01-01") + 0:2
v$x <- 4:6
f <- tempfile(fileext=".gpkg")
writeVector(v, f)
x <- vect(f)
expect_equal(x$d, v$d)
expect_equal(x$x, v$x)

# names that only differ in case
w <- vect(cbind(1:2, 1:2))
w$a <- 1:2
w$A <- 3:4
f <- tempfile(fileext=".gpkg")
writeVector(w, f)
expect_equivalent(unlist(values(vect(f))), 1:4)

# delete the first layer
f <- tempfile(fileext=".gpkg")
writeVector(v, f, layer="one")
writeVector(v, f, layer="two", insert=TRUE)
suppressWarnings(vector_layers(f, delete="one"))
expect_equal(vector_layers(f), "two")

# insert into a file that is not a vector file
f <- tempfile(fileext=".gpkg")
writeLines("garbage", f)
expect_error(suppressWarnings(writeVector(v, f, insert=TRUE, layer="q")))

# all points of a multipoint
m <- cbind(object=c(1,1,1,2), part=1, x=1:4, y=c(1,3,2,4), hole=0)
v <- vect(m, "points")
f <- tempfile(fileext=".gpkg")
writeVector(v, f)
expect_equal(nrow(crds(vect(f))), 4)
expect_equal(nrow(disagg(v)), 4)

## attributes when geometries disappear
square <- function(x, y, d) {
	sprintf("POLYGON((%s %s,%s %s,%s %s,%s %s,%s %s))", x, y, x+d, y, x+d, y+d, x, y+d, x, y)
}
v <- vect(c(square(0,0,1), square(10,10,10), square(30,30,1), square(40,40,10)), crs="EPSG:32633")
v$id <- 1:4
x <- simplifyGeom(v, 5, preserveTopology=FALSE)
expect_equal(x$id, c(2, 4))
expect_equivalent(as.vector(ext(x[1])), c(10, 20, 10, 20))
x <- crop(v, ext(5, 35, 5, 35))
expect_equal(x$id, 2:3)

## holes
h <- vect("POLYGON((0 0,4 0,4 4,0 4,0 0),(1 1,2 1,2 2,1 2,1 1))")
expect_equal(nrow(disagg(h, segments=TRUE)), 8)

## sort vector and data.frame
d <- data.frame(a=c(1,2,1,2), b=c(1,1,2,2))
expect_equal(sort(d, c("a", "b"), decreasing=TRUE)$b, c(2,1,2,1))
expect_equal(sort(d[,1,drop=FALSE], "a")$a, c(1,1,2,2))
p <- vect(cbind(1:4, 1:4), atts=d)
expect_equal(sort(p, c("a", "b"), decreasing=TRUE)$b, c(2,1,2,1))

## vector
v1 <- vect(c("POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))", "POLYGON ((1 1, 2 1, 2 2, 1 2, 1 1))", "POLYGON ((6 0, 7 0, 7 1, 6 1, 6 0))"), crs="local")
v1$id <- 1:3
for (seq in c(TRUE, FALSE)) {
	x <- erase(v1, sequential=seq)
	expect_equal(nrow(x), length(expanse(x, transform=FALSE)))
	expect_equal(nrow(x), nrow(values(x)))
}
x <- erase(v1, sequential=FALSE)
expect_equal(x$id, c(1,3))

sq <- function(x, y, s=1) sprintf("POLYGON ((%s %s, %s %s, %s %s, %s %s, %s %s))", x, y, x+s, y, x+s, y+s, x, y+s, x, y)
crsm <- "+proj=utm +zone=1 +datum=WGS84"
x <- vect(c(sq(0,0,10), sq(20,0,10), sq(40,0,10)), crs=crsm)
x$n <- c("a", "b", "c")
# overlaps with c; shares boundary with b; near a
y <- vect(c(sq(41,5,8), sq(30,2,3), sq(-6,0,3)), crs=crsm)
y$n <- c("d", "e", "f")
for (er in c(TRUE, FALSE)) {
	z1 <- combineGeoms(x, y, erase=er)
	z1 <- z1[order(z1$n), ]
	expect_equal(z1$n, c("a", "b", "c"))
	expect_equal(expanse(z1, transform=FALSE), c(109, 109, 124), tolerance=1e-6)
}

l <- vect(c("LINESTRING (0 0, 10 0)", "LINESTRING (0 1, 10 1)", "LINESTRING (0 9, 10 9)", "LINESTRING (0 8, 10 8)"), crs="local")
l$id <- 1:4
f <- vect("LINESTRING (5 -1, 5 2)", crs="local")
x <- split(l, f)
expect_equal(as.vector(table(x$id)), c(2,2,1,1))
expect_equal(sum(perim(x)), 40, tolerance=1e-6)
# shared segments are removed, and closed lines are split
x <- split(vect("LINESTRING (0 0, 10 0)", crs="local"), vect("LINESTRING (4 0, 6 0)", crs="local"))
expect_equal(sort(geom(x, wkt=TRUE)), c("LINESTRING (0 0, 4 0)", "LINESTRING (6 0, 10 0)"))
x <- split(vect("LINESTRING (0 0, 4 0, 4 4, 0 4, 0 0)", crs="local"), vect("LINESTRING (2 -1, 2 5)", crs="local"))
expect_equal(nrow(x), 3)

expect_equal(nrow(union(v1[3,], ext(6.5, 8, 0, 1))), 3)

p <- vect(cbind(1:5, 1:5), crs="local")
pls <- vect(c(sq(0,0,1.5), sq(3.5,3.5,2)), crs="local")
expect_equal(relate(pls, p, "T********"), relate(pls, p, "intersects"))

## query with a combination of arguments
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)
vp <- vect(f, proxy=TRUE)
expect_equal(query(vp, start=3, n=2)$ID_2, v$ID_2[3:4])
expect_equal(query(vp, start=2, n=2, where="ID_1 = 2")$ID_2, v$ID_2[v$ID_1==2][2:3])
expect_equal(names(query(vp, vars=names(v))), names(v))
expect_equal(rownames(quantile(v)), c("0%", "25%", "50%", "75%", "100%"))

## rbind with factors that have different levels, and with variables of a different type
mk <- function(...) {
	v <- vect(cbind(1:3, 1:3))
	values(v) <- data.frame(...)
	v
}
f1 <- factor(c("b", "c", NA))
f2 <- factor(c("a", NA, "b"))
x <- rbind(mk(f=f1), mk(f=f2))$f
expect_true(is.factor(x))
expect_equal(as.character(x), c("b", "c", NA, "a", NA, "b"))
tm <- as.Date(c("2020-01-02", NA, "2021-02-03"))
num <- c(1.5, NA, 1e-9)
int <- c(1L, NA, 3L)
chr <- c("x", NA, "NA")
lgl <- c(TRUE, FALSE, NA)
expect_equal(rbind(mk(q=1:3, x=num), mk(x=int, q=4:6)), rbind(mk(q=1:3, x=num), mk(q=4:6, x=as.numeric(int))), check.attributes=FALSE)
expect_equal(rbind(mk(q=1:3, x=int), mk(x=num, q=4:6))$x, c(1, NA, 3, num))
expect_equal(rbind(mk(q=1:3, x=chr), mk(x=num, q=4:6))$x, c(chr, "1.5", NA, "1e-09"))
expect_equal(rbind(mk(q=1:3, x=num), mk(x=chr, q=4:6))$x, c("1.5", NA, "1e-09", chr))
expect_equal(rbind(mk(q=1:3, x=chr), mk(x=lgl, q=4:6))$x, c(chr, "TRUE", "FALSE", NA))
expect_equal(rbind(mk(q=1:3, x=lgl), mk(x=int, q=4:6))$x, c(1, 0, NA, int))
expect_equal(rbind(mk(q=1:3, x=chr), mk(x=f1, q=4:6))$x, c(chr, "b", "c", NA))
x <- rbind(mk(q=1:3), mk(x=tm, f=f1, q=4:6))
expect_equal(x$x, c(tm[c(2,2,2)], tm))
expect_equal(as.character(x$f), c(NA, NA, NA, "b", "c", NA))
expect_equal(x$q, 1:6)

## text that is "NA" is not a missing value, and NA_integer_ is
v <- mk(iso=chr, i=int, o=factor(c("lo", "hi", NA), levels=c("lo", "hi"), ordered=TRUE))
expect_equal(v$iso, chr)
expect_true(is.ordered(v[1:2]$o))
expect_equal(values(disagg(v)), values(v))
r <- rast(ext(0, 4, 0, 4), res=1)
expect_equal(unique(rasterize(v, r, "i"))[,1], c(1, 3))
expect_equal(levels(rasterize(mk(s=c("a", NA, "b")), r, "s"))[[1]][,2], c("a", "b"))

## replace with a zero-length vector does not affect the other variables
v$i <- integer(0)
expect_equal(v$iso, chr)
expect_true(all(is.na(v$i)))

## names are unique
names(v) <- c("a", "a", "a_1")
expect_equal(length(unique(names(v))), 3)

## a file name that starts with a WKT keyword
d <- tempfile()
dir.create(d)
owd <- setwd(d)
writeVector(mk(a=1:3), "POINTS.gpkg")
expect_equal(nrow(vect("POINTS.gpkg")), 3)
setwd(owd)
unlink(d, recursive=TRUE)

## rotate with all geometries on one side of the longitude
v <- vect(ext(170, 190, 0, 10), crs="lonlat")
expect_equal(as.vector(ext(rotate(v, 0, left=FALSE)))[1:2], c(xmin=170, xmax=190))
expect_equal(as.vector(ext(rotate(v, 0, left=TRUE)))[1:2], c(xmin=-190, xmax=-170))

## split keeps the crs
p <- vect("POLYGON((0 0,0 1,1 1,1 0,0 0))", crs="EPSG:4269")
x <- split(p, vect("LINESTRING(.5 -1,.5 2)", crs="EPSG:4269"))
expect_equal(nrow(x), 2)
expect_equal(crs(x), crs(p))

## is.valid with points
h <- vect(c("POLYGON((0 0,0 10,10 10,10 0,0 0),(20 20,20 21,21 21,20 20))", "POLYGON((0 0,1 1,1 0,0 1,0 0))"))
expect_equivalent(crds(is.valid(h, as.points=TRUE)), cbind(c(20, .5), c(20, .5)))

## SpatVectorCollection
s <- svc(p, p)
names(s) <- c("a", "b")
x <- s
x[1] <- shift(p, 5)
expect_equal(ext(s[1]), ext(p))
expect_equal(names(project(s, "EPSG:4326")), c("a", "b"))

## divide
v <- vect(ext(0, 10, 0, 10), crs="EPSG:32631")
expect_equal(sort(expanse(divide(v, list(vertical=0.6)), transform=FALSE)), c(40, 60), tolerance=1e-4)
expect_equal(length(unique(round(expanse(divide(v, list(horizontal=c(1/4, 1/2, 1))), transform=FALSE)))), 2)
