# Value checks for spatSample() with different methods and options (see ?spatSample).

set.seed(42)
r <- rast(
  nrows = 10, ncols = 10,
  xmin = 0, xmax = 1, ymin = 0, ymax = 1,
  crs = "local", vals = 1:100
)
nc <- ncell(r)
vv <- values(r)[, 1]

## method = "random" — row count, valid cells, no duplicates without replacement
sr <- spatSample(r, 20, method = "random", cells = TRUE)
expect_equal(nrow(sr), 20)
expect_true(all(sr[, "cell"] %in% seq_len(nc)))
expect_equal(length(unique(sr[, "cell"])), 20)

## method = "random", replace = TRUE — sample size can exceed unique cells
set.seed(1)
r5 <- rast(nrows = 5, ncols = 5, xmin = 0, xmax = 1, ymin = 0, ymax = 1, crs = "local", vals = 1:25)
srep <- spatSample(r5, 30, method = "random", replace = TRUE, cells = TRUE)
expect_equal(nrow(srep), 30)
expect_true(length(unique(srep[, "cell"])) < nrow(srep))

## method = "random", na.rm = TRUE — only non-NA cells
rna <- r
rna[1:70] <- NA
sn <- spatSample(rna, 8, method = "random", na.rm = TRUE, cells = TRUE)
expect_equal(nrow(sn), 8)
expect_true(all(!is.na(vv[sn[, "cell"]])))

## method = "regular" — coordinates inside extent, values match source raster
sreg <- spatSample(r, 9, method = "regular", cells = TRUE, xy = TRUE, values = TRUE)
expect_true(all(sreg[, "x"] >= 0 & sreg[, "x"] <= 1))
expect_true(all(sreg[, "y"] >= 0 & sreg[, "y"] <= 1))
expect_equal(sreg[, "lyr.1"], vv[sreg[, "cell"]])

## method = "regular", as.raster = TRUE — coarser grid, same extent
srast <- spatSample(r, 50, method = "regular", as.raster = TRUE)
expect_true(ncell(srast) < nc)
expect_equal(as.vector(ext(srast)), as.vector(ext(r)))

## method = "regular", exact = TRUE — requested number of rows (projected crs)
sreg25 <- spatSample(r, 25, method = "regular", cells = TRUE, exact = TRUE)
expect_equal(nrow(sreg25), 25)

## method = "regular" — size as c(nrow, ncol) grid dimensions
sgrid <- spatSample(r, c(4, 5), method = "regular", cells = TRUE)
expect_equal(nrow(sgrid), 20)

## method = "stratified", each = TRUE — size per stratum
set.seed(1)
rr <- rast(
  nrows = 10, ncols = 10,
  xmin = 0, xmax = 1, ymin = 0, ymax = 1,
  crs = "local"
)
values(rr) <- sample(1:3, ncell(rr), replace = TRUE)
st1 <- spatSample(rr, 3, method = "stratified", cells = TRUE, values = TRUE, each = TRUE)
expect_equal(nrow(st1), 9)
tb1 <- table(st1[, "lyr.1"])
expect_equal(as.vector(tb1), c(3L, 3L, 3L))

## method = "stratified", each = FALSE — total sample size across strata
st2 <- spatSample(rr, 9, method = "stratified", cells = TRUE, values = TRUE, each = FALSE)
expect_equal(nrow(st2), 9)

## method = "stratified" on categorical raster — return category names (#2159)
rrf <- rr
levels(rrf) <- data.frame(id = 1:3, labels = c("a", "b", "c"))
stf <- spatSample(rrf, 2, method = "stratified", as.points = TRUE)
expect_true(is.factor(stf$labels))
expect_equal(sort(unique(as.character(stf$labels))), c("a", "b", "c"))
stf2 <- spatSample(rrf, 2, method = "stratified", cells = TRUE)
expect_true(is.factor(stf2$labels))

## method = "weights" — draws follow cell index raster (positive weights)
rw <- init(r, "cell") / nc
sw <- spatSample(rw, 24, method = "weights", cells = TRUE)
expect_equal(nrow(sw), 24)
expect_true(all(sw[, "cell"] %in% seq_len(nc)))

## method = "spread" — approximately uniform coverage, requested count
set.seed(0)
ssp <- spatSample(r, 12, method = "spread", cells = TRUE)
expect_equal(nrow(ssp), 12)
expect_true(all(ssp[, "cell"] %in% seq_len(nc)))

## ext — samples restricted to sub-extent
sube <- ext(0, 0.5, 0, 0.5)
sext <- spatSample(r, 20, method = "random", cells = TRUE, ext = sube)
xye <- xyFromCell(r, sext[, "cell"])
expect_true(all(xye[, 1] <= 0.5 + 1e-9))
expect_true(all(xye[, 2] <= 0.5 + 1e-9))

## SpatExtent — random points in bounding box
e <- ext(r)
sm <- spatSample(e, 12, method = "random", lonlat = FALSE)
expect_equal(nrow(sm), 12)
expect_true(all(sm[, "x"] >= as.vector(e)[1] & sm[, "x"] <= as.vector(e)[2]))
expect_true(all(sm[, "y"] >= as.vector(e)[3] & sm[, "y"] <= as.vector(e)[4]))

## SpatVector — random points inside data extent
f <- system.file("ex/lux.shp", package = "terra")
v <- vect(f)
set.seed(2)
pv <- spatSample(v, 6)
expect_equal(nrow(pv), 6)
ev <- as.vector(ext(v))
cr <- crds(pv)
expect_true(all(cr[, 1] >= ev[1] & cr[, 1] <= ev[2]))
expect_true(all(cr[, 2] >= ev[3] & cr[, 2] <= ev[4]))

## SpatVector — sparse multipolygon still returns size points (#2233)
p1 <- as.polygons(ext(0, 1, 0, 1))
p2 <- as.polygons(ext(100, 100.1, 50, 50.1))
p <- rbind(p1, p2)
crs(p) <- "local"
set.seed(1)
ps <- spatSample(p, 15)
expect_equal(nrow(ps), 15)

## SpatVector — date-line crossing ring (#2233)
dl <- vect("POLYGON ((170 -18, 179 -18, -179 -18, -175 -18, -175 -16, 170 -16, 170 -18))",
	crs = "+proj=longlat +datum=WGS84")
set.seed(1)
sdl <- spatSample(dl, 12)
expect_equal(nrow(sdl), 12)
xc <- crds(sdl)[, 1]
expect_true(all(xc <= 180 & xc >= -180))
expect_true(all(xc >= 170 | xc <= -175))

## spatSample
half <- vect("POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0))", crs="local")
half <- rbind(half, shift(half, 1))
values(half) <- data.frame(v=1:2, w=3:4)
p <- vect(cbind(1:5, 1:5), crs="local")
set.seed(1)
m <- setValues(rast(nrows=10, ncols=10, xmin=0, xmax=10, ymin=0, ymax=10, crs="local"), 1:100)
x <- spatSample(m, 100, as.raster=TRUE)
expect_equal(sort(as.vector(values(x))), 1:100)
x <- spatSample(m, c(3,4), "regular", cells=TRUE)
expect_equal(x[,1], x[,2])
expect_equal(nrow(x), 12)
expect_true(max(x[,1]) > 80)
e <- ext(5, 10, 0, 5)
incells <- cells(m, e)
for (meth in c("random", "regular", "weights", "stratified", "spread")) {
	x <- suppressWarnings(spatSample(m, 5, meth, cells=TRUE, ext=e))
	expect_true(all(x[,1] %in% incells), info=meth)
	expect_equal(as.numeric(x[,1]), as.numeric(x[,ncol(x)]), info=meth)
}
x <- spatSample(m, 5, "random", cells=TRUE, ext=e, na.rm=TRUE, exhaustive=TRUE)
expect_true(all(x[,1] %in% incells))
x <- spatSample(m, 6, "regular", cells=TRUE, ext=e, exact=TRUE)
expect_true(all(x[,1] %in% incells))
x <- spatSample(m, c(2,2), "regular", cells=TRUE, ext=e)
expect_true(all(x[,1] %in% incells))
mm <- c(m, m)
x <- suppressWarnings(spatSample(mm, 5, ext=e))
expect_equal(dim(x), c(5, 2))
one <- m
one[-50] <- NA
expect_equal(spatSample(one, 1, cells=TRUE, na.rm=TRUE, exhaustive=TRUE)[,1], 50)
half$n <- c("a", "b")
x <- spatSample(half, c(2, 5), strata="n")
expect_equal(as.vector(table(x$n)), c(2,5))
expect_equal(nrow(spatSample(p[1], 1, strata=m)), 1)

## the extent should not change
e <- ext(-180, 180, -90, 90)
x <- spatSample(e, 100, "regular", lonlat=TRUE)
expect_equal(as.vector(e), c(xmin=-180, xmax=180, ymin=-90, ymax=90), tolerance=1e-12)

## random sample; the size is as requested, also with many NAs or when most cells are used
r <- rast(nrows=50, ncols=40, xmin=0, xmax=40, ymin=0, ymax=50, crs="local", names="v")
set.seed(1)
ok <- sort(sample(ncell(r), 100))
r[ok] <- ok
for (size in c(1, 10, 90, 100)) {
	x <- spatSample(r, size, cells=TRUE, na.rm=TRUE)
	expect_equal(nrow(x), size)
	expect_equal(x$cell, x$v)
	expect_equal(anyDuplicated(x$cell), 0)
}
expect_equal(sort(spatSample(r, 100, na.rm=TRUE)$v), ok)
expect_warning(x <- spatSample(r, 150, na.rm=TRUE))
expect_equal(nrow(x), 100)
x <- spatSample(r, 150, na.rm=TRUE, replace=TRUE)
expect_equal(nrow(x), 150)
expect_false(anyNA(x))
x <- spatSample(c(r, init(r, "cell")), 50, na.rm=TRUE)
expect_equal(x[,1], x[,2])
ll <- rast(nrows=18, ncols=10, vals=1)
expect_equal(nrow(unique(spatSample(ll, 150, cells=TRUE))), 150)
# the same sample with the same seed
set.seed(5); a <- spatSample(r, 10, na.rm=TRUE)
set.seed(5); b <- spatSample(r, 10, na.rm=TRUE)
expect_equal(a, b)

## the probability to be sampled
freqs <- function(n, f) {
	x <- table(factor(unlist(lapply(1:n, function(i) f())), levels=1:20))
	as.vector(x) / n
}
set.seed(1)
w <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local", names="w")
values(w) <- c(NA, 0, -1, 1:17)
p <- c(0, 0, 0, 1:17) / sum(1:17)
x <- freqs(50, function() spatSample(w, 500, "weights", cells=TRUE, replace=TRUE)$cell)
expect_equal(x, p*500, tolerance=0.1)
expect_equal(x[1:3], rep(0, 3))
# without replacement; the expected values are for sequential draws
x <- freqs(400, function() spatSample(w, 2, "weights", cells=TRUE)$cell)
e <- p + sapply(1:20, function(i) sum((p * p[i] / (1-p))[-i]))
expect_equal(x, e, tolerance=0.25)
x <- freqs(200, function() spatSample(w, 5, cells=TRUE)$cell)
expect_equal(x, rep(0.25, 20), tolerance=0.25)

## stratified; with replacement
s <- rast(nrows=20, ncols=20, xmin=0, xmax=1, ymin=0, ymax=1, crs="local", vals=c(rep(1, 5), rep(2, 395)))
f <- tempfile(fileext=".tif")
sf <- writeRaster(s, f)
for (n in c(0, 6)) { # number of blocks
	terraOptions(steps=n)
	x <- spatSample(sf, 200, "stratified", replace=TRUE)
	expect_equal(as.vector(table(x[,2])), c(200, 200))
	expect_true(anyDuplicated(x[x[,2]==2, 1]) > 0)
	expect_equal(s[x[,1]][,1], as.vector(x[,2]))
	expect_warning(x <- spatSample(sf, 10, "stratified"), "group")
	expect_equal(sum(x[,2] == 1), 5)
	expect_equal(anyDuplicated(x[,1]), 0)
	x <- spatSample(sf, 7, "stratified", each=FALSE, warn=FALSE)
	expect_equal(sort(as.vector(table(x[,2]))), c(3, 4))
}
terraOptions(steps=0)
sf <- NULL
unlink(f)
# by cell area with lon/lat data
set.seed(1)
y <- unlist(lapply(1:50, function(i) yFromCell(ll, spatSample(ll, 50, "stratified")[,1])))
expect_equal(mean(abs(y) > 60), 1 - sin(pi/3), tolerance=0.2)
# with weights
w <- init(s, "x") > 0.5
x <- spatSample(s, 20, "stratified", weights=w, warn=FALSE)
expect_true(all(xFromCell(s, x$cell) > 0.5))
expect_equal(nrow(x), 20)
expect_error(spatSample(s, 2, "stratified", weights=rast(ll, vals=1)))

## regular, exact
for (size in c(1, 7, 24, 25, 350, 399)) {
	x <- spatSample(s, size, "regular", exact=TRUE, cells=TRUE)
	expect_equal(nrow(unique(x[,1,drop=FALSE])), size)
}
expect_equal(nrow(spatSample(s, 7, "regular", exact=TRUE)), 7)
x <- spatSample(s, 25, "regular", exact=TRUE, xy=TRUE)
expect_equal(as.vector(table(x$x)), rep(5, 5))
x <- spatSample(ext(0, 10, 0, 1), 11, "regular", lonlat=FALSE, exact=TRUE)
expect_equal(x[,1], (1:11 - 0.5) * 10 / 11)

## points by grid cell
set.seed(1)
p <- vect(cbind(runif(500, 0, 6), runif(500, 0, 5)), crs="local")
g <- rast(nrows=5, ncols=5, xmin=0, xmax=5, ymin=0, ymax=5, crs="local")
x <- spatSample(p, 2, strata=g)
expect_equal(as.vector(table(cellFromXY(g, crds(x)))), rep(2, 25))
i <- cellFromXY(g, crds(spatSample(p, 1, strata=g, chess="white")))
expect_equal(sort(i), seq(1, 25, 2))
i <- cellFromXY(g, crds(spatSample(p, 1, strata=g, chess="black")))
expect_equal(sort(i), seq(2, 24, 2))

## random points from a lon/lat extent; all latitudes are used, by area, and none are outside
set.seed(1)
e <- c(0, 10, 0, 80)
y <- spatSample(ext(e), 20000, lonlat=TRUE)
expect_true(all(y[,1] >= e[1] & y[,1] <= e[2] & y[,2] >= e[3] & y[,2] <= e[4]))
expect_true(ks.test(y[,2], function(q) sin(q * pi / 180) / sin(80 * pi / 180))$p.value > 0.001)
# the latitudes are not in bands
expect_equal(as.vector(table(floor((y[,2] %% 0.08) / 0.02))) / 20000, rep(0.25, 4), tolerance=0.1)
y <- spatSample(ext(0, 360, -90, 90.5), 5000, lonlat=TRUE)[,2]
expect_true(all(abs(y) <= 90))
expect_equal(mean(abs(y) > 60), 1 - sin(pi/3), tolerance=0.15)

## layer names are not changed
r <- rast(nrows=10, ncols=10, nlyrs=2, vals=1:200, names=c("a b", "1"))
expect_equal(names(spatSample(r, 5, "regular")), names(r))
expect_equal(names(spatSample(r, 80, "random")), names(r))
# no values
expect_true(nrow(spatSample(rast(r), 5, "regular", na.rm=TRUE, as.points=TRUE)) > 0)
