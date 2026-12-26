# Value checks for raster spatial-context and distance helpers (see man/*.Rd).

## adjacent — rook neighbours of centre cell in a 1x5 raster
ra <- rast(nrows = 1, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 1, vals = 1:5)
adj <- adjacent(ra, cells = 3, directions = "rook", pairs = TRUE)
expect_equivalent(sort(adj[, "to"]), c(2L, 4L))

## boundaries — edges between two classes (see ?boundaries)
rb <- rast(nrows = 1, ncols = 5, vals = c(1, 1, 2, 2, 2))
expect_equivalent(as.vector(boundaries(rb, classes = TRUE)[]), c(0, 1, 1, 0, 0))

## patches — 2x2 clump of 1s on NA background (four cells same patch id)
rp <- rast(nrows = 4, ncols = 4, vals = NA_real_)
rp[2:3, 2:3] <- 1
pp <- patches(rp)
expect_equal(sum(pp[] == 1, na.rm = TRUE), 4)

## sieve — isolated single cell removed (see ?sieve)
rsv <- rast(nrows = 18, ncols = 18, xmin = 0, vals = 0, crs = "local")
rsv[2, 5] <- 1
expect_equal(as.numeric(sieve(rsv, 8)[2, 5]), 0)

## cellSize + expanse (elev.tif layer)
f <- system.file("ex/elev.tif", package = "terra")
r <- rast(f)
r <- if (nlyr(r) > 1) r[[1]] else r
cs <- cellSize(r)
expect_true(all(cs[] > 0, na.rm = TRUE))
expect_true(sum(unlist(expanse(r))) > 0)

## surfArea — projected synthetic (lon/lat not supported)
rpj <- rast(
  nrows = 10, ncols = 10,
  crs = "+proj=utm +zone=32 +datum=WGS84",
  xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
  vals = runif(100)
)
sa <- surfArea(rpj)
expect_true(all(sa[] > 0, na.rm = TRUE))


## direction — ?direction example
rd <- rast(ncol = 36, nrow = 18, crs = "+proj=merc")
values(rd) <- NA
rd[306] <- 1
di <- direction(rd, degrees = TRUE)
expect_true(all(di[] >= 0 & di[] <= 360, na.rm = TRUE))

## shade — hillshade in [0, 1]
slope <- terrain(r, v = "slope", unit = "radians")
asp <- terrain(r, v = "aspect", unit = "radians")
sh <- shade(slope, asp)
expect_true(min(sh[], na.rm = TRUE) >= 0 && max(sh[], na.rm = TRUE) <= 1)

## global Moran's I in [-1, 1]
aci <- autocor(r, global = TRUE)
expect_true(all(aci >= -1 & aci <= 1, na.rm = TRUE))

## where.min / where.max — global cell for single layer (see ?where)
r9 <- rast(nrows = 3, ncols = 3, vals = 1:9)
wm <- where.min(r9)
wx <- where.max(r9)
expect_equal(as.numeric(wm[1, "cell"]), 1)
expect_equal(as.numeric(wm[1, "value"]), 1)
expect_equal(as.numeric(wx[1, "cell"]), 9)
expect_equal(as.numeric(wx[1, "value"]), 9)

## NIDP — neighbour counts from flow directions
fd <- terrain(r, v = "flowdir")
nid <- NIDP(fd)
expect_true(all(nid[] >= 0 & nid[] <= 9, na.rm = TRUE))

## as.polygons uses the correct layer (#2156)
r_m <- rast(nrows = 10, ncols = 10, nlyrs = 2, vals=c(rep(NA, 50), rep(1:5, 30)))
r_disk <- writeRaster(r_m,  tempfile(fileext = ".tif"), overwrite = TRUE)
p_mem <- as.polygons(r_m[[2]])
p_disk <- as.polygons(r_disk[[2]])
expect_equal(sort(unique(values(p_disk)[, 1])), sort(unique(values(p_mem)[, 1])))
expect_false(0 %in% values(p_disk)[, 1])

## blocks() align to GDAL tile height on a tiled GeoTIFF
nr <- 1024L
bh <- 128L
rt <- rast(nrows=nr, ncols=32, ext=ext(0, 32, 0, nr), crs="local")
values(rt) <- 1:ncell(rt)
ft <- tempfile(fileext=".tif")
writeRaster(rt, ft, overwrite=TRUE,
	gdal=c("TILED=YES", "BLOCKXSIZE=32", "BLOCKYSIZE=128"))
tiled <- rast(ft)
expect_equal(as.integer(fileBlocksize(tiled)[1, "rows"]), bh)

opt <- terra:::spatOptions(steps=5)
b <- tiled@pntr$getBlockSizeR(opt)
rows <- as.integer(unlist(b$row))
nrows <- as.integer(unlist(b$nrows))
expect_equal(sum(nrows), nr)
expect_equal(rows[1], 0L)
# starts after the first chunk are tile-row boundaries; interior heights
# are a multiple of the tile height (the last chunk may be a remainder)
if (length(rows) > 1) {
	expect_true(all(rows[-1] %% bh == 0L))
}
if (length(nrows) > 1) {
	expect_true(all(nrows[-length(nrows)] %% bh == 0L))
}

# window that does not start on a file-block row: first chunk reaches the
# next boundary; later chunks stay on file tile rows
window(tiled) <- ext(0, 32, 0, nr - 50)
nrw <- nrow(tiled)
off <- 50L
optw <- terra:::spatOptions(steps=4)
bw <- tiled@pntr$getBlockSizeR(optw)
wrows <- as.integer(unlist(bw$row))
wnrows <- as.integer(unlist(bw$nrows))
expect_equal(sum(wnrows), nrw)
file_starts <- wrows + off
if (length(file_starts) > 1) {
	expect_true(all(file_starts[-1] %% bh == 0L))
}

# chunked math still matches in-memory values
expect_equal(as.vector(values(tiled * 2)), as.vector(values(tiled)) * 2)

unlink(ft)

## writeValues col/ncols (rectangle, like readValues)
x <- rast(nrows=4, ncols=6)
writeStart(x, "")
writeValues(x, 1:24, 1, 4)
x <- writeStop(x)
expect_equal(as.vector(values(x)), 1:24)

x <- rast(nrows=4, ncols=6)
writeStart(x, "")
writeValues(x, 101:106, start=2, nrows=2, col=3, ncols=3)
x <- writeStop(x)
expect_equal(as.vector(values(x, row=2, nrows=2, col=3, ncols=3)), 101:106)
expect_true(all(is.na(values(x)[1, ])))

f <- tempfile(fileext=".tif")
x <- rast(nrows=4, ncols=6)
writeStart(x, f, overwrite=TRUE)
writeValues(x, 201:206, start=2, nrows=2, col=3, ncols=3)
x <- writeStop(x)
expect_equal(as.vector(values(x, row=2, nrows=2, col=3, ncols=3)), 201:206)
unlink(f)

# predict on a one-column raster (#2206)
r1 <- rast(nrows=50, ncols=1, nlyr=2, vals=cbind(1:50, (1:50)^2))
names(r1) <- c("a", "b")
m1 <- lm(y ~ a + b, data=data.frame(y=1:10, a=1:10, b=(1:10)^2))
p1 <- predict(r1, m1)
expect_equal(ncol(p1), 1)
expect_equal(nrow(p1), 50)
expect_false(anyNA(values(p1)))

# toMemory and set.values close source files (#2248)
f1 <- tempfile(fileext=".tif")
f2 <- tempfile(fileext=".tif")
writeRaster(rast(nrows=4, ncols=4, nlyrs=2, vals=1:32), f1)
writeRaster(rast(nrows=4, ncols=4, nlyrs=2, vals=33:64), f2)
r <- c(rast(f1), rast(f2))[[c(3, 1, 4)]]
expected <- values(r)
m <- toMemory(r)
expect_true(inMemory(m))
expect_equal(values(m), expected)
r2 <- rast(f1)
set.values(r2)
expect_true(inMemory(r2))
expect_equal(values(r2), values(rast(f1)))
s <- sds(rast(f1), rast(f2))
ms <- toMemory(s)
expect_true(inMemory(ms[1]))
expect_true(inMemory(ms[2]))
expect_true(file.remove(f1))
expect_true(file.remove(f2))
if (dir.exists("/proc/self/fd")) {
	f3 <- tempfile(fileext=".tif")
	writeRaster(rast(nrows=4, ncols=4, vals=1:16), f3)
	n0 <- length(list.files("/proc/self/fd"))
	for (i in 1:20) x <- toMemory(rast(f3))
	n1 <- length(list.files("/proc/self/fd"))
	expect_true(n1 - n0 < 5)
	unlink(f3)
}

## libVersion("tbb") returns the TBB availability flag
expect_identical(libVersion("tbb"), libVersion("all")$TBB)
expect_identical(libVersion("TBB"), libVersion("tbb"))
expect_true(is.logical(libVersion("tbb")))


## centroids of a SpatRaster
r <- rast(system.file("ex/elev.tif", package="terra"))
x <- c(r, r * 2)
a <- centroids(r, data.frame=TRUE)
expect_equal(a, centroids(x, data.frame=TRUE)[1,])
expect_equal(dim(centroids(x, data.frame=TRUE)), c(2, 2))
expect_true(same.crs(centroids(x), x))
expect_equal(nrow(centroids(x, weighted=TRUE)), 2)
expect_equal(nrow(centroids(x, na.rm=FALSE, data.frame=TRUE)), 2)
b <- centroids(project(r, "EPSG:32632"), lonlat=TRUE, data.frame=TRUE)
expect_equal(a, b, tolerance=0.001)


## chunk with a buffer
f <- function(x) focal(x, 5, "mean", na.rm=TRUE)
e <- f(r)
expect_equal(values(chunk(r, f, n=40, buffer=2)), values(e), tolerance=1e-6)
expect_equal(values(chunk(r, f, n=c(30, 50), buffer=c(2, 3))), values(e), tolerance=1e-6)
expect_equal(as.vector(ext(chunk(r, f, n=40, buffer=2))), as.vector(ext(r)))
