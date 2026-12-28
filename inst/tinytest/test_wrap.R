# #2265: wrap/unwrap must keep per-layer units when some layers are empty
for (u in list(c("kg", ""), c("", "kg"), c("kg", "kg"), c("", ""))) {
	x <- rast(nrows=2, ncols=3, nlyrs=2, vals=1:12)
	units(x) <- u
	y <- unwrap(wrap(x))
	expect_identical(units(y), u)
	expect_equal(values(y), values(x))
}

# #2266: user-defined R attributes survive wrap/unwrap
x <- rast(nrows=2, ncols=3, vals=1:6)
attr(x, "provenance") <- "manual"
attr(x, "note") <- list(a=1)
y <- unwrap(wrap(x))
expect_identical(attr(y, "provenance"), "manual")
expect_identical(attr(y, "note"), list(a=1))
expect_equal(values(y), values(x))

v <- vect(cbind(1:3, 1:3), type="points", crs="EPSG:4326")
attr(v, "provenance") <- "manual"
attr(v, "note") <- list(a=1)
w <- unwrap(wrap(v))
expect_identical(attr(w, "provenance"), "manual")
expect_identical(attr(w, "note"), list(a=1))
expect_equal(geom(w)[, c("x", "y")], geom(v)[, c("x", "y")])

e <- ext(0, 1, 0, 1)
attr(e, "provenance") <- "manual"
expect_identical(attr(unwrap(wrap(e)), "provenance"), "manual")

s <- sds(x, x)
attr(s, "provenance") <- "manual"
expect_identical(attr(unwrap(wrap(s)), "provenance"), "manual")

# extent must round-trip as doubles, not via 15-digit as.character (#2269)
x <- rast(xmin=165714.6671201805, xmax=265714.6671201805, ymin=5977701.747386626,
		ymax=6077701.747386626, resolution=500, crs="EPSG:3400", vals=1L)
y <- unwrap(wrap(x))
expect_identical(as.vector(ext(y)), as.vector(ext(x)))
expect_identical(res(y), res(x))

## wrap
x <- rast(nrows=2, ncols=2, nlyrs=2, vals=1:8)
names(x) <- c("d'Ivoire", "x\\y")
expect_equal(names(unwrap(wrap(x))), names(x))
fa <- tempfile(fileext=".tif")
fb <- tempfile(fileext=".tif")
a <- writeRaster(x, fa)
b <- writeRaster(x+100, fb)
w <- a
window(w) <- ext(0, 180, 0, 90)
for (y in list(c(x, a), c(a[[2]], b[[2:1]]), w)) {
	expect_equivalent(values(unwrap(wrap(y, proxy=TRUE))), values(y))
}
for (y in list(c(a, b), b[[2]], c(x, b), w)) {
	p <- tempfile()
	dir.create(p)
	expect_equivalent(values(unwrap(wrapCache(y, filename=tempfile(fileext=".tif")))), values(y))
	expect_equivalent(values(unwrap(wrapCache(y, path=p))), values(y))
	expect_equivalent(values(unwrap(wrapCache(y, path=p, overwrite=TRUE))), values(y))
}
