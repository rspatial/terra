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

# wrap/unwrap must keep the extent exactly; 15 significant digits changed the resolution
# from 500 to 500.00000000000017 for an extent with more digits than that
x <- rast(xmin=165714.6671201805, xmax=265714.6671201805, ymin=5977701.747386626, ymax=6077701.747386626,
		resolution=500, crs="EPSG:3400", vals=1L)
y <- unwrap(wrap(x))
expect_identical(as.vector(ext(y)), as.vector(ext(x)))
expect_identical(res(y), res(x))
e <- ext(x)
expect_identical(as.vector(eval(parse(text=as.character(e)))), as.vector(e))
