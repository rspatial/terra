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
