# #2265: wrap/unwrap must keep per-layer units when some layers are empty
for (u in list(c("kg", ""), c("", "kg"), c("kg", "kg"), c("", ""))) {
	x <- rast(nrows=2, ncols=3, nlyrs=2, vals=1:12)
	units(x) <- u
	y <- unwrap(wrap(x))
	expect_identical(units(y), u)
	expect_equal(values(y), values(x))
}
