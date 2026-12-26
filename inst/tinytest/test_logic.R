
# zero is FALSE, all other numbers are TRUE (as in base R)

x <- c(-1, 0, 0.5, 1, 2, NA)
r <- rast(nrows=1, ncols=6, vals=x)
v <- function(r) as.logical(as.vector(values(r)))

expect_equal(v(as.logical(r)), as.logical(x))
expect_equal(v(as.bool(r)), as.logical(x))
expect_equal(v(isTRUE(r)), as.logical(x))
expect_equal(v(isFALSE(r)), !as.logical(x))
expect_equal(v(!r), !x)
expect_true(is.bool(as.logical(r)))

expect_equal(v(logic(r, "isTRUE", falseNA=TRUE)), c(TRUE, NA, TRUE, TRUE, TRUE, NA))
expect_equal(v(logic(r, "isFALSE", falseNA=TRUE)), c(NA, TRUE, NA, NA, NA, NA))

# with a single value
for (y in list(TRUE, FALSE, NA, 0, 1, 2)) {
	expect_equal(v(r & y), x & y)
	expect_equal(v(y & r), y & x)
	expect_equal(v(r | y), x | y)
	expect_equal(v(y | r), y | x)
}

# with a vector and with a SpatRaster, for all combinations
g <- expand.grid(x, x)
a <- rast(nrows=6, ncols=6, vals=g[,1])
b <- rast(nrows=6, ncols=6, vals=g[,2])
expect_equal(v(a & b), g[,1] & g[,2])
expect_equal(v(a | b), g[,1] | g[,2])
expect_equal(v(a & as.logical(g[,2])), g[,1] & g[,2])
expect_equal(v(a | as.logical(g[,2])), g[,1] | g[,2])

# comparison with logical values; TRUE is compared as 1 (as in base R)
for (op in c("==", "!=", ">", "<", ">=", "<=")) {
	f <- get(op)
	for (y in c(TRUE, FALSE, NA)) {
		expect_equal(v(f(r, y)), f(x, y))
		expect_equal(v(f(y, r)), f(y, x))
	}
	# one value for each layer
	expect_equal(v(f(r, c(TRUE, FALSE))), c(f(x, TRUE), f(x, FALSE)))
	expect_equal(v(f(c(TRUE, FALSE), r)), c(f(TRUE, x), f(FALSE, x)))
	expect_equal(v(f(r, c(1, 0))), c(f(x, 1), f(x, 0)))
}
expect_true(is.bool(r == TRUE))

# ifel
expect_equal(as.vector(values(ifel(r, 10, 20))), ifelse(x, 10, 20))
expect_equal(as.vector(values(ifel(r, r*10, 20))), ifelse(x, x*10, 20))
expect_equal(as.vector(values(ifel(r, 10, r+5))), ifelse(x, 10, x+5))
