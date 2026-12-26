
# arithmetic and comparison with a matrix (rows are cells, columns are layers)
# or with a vector (one value for each layer), on either side of the operator

ops <- c("+", "-", "*", "/", "^", "%%", "%/%", "==", "!=", ">", "<", ">=", "<=")

x <- c(7, -3, 2, NA, 0, 5)
r <- rast(nrows=2, ncols=3, vals=x)
rr <- c(r, r+1)
xx <- cbind(x, x+1)
val <- function(r) as.vector(values(r)) + 0

m1 <- matrix(c(2, NA, 3), ncol=1)
y1 <- rep(m1[,1], 2)
m2 <- cbind(m1, c(1, 4, 0))
y2 <- m2[c(1:3, 1:3), ]

for (op in ops) {
	f <- get(op)
	check <- function(current, target, a, b) {
		if (op == "^") {
			# always NA in terra; but 1^NA and NA^0 are 1 in base R
			target[is.na(a) | is.na(b)] <- NA
		}
		expect_equal(current, target, info=op)
	}
	# recycled over the cells
	check(val(f(r, m1)), f(x, y1) + 0, x, y1)
	check(val(f(m1, r)), f(y1, x) + 0, x, y1)
	# one column for each layer
	check(val(f(rr, m2)), as.vector(f(xx, y2)) + 0, xx, y2)
	check(val(f(m2, rr)), as.vector(f(y2, xx)) + 0, xx, y2)
	# vector
	check(val(f(r, c(2, 3))), c(f(x, 2), f(x, 3)) + 0, c(x, x), 1)
	check(val(f(c(2, 3), r)), c(f(2, x), f(3, x)) + 0, c(x, x), 1)
}

expect_true(is.bool(m1 == r))
expect_equal(val(r == matrix(c(TRUE, FALSE, NA), ncol=1)), (x == rep(c(1, 0, NA), 2)) + 0)

# matrix rows are matched to cells across processing blocks
z <- rast(nrows=10, ncols=7, vals=1:70)
opts <- terraOptions(print=FALSE)
terraOptions(steps=4, progress=0)
expect_equal(val(z - cbind(1:5)), 1:70 - rep(1:5, 14))
expect_equal(val(cbind(1:5) - z), rep(1:5, 14) - 1:70)
terraOptions(steps=opts$steps, progress=opts$progress)

# powers with NA, for cells that are NA in the input or after a computation
for (n in list(r, r+1)) {
	na <- is.na(x)
	expect_equal(is.na(val(1^n)), na)
	expect_equal(is.na(val(n^0)), na)
	expect_equal(is.na(val(c(1, 1)^n)), c(na, na))
	expect_equal(is.na(val(n^c(0, 0))), c(na, na))
	expect_equal(is.na(val(matrix(1, 2, 1)^n)), na)
	expect_equal(is.na(val(n^matrix(0, 2, 1))), na)
	expect_equal(is.na(val((r*0)^n)), na)
	expect_equal(is.na(val(init(r, 1)^n)), na)
}
expect_true(all(is.na(val(r^NA))))
expect_true(all(is.na(val(init(r, 1)^NA))))
