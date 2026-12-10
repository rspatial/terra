# tapp with factor index whose levels differ from first-occurrence order (#2255)
x <- rast(
	nrows = 2, ncols = 2, nlyrs = 6,
	xmin = 0, xmax = 2, ymin = 0, ymax = 2
)
values(x) <- matrix(rep(c(20, 30, 10, 40, 60, 20), each = 4), nrow = 4)
groups <- factor(c("B", "C", "A", "B", "C", "A"), levels = c("A", "B", "C"))

expected <- c(A = 30, B = 60, C = 90)

r <- tapp(x, index = groups, fun = "sum")
expect_equal(names(r), c("A", "B", "C"))
expect_equal(unname(values(r)[1, ]), unname(expected))

# custom R function path
r2 <- tapp(x, index = groups, fun = function(v, ...) sum(v, ...))
expect_equal(names(r2), c("A", "B", "C"))
expect_equal(unname(values(r2)[1, ]), unname(expected))

# non-factor index still uses first-occurrence order as levels
r3 <- tapp(x, index = c("B", "C", "A", "B", "C", "A"), fun = "sum")
expect_equal(names(r3), c("B", "C", "A"))
expect_equal(unname(values(r3)[1, ]), c(60, 90, 30))
