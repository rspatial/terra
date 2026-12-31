
r <- rast(matrix(0.5, 2, 2))
expect_equal(as.vector(values(2 - r)), rep(1.5, 4))
expect_equal(as.vector(values(r - 2)), rep(-1.5, 4))
expect_equal(as.vector(values(2 / r)), rep(4, 4))
expect_equal(as.vector(values(r / 2)), rep(0.25, 4))

r <- rast(nrows=3, ncols=3, nlyr=2, vals=1:18)
s <- scale(r)
expect_equal(attr(s, "scaled:center"), as.vector(global(r, "mean")[,1]))
rr <- r - attr(s, "scaled:center")
expect_equal(attr(s, "scaled:scale"), as.vector(global(rr, "rms")[,1]))
expect_equal(as.vector(values(s)), as.vector(values(rr / attr(s, "scaled:scale"))))

s <- scale(r, center=FALSE)
expect_null(attr(s, "scaled:center"))
expect_equal(attr(s, "scaled:scale"), as.vector(global(r, "rms")[,1]))

s <- scale(r, scale=FALSE)
expect_null(attr(s, "scaled:scale"))
expect_equal(attr(s, "scaled:center"), as.vector(global(r, "mean")[,1]))

s <- scale(r, center=c(1, 2), scale=10)
expect_equal(attr(s, "scaled:center"), c(1, 2))
expect_equal(attr(s, "scaled:scale"), 10)

## arith: negative exponents of integer rasters
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
a <- setValues(r, 1:20)
expect_equal(values(a^-1)[,1], (1:20)^-1)
expect_equal(values(a^c(-1,2))[,1], (1:20)^-1)
expect_equal(values(2^(a-10L))[,1], 2^(1:20-10))
expect_equal(values(a^(a-10L))[,1], (1:20)^(1:20-10))
expect_equal(values(a^2L)[,1], (1:20)^2)

# signif with negative numbers and numbers smaller than one
x <- c(0.00123456, -123.456, -0.0987, 123456, 0, NA, 1e-20, 9.996, 10, 1)
r <- rast(nrows=1, ncols=length(x), vals=x)
for (i in 1:4) expect_equal(as.vector(values(signif(r, i))), signif(x, i), tolerance=1e-12)
expect_equal(as.vector(values(as.integer(r)))[2], -123)
