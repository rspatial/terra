
r <- rast(ncol = 4, nrow = 4, xmin=0, xmax=1, ymin=0, ymax=1)
values(r) <- c(NA, 2:16)

# tolerance: default on-disk datatype is FLT4S
expect_equal(as.vector(values(aggregate(r, 2, mean))), c(NaN, 5.5, 11.5, 13.5), tolerance = 1e-6)
expect_equal(as.vector(values(aggregate(r, 2, mean, na.rm=TRUE))), c(4 + 1/3, 5.5, 11.5, 13.5), tolerance = 1e-6)

rr = c(r,r*2)
expect_equal(as.vector(values(aggregate(rr, 2, mean))), c(NaN, 5.5, 11.5, 13.5, NaN, 11.0, 23.0, 27.0), tolerance = 1e-6)
expect_equal(as.vector(values(aggregate(rr, 2, mean, na.rm=TRUE))), c(4 + 1/3, 5.5, 11.5, 13.5, 8+2/3, 11.0, 23.0, 27.0), tolerance = 1e-6)
expect_equal(as.vector(values(aggregate(rr, 2, min, na.rm=TRUE))), c(2, 3, 9, 11, 4, 6, 18, 22))

## aggregate with an R function
m <- setValues(rast(nrows=10, ncols=10, xmin=0, xmax=10, ymin=0, ymax=10, crs="local"), 1:100)
x <- as.vector(aggregate(m, 5, function(i) sum(i)))
expect_equal(x, as.vector(aggregate(m, 5, "sum")))
