
r <- rast(nrow=2, ncol=2, vals=1:4)
x <- c(r, r)
x[1] <- cbind(5, 6)
x[2] <- c(7, 8)
expect_equal(as.vector(values(x)), c(5,7,3,4,6,8,3,4))


r <- rast(nrow=20, ncol=20)
x <- setValues(r, 1:400)
y <- setValues(r, rep(1:5, 80))
set.seed(1)
x[sample(ncell(r), 100)] <- NA
y <- mask(y, x)
z1 <- rast(x)
z1[y==1] <- x[y==1]

y <- y == 1
z1[y] <- x[y]

z2 <- mask(x, y, maskvalue=FALSE)
z3 <- ifel(y, x, NA)
z <- as.data.frame(c(z1, z2, z3))
expect_true(all(z[,1] == z[,2]) && all(z[,1] == z[,3]))

## indexing
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
a <- setValues(r, 1:20)
expect_equivalent(as.vector(r[ext(0,2,2,4)]), as.vector(values(crop(r, ext(0,2,2,4)))))
expect_equal(as.vector(a[ext(0,2,2,4)]), c(1,2,6,7))
expect_equal(nlyr(c(a, a, a)[cbind(1, 1:2, 1:2), drop=FALSE]), 2)
x <- a
x[2] <- NA
i <- setValues(r, c(rep(FALSE, 10), rep(TRUE, 10)))
x[i] <- a * 100L
expect_equal(as.vector(values(x)), c(1, NA, 3:10, 11:20*100))
x <- a
x[ext(0,2,2,4)] <- 101:104
expect_equal(as.vector(values(x))[c(1,2,6,7)], 101:104)

## setValues with a raster-shaped matrix for multiple layers
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
z <- setValues(rast(r, nlyrs=2), 1:40)
m <- cbind(matrix(1:20, nrow=4, byrow=TRUE), matrix(21:40, nrow=4, byrow=TRUE))
expect_equal(as.vector(values(setValues(z, m))), 1:40)
