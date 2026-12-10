
v <- rast(matrix(c(1, 2, 3, NA), ncol = 2))
z <- rast(matrix(c(1, 1, 2, 2), ncol = 2))

a <- zonal(v, z, \(x) sum(is.na(x)))
expect_equal(unlist(a, use.names=FALSE), c(1,2,0,1))

a <- zonal(v, z, "isNA")
expect_equal(unlist(a, use.names=FALSE), c(1,2,0,1))

a <- zonal(v, z, \(x) mean(x))
expect_equal(unlist(a, use.names=FALSE), c(1,2,1.5,NA))

a <- zonal(v, z, "mean")
expect_equal(unlist(a, use.names=FALSE), c(1,2,1.5,NA))

a <- zonal(v, z, \(x) mean(x, na.rm=T))
expect_equal(unlist(a, use.names=FALSE), c(1,2,1.5,3))

a <- zonal(v, z, \(x, ...) mean(x, ...), na.rm=T)
expect_equal(unlist(a, use.names=FALSE), c(1,2,1.5,3))

a <- zonal(v, z, "mean", na.rm=T)
expect_equal(unlist(a, use.names=FALSE), c(1,2,1.5,3))

# wide sum must keep genuine NA when na.rm=FALSE (#2256)
x <- rast(nrows=2, ncols=2, vals=c(10, NA, 30, 40))
names(x) <- "measurement"
zz <- rast(x); values(zz) <- c(1, 1, 2, 2); names(zz) <- "zone"
gg <- rast(x); values(gg) <- c(1, 2, 1, 2); names(gg) <- "group"
r <- zonal(x, c(zz, gg), fun="sum", na.rm=FALSE, wide=TRUE)
expect_equal(sum(is.na(r)), 1L)
expect_equal(r[1, "measurement.1"], 10)
expect_true(is.na(r[1, "measurement.2"]))
expect_equal(r[2, "measurement.1"], 30)
expect_equal(r[2, "measurement.2"], 40)

# missing zone×group combinations still become 0 for sum
gg2 <- rast(x); values(gg2) <- c(1, 1, 1, 2); names(gg2) <- "group"
r2 <- zonal(x, c(zz, gg2), fun="sum", na.rm=TRUE, wide=TRUE)
expect_equal(r2[1, "measurement.2"], 0)
