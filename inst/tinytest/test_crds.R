
m <- matrix(c(0,1,0,0,0,1), ncol=2)
v <- vect(m, type="polygons")
x <- as.vector(crds(v))

expect_equal(x, c(0,1,0,0,0,0,1,0))


r <- rast()
xy <- cbind(NA, c(NA, 0))
expect_equal(cellFromXY(r, xy), as.numeric(c(NA, NA)))

xy <- cbind(0, 0)
expect_equal(cellFromXY(r, xy), 32581)

# na.rm for SpatVector
xy <- cbind(x=c(1, NA, 3, 4), y=c(1, 2, NA, 4))
v <- vect(xy)
expect_equal(nrow(crds(v)), 4)
expect_equal(crds(v, na.rm=TRUE), xy[c(1,4), ])
expect_equal(crds(v, df=TRUE, na.rm=TRUE), data.frame(x=c(1,4), y=c(1,4)))
# always a matrix
expect_equal(dim(crds(v[1:2], na.rm=TRUE)), c(1, 2))
expect_equal(dim(crds(v[2], na.rm=TRUE)), c(0, 2))
expect_error(crds(v, list=TRUE, na.rm=TRUE))
# nothing to remove
p <- vect(system.file("ex/lux.shp", package="terra"))
expect_equal(crds(p, na.rm=TRUE), crds(p))
