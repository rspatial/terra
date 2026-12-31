
m <- matrix(0,3,3)
m[c(4,6)] <- c(1,-1)
r <- rast(nrows=3, ncols=3, vals=1:9, crs="+proj=merc")
f <- focal(r, m, na.rm=TRUE)
e <- c(-4, -5, -6, -6, -6, -6, 4, 5, 6)
expect_equal(e, as.vector(values(f)))

f <- focal(r, t(m), na.rm=TRUE)
e <- c(-2, -2, 2, -5, -2, 5, -8, -2, 8)
expect_equal(e, as.vector(values(f)))

#expect_error(focal(r, m, fun=mean, na.rm=TRUE), pattern="[focal]")

#e <- c(-4, -5, -6, -3, -3, -3, 4, 5, 6)
#expect_equal(e, as.vector(values(f)))

m <- matrix(1,3,3)
f <- focal(r, m, na.rm=TRUE)
e <- c(12,21,16,27,45,33,24,39,28)
expect_equal(e, as.vector(values(f)))

f <- focal(r, 3, na.rm=TRUE)
expect_equal(e, as.vector(values(f)))

f <- focal(r, m, na.rm=FALSE, fillvalue=0)
expect_equal(e, as.vector(values(f)))

f <- focal(r, m, na.rm=FALSE)
e <- c(NA, NA, NA, NA, 45, NA, NA, NA, NA)
expect_equal(e, as.vector(values(f)))

f <- focal(r, 3, na.rm=FALSE)
expect_equal(e, as.vector(values(f)))



r <- rast(nrow=3, ncol=3)
values(r) <- 1:ncell(r)
rr <- rast(nrow=3, ncol=3, xmin=0)
values(rr) <- 1:ncell(rr)

f <- focalValues(r)[1,] 
e <- c(NA, NA, NA, 3, 1, 2, 6, 4, 5)
expect_equal(e, f)

f <- focalValues(rr)[1,]
e <- c(NA, NA, NA, NA, 1, 2, NA, 4, 5)
expect_equal(e, f)

f <- as.vector(values(focal(rr, 3, max, na.rm=TRUE)))
e <- c(5, 6, 6, 8, 9, 9, 8, 9, 9)
expect_equal(e, f)

f <- as.vector(values(focal(r, 3, max, na.rm=TRUE)))
e <- c(6, 6, 6, 9, 9, 9, 9, 9, 9)
expect_equal(e, f)

f <- as.vector(values(focal(rr, 3, sum, na.rm=TRUE)))
e <- c(12, 21, 16, 27, 45, 33, 24, 39, 28)
expect_equal(e, f)

f <- as.vector(values(focal(r, 3, sum, na.rm=TRUE)))
e <- c(21, 21, 21, 45, 45, 45, 39, 39, 39)
expect_equal(e, f)

f <- as.vector(values(focal(rr, 3, mean, na.rm=FALSE)))
e <- c(NA, NA, NA, NA, 5, NA, NA, NA, NA)
expect_equal(e, f)

f <- as.vector(values(focal(r, 3, mean, na.rm=FALSE)))
e <- c(NA, NA, NA, 5, 5, 5, NA, NA, NA)
expect_equal(e, f)


r <- rast(ncols=100, nrows=100, ext(0, 10, 0, 10))
values(r) = 1:ncell(r)
r[5,]=NA
f= focal(r, w=5, fun=mean, na.policy="only", na.rm=TRUE, wopt=list(steps=4))
x  = (f - r)
expect_equal(sum(values(x), na.rm=TRUE), 0)

expect_error(focal(r, 3, fun=mean, na.rm=TRUE, NAonly=TRUE), pattern="na.policy")
expect_warning(focal(r, 3, fun=mean, na.rm=TRUE, pad=TRUE), pattern="pad")


## focalReg with a variable that is constant
i <- 0:8
x <- rast(nrows=3, ncols=3, nlyrs=3, vals=c(2*i+1, rep(1,9), i))
expect_equivalent(unlist(focalReg(x, 3)[5]), c(1, 0, 2))
expect_equivalent(unlist(focalReg(x, 3, na.rm=TRUE)[5]), c(1, 0, 2))


# focalMat with cells that are not square
m <- terra::focalMat(terra::rast(res=c(90, 60)), 200)
expect_equal(dim(m), c(7, 5))
expect_equal(sum(m > 0), 23)
expect_equal(m, m[7:1, 5:1])


# focalReg and focalPairs compared with lm and cor
set.seed(1)
r <- rast(nrows=8, ncols=9, nlyrs=3, xmin=0, xmax=9, ymin=0, ymax=8, crs="EPSG:3857")
values(r) <- round(runif(ncell(r) * 3, 0, 10), 2)
s <- r
a <- focalReg(s, 3, na.rm=TRUE)
i <- cellFromRowCol(s, 4, 5)
k <- cells(s, ext(3, 6, 3, 6))
v <- values(s)[k,]
expect_equivalent(unlist(a[i]), coef(lm(v[,1] ~ v[,2] + v[,3])), tolerance=1e-8)
a <- focalPairs(r[[1:2]], 3, "pearson", na.rm=TRUE)
expect_equivalent(unlist(a[i]), cor(v[,1], v[,2]), tolerance=1e-8)
u <- focalPairs(r[[1:2]], 3, function(x, y, ...) cor(x, y, use="complete.obs"))
expect_equivalent(unlist(u[i]), cor(v[,1], v[,2]), tolerance=1e-8)

# focal3D with weights that are not symmetric
r <- rast(nrows=5, ncols=5, nlyrs=3, xmin=0, xmax=5, ymin=0, ymax=5, crs="EPSG:32633", vals=1:75)
w <- array(0, c(3,3,3))
w[1,2,2] <- 1  # the cell above
x <- focal3D(r, w, fun=sum, na.rm=TRUE)
expect_equivalent(unlist(x[13]), 33) # cell 8 of layer 2

## focal with blocks, names, and small rasters
terraOptions(progress=0)
set.seed(1)
x <- rast(nrows=20, ncols=20, nlyrs=2, vals=sample(800))
names(x) <- c("a", "b")
x[5] <- NA
w <- matrix(c(NA,1,NA,1,1,1,NA,1,NA), 3)
terraOptions(steps=4)
y <- focal(x, w, function(i) sum(i, na.rm=TRUE), na.policy="omit")
z <- focalCpp(x, 3, function(x, ni, nw) colSums(matrix(x, nrow=nw)))
terraOptions(steps=0)
expect_equivalent(values(y), values(focal(x, w, "sum", na.rm=TRUE, na.policy="omit")))
expect_equivalent(values(z), values(focal(x, 3, "sum")))
y <- focal(x, 3, function(i) c(u=1, v=2, w=3))
expect_equal(names(y), c("a_u", "a_v", "a_w", "b_u", "b_v", "b_w"))
x <- rast(nrows=8, ncols=1, vals=1:8)
expect_equal(dim(focal(x, 3, function(i) mean(i, na.rm=TRUE))), c(8, 1, 1))

x <- rast(nrows=4, ncols=4, nlyrs=4, vals=1:64)
y <- focal3D(x, c(1,1,3), mean, expand=TRUE)
expect_equivalent(unlist(y[1]), c(19/3, 17, 33, 131/3))

for (fun in list(focalReg, function(x, ...) focalPairs(x, fun="pearson", ...))) {
	f <- tempfile(fileext=".tif")
	y <- fun(x[[1:2]], w=3, filename=f)
	y <- try(fun(x[[1:2]], w=3, filename=f, overwrite=TRUE), silent=TRUE)
	expect_true(inherits(y, "SpatRaster"))
}

# d/res is not affected by floating point imprecision (0.3/0.1 < 3)
r <- rast(nrows=10, ncols=10, xmin=0, xmax=1, ymin=0, ymax=1, crs="local")
r1 <- rast(nrows=10, ncols=10, xmin=0, xmax=10, ymin=0, ymax=10, crs="local")
for (i in 1:9) {
	for (type in c("rectangle", "circle")) {
		expect_equal(focalMat(r, i/10, type), focalMat(r1, i, type), info=paste(type, i))
	}
}
