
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


# median, sd and var compared with aggregate
set.seed(1)
r <- rast(nrows=8, ncols=9, nlyrs=6, xmin=0, xmax=9, ymin=0, ymax=8, crs="EPSG:3857")
values(r) <- round(runif(ncell(r) * 6, 0, 10), 2)
rna <- r
rna[sample(ncell(r), 10)] <- NA
rna[[2]][c(3, 20, 41)] <- NA
z <- init(r[[1]], "row") %/% 3
names(z) <- "z"
v <- as.data.frame(rna, na.rm=FALSE)
for (f in c("median", "sd", "var")) {
	b <- aggregate(v, list(z=values(z)[,1]), get(f), na.rm=TRUE)
	expect_equivalent(zonal(rna, z, f, na.rm=TRUE), b, tolerance=1e-8)
	# user-defined function
	expect_equivalent(zonal(rna, z, function(x, ...) get(f)(x, na.rm=TRUE)), b, tolerance=1e-8)
}

# as.raster with a categorical zone raster
zc <- z
levels(zc) <- data.frame(id=0:2, cls=c("a", "b", "c"))
expect_equal(unname(values(zonal(r, zc, "median", as.raster=TRUE))), unname(values(zonal(r, z, "median", as.raster=TRUE))))

## zonal with categories and other arguments
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
a <- setValues(r, 1:20)
f <- tempfile(fileext=".tif")
zn <- setValues(r, rep(1:2, each=10))
levels(zn) <- data.frame(id=1:2, name=c("county A", "area B"))
gr <- setValues(r, rep(1:2, 10))
levels(gr) <- data.frame(id=1:2, grp=c("x", "y"))
x <- zonal(a, c(zn, gr), "mean", wide=FALSE)
y <- zonal(a, c(zn, gr), function(i, ...) mean(i, ...), wide=FALSE)
expect_equal(colnames(x), c("layer", "name", "grp", "value"))
expect_equal(x[order(x$name, x$grp), "value"], y[order(y$name, y$grp), "value"])
y <- zonal(a, c(zn, gr), function(i, ...) mean(i, ...))
expect_equal(y$name, c("county A", "area B"))
nz <- zonal(c(a, a*2), zn, "mean", wide=FALSE)
expect_equal(colnames(nz), c("layer", "name", "value"))
expect_equal(nz$layer, c(1,1,2,2))
x <- zonal(a, zn, "mean", as.raster=TRUE, filename=f, overwrite=TRUE)
expect_equal(unique(values(x)[,1]), c(5.5, 15.5))
an <- a
an[2] <- NA
expect_equal(zonal(an, zn, "min")[,2], c(NA, 11))
expect_equal(zonal(an, zn, "max")[,2], c(NA, 20))
expect_equal(zonal(an, zn, "max", na.rm=TRUE)[,2], c(10, 20))

pol <- as.polygons(rast(nrows=1, ncols=2, xmin=0, xmax=2, ymin=0, ymax=1, crs="local"))
pol$id <- 1:2
pts <- vect(rbind(c(.5,.5), c(1,.5), c(1.5,.5)), atts=data.frame(v=1:3), crs="local")
expect_equal(zonal(pts, pol, sum)$v, c(3, 5))
half <- vect("POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0))", crs="local")
half <- rbind(half, shift(half, 1))
values(half) <- data.frame(v=1:2, w=3:4)
one <- as.polygons(ext(0.5, 2, 0, 1), crs="local")
x <- zonal(half, one, weighted=TRUE)
expect_equal(unlist(x[1, 2:3], use.names=FALSE), c((.5*1+2)/1.5, (.5*3+4)/1.5), tolerance=1e-6)
