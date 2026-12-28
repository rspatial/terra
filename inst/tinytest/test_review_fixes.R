# regression tests for a number of bugs that were found with a review of the package

terraOptions(progress=0)
quiet <- function(x) suppressWarnings(suppressMessages(x))
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")

## datatype when writing int and float layers, or large integers
f <- tempfile(fileext=".tif")
a <- setValues(r, 1:20)
b <- setValues(r, seq(-1.5, by=0.25, length.out=20))
x <- writeRaster(c(a, b), f, overwrite=TRUE)
expect_equivalent(values(x), values(c(a, b)))
x <- writeRaster(c(a, a-10L), f, overwrite=TRUE)
expect_equivalent(values(x), cbind(1:20, 1:20-10))
big <- a * 1000000L
x <- writeRaster(big * big, f, overwrite=TRUE)
expect_equivalent(values(x)[,1], (1:20*1000000)^2)

## arith: negative exponents of integer rasters
expect_equal(values(a^-1)[,1], (1:20)^-1)
expect_equal(values(a^c(-1,2))[,1], (1:20)^-1)
expect_equal(values(2^(a-10L))[,1], 2^(1:20-10))
expect_equal(values(a^(a-10L))[,1], (1:20)^(1:20-10))
expect_equal(values(a^2L)[,1], (1:20)^2)

## sort 
v <- rbind(c(3,NA,1,2), c(4,3,2,1), c(NA,NA,5,1), c(NA,NA,NA,NA))
s <- rast(nrows=2, ncols=2, nlyrs=4, xmin=0, xmax=1, ymin=0, ymax=1, crs="local", vals=as.vector(v))
expect_equivalent(values(sort(s)), t(apply(v, 1, sort, na.last=TRUE)))
expect_equivalent(values(sort(s, decreasing=TRUE)), t(apply(v, 1, sort, na.last=TRUE, decreasing=TRUE)))
o <- values(sort(s, order=TRUE))
expect_equivalent(o[1:2,], t(apply(v[1:2,], 1, order)))
expect_equivalent(o[1:3,1], values(which.min(s))[1:3])

## cover with multiple values 
x <- c(setValues(r, rep(c(1,2,3,NA), 5)), setValues(r, 11:30))
expect_equal(values(cover(x, values=c(1,NA)))[,1], ifelse(rep(1:4, 5) %in% c(1,4), 11:30, rep(1:4, 5)))

## stretch
z <- setValues(rast(r, nlyrs=2), 1:40)
st <- stretch(z, histeq=TRUE, bylayer=FALSE, scale=10)
expect_equal(as.vector(values(st)), 1:40/4)
st <- stretch(z, histeq=TRUE, bylayer=FALSE, scale=10, filename=f, overwrite=TRUE)
expect_equal(as.vector(values(st)), 1:40/4, tolerance=1e-6)

## tessellate
e <- ext(0, 100, 0, 80)
x <- tessellate(e, size=20, type="rect", geo=FALSE)
expect_equal(nrow(x), 20)
expect_equal(as.vector(ext(x)), as.vector(e))
x <- tessellate(rast(e, res=1, crs="EPSG:32631"), size=30, type="rect", align="cube")
expect_equal(nrow(x), 12)
expect_true(all(abs(expanse(x, transform=FALSE) - 900) < 1e-6))
expect_equal(crs(x, describe=TRUE)$code, "32631")

## sort vector and data.frame
d <- data.frame(a=c(1,2,1,2), b=c(1,1,2,2))
expect_equal(sort(d, c("a", "b"), decreasing=TRUE)$b, c(2,1,2,1))
expect_equal(sort(d[,1,drop=FALSE], "a")$a, c(1,1,2,2))
p <- vect(cbind(1:4, 1:4), atts=d)
expect_equal(sort(p, c("a", "b"), decreasing=TRUE)$b, c(2,1,2,1))

## categories
k <- setValues(r, rep(1:4, 5))
levels(k) <- data.frame(id=1:4, cover=c("a","b","c","a"))
x <- subst(k, c("b", "c"), c("new", "new"))
expect_equal(as.character(values(x, dataframe=TRUE)[1:4,1]), c("a", "new", "new", "a"))
k3 <- categories(k, 1, data.frame(id=1:4, cover=c("a","b","c","d"), nr=c(5,6,7,8), lab=c("w","x","y","z")), active=3)
x <- subst(k3, "x", "q")
expect_equal(as.character(values(x, dataframe=TRUE)[1:4,1]), c("w", "q", "y", "z"))

x <- simplifyLevels(k)
expect_equal(levels(x)[[1]][,1], 1:3)
expect_equal(as.vector(values(x))[1:4], c(1,2,3,1))
expect_equal(levels(simplifyLevels(x)), levels(x))
k0 <- setValues(r, rep(c(10,20,30,40), 5))
levels(k0) <- data.frame(id=c(10,20,30,40), cover=c("a","b","a","c"))
expect_equal(levels(simplifyLevels(k0))[[1]][,1], c(10,20,40))

activeCat(k3) <- 2
expect_equal(as.vector(values(as.numeric(k3)))[1:4], 5:8)
activeCat(k3) <- 3
kc <- categories(k, 1, data.frame(id=1:4, cover=c("a","b",NA,"d")))
expect_equal(as.vector(values(as.numeric(kc, 1)))[1:4], c(1,2,NA,3))

x <- catalyze(c(a, k3, k))
expect_equal(nlyr(x), 5)
expect_equivalent(as.matrix(values(x)[1:4,]), cbind(1:4, 1:4, 5:8, 1:4, c(1,2,3,1)))

## app, tapp with a single column
r1 <- rast(nrows=6, ncols=1, nlyrs=2, xmin=0, xmax=1, ymin=0, ymax=6, crs="local", vals=1:12)
x <- app(r1, function(i) c(u=min(i), v=max(i), w=sum(i)))
expect_equivalent(values(x), cbind(1:6, 7:12, 1:6 + 7:12))
x <- tapp(r1, c(1,1), function(i) c(min(i), max(i), sum(i)))
expect_equivalent(values(x), cbind(1:6, 7:12, 1:6 + 7:12))
s2 <- sds(z, z*2)
x <- app(s2, function(i) c(a=i[1], b=i[2]))
expect_equivalent(as.vector(values(x)), c(1:40, 1:40*2))
expect_error(quiet(lapp(r1, function(x, y) stop("no"))))

## parallel
if (at_home()) {
	g <- function(x, y, k=1) cbind(x, y*k)
	expect_equal(values(lapp(z, g, k=3, cores=2)), values(lapp(z, g, k=3)))
	h <- function(x, y, k=1) cbind(x[,1], y[,2]*k)
	expect_equal(values(lapp(s2, h, k=3, cores=2)), values(lapp(s2, h, k=3)))
	g2 <- function(x, y) x+y
	expect_equal(values(lapp(s2, g2, recycle=TRUE, cores=2)), values(lapp(s2, g2, recycle=TRUE)))
	q <- function(x, k=1) range(x) * k
	expect_equal(values(app(s2, q, k=2, cores=2)), values(app(s2, q, k=2)))
	expect_equal(values(app(z, q, k=2, cores=2)), values(app(z, q, k=2)))
}

## zonal, freq, expanse 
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
expect_equal(colnames(freq(zn, wide=TRUE)), c("layer", "county A", "area B"))
expect_true(all(c("county A", "area B") %in% colnames(expanse(zn, byValue=TRUE, wide=TRUE))))
expect_equal(global(a, "median")[[1]], 10.5)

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

## rasterize
x <- rasterize(cbind(c(.5,1.5,2.5), 0.5), r, values=cbind(1:3, 4:6), fun="first")
expect_equivalent(as.matrix(x[16:18]), cbind(1:3, 4:6))
pp <- vect(cbind(c(.5,1.5,2.5), 0.5), crs="local")
expect_equal(rasterize(pp, r, field=5:7)[16:18][,1], 5:7)
expect_equal(rasterize(pp, r, field=9)[16:18][,1], rep(9, 3))
off <- vect(cbind(50, 50), atts=data.frame(a="x", b=1), crs="local")
expect_equal(unique(values(rasterize(off, r, "a", background=0))[,1]), 0)
x <- rasterize(cbind(c(.5,1.5,2.5), 0.5), r, values=1:3, by=c("b", "a", "b"))
expect_equal(names(x), c("a", "b"))
expect_equal(as.vector(x[["a"]][17][1,1]), 2)

## rasterizeWin 
d <- data.frame(x=c(.5, 3.5), y=c(3.5, .5), z=1:2)
x <- rasterizeWin(d, r, fun="distto", pars=c(2,2,0))
expect_inherits(x, "SpatRaster")
expect_equal(x[1][1,1], 0)
x <- rasterizeWin(d, r, win="buffer", fun="sum", pars=0.2)
expect_equal(which(!is.na(values(x))), c(1, 19))
expect_equal(as.vector(values(x))[c(1,19)], c(1,2))

## indexing 
expect_equivalent(as.vector(r[ext(0,2,2,4)]), as.vector(values(crop(r, ext(0,2,2,4)))))
expect_equal(as.vector(a[ext(0,2,2,4)]), c(1,2,6,7))
expect_equal(nlyr(c(a, a, a)[cbind(1, 1:2, 1:2), drop=FALSE]), 2)
x <- an
i <- setValues(r, c(rep(FALSE, 10), rep(TRUE, 10)))
x[i] <- a * 100L
expect_equal(as.vector(values(x)), c(1, NA, 3:10, 11:20*100))
x <- a
x[ext(0,2,2,4)] <- 101:104
expect_equal(as.vector(values(x))[c(1,2,6,7)], 101:104)

## setValues with a raster-shaped matrix for multiple layers
m <- cbind(matrix(1:20, nrow=4, byrow=TRUE), matrix(21:40, nrow=4, byrow=TRUE))
expect_equal(as.vector(values(setValues(z, m))), 1:40)

## readValues, identical
readStart(s2)
v <- readValues(s2, 1, 1, 3, 2)
readStop(s2)
expect_equivalent(v[[1]], c(3,4,23,24))
n1 <- setValues(r, NA)
expect_true(identical(n1, n1))
expect_false(identical(a, a*2L))

## extract table
x <- extract(k, pol, fun=table, ID=FALSE, bind=TRUE)
expect_equal(ncol(x), 1 + length(unique(extract(k, pol, ID=FALSE)[,1])))

## bestMatch, order of the columns
s3 <- c(a, 21L-a)
names(s3) <- c("A", "B")
y <- cbind(B=c(20,1), A=c(1,20))
expect_equal(as.vector(values(bestMatch(s3, y)))[c(1,20)], 1:2)

## vector
v1 <- vect(c("POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))", "POLYGON ((1 1, 2 1, 2 2, 1 2, 1 1))", "POLYGON ((6 0, 7 0, 7 1, 6 1, 6 0))"), crs="local")
v1$id <- 1:3
for (seq in c(TRUE, FALSE)) {
	x <- erase(v1, sequential=seq)
	expect_equal(nrow(x), length(expanse(x, transform=FALSE)))
	expect_equal(nrow(x), nrow(values(x)))
}
x <- erase(v1, sequential=FALSE)
expect_equal(x$id, c(1,3))

sq <- function(x, y, s=1) sprintf("POLYGON ((%s %s, %s %s, %s %s, %s %s, %s %s))", x, y, x+s, y, x+s, y+s, x, y+s, x, y)
crsm <- "+proj=utm +zone=1 +datum=WGS84"
x <- vect(c(sq(0,0,10), sq(20,0,10), sq(40,0,10)), crs=crsm)
x$n <- c("a", "b", "c")
# overlaps with c; shares boundary with b; near a
y <- vect(c(sq(41,5,8), sq(30,2,3), sq(-6,0,3)), crs=crsm)
y$n <- c("d", "e", "f")
for (er in c(TRUE, FALSE)) {
	z1 <- combineGeoms(x, y, erase=er)
	z1 <- z1[order(z1$n), ]
	expect_equal(z1$n, c("a", "b", "c"))
	expect_equal(expanse(z1, transform=FALSE), c(109, 109, 124), tolerance=1e-6)
}

l <- vect(c("LINESTRING (0 0, 10 0)", "LINESTRING (0 1, 10 1)", "LINESTRING (0 9, 10 9)", "LINESTRING (0 8, 10 8)"), crs="local")
l$id <- 1:4
f <- vect("LINESTRING (5 -1, 5 2)", crs="local")
x <- split(l, f)
expect_equal(as.vector(table(x$id)), c(2,2,1,1))
expect_equal(sum(perim(x)), 40, tolerance=1e-6)

expect_equal(nrow(union(v1[3,], ext(6.5, 8, 0, 1))), 3)

p <- vect(cbind(1:5, 1:5), crs="local")
pls <- vect(c(sq(0,0,1.5), sq(3.5,3.5,2)), crs="local")
expect_equal(relate(pls, p, "T********"), relate(pls, p, "intersects"))

## spatSample
set.seed(1)
m <- setValues(rast(nrows=10, ncols=10, xmin=0, xmax=10, ymin=0, ymax=10, crs="local"), 1:100)
x <- spatSample(m, 100, as.raster=TRUE)
expect_equal(sort(as.vector(values(x))), 1:100)
x <- spatSample(m, c(3,4), "regular", cells=TRUE)
expect_equal(x[,1], x[,2])
expect_equal(nrow(x), 12)
expect_true(max(x[,1]) > 80)
e <- ext(5, 10, 0, 5)
incells <- cells(m, e)
for (meth in c("random", "regular", "weights", "stratified", "spread")) {
	x <- quiet(spatSample(m, 5, meth, cells=TRUE, ext=e))
	expect_true(all(x[,1] %in% incells), info=meth)
	expect_equal(as.numeric(x[,1]), as.numeric(x[,ncol(x)]), info=meth)
}
x <- spatSample(m, 5, "random", cells=TRUE, ext=e, na.rm=TRUE, exhaustive=TRUE)
expect_true(all(x[,1] %in% incells))
x <- spatSample(m, 6, "regular", cells=TRUE, ext=e, exact=TRUE)
expect_true(all(x[,1] %in% incells))
x <- spatSample(m, c(2,2), "regular", cells=TRUE, ext=e)
expect_true(all(x[,1] %in% incells))
mm <- c(m, m)
x <- quiet(spatSample(mm, 5, ext=e))
expect_equal(dim(x), c(5, 2))
one <- m
one[-50] <- NA
expect_equal(spatSample(one, 1, cells=TRUE, na.rm=TRUE, exhaustive=TRUE)[,1], 50)
half$n <- c("a", "b")
x <- spatSample(half, c(2, 5), strata="n")
expect_equal(as.vector(table(x$n)), c(2,5))
expect_equal(nrow(spatSample(p[1], 1, strata=m)), 1)

e <- ext(-180, 180, -90, 90)
x <- spatSample(e, 100, "regular", lonlat=TRUE)
expect_equal(as.vector(e), c(xmin=-180, xmax=180, ymin=-90, ymax=90), tolerance=1e-12)

x <- as.vector(aggregate(m, 5, function(i) sum(i)))
expect_equal(x, as.vector(aggregate(m, 5, "sum")))

## layerCor, compare with base R
set.seed(3)
cr <- rast(nrows=10, ncols=10, nlyrs=3, xmin=0, xmax=1, ymin=0, ymax=1, crs="local")
m <- matrix(rnorm(300), ncol=3)
m[,2] <- m[,2] + m[,1]
m[c(1,5,9),1] <- NA
m[c(5,20:30),3] <- NA
values(cr) <- m
for (use in c("complete.obs", "pairwise.complete.obs")) {
	expect_equivalent(layerCor(cr, "cor", use=use)$correlation, cor(m, use=use), info=use)
	expect_equivalent(layerCor(cr, "cov", use=use)$covariance, cov(m, use=use), info=use)
}
expect_true(is.na(layerCor(cr, "cor")$correlation[1,2]))
mc <- mask(cr, anyNA(cr), maskvalue=TRUE)
expect_equivalent(layerCor(mc, "cor", use="masked.complete")$correlation, cor(m, use="complete.obs"))
expect_equivalent(layerCor(mc, "cov", use="masked.complete")$covariance, cov(m, use="complete.obs"))
expect_equal(global(cr, "anyNA")[[1]], c(TRUE, FALSE, TRUE))

## SpatRasterDataset
sa <- sds(z, z*2)
names(sa) <- c("a", "b")
expect_equal(dim(as.array(sa)), c(4,5,2,2))
expect_equivalent(as.array(sa)[2,3,2,2], z[2,3][1,2]*2)
expect_equal(length(sa[c(TRUE, TRUE)]), 2)
expect_inherits(sa[c(FALSE, TRUE)], "SpatRaster")
sb <- sa
add(sb) <- z
expect_equal(c(length(sa), length(sb)), 2:3)
sb <- sa
sb[1] <- z*5
expect_equal(sa[1][1,1][1,1], 1)
expect_equal(sb[1][1,1][1,1], 5)
co <- sprc(a, b)
cp <- co
add(cp) <- a
expect_equal(c(length(co), length(cp)), 2:3)

## time
t1 <- a
time(t1) <- as.Date("2020-01-01")
t2 <- a*3L
time(t2) <- as.Date("2020-01-01")
expect_equivalent(values(mergeTime(sds(t1, t2), mean)), values(a*2))
expect_equal(nlyr(fillTime(t1)), 1)

expect_equal(units(rast(nrows=2, ncols=2, xmin=0, xmax=1, ymin=0, ymax=1, units="m")), "m")

## query with a combination of arguments
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)
vp <- vect(f, proxy=TRUE)
expect_equal(query(vp, start=3, n=2)$ID_2, v$ID_2[3:4])
expect_equal(query(vp, start=2, n=2, where="ID_1 = 2")$ID_2, v$ID_2[v$ID_1==2][2:3])
expect_equal(names(query(vp, vars=names(v))), names(v))
expect_equal(rownames(quantile(v)), c("0%", "25%", "50%", "75%", "100%"))

## methods should not depend on the number of blocks that are used
big <- rast(nrows=23, ncols=7, nlyrs=3, xmin=0, xmax=7, ymin=0, ymax=23, crs="local", names=c("a", "b", "c"))
set.seed(9)
values(big) <- sample(1000, ncell(big)*3, replace=TRUE)
f <- tempfile(fileext=".tif")
bigf <- writeRaster(big, f)
funs <- list(t=t, rev=rev, chess=function(x) init(x[[1]], "chess"), flip=flip, 
	wmin=function(x) where.min(x), wmax=function(x) where.max(x), anyNA=function(x) global(subst(x, 1:500, NA), "anyNA"))
for (n in names(funs)) {
	terraOptions(steps=1)
	x <- funs[[n]](big)
	terraOptions(steps=6)
	y <- funs[[n]](bigf)
	terraOptions(steps=0)
	if (inherits(x, "SpatRaster")) { x <- values(x); y <- values(y) }
	expect_equivalent(x, y, info=n)
}

## range of the values in a window
for (x in list(big, rast(f))) {
	mm <- minmax(x, compute=TRUE)
	e <- ext(1,4,10,15)
	y <- x
	window(y) <- e
	expect_equivalent(minmax(y, compute=TRUE), apply(values(crop(big, e)), 2, range))
	expect_equal(minmax(x), mm)
	window(y) <- NULL
	expect_equal(minmax(y, compute=TRUE), mm)
	expect_equal(dim(y), dim(big))
}
y <- deepcopy(big)
set.window(y, e)
expect_true(all(window(y)))

## cost and grid distance: one block (in memory) or several blocks (iterative), and the poles
set.seed(1)
for (e in list(c(-180,180,-90,90), c(-180,180,0,90), c(-180,180,-90,0), c(0,90,20,60))) {
	x <- rast(nrows=18, ncols=36, ext=ext(e), crs="lonlat")
	v <- runif(ncell(x))
	v[sample(ncell(x), 160)] <- NA
	v[c(50, 400)] <- 2
	values(x) <- v
	terraOptions(steps=0)
	g1 <- gridDist(x, 2)
	d1 <- costDist(x, 2)
	n1 <- gridDist(subst(x, 2, NA, others=1), NA)
	terraOptions(steps=5)
	g2 <- gridDist(x, 2, maxiter=200)
	d2 <- costDist(x, 2, maxiter=200)
	n2 <- gridDist(subst(x, 2, NA, others=1), NA)
	terraOptions(steps=0)
	expect_equivalent(values(g1), values(g2), info=paste(e, collapse=","))
	expect_equivalent(values(d1), values(d2), info=paste(e, collapse=","))
	expect_equivalent(values(n1), values(n2), info=paste(e, collapse=","))
}
# over the pole, the distance is two half rows
x <- rast(nrows=18, ncols=36, vals=1)
x[1] <- 0
expect_equal(gridDist(x)[1,19][[1]], distance(cbind(-175,85), cbind(5,85), lonlat=TRUE)[1], tolerance=0.001)

## focal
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

## setting properties should not change the original object
x <- rast(nrows=2, ncols=2, nlyrs=2, vals=1:8)
y <- x
units(y) <- "m"
depth(y) <- 1:2
expect_equal(units(x), c("", ""))
expect_equal(depth(x), c(0, 0))

## SpatRasterDataset time and layer names
s <- sds(x, x*2)
d <- as.Date("2001-01-01") + 0:1
time(s) <- d
expect_equivalent(time(s), list(d, d))
time(s) <- list(d, d+5)
expect_equivalent(time(s), list(d, d+5))
names(s) <- list(c("a","b"), c("c","d"))
expect_equal(names(s[2]), c("c","d"))

## math
expect_equivalent(values(math(x, "cumsum")), values(cumsum(x)))
expect_equivalent(values(math(x, "exp")), exp(values(x)))

expect_true(same.crs("", NA_character_))

## wrap
names(x) <- c("d'Ivoire", "x\\y")
expect_equal(names(unwrap(wrap(x))), names(x))
fa <- tempfile(fileext=".tif")
fb <- tempfile(fileext=".tif")
a <- writeRaster(x, fa)
b <- writeRaster(x+100, fb)
w <- a
window(w) <- ext(0, 180, 0, 90)
for (y in list(c(x, a), c(a[[2]], b[[2:1]]), w)) {
	expect_equivalent(values(unwrap(wrap(y, proxy=TRUE))), values(y))
}
for (y in list(c(a, b), b[[2]], c(x, b), w)) {
	p <- tempfile()
	dir.create(p)
	expect_equivalent(values(unwrap(wrapCache(y, filename=tempfile(fileext=".tif")))), values(y))
	expect_equivalent(values(unwrap(wrapCache(y, path=p))), values(y))
	expect_equivalent(values(unwrap(wrapCache(y, path=p, overwrite=TRUE))), values(y))
}

## impose. This accessed the first source of a SpatRaster without sources
x <- rast(nrows=10, ncols=20, nlyrs=2, vals=1:400)
y <- rast(nrows=5, ncols=10)
z <- impose(sprc(x, crop(x, ext(-180,0,-90,90))), y)
expect_equal(dim(z), c(5, 10, 4))
expect_equivalent(values(z[[1:2]]), values(resample(x, y)))
