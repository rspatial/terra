
# compare the results of the faster algorithms with those of simple alternatives

grid <- function(n, off=0) {
	as.polygons(rast(nrows=n, ncols=n, xmin=off, xmax=100+off, ymin=off, ymax=100+off, crs="EPSG:3857"))
}
set.seed(1)
circles <- buffer(vect(cbind(runif(40, 0, 100), runif(40, 0, 100)), crs="EPSG:3857"), 8)
circles$id <- 1:40
area <- function(x) expanse(x, transform=FALSE)

# erase(x, y)
x <- grid(5)
x$id <- 1:25
e <- erase(x, circles)
one <- sapply(1:25, function(i) {
	z <- erase(x[i], aggregate(circles))
	if (nrow(z) == 0) 0 else sum(area(z))
})
expect_equal(area(e), one[e$id], tolerance=1e-8)
expect_equal(e$id, which(one > 0))
expect_equal(area(erase(x, shift(circles, 1000))), area(x))
expect_equal(nrow(erase(x, as.polygons(ext(-1, 101, -1, 101), crs="EPSG:3857"))), 0)

# erase(x)
e <- erase(circles, sequential=FALSE)
f <- union(circles)
n <- rowSums(as.data.frame(f))
expect_equal(sum(area(e)), sum(area(f)[n == 1]), tolerance=1e-8)
e <- erase(circles, sequential=TRUE)
expect_equal(sum(area(e)), sum(area(aggregate(circles))), tolerance=1e-8)

# union(x)
expect_equal(names(f), paste0("id_", 1:40))
expect_equal(sum(area(f)), sum(area(aggregate(circles))), tolerance=1e-8)
expect_equal(colSums(as.data.frame(f) * area(f)), area(circles), tolerance=1e-8, check.attributes=FALSE)
expect_equal(anyDuplicated(as.data.frame(f)), 0)
p <- vect(c("POLYGON ((0 0, 2 0, 2 2, 0 2, 0 0))", "POLYGON ((1 0, 3 0, 3 2, 1 2, 1 0))", "POLYGON ((9 0, 10 0, 10 1, 9 1, 9 0))"))
u <- union(p)
expect_equal(as.data.frame(u), data.frame(id_1=c(1,0,1,0), id_2=c(0,1,1,0), id_3=c(0,0,0,1)))
expect_equal(area(u), c(2,2,2,1))

# points and polygons
pts <- vect(cbind(runif(200, 0, 100), runif(200, 0, 100)), crs="EPSG:3857")
pts <- rbind(pts, vect(crds(x)[1:20,], crs="EPSG:3857"))
inverse <- c(within="contains", coveredby="covers", intersects="intersects", touches="touches", disjoint="disjoint")
for (i in seq_along(inverse)) {
	a <- relate(pts, x, names(inverse)[i])
	expect_equal(a, t(relate(x, pts, inverse[i])), info=names(inverse)[i])
	expect_equal(is.related(pts, x, names(inverse)[i]), rowSums(a) > 0, info=names(inverse)[i])
}

# nearest
y <- shift(circles, 40, 25)
d <- distance(circles, y)
z <- nearest(circles, y, centroids=FALSE)
expect_equal(z$distance, apply(d, 1, min))
expect_equal(z$to_id, apply(d, 1, which.min))
d <- as.matrix(distance(circles))
diag(d) <- Inf
z <- nearest(circles, centroids=FALSE)
expect_equal(z$distance, apply(d, 1, min), check.attributes=FALSE)
expect_equal(z$to_id, apply(d, 1, which.min), check.attributes=FALSE)

# exact
r <- rast(nrows=50, ncols=40, xmin=0, xmax=100, ymin=0, ymax=100, crs="EPSG:3857")
values(r) <- 1:ncell(r)
v <- erase(circles[1:4], vect("POLYGON ((20 20, 40 20, 40 60, 20 20))", crs="EPSG:3857"))
v <- crop(v, r)
e <- extract(r, v, exact=TRUE, cells=TRUE)
expect_equal(as.vector(tapply(e$fraction, e$ID, sum)) * prod(res(r)), area(v), tolerance=1e-5)
cp <- as.polygons(r, dissolve=FALSE)
z <- intersect(cp, v[1])
expect_equal(e$fraction[e$ID == 1], area(z) / prod(res(r)), tolerance=1e-5)
expect_equal(e$cell[e$ID == 1], z$lyr.1)

# aggregate and split
v <- pts
v$g <- rep_len(c("b", "a", NA, "c"), nrow(v))
v$h <- rep_len(c(2.5, 1, NA), nrow(v))
a <- aggregate(v, "h", dissolve=FALSE)
expect_equal(as.vector(table(geom(a)[,"geom"])), as.vector(table(v$h, useNA="always")))
s <- split(v, "g")
expect_equal(sum(sapply(s, nrow)), nrow(v))
expect_true(all(sapply(s, function(i) length(unique(i$g))) == 1))

# focal
focalR <- function(x, w, fun, na.rm, fillvalue=NA, expand=FALSE) {
	h <- dim(w) %/% 2
	m <- as.matrix(x, wide=TRUE)
	i <- (1-h[1]):(nrow(m)+h[1])
	j <- (1-h[2]):(ncol(m)+h[2])
	if (expand) {
		m <- m[pmin(pmax(i, 1), nrow(m)), pmin(pmax(j, 1), ncol(m))]
	} else {
		mm <- matrix(fillvalue, length(i), length(j))
		mm[i > 0 & i <= nrow(m), j > 0 & j <= ncol(m)] <- m
		m <- mm
	}
	k <- !is.na(w)
	out <- matrix(NA, nrow(x), ncol(x))
	for (r in 1:nrow(x)) {
		for (cc in 1:ncol(x)) {
			v <- m[r:(r+2*h[1]), cc:(cc+2*h[2])][k]
			ww <- w[k]
			if (na.rm) {
				ww <- ww[!is.na(v)]
				v <- v[!is.na(v)]
			}
			if (length(v) == 0) next
			out[r,cc] <- switch(fun, sum=sum(v*ww), mean=if (sum(abs(ww)) > 0) sum(v*ww)/sum(abs(ww)) else NA, median=median(v*ww))
		}
	}
	as.vector(t(out))
}

r <- rast(nrows=30, ncols=25, xmin=0, xmax=25, ymin=0, ymax=30, crs="EPSG:3857")
values(r) <- round(runif(ncell(r), 1, 50), 1)
rna <- r
rna[sample(ncell(r), 200)] <- NA
rna[1:9, 1:9] <- NA
circle <- focalMat(r, 4, "circle")
circleNA <- circle
circleNA[circle == 0] <- NA
blocks <- matrix(1, 9, 7)
blocks[3:7, 2:5] <- 3
blocks[1:2, 1:3] <- NA
single <- matrix(2, 5, 7)

for (w in list(circle, circleNA, blocks, single)) {
	for (fun in c("sum", "mean", "median")) {
		for (na.rm in c(TRUE, FALSE)) {
			for (x in list(r, rna)) {
				info <- paste(fun, na.rm, dim(w)[1], global(is.na(x), "sum"))
				a <- values(focal(x, w, fun, na.rm=na.rm), mat=FALSE)
				expect_equal(a, focalR(x, w, fun, na.rm), info=info)
				a <- values(focal(x, w, fun, na.rm=na.rm, expand=TRUE), mat=FALSE)
				expect_equal(a, focalR(x, w, fun, na.rm, expand=TRUE), info=info)
			}
			a <- values(focal(r, w, fun, na.rm=na.rm, fillvalue=10), mat=FALSE)
			expect_equal(a, focalR(r, w, fun, na.rm, fillvalue=10), info=paste("fill", info))
		}
	}
}
a <- focal(rna, circleNA, "median", na.rm=TRUE)
expect_equal(values(a), values(focal(rna, circleNA, "median", na.rm=TRUE, wopt=list(steps=5))))
b <- focal(rna, circleNA, "median", na.policy="omit", na.rm=TRUE)
expect_equal(values(b), values(mask(a, rna)))
b <- focal(rna, circleNA, "median", na.policy="only", na.rm=TRUE)
expect_equal(values(b, mat=FALSE), values(cover(rna, a), mat=FALSE))
