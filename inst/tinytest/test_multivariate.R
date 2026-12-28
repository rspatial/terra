
f <- system.file("ex/logo.tif", package = "terra")
r <- rast(f)
km <- k_means(r, centers=5)
r[1] <- NA
km <- k_means(r, centers=5)
km <- k_means(r, centers=5, maxcell=10)

x <- rast(system.file("ex/logo.tif", package="terra"))   
a <- layerCor(x, "cor")
b <- layerCor(x, cor)
expect_equivalent(a$correlation, b)


# regress and layerCor compared with lm and cov
set.seed(1)
r <- rast(nrows=8, ncols=9, nlyrs=6, xmin=0, xmax=9, ymin=0, ymax=8, crs="EPSG:3857")
values(r) <- round(runif(ncell(r) * 6, 0, 10), 2)
rna <- r
rna[sample(ncell(r), 10)] <- NA
rna[[2]][c(3, 20, 41)] <- NA

# regress
x <- c(1, 2, 4, 5, 7, 11)
v <- values(r)
b <- t(apply(v, 1, function(y) coef(lm(y ~ x))))
expect_equivalent(values(regress(r, x)), b, tolerance=1e-8)
b <- t(apply(v, 1, function(y) coef(lm(y ~ x + I(x^2)))))
expect_equivalent(values(regress(r, x, y ~ x + I(x^2))), b, tolerance=1e-8)

# cells with some missing values
v <- values(rna)
b <- t(apply(v, 1, function(y) if (all(is.na(y))) c(NA, NA) else coef(lm(y ~ x))))
expect_equivalent(values(regress(rna, x, na.rm=TRUE)), b, tolerance=1e-8)

# two rasters. The pairs of x and y were not kept together with na.rm=TRUE
y <- r
values(y) <- round(runif(ncell(r) * 6, 0, 10), 2)
y[[4]][c(1, 3, 50)] <- NA
vx <- values(rna)
vy <- values(y)
b <- t(sapply(1:ncell(r), function(i) {
	k <- !is.na(vx[i,] + vy[i,])
	if (sum(k) < 2) c(NA, NA) else coef(lm(vy[i,k] ~ vx[i,k]))
}))
expect_equivalent(values(regress(y, rna, na.rm=TRUE)), b, tolerance=1e-8)

# covariance
v <- values(r)
expect_equivalent(layerCor(r, "cov")$covariance, cov(v), tolerance=1e-8)
expect_equivalent(layerCor(r, "cov", asSample=FALSE)$covariance, cov(v) * 71/72, tolerance=1e-8)
w <- init(r[[1]], "row")
cw <- cov.wt(v, values(w)[,1] / sum(values(w)), method="ML")$cov
expect_equivalent(layerCor(r, "weighted.cov", w=w, asSample=FALSE)$weighted_covariance, cw, tolerance=1e-8)
