# Value checks for local / cell-based raster functions (man/*.Rd).

r <- rast(nrows = 9, ncols = 9, xmin = 0, xmax = 1, ymin = 0, ymax = 1, crs = "local")
values(r) <- 1:ncell(r)
v <- values(r)[, 1]

## clamp
cl <- clamp(r, lower = 10, upper = 50)
expect_equal(as.vector(values(cl)), pmin(pmax(v, 10), 50))

## subst
sb <- subst(r, from = c(1, 2), to = c(NA, NA))
vv <- v
vv[v %in% c(1, 2)] <- NA
expect_equal(as.vector(values(sb)), vv)

## init — cell index
ini <- init(r, fun = "cell")
expect_equal(as.vector(values(ini)), as.numeric(1:ncell(r)))

## init — mask=TRUE uses x
e <- rast(system.file("ex/elev.tif", package="terra"))
lat <- init(e, fun="y", mask=TRUE)
expect_equal(as.vector(is.na(values(lat))), as.vector(is.na(values(e))))
expect_false(all(is.na(values(lat))))
z <- init(e, fun=8, mask=TRUE)
expect_equal(as.vector(is.na(values(z))), as.vector(is.na(values(e))))
expect_equal(unique(as.vector(values(z)[!is.na(values(z))])), 8)

## init — "cell" on a multi-source raster (uses layer 1; works across blocks)
r1 <- rast(nrows=5, ncols=5, vals=1)
r2 <- rast(r1, vals=2)
xs <- rast(list(r1, r2))
ini2 <- init(xs, "cell")
expect_equal(nlyr(ini2), 1)
expect_equal(as.vector(values(ini2)), as.numeric(1:ncell(r1)))
ini2m <- init(xs, "cell", mask=TRUE)
expect_equal(nlyr(ini2m), 1)
expect_equal(as.vector(values(ini2m)), as.numeric(1:ncell(r1)))

## segregate — three binary layers for r < 20
sg <- segregate(r < 20)
expect_equal(nlyr(sg), 2L)
expect_equal(sum(values(sg)[]), ncell(r))

## cover — first layer wins where not NA
r2 <- r * 2
cv <- cover(r, r2)
expect_equal(as.vector(values(cv)), v)

## roll — constant stack, rolling mean equals constant
r1 <- rast(nrows = 3, ncols = 3, crs = "local", vals = 1)
stk <- c(r1, r1, r1, r1, r1)
rl <- roll(stk, 3, "mean", circular = TRUE)
expect_true(max(abs(values(rl)[] - 1), na.rm = TRUE) < 1e-10)

## diff — second minus first layer
expect_equal(as.vector(values(diff(c(r, r * 2)))), v)

## modal — identical layers
md <- modal(c(r, r, r))
expect_equal(as.vector(values(md)), v)

## modal — vectors
expect_equal(modal(c(1, 2, 2, 3), ties="lowest"), 2)
expect_equal(modal(c(1L, 1L, 2L, 2L), ties="lowest"), 1L)
expect_equal(modal(c(1, 1, 2, 2), ties="highest"), 2)
expect_equal(modal(c(2, 2, 1, 1), ties="first"), 2)
expect_true(is.na(modal(c(1, NA, 1), na.rm=FALSE)))
expect_equal(modal(c(1, NA, 1), na.rm=TRUE), 1)
expect_equal(modal(c(1, 1, 2), freq=TRUE), 2L)
expect_equal(modal(c("a", "b", "b")), "b")
expect_equal(as.character(modal(factor(c("a", "b", "b"), levels=c("a","b","c")))), "b")
expect_true(modal(c(TRUE, FALSE, TRUE)))

## thresh — mean split vs manual classify
tr <- thresh(r, method = "mean", as.raster = TRUE)
mu <- unlist(global(r, "mean", na.rm = TRUE))[1]
br <- ifel(r > mu, 1, 0)
expect_equal(as.numeric(values(tr)), as.numeric(values(br)))

## scale_linear — [0, 1] range
scl <- scale_linear(r, min = 0, max = 1)
mn <- min(v)
mx <- max(v)
# tolerance: FLT4S on-disk rounding
expect_equal(as.vector(values(scl)), (v - mn) / (mx - mn), tolerance = 1e-6)

## focalMat — circle weights (d in map units relative to resolution)
fm <- focalMat(r, d = 3 * res(r)[1], type = "circle")
expect_equal(dim(fm), c(7L, 7L))
expect_true(sum(fm) > 0)

## which.lyr — first layer where condition is true
wly <- which.lyr(c(r > 0, r > 10000))
expect_true(all(as.vector(values(wly)) == 1, na.rm = TRUE))

## selectRange / extractRange
idx <- classify(r, rbind(c(-Inf, 40, 1), c(40, Inf, 2)))
sr <- selectRange(c(r, r * 2, r * 3), idx)
exp_sr <- ifelse(values(idx)[, 1] == 1, v, 2 * v)
expect_equal(as.vector(values(sr)), exp_sr)
xy <- data.frame(x = c(0.15, 0.5), y = c(0.15, 0.5))
stk <- c(r, r * 2, r * 3)
er <- extractRange(stk, xy, first = 1, last = 3)
ex <- extract(stk, xy)
expect_equal(as.numeric(unlist(er[[1]][1, ])), as.numeric(ex[1, -1]))

## selectHighest — five largest / smallest values marked
sh <- selectHighest(r, n = 5)
ish <- which(as.vector(sh[]) == 1)
expect_equal(length(ish), 5)
expect_equal(sort(v[ish]), sort(tail(sort(v), 5)))
sl <- selectHighest(r, n = 5, low=TRUE)
isl <- which(as.vector(sl[]) == 1)
expect_equal(length(isl), 5)
expect_equal(sort(v[isl]), sort(head(sort(v), 5)))
# integer ties: all cells with the selected values, or exactly n cells
rt <- rast(nrows=5, ncols=5, vals=rep(1:5, each=5))
vt <- as.vector(values(rt))
st <- selectHighest(rt, n=7, ties="all")
ist <- which(as.vector(st[]) == 1)
expect_equal(length(ist), 10)
expect_true(all(vt[ist] >= 4))
st1 <- selectHighest(rt, n=7, ties="first")
ist1 <- which(as.vector(st1[]) == 1)
expect_equal(length(ist1), 7)
expect_true(all(vt[ist1] >= 4))
expect_equal(sort(ist1), sort(order(vt, decreasing=TRUE)[1:7]))

## classify — two-column lookup (from test_classify.R pattern)
set.seed(1)
rcin <- rast(nrows = 10, ncols = 10, vals = sample(1:5, 100, replace = TRUE))
rcl <- data.frame(from = 1:3, to = 11:13)
rco <- classify(rcin, rcl)
vi <- as.vector(values(rcin))
vo <- as.vector(values(rco))
expect_equal(vo[vi == 1], rep(11, sum(vi == 1)))
expect_equal(vo[vi == 2], rep(12, sum(vi == 2)))
expect_equal(vo[vi == 3], rep(13, sum(vi == 3)))
expect_equal(vo[vi > 3], vi[vi > 3])

## not.na / as.bool
expect_equal(sum(not.na(r)[]), ncell(r))
expect_equal(sum(as.bool(r > 40)[]), sum(v > 40))

## divide — total cell value mass conserved across zones
set.seed(0)
dv <- divide(r, n = 2, as.raster = TRUE)
zs <- zonal(r, dv, sum, na.rm = TRUE)
expect_equal(sum(zs[, 2]), sum(v))
expect_true(nrow(zs) >= 2)
dvp <- divide(r, n = 3, as.raster = FALSE, na.rm = FALSE)
expect_equal(nrow(dvp), 8)
dn <- divide(r, n = 1, as.raster = TRUE, split = "notNA")
expect_equal(sum(dn[] == 1, na.rm = TRUE) + sum(dn[] == 2, na.rm = TRUE), ncell(r))
dw <- divide(r, n = 1, as.raster = TRUE, split = "values")
expect_false(isTRUE(all.equal(values(dn), values(dw))))
rdiv <- rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6, crs = "local", vals = 1)
rdiv[c(1, 2, 35, 36)] <- NA
dnr <- divide(rdiv, n = 1, as.raster = TRUE, na.rm = TRUE)
expect_equal(sum(is.na(values(dnr))), 4)
dnc <- divide(rdiv, n = 1, as.raster = FALSE, na.rm = TRUE)
expect_true(nrow(dnc) >= 1)
expect_true(nrow(dnc) <= 2)

## approximate — NA filled from neighbouring layers
ra <- rast(ncols = 3, nrows = 3, crs = "local", vals = 1:9)
rb <- ra * 1.1
ra[5] <- NA
ap <- approximate(c(ra, rb))
expect_false(is.na(values(ap)[5, 1]))

## sum across layers (per-cell)
rs <- app(c(r, r2), sum)
expect_equal(as.vector(values(rs)), v + 2 * v)

## rapp circular custom function uses first:nlyr and 1:last
rr <- rast(nrows=1, ncols=2, nlyrs=5, vals=rep(1:5, each=2))
rf <- rast(rr, nlyrs=1, vals=4)
rl <- rast(rr, nlyrs=1, vals=2)
expect_equal(as.vector(values(rapp(rr, rf, rl, "sum", circular=TRUE))), c(12, 12))
expect_equal(as.vector(values(rapp(rr, rf, rl, function(i) sum(i), circular=TRUE))), c(12, 12))


## regress with a variable that is constant
y <- rast(nrows=1, ncols=1, nlyrs=4, vals=c(5, 7, 9, 11))
z <- data.frame(a=c(1,1,1,1), b=1:4)
expect_equivalent(unlist(regress(y, z)[1]), c(3, 0, 2))
