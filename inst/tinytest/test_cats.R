
set.seed(0)
r <- rast(nrows=10, ncols=10)
values(r) <- sample(3, ncell(r), replace=TRUE)
r0 <- r * 1

# categories in a single layer
lv <- data.frame(id=1:4, cover=c("forest", "water", "urban", "other"), stringsAsFactors=FALSE)
levels(r) <- lv
names(r) <- "land cover"
v <- cats(r)[[1]]
#coltab(r) <- rainbow(4)

expect_equal(v$id, lv[,1])
expect_equal(v$cover, lv[,2])

r <- droplevels(r)
expect_equal(levels(r)[[1]][,2], c("forest", "water", "urban"))
lv <- lv[-4,]

if (gdal_has_pam()) {
  # reading/writing categories
  ftmp <- tempfile(fileext = ".tif")
  z <- writeRaster(r, ftmp, overwrite=TRUE)
  v <- cats(z)[[1]]
  expect_equal(v$value, 1:3)
  expect_equal(v$`land cover`, lv[,2])

  # reading/writing subset of categories
  levels(r) = cats(r)[[1]][2:3,]
  zz = writeRaster(r, ftmp, overwrite=TRUE)
  v <- cats(zz)[[1]]

  expect_equal(v$value, 2:3)
  expect_equal(v$cover, lv[-1,2])
}

# categories in multiple layers
r2 <- rast(list(a=r0, b=r0))

# values are numeric initially
expect_equal(values(r2)[1,], c(a = 2, b = 2))

# set layer a categories
levels(r2) <- lv
expect_equal(levels(r2), list(lv, ""))

# verify samples for layer a have categories
expect_equal( r2[c(15,3)], data.frame(cover = factor(c("forest", "urban"), levels = lv[,2]),
                                           b = c(1, 3), stringsAsFactors=FALSE ))

# set all layer categories
levels(r2) <- rep(list(lv), 2)
expect_equal(levels(r2), list(lv, lv))

# verify samples for layer a and layer b have categories
expect_equal(r2[c(15,3)], data.frame(cover = factor(c("forest", "urban"), levels = lv[,2]),
                                           cover = factor(c("forest", "urban"), levels = lv[,2]), stringsAsFactors=FALSE, check.names = FALSE))

# make sure no errors when show()ing factors
expect_silent(show(r2))

# catalyze multi-column lookup
r <- rast(nrows=10, ncols=10, vals=sample(1:5, 100, replace=TRUE))
levels(r) <- data.frame(ID=1:5, val1=101:105, val2=seq(0.1, 0.5, length.out=5))
r_cat <- catalyze(r)
expect_equal(nlyr(r_cat), 2)
expect_equal(names(r_cat), c("val1", "val2"))
expect_false(any(is.factor(r_cat)))
expect_silent(show(r_cat))
expect_equal(as.vector(values(r_cat[[1]])), as.vector(values(r)) + 100)
# tolerance: FLT4S on-disk may round 0.1 multiples
expect_equal(as.vector(values(r_cat[[2]])), as.vector(values(r)) * 0.1, tolerance = 1e-6)

r_num <- as.numeric(r)
expect_false(any(is.factor(r_num)))
expect_equal(names(r_num), "val1")
expect_equivalent(as.vector(values(r_num)), as.vector(values(r)))

## write logical categories
r <- rast(nrows=2, ncols=2, nlyrs=3, vals=1:12)
levels(r) <- list(data.frame(id=1:12, ok=rep(c(TRUE,FALSE), 6)), NULL, NULL)
x <- suppressWarnings(writeRaster(r[[1]], tempfile(fileext=".tif")))
expect_equal(as.logical(cats(x)[[1]][,2]), rep(c(TRUE,FALSE), 6))

## categories
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
a <- setValues(r, 1:20)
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

## matching labels: active category, labels that are used more than once, and "NA" as text
x <- rast(nrows=2, ncols=3, vals=c(1:3, 3, 2, NA))
levels(x) <- data.frame(id=1:3, a=c("p", "NA", "r"), b=c("u", "v", "u"))
expect_equal(cats(x)[[1]]$a, c("p", "NA", "r"))
expect_equal(as.vector(values(x == "p")), c(TRUE, FALSE, FALSE, FALSE, FALSE, NA))
activeCat(x) <- 2
expect_equal(as.vector(values(x == "u")), c(TRUE, FALSE, TRUE, TRUE, FALSE, NA))
expect_equal(as.vector(values(x %in% "v")), c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE))
expect_equal(as.vector(values(match(x, c("z", "v", "u")))), c(3, 2, 3, 3, 2, NA))
expect_equal(as.vector(values(match(as.numeric(x*1), c(1, 1, 3)))), c(1, NA, 3, 3, NA, NA))

## colors
r <- rast(nrows=2, ncols=2, vals=0:3)
coltab(r) <- c("red", "blue")
expect_equivalent(coltab(r)[[1]], data.frame(0:1, c(255, 0), 0, c(0, 255), 255))
values(r) <- c("#FF0000", "#00FF00", "#0000FF", "#FF0000")
expect_equivalent(values(colorize(r, "rgb")), rbind(c(255,0,0), c(0,255,0), c(0,0,255), c(255,0,0)))

x <- rast(nrows=1, ncols=2, vals=1:2)
levels(x) <- data.frame(id=1:2, x=c("a", NA))
expect_equal(levels(concats(x, x))[[1]][,2], c("a_a", "a_NA", "NA_a", "NA_NA"))
