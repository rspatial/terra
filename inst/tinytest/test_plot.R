
# multiple sources
s <- rast(system.file("ex/logo.tif", package="terra"))
plotRGB(c(s[[1]], s[[2]], s[[3]]))

# blend: grayscale hill-like layer, RGB, user function, and resample
r <- rast(nrows=6, ncols=6, xmin=0, xmax=6, ymin=0, ymax=6, crs="local", vals=1:36)
h <- rast(r, vals=rep(seq(0.3, 1, length.out=6), each=6))
png(tempfile(fileext=".png"))
plot(r, blend=h, legend=FALSE, axes=FALSE, mar=NA)
plot(r, blend=h, blendfun="screen", legend=FALSE, axes=FALSE, mar=NA)
plot(r, blend=h, blendfun="overlay", legend=FALSE, axes=FALSE, mar=NA)
plot(r, blend=h, blendfun=function(a, b) a * b, legend=FALSE, axes=FALSE, mar=NA)
hrgb <- c(h, h, h)
plot(r, blend=hrgb, legend=FALSE, axes=FALSE, mar=NA)
h2 <- rast(nrows=3, ncols=3, ext=ext(r), crs="local", vals=0.5)
plot(r, blend=h2, legend=FALSE, axes=FALSE, mar=NA)
ha <- rast(r, vals=0.5)
plot(r, blend=h, alpha=ha, legend=FALSE, axes=FALSE, mar=NA)
h4 <- c(h, h, h, ha)
plot(r, blend=h4, legend=FALSE, axes=FALSE, mar=NA)
dev.off()
expect_error(plot(r, blend=1, legend=FALSE, axes=FALSE, mar=NA))
expect_error(plot(r, blend=h, blendfun="nope", legend=FALSE, axes=FALSE, mar=NA))

# main=TRUE uses the layer or column name for a single map (#2237)
png(tempfile(fileext=".png"))
r1 <- rast(nrows=2, ncols=2, vals=1)
names(r1) <- "ndvi"
expect_equal(plot(r1)$main, "")
expect_equal(plot(r1, main=TRUE)$main, "ndvi")
r2 <- c(r1, r1)
names(r2) <- c("a", "b")
expect_equal(plot(r2, 2, main=TRUE)$main, "b")
dev.off()

# colNA for continuous vector plot (#2198)
v <- vect(system.file("ex/lux.shp", package="terra"))
png(tempfile(fileext=".png"))
nm <- names(v)[1]
expect_equal(plot(v, nm)$main, "")
expect_equal(plot(v, nm, main=TRUE)$main, nm)
expect_equal(plot(v, 1, main=TRUE)$main, nm)
dev.off()
v[5, "AREA"] <- NA
png(tempfile(fileext=".png"))
plot(v, "AREA", colNA="grey", type="continuous")
dev.off()
out <- list(v=c(1, 2, NA, 4), range=c(1, 4), cols=grDevices::terrain.colors(5),
	leg=list(border="black"), colNA="grey")
out <- terra:::.vect.legend.continuous(out)
expect_equal(out$main_cols[3], "grey")
expect_true(all(!is.na(out$main_cols)))

# continuous legend: same size, different vertical alignment
mkleg <- function(yalign) {
	list(clip=TRUE, lim=c(0, 1, 0, 100),
		leg=list(reverse=FALSE, horiz=FALSE, size=0.75,
			ext=c(1, 1.1, 0, 100), yalign=yalign))
}
et <- terra:::.get.leg.coords(mkleg("top"))$leg$ext
ec <- terra:::.get.leg.coords(mkleg("center"))$leg$ext
eb <- terra:::.get.leg.coords(mkleg("bottom"))$leg$ext
expect_equal(et$dy, 75)
expect_equal(ec$dy, 75)
expect_equal(eb$dy, 75)
expect_equal(et$ymax, 100)
expect_equal(eb$ymin, 0)
expect_equal((ec$ymin + ec$ymax) / 2, 50)

# categorical legend inside vs outside placement
p <- terra:::.parse_leg_loc("bottomleft-out")
expect_equal(p$pos, "bottomleft")
expect_true(p$outside)
p <- terra:::.parse_leg_loc("top")
expect_equal(p$pos, "top")
expect_false(p$outside)
p <- terra:::.parse_leg_loc("default")
expect_equal(p$pos, "topright")
expect_true(p$outside)
rct <- list(left=0, top=10, w=2, h=3)
e <- c(0, 10, 0, 20)
xy <- terra:::get_legxy(rct, e, "bottomleft", NULL)
expect_equal(unname(xy[1]), 0)
expect_equal(unname(xy[2]), 3)
xyo <- terra:::get_legxy(rct, e, "bottomleft", NULL, outside=TRUE)
expect_equal(unname(xyo[1]), -2)
expect_equal(unname(xyo[2]), 3)
xyt <- terra:::get_legxy(rct, e, "top", NULL, outside=TRUE)
expect_equal(unname(xyt[2]), 23)
v <- vect(system.file("ex/lux.shp", package="terra"))
png(tempfile(fileext=".png"))
plot(v, "NAME_1", legend="bottomleft-out")
plot(v, "NAME_1", legend="top")
plot(v, "NAME_1", legend="top-out")
dev.off()

## legends, titles, values, and other plot arguments
pf <- tempfile(fileext=".pdf")
pdf(pf)
r <- rast(nrows=5, ncols=5, xmin=0, xmax=5, ymin=0, ymax=5, crs="EPSG:32633", vals=1:25)
expect_equal(terra:::prettyNumbs(c(1, 10.25, 100), 1), c("1.0", "10.2", "100.0"))
expect_equal(nchar(terra:::prettyNumbs(1234.5678, 2)), 7)
expect_silent(suppressWarnings(plot(r, legend="topright")))
expect_silent(suppressWarnings(image(r)))
v <- vect(system.file("ex/lux.shp", package="terra"))
expect_silent(suppressWarnings(plot(v, "AREA", type="continuous", alpha=.5)))
expect_silent(suppressWarnings(plot(v, values=v$NAME_1)))
expect_silent(suppressWarnings(lines(rast(v, nrows=5, ncols=5, vals=1:25))))
h <- hist(c(r, r*2), 2, plot=FALSE)
expect_silent(suppressWarnings(plot(c(r,r), c(r,r))))
expect_silent(suppressWarnings(plot(sds(r, c(r,r)), 2)))
expect_error(suppressWarnings(text(r, labels="nolayer")))
dev.off()
unlink(pf)
