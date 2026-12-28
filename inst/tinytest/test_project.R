
r <- rast(nrow = 10, ncol = 10, xmin = 0, ymin = 0, xmax = 10, ymax = 10,  crs = "EPSG:4326")
values(r) <- 1:100
target <- "+proj=laea +lat_0=45 +lon_0=-100 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
x <- project(r, target, method = "bilinear", res = 1e5)
tmp <- rast(crs = target, extent = ext(x), resolution = 1e5)
y <- project(r, tmp)
expect_true(all.equal(x, y))

r <- rast(nrows=2, ncols=2, xmin=500000, xmax=500200, ymin=0, ymax=200, crs="EPSG:32631", vals=1:4)
target <- rast(r)
crs(target) <- "EPSG:32632"
expect_warning(resample(r, target), pattern="Use project")
crs(target) <- crs(r, proj=TRUE)
expect_silent(resample(r, target))
crs(target) <- ""
expect_silent(resample(r, target))

## pipelines 
## basic: returns a data.frame with expected columns
pp <- proj_pipelines("EPSG:4326", "EPSG:32632")

## first pipeline should be instantiable with 0 grids needed
expect_true(pp$instantiable[1])
expect_equal(pp$grid_count[1], 0)
expect_true(nchar(pp$definition[1]) > 0)

## accuracy == 0 for an exact same-datum transformation
#CI OSX fail
#expect_equal(pp$accuracy[1], 0)

## accepts SpatRaster input
r <- rast(ncols=10, nrows=10, crs="EPSG:4326")
pp2 <- proj_pipelines(r, "EPSG:3857")
expect_true(nrow(pp2) >= 1)

## grid_availability="DISCARD" reduces results
pp_all  <- proj_pipelines("EPSG:5070", "EPSG:4326")
pp_disc <- proj_pipelines("EPSG:5070", "EPSG:4326", grid_availability="DISCARD")
expect_true(nrow(pp_disc) <= nrow(pp_all))
expect_true(nrow(pp_disc) >= 1)

## AOI constrains results
pp_aoi <- proj_pipelines("EPSG:5070", "EPSG:4326", AOI=ext(-100, -90, 30, 40))
expect_true(nrow(pp_aoi) >= 1)
expect_true(nrow(pp_aoi) <= nrow(pp_all))

## invalid CRS
expect_error(proj_pipelines("INVALID", "EPSG:4326"))
expect_error(proj_pipelines("EPSG:4326", "INVALID"))


### 

a <- rast(ncols=40, nrows=40, xmin=-120, xmax=-60, ymin=20, ymax=60, crs="EPSG:4326")
values(a) <- 1:ncell(a)
b <- rast(ncols=94, nrows=124, ext=c(-2562000, 3768000, -364000, 4470000), crs="EPSG:5070")
pp <- proj_pipelines("EPSG:4326", "EPSG:5070")

w1 <- project(a, b, pipe=pp[1,])
w2 <- project(a, b, pipe=pp[2,])
w3 <- project(a, crs(b), pipe=pp[2,])
w4 <- project(a, pipe=pp[2,])

#expect_true(all.equal(w1, w2))
#expect_true(all.equal(w3, w4))

r <- rast(ncols=40, nrows=40, xmin=-80, xmax=-56.5, ymin=45, ymax=62, crs="EPSG:4326")
values(r) <- 1:ncell(r)
vr <- as.polygons(r)
p1 <- project(vr, pipe=pp[1,])
p2 <- project(vr, pipe=pp[2,])
p3 <- project(vr, pipe=pp[3,])

p1b <- project(vr, "EPSG:5070", pipe=pp[1,])
p3b <- project(vr, "EPSG:5070", pipe=pp[3,])

## by_util must keep selected / reordered layers (#2258 / #2246)
r <- rast(nrows=2, ncols=2, nlyrs=2, crs="EPSG:4326",
          xmin=0, xmax=2, ymin=0, ymax=2)
values(r) <- cbind(1:4, 11:14)
x <- writeRaster(r, tempfile(fileext=".tif"))[[2:1]]
target <- rast(x, nlyrs=1)
expect_equal(
	unname(values(project(x, target, method="near", by_util=FALSE))[1, ]),
	c(11, 1)
)
expect_equal(
	unname(values(project(x, target, method="near", by_util=TRUE))[1, ]),
	c(11, 1)
)
# multi-source: same layer twice from one file
x2 <- c(x[[1]], x[[1]])
expect_equal(
	unname(values(project(x2, target, method="near", by_util=TRUE))[1, ]),
	c(11, 11)
)

# mixed selection / reordering / repeats across files (#2246)
bands <- rast(nrows=3, ncols=4, nlyrs=3, crs="EPSG:3857")
values(bands) <- seq_len(ncell(bands) * nlyr(bands))
files <- c(tempfile(fileext=".tif"), tempfile(fileext=".tif"))
bx <- writeRaster(bands, files[1])
by <- writeRaster(bands[[1]] + 100, files[2])
sel <- c(bx[[c(3, 1)]], by, bx[[c(2, 2)]])
projected <- project(sel, bx[[1]], method="near", by_util=TRUE)
expect_equal(unname(values(projected)), unname(values(sel)))
unlink(files)

# by_util: pipeline, units, and areas outside of the input
r <- rast(system.file("ex/elev.tif", package="terra"))
units(r) <- "m"
pp <- "+proj=pipeline +step +proj=axisswap +order=2,1 +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=utm +zone=32 +ellps=WGS84 +step +proj=affine +xoff=5000"
tmp <- project(rast(r), "EPSG:32632", res=2000)
a <- project(r, tmp, pipeline=pp)
b <- project(r, tmp, pipeline=pp, by_util=TRUE)
expect_true(global(abs(a-b), "mean", na.rm=TRUE)[[1]] < 1)
far <- shift(tmp, 5e5)
expect_true(all(is.na(values(project(r, far, by_util=TRUE)))))
expect_equal(units(b), "m")
