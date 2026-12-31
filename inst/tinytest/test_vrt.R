#https://github.com/rspatial/terra/issues/1410

r <- terra::rast(ncols=100, nrows=100)
values(r) <- 1:ncell(r)
r2 <- r*2
file_name_1 <- paste0(tempfile(), ".tif")
file_name_2 <- paste0(tempfile(), ".tif")
vrt_filename <- file.path(tempdir(),"test.vrt")
terra::writeRaster(r, file_name_1)
terra::writeRaster(r2, file_name_2)
x <- terra::vrt(c(file_name_1,file_name_2), filename = vrt_filename, overwrite=TRUE, options="-separate")

expect_equal(nlyr(x), 2)

## makeVRT with multiple layers
r <- rast(nrows=5, ncols=4, nlyrs=3, vals=1:60)
v <- values(r)
bin <- list(BSQ=as.vector(v), BIP=as.vector(t(v)), BIL=as.vector(aperm(array(v, c(4, 5, 3)), c(1, 3, 2))))
for (i in names(bin)) {
	f <- tempfile(fileext=".bin")
	writeBin(as.integer(bin[[i]]), f, size=2)
	x <- rast(makeVRT(f, 5, 4, 3, extent=ext(0, 4, 0, 5), datatype="INT2S", bandorder=i))
	expect_equivalent(values(x), v, info=i)
	expect_equal(as.vector(ext(x)), c(xmin=0, xmax=4, ymin=0, ymax=5))
}
