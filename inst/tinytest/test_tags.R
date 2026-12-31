
x <- r <- rast(system.file("ex/elev.tif", package = "terra"))
metags(r) <- "FOO=BAR"
metags(r, layer = 1) <- "this=that"

metags(x) <- data.frame(name="FOO", value="BAR", domain="")

expect_equal(metags(r), metags(x))
expect_equal(metags(r, layer=1), data.frame(layer=1, name="this", value="that"))



## tags as a write option
f <- tempfile(fileext=".tif")
tags <- function(x) {
	x <- metags(x)
	x[x$name != "AREA_OR_POINT", ]
}
w <- crop(x, ext(6, 6.2, 49.7, 49.9), filename=f, wopt=list(metadata=c("author=me", "a:b=c")))
expect_equivalent(tags(w), data.frame(name=c("author", "b"), value=c("me", "c"), domain=c("", "a")))
# only the default domain is read by default
expect_equivalent(tags(rast(f)), tags(w)[1,])
expect_equal(sort(tags(rast(f, domains=c("", "a")))$name), c("author", "b"))
w <- writeRaster(x * 1, f, overwrite=TRUE, metadata=c(author="me"))
expect_equivalent(tags(rast(f)), data.frame(name="author", value="me", domain=""))

## SpatRasterDataset and SpatRasterCollection
r <- rast(nrows=2, ncols=2, vals=1:4)
for (s in list(sds(list(a=r, b=r)), sprc(r, r))) {
	metags(s) <- c("b=2", "a=x=y")
	m <- metags(s)
	expect_true(is.data.frame(m))
	expect_equal(m$value[match(c("a", "b"), m$name)], c("x=y", "2"))
	metags(s) <- "b=3"
	expect_equal(metags(s)$value[metags(s)$name == "b"], "3")
	metags(s) <- NULL
	expect_equal(NROW(metags(s)), 0)
}
