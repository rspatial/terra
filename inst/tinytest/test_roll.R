# circular windows that go past the last layer; the numeric method is the reference
v <- c(3, 8, 1, 9, 4, 7, 2, 12, 6, 11, 5, 10)
x <- rast(nrows=1, ncols=2, nlyrs=12, vals=rbind(v, rev(v)))

for (type in c("around", "from", "to")) {
	for (n in 2:11) {
		for (fun in c("mean", "which.min")) {
			f <- match.fun(fun)
			e <- rbind(roll(v, n, f, type, circular=TRUE), roll(rev(v), n, f, type, circular=TRUE))
			r <- roll(x, n, fun, type, circular=TRUE)
			expect_equivalent(values(r), e, info=paste(type, n, fun))
		}
	}
}

# wopt, and functions that are not implemented in C++
r <- rast(nrows=2, ncols=2, nlyrs=7, vals=c(1:27, 5))
f <- tempfile(fileext=".tif")
x <- roll(r, 3, "mean", filename=f, wopt=list(datatype="INT2S"))
expect_equal(unique(datatype(x)), "INT2S")
expect_silent(x <- roll(r, 3, function(i) sum(i), filename=f, overwrite=TRUE))
expect_equal(values(x), values(roll(r, 3, "sum")))
