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
