
r <- rast(nrows=10, ncols=10)
set.seed(2)
v <- sample(5, ncell(r), replace=TRUE)
values(r) <- v

f <- freq(r)
expect_true(is.data.frame(f))
expect_equal(colnames(f), c("layer", "value", "count"))
tbl <- table(v)
expect_equivalent(f$count, as.vector(tbl))
expect_equivalent(f$value, as.numeric(names(tbl)))

# freq bylayer=FALSE
x <- c(r, r)
f2 <- freq(x, bylayer=FALSE)
expect_equal(colnames(f2), c("value", "count"))
# Should be double the counts
expect_equivalent(f2$count, as.vector(tbl) * 2)

# freq digits
r_float <- r + 0.1
f3 <- freq(r_float, digits=0)
expect_equivalent(f3$count, as.vector(tbl))
expect_equivalent(f3$value, as.numeric(names(tbl))) # rounded values should match integers

# freq value argument
f4 <- freq(r, value=5)
expect_equal(f4$count, as.integer(tbl["5"]))

# freq zones
z <- r
values(z) <- 1
f5 <- freq(r, zones=z)
expect_true(is.data.frame(f5))


## freq with zones
i <- c(1,1,2,2,NA,3,3,2,1,2,2,3,1,1,2,NA)
r <- rast(nrows=4, ncols=4, nlyrs=2, xmin=0, xmax=4, ymin=0, ymax=4, crs="local", vals=c(i, i+1), names=c("a", "b"))
v <- vect(c("POLYGON((0 0,2 0,2 4,0 4,0 0))", "POLYGON((1.2 2.2,4 2.2,4 4,1.2 4,1.2 2.2))"), crs="local")
z <- rast(r, 1)
values(z) <- rep(c(5, 7), each=8)
e <- freq(r, zones=z, bylayer=FALSE)
expect_equal(names(e), c("value", "count", "zone"))
expect_equal(e$count[e$zone == 5], c(2, 5, 5, 2))
expect_equal(freq(r, zones=z, bylayer=FALSE, wide=TRUE)$zone, c(5, 7))
expect_equal(freq(r, zones=v, bylayer=FALSE)$zone, rep(1:2, each=4))
# only the NAs in the zone
values(z) <- c(rep(5, 7), rep(7, 9))
expect_equal(freq(r, zones=z, value=NA)$count, c(1, 1, 1, 1))
expect_equal(freq(r, zones=v, value=NA)$count, c(1, 0, 1, 0))
# categories
x <- r
levels(x[[1]]) <- data.frame(id=1:3, cover=c("x", "y", "w"))
expect_equal(freq(x, value="y")$count, 6)
expect_equal(freq(x, value="y", bylayer=FALSE)$count, 6)
expect_equal(freq(x, zones=z, value="y")$count, c(2, 4))
levels(z) <- data.frame(id=c(5, 7), zone=c("n", "s"))
expect_equal(freq(r, zones=z, value=2)$zone, c("n", "s", "n", "s"))
# wide, without zones
expect_equal(dim(freq(r, wide=TRUE)), c(2, 5))
expect_equivalent(unlist(freq(r, bylayer=FALSE, wide=TRUE)), c(5, 11, 9, 3))


# zones compared with table
set.seed(1)
r <- rast(nrows=8, ncols=9, nlyrs=2, xmin=0, xmax=9, ymin=0, ymax=8, crs="EPSG:3857")
values(r) <- round(runif(ncell(r) * 2, 0, 10), 2)
z <- init(r[[1]], "row") %/% 3
ri <- round(r / 4)
names(ri) <- c("a", "b")
f <- freq(ri, zones=z)
tb <- as.data.frame(table(value=values(ri)[,2], zone=values(z)[,1]))
tb <- tb[tb$Freq > 0,]
f <- f[f$layer == 2, ]
expect_equal(sort(paste(f$zone, f$value, f$count)), sort(paste(tb$zone, tb$value, tb$Freq)))

## freq and expanse, wide
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
zn <- setValues(r, rep(1:2, each=10))
levels(zn) <- data.frame(id=1:2, name=c("county A", "area B"))
expect_equal(colnames(freq(zn, wide=TRUE)), c("layer", "county A", "area B"))
expect_true(all(c("county A", "area B") %in% colnames(expanse(zn, byValue=TRUE, wide=TRUE))))
