# SpatRasterDataset and SpatRasterCollection

## SpatRasterDataset
r <- rast(nrows=4, ncols=5, xmin=0, xmax=5, ymin=0, ymax=4, crs="local")
a <- setValues(r, 1:20)
b <- setValues(r, seq(-1.5, by=0.25, length.out=20))
z <- setValues(rast(r, nlyrs=2), 1:40)
sa <- sds(z, z*2)
names(sa) <- c("a", "b")
expect_equal(dim(as.array(sa)), c(4,5,2,2))
expect_equivalent(as.array(sa)[2,3,2,2], z[2,3][1,2]*2)
expect_equal(length(sa[c(TRUE, TRUE)]), 2)
expect_inherits(sa[c(FALSE, TRUE)], "SpatRaster")
sb <- sa
add(sb) <- z
expect_equal(c(length(sa), length(sb)), 2:3)
sb <- sa
sb[1] <- z*5
expect_equal(sa[1][1,1][1,1], 1)
expect_equal(sb[1][1,1][1,1], 5)
co <- sprc(a, b)
cp <- co
add(cp) <- a
expect_equal(c(length(co), length(cp)), 2:3)

## SpatRasterDataset time and layer names
x <- rast(nrows=2, ncols=2, nlyrs=2, vals=1:8)
s <- sds(x, x*2)
d <- as.Date("2001-01-01") + 0:1
time(s) <- d
expect_equivalent(time(s), list(d, d))
time(s) <- list(d, d+5)
expect_equivalent(time(s), list(d, d+5))
names(s) <- list(c("a","b"), c("c","d"))
expect_equal(names(s[2]), c("c","d"))

## subsetting a SpatRasterCollection
r <- rast(nrows=2, ncols=2, vals=1:4)
s <- sprc(list(a=r, b=r*2, c=r*3))
expect_equal(names(s[2:3]), c("b", "c"))
expect_equal(values(s[["c"]]), values(r*3), check.attributes=FALSE)
expect_equal(length(c(s, s)), 6)
