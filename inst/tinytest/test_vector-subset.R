
f <- system.file("ex/lux.shp", package="terra")
lux <- vect(f)

expect_equal(dim(lux), c(12,6)) 
expect_equivalent(unlist(lux[,"ID_2",drop=TRUE]), c(1:7, 12, 8:11))	

x <- lux[lux$NAME_1 == "Luxembourg", 2:3]

expect_equal(length(x), 4) 
expect_equal(nrow(x), 4) 
expect_equal(ncol(x), 2)
expect_equal(unique(x$NAME_1), "Luxembourg")
expect_equivalent(unlist(x[,2,drop=TRUE]), 8:11)	

lux$ID_1 <- factor(LETTERS[1:12])
expect_equal(class(lux$ID_1), "factor")


## subset of a SpatVectorCollection
v <- vect(system.file("ex/lux.shp", package="terra"))
s <- svc(v, v[1:2], v[1])
names(s) <- c("a", "b", "c")
expect_equal(length(s[2, drop=FALSE]), 1)
expect_equal(names(s[3:2]), c("c", "b"))
expect_equal(nrow(s[3:2][1]), 1)
expect_equal(length(s[c(1,1,2,3)]), 4)
