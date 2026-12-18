
f <- system.file("ex/lux.shp", package="terra")
lux <- vect(f)

listofraw <- geom(lux[1:2, ], wkb = TRUE)
wkb <- listofraw[[1]]

expect_equal(vect(listofraw, type = NULL, crs = crs(lux)), lux[1:2, 0])

hex <- geom(lux[1, ], hex = TRUE)

expect_equal(typeof(listofraw), "list") 
expect_equal(typeof(wkb), "raw")

expect_equal(tolower(paste0(as.character(wkb), collapse = "")), tolower(hex))

# #2267: WKB type mismatch on the second feature must error (same as WKT);
# mixed types belong in a SpatVectorCollection
wkb_pt <- geom(vect("POINT (0 1)"), wkb = TRUE)
wkb_ln <- geom(vect("LINESTRING (0 0, 1 1)"), wkb = TRUE)
expect_error(vect(c(wkb_pt, wkb_ln)))
expect_error(vect(c(wkb_ln, wkb_pt)))
expect_error(vect(c(wkb_pt, wkb_pt, wkb_ln)))
expect_silent(empty <- vect(list()))
expect_equal(nrow(empty), 0)
sc <- svc(c(wkb_pt, wkb_ln))
expect_equal(length(sc), 2)
expect_equal(geomtype(sc[1]), "points")
expect_equal(geomtype(sc[2]), "lines")

