# empty spatvectors

f <- system.file("ex", "lux.shp", package="terra")
v <- vect(f)
empty_v <- v[0,]

outfile <- file.path(tempdir(), "empty.gpkg")
writeVector(empty_v, outfile, overwrite=TRUE)

read_v <- vect(outfile)
expect_equal(nrow(read_v), 0)
expect_equal(ncol(read_v), ncol(empty_v))
expect_equal(names(read_v), names(empty_v))

expect_equal(nrow(vect(outfile, proxy=TRUE)), 0)
expect_equal(names(vect(outfile, proxy=TRUE)), names(empty_v))

unlink(outfile)


# insert=TRUE with empty layer
outfile <- file.path(tempdir(), "empty.gpkg")
writeVector(v, outfile, layer="data", overwrite=TRUE)
writeVector(empty_v, outfile, layer="empty", insert=TRUE)

expect_equal(nrow(vect(outfile, layer="data")), nrow(v))
expect_equal(nrow(vect(outfile, layer="empty")), 0)
expect_equal(names(vect(outfile, layer="empty")), names(empty_v))

unlink(outfile)

outfile <- file.path(tempdir(), "schema_mismatch.gpkg")

a <- vect("POLYGON ((0 0, 0 1, 1 1, 1 0, 0 0))")
b <- vect("POLYGON ((10 10, 10 11, 11 11, 11 10, 10 10))")
a$id <- 1L
b$id <- "text"

suppressWarnings({
  empty_intersect <- intersect(a, b)
})

expect_equal(nrow(empty_intersect), 0)
expect_equal(names(empty_intersect), c("id_1", "id_2"))

writeVector(empty_intersect, outfile, overwrite=TRUE)

read_result <- vect(outfile)
expect_equal(nrow(read_result), 0)
expect_equal(names(read_result), c("id_1", "id_2"))

proxy_result <- vect(outfile, proxy=TRUE)
expect_equal(nrow(proxy_result), 0)
expect_equal(names(proxy_result), c("id_1", "id_2"))

unlink(outfile)

# null geometries keep their place
f <- tempfile(fileext=".geojson")
writeLines('{"type":"FeatureCollection","features":[
{"type":"Feature","properties":{"a":1},"geometry":null},
{"type":"Feature","properties":{"a":2},"geometry":{"type":"Point","coordinates":[1.5,1.5]}},
{"type":"Feature","properties":{"a":3},"geometry":{"type":"Point","coordinates":[2.5,1.5]}}]}', f)
p <- vect(f)
expect_equal(p$a, 1:3)
expect_equal(nrow(p), 3)
r <- rast(nrows=5, ncols=5, ext=ext(0,5,0,5), vals=1:25, crs="EPSG:4326")
expect_equal(extract(r, p)[,2], c(NA, 17, 18))
expect_equal(nrow(project(p, "EPSG:3857")), 3)

# the first geometry is empty
p <- vect(c("LINESTRING EMPTY", "LINESTRING(0 0,1 1)"))
expect_equal(nrow(p), 2)
expect_equivalent(as.vector(ext(p)), c(0, 1, 0, 1))
f <- tempfile(fileext=".gpkg")
suppressWarnings(writeVector(p, f))
expect_equal(nrow(suppressWarnings(vect(f))), 2)
expect_equal(nrow(vect("MULTILINESTRING((1 1, 2 2), EMPTY)")), 1)
