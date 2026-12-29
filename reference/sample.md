# Take a sample from a spatial object

Take a spatial sample from a SpatRaster, SpatVector or SpatExtent.
Sampling a SpatVector or SpatExtent always returns a SpatVector of
points.

With a SpatRaster, you can get cell values, cell numbers (`cells=TRUE`),
coordinates (`xy=TRUE`) or (when `method="regular"` and
`as.raster=TRUE`) get a new SpatRaster with the same extent, but fewer
cells.

In order to assure regularity when requesting a regular sample, the
number of cells or points returned may not be exactly the same as the
`size` requested unless you use `exact=TRUE` (and do not use
`na.rm=TRUE`). Alternatively, use `method="spread"` to get an
approximately regular sample for the cells that are not `NA`.

## Usage

``` r
# S4 method for class 'SpatRaster'
spatSample(x, size, method="random", replace=FALSE, na.rm=FALSE, 
    as.raster=FALSE, as.df=TRUE, as.points=FALSE, as.mask=FALSE, values=hasValues(x), 
  cells=FALSE, xy=FALSE, ext=NULL, warn=TRUE, weights=NULL, exp=5, exhaustive=FALSE, 
  exact=FALSE, each=TRUE, ...)

# S4 method for class 'SpatVector'
spatSample(x, size, method="random", strata=NULL, chess="")

# S4 method for class 'SpatExtent'
spatSample(x, size, method="random", lonlat, as.points=FALSE, exact=FALSE)
```

## Arguments

- x:

  SpatRaster, SpatVector or SpatExtent

- size:

  numeric. The sample size. If `x` is a SpatVector, you can also provide
  a vector of the same length as `x` in which case sampling is done
  separately for each geometry. If `x` is a SpatRaster, and you are
  using `method="regular"` you can specify the size as two numbers
  (number of rows and columns). Note that when using
  `method="stratified"`, the sample size is returned for each stratum

- method:

  character. Should be one of "regular", "random", or, if `x` is a
  `SpatRaster`, "stratified" (each value in `x` is a stratum), "weights"
  (each value in `x` is a probability weight), or "spread" (an
  approximately regular sample, using compact zones generated with
  [`k_means`](https://rspatial.github.io/terra/reference/k_means.md)
  clustering of the raster cell locations). An additional method for
  `SpatRaster` is "display" which is used to quickly create a subsample
  for mapping. It uses regular sampling but this method should not be
  used in data analysis because the results may depend on whether the
  data are on-disk or in-memory

- replace:

  logical. If `TRUE`, sampling is with replacement. Not used with
  `method="regular"` or `method="spread"`

- na.rm:

  logical. If `TRUE`, `NAs` are removed. Not used with `method="spread"`
  or `as.raster=TRUE`

- as.raster:

  logical. If `TRUE`, a SpatRaster is returned

- as.df:

  logical. If `TRUE`, a data.frame is returned instead of a matrix

- as.points:

  logical. If `TRUE`, a SpatVector of points is returned

- as.mask:

  logical. If `TRUE` `x` is returned, with its values "masked" by the
  sample. That is, only cells that are included in the sample retain
  their values

- values:

  logical. If `TRUE` raster cell values are returned

- cells:

  logical. If `TRUE`, cell numbers are returned. If
  `method="stratified"` this is always set to `TRUE` if `xy=FALSE`

- xy:

  logical. If `TRUE`, cell coordinates are returned

- ext:

  SpatExtent or NULL to restrict sampling to a subset of the area of `x`

- warn:

  logical. Give a warning if the sample size returned is smaller than
  requested

- weights:

  SpatRaster. Used to provide weights when `method="stratified"`. Cells
  with a weight that is `NA`, zero or negative are not sampled

- lonlat:

  logical. If `TRUE`, sampling of a SpatExtent is weighted by
  `cos(latitude)`. For SpatRaster and SpatVector this is done based on
  the [`crs`](https://rspatial.github.io/terra/reference/crs.md), but it
  is ignored if `as.raster=TRUE`, if `method="weights"`, or if `weights`
  are used

- exp:

  ignored. It is no longer needed to get a sample of the requested size

- exhaustive:

  ignored. With `na.rm=TRUE`, all cells that are not `NA` are now
  considered if that is needed to get a sample of the requested size

- exact:

  logical. If `TRUE` and `method="regular"`, the sample returned is
  exactly `size`, perhaps at the expense of some regularity (the number
  of samples may differ by one between rows). Otherwise you get at least
  `size` many samples. Ignored for lon/lat data

- each:

  logical. If `TRUE` and `method="stratified"`, the sample returned is
  `size` for each stratum. Otherwise `size` is the total sample size

- ...:

  additional arguments passed to
  [`k_means`](https://rspatial.github.io/terra/reference/k_means.md)
  when `method="spread"`

- strata:

  if not NULL, stratified random sampling is done, taking `size` samples
  from each stratum. If `x` has polygon geometry, `strata` must be a
  field name (or index) in `x`. If `x` has point geometry, `strata` can
  be a SpatVector of polygons or a SpatRaster

- chess:

  character. One of "", "white", or "black". For stratified sampling if
  `strata` is a SpatRaster. If not "", samples are only taken from
  alternate cells, organized like the "white" or "black" fields on a
  chessboard

## Value

numeric matrix, data.frame, SpatRaster or SpatVector

## Examples

``` r
f <- system.file("ex/elev.tif", package="terra")
r <- rast(f)
s <- spatSample(r, 10, as.raster=TRUE)
spatSample(r, 5)
#>   elevation
#> 1       291
#> 2        NA
#> 3        NA
#> 4       328
#> 5        NA
spatSample(r, 5, na.rm=TRUE)
#>   elevation
#> 1       315
#> 2       309
#> 3       485
#> 4       488
#> 5       295
spatSample(r, 5, "regular")
#>   elevation
#> 1       479
#> 2       NaN
#> 3       NaN
#> 4       419
#> 5       290
#> 6       306
#> 7       281
#> 8       286
#> 9       NaN

## if you require cell numbers and/or coordinates
size <- 6
spatSample(r, 6, "random", cells=TRUE, xy=TRUE, values=FALSE)
#>      cell        x        y
#> [1,] 4067 6.379167 49.83750
#> [2,] 8035 6.195833 49.48750
#> [3,] 1996 5.745833 50.01250
#> [4,]  252 6.254167 50.17083
#> [5,] 3512 6.504167 49.88750
#> [6,] 6327 6.212500 49.63750

# regular, with values 
spatSample(r, 6, "regular", cells=TRUE, xy=TRUE)
#>   cell        x        y elevation
#> 1 7458 6.137500 49.53750       264
#> 2 7505 6.529167 49.53750        NA
#> 3 7411 5.745833 49.53750        NA
#> 4 5368 6.137500 49.72083       289
#> 5 5415 6.529167 49.72083        NA
#> 6 5321 5.745833 49.72083        NA
#> 7 3183 6.137500 49.91250       322
#> 8 1093 6.137500 50.09583        NA

# stratified
rr <- rast(ncol=10, nrow=10, names="stratum")
set.seed(1)
values(rr) <- round(runif(ncell(rr), 1, 3))
spatSample(rr, 2, "stratified", xy=TRUE)
#>        x   y stratum
#> [1,]  18  -9       1
#> [2,]  54   9       1
#> [3,] -90  45       2
#> [4,] -90  -9       2
#> [5,]  18 -45       3
#> [6,] 162 -27       3

s <- spatSample(rr, 5, "stratified", as.points=TRUE, each=FALSE)
plot(rr, plg=list(title="raster"))
plot(s, 1, add=TRUE, plg=list(x=185, y=1, title="points"), col=rainbow(5))

 
# spread 
s <- spatSample(r, 10, "spread", as.points=TRUE)
plot(r); points(s)

  
## SpatExtent 
e <- ext(r)
spatSample(e, 10, "random", lonlat=TRUE)
#>              x        y
#>  [1,] 6.240647 49.64025
#>  [2,] 6.485050 49.81397
#>  [3,] 5.885916 49.72566
#>  [4,] 6.389876 49.75042
#>  [5,] 6.307978 50.01339
#>  [6,] 5.892183 49.90861
#>  [7,] 6.132606 49.55011
#>  [8,] 5.846582 49.84594
#>  [9,] 6.359071 50.11472
#> [10,] 5.769330 49.85284

## SpatVector
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)

# sample the geometries 
i <- sample(v, 3)

# sample points in geometries
p <- spatSample(v, 3)
```
