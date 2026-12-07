# Select a named component from a spatial object

Select a single named component using `$`. For a `SpatRaster`, this
extracts a layer; for a `SpatVector`, an attribute column; and for a
`SpatExtent`, a coordinate.

## Usage

``` r
# S4 method for class 'SpatRaster'
x$name
# S4 method for class 'SpatRasterDataset'
x$name
# S4 method for class 'SpatVector'
x$name
# S4 method for class 'SpatVectorCollection'
x$name
# S4 method for class 'SpatExtent'
x$name
```

## Arguments

- x:

  SpatRaster, SpatVector or SpatExtent

- name:

  character. If `x` is a SpatRaster: layer name. If `x` is a SpatVector:
  attribute (variable) name. If `x` is a SpatExtent: xmin, xmax, ymin or
  ymax

## Value

If `x` is a `SpatRaster`: SpatRaster

If `x` is a `SpatVector`: attribute column

If `x` is a `SpatExtent`: numeric value

## See also

[`subset`](https://rspatial.github.io/terra/reference/subset.md),
[`[`](https://rspatial.github.io/terra/reference/subset_single.md),
[`[[`](https://rspatial.github.io/terra/reference/subset_double.md),
[`extract`](https://rspatial.github.io/terra/reference/extract.md)

## Examples

``` r
### SpatRaster
r <- rast(system.file("ex/logo.tif", package="terra"))
names(r)
#> [1] "red"   "green" "blue" 
r$red
#> class       : SpatRaster
#> size        : 77, 101, 1  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 101, 0, 77  (xmin, xmax, ymin, ymax)
#> coord. ref. : Cartesian (Meter)
#> source      : logo.tif
#> name        : red
#> min value   :   0
#> max value   : 255

### SpatVector
v <- vect(system.file("ex/lux.shp", package="terra"))
names(v)
#> [1] "ID_1"   "NAME_1" "ID_2"   "NAME_2" "AREA"   "POP"   
v$NAME_1
#>  [1] "Diekirch"     "Diekirch"     "Diekirch"     "Diekirch"     "Diekirch"    
#>  [6] "Grevenmacher" "Grevenmacher" "Grevenmacher" "Luxembourg"   "Luxembourg"  
#> [11] "Luxembourg"   "Luxembourg"  

### SpatExtent
e <- ext(c(0, 2.5, 0, 1.5))
e$xmin
#> xmin 
#>    0 
e$xmax
#> xmax 
#>  2.5 
```
