# simplifyGeom geometries

Reduce the number of nodes used to represent geometries.

By default, boundaries that are shared by geometries are simplified only
once, so that neighboring polygons still fit together. With
`preserveTopology` 0 or 1, each geometry is simplified separately. That
can create gaps and overlaps between neighbors.

## Usage

``` r
# S4 method for class 'SpatVector'
simplifyGeom(x, tolerance=0.1, preserveTopology=3, makeValid=TRUE, 
    algorithm="weighted", fraction=NULL)
```

## Arguments

- x:

  SpatVector of lines or polygons

- tolerance:

  numeric. The minimum distance between nodes in units of the crs (i.e.
  degrees for long/lat). See Details if `preserveTopology` is 2 or 3

- preserveTopology:

  integer. One of:

  `0` (or `FALSE`): topology is not preserved. Small polygons can
  disappear

  `1` (or `TRUE`): the topology of each geometry is preserved, so that
  valid geometries remain valid. But there can be new gaps and overlaps
  between geometries

  `2`: the topology between geometries is also preserved. Shared
  boundaries are simplified only once and remain the same. Small
  polygons can disappear, and that can leave a gap

  `3`: as `2`, but polygons do not disappear. Small parts of a
  multi-part polygon still can

- makeValid:

  logical. If `TRUE`,
  [`makeValid`](https://rspatial.github.io/terra/reference/is.valid.md)
  is run after simplification to assure that the output polygons are
  valid

- algorithm:

  character. One of "weighted", "visvalingam" or "douglas". Only used if
  `preserveTopology` is 2 or 3. See Details

- fraction:

  numeric between 0 and 1. The fraction of the nodes to keep, as an
  alternative to `tolerance`. Only used if `preserveTopology` is 2 or 3.
  The end points of shared boundaries are always kept, and are not
  considered in the fraction

## Details

The algorithms for `preserveTopology` 2 and 3 are:

- "visvalingam": Visvalingam-Whyatt. Repeatedly removes the node that
  forms the triangle with the smallest area with its two neighbors.
  `tolerance` is compared with 0.65 times the square root of that area.

- "weighted": as "visvalingam", but sharp corners are removed sooner,
  which makes smoother boundaries.

- "douglas": Douglas-Peucker. `tolerance` is the maximum distance
  between the original and the simplified boundary. That is also the
  algorithm that is used if `preserveTopology` is 0 or 1.

The same `tolerance` can thus give a different number of nodes for
different algorithms. With lon/lat coordinates, distances and areas are
computed on a sphere, and `tolerance` (in degrees) is the distance along
the equator.

A boundary is only shared if it has the same nodes in both polygons. If
that is not the case, use
[`cleanGeom`](https://rspatial.github.io/terra/reference/cleanGeom.md)
before you use `preserveTopology` 2 or 3; otherwise existing gaps and
overlaps remain, and may get larger.

After simplification, nodes are put back where boundaries would
otherwise cross.

Before version 1.9-70, the default was the same as `preserveTopology=1`.

## Value

SpatVector

## References

The algorithms for `preserveTopology` 2 and 3 are from mapshaper by
Matthew Bloch, <https://github.com/mbloch/mapshaper/>

## See also

[`cleanGeom`](https://rspatial.github.io/terra/reference/cleanGeom.md),
[`densify`](https://rspatial.github.io/terra/reference/densify.md),
[`sharedPaths`](https://rspatial.github.io/terra/reference/sharedPaths.md),
[`gaps`](https://rspatial.github.io/terra/reference/gaps.md),
[`is.valid`](https://rspatial.github.io/terra/reference/is.valid.md)

## Examples

``` r
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)

# no gaps or overlaps
m <- simplifyGeom(v, .02)
plot(m, lwd=5, border="light gray")

nrow(gaps(m))
#> [1] 0

# simplify each polygon separately
w <- simplifyGeom(v, .02, preserveTopology=1, makeValid=FALSE)
e <- erase(w)
g <- gaps(e)
plot(e, lwd=5, border="light gray")
polys(g, col="red", border="red")


# keep 5 percent of the nodes
k <- simplifyGeom(v, fraction=0.05)
nrow(crds(v))
#> [1] 3995
nrow(crds(k))
#> [1] 232

# for polygons with boundaries that do not match, first use cleanGeom
x <- simplifyGeom(cleanGeom(w), .05)
```
