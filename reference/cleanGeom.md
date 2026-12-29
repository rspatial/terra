# Remove overlaps and small gaps between polygons

Improve polygon geometries such that should form a tessalation (no
overlaps or narrow gaps), such as administrative areas or parcels, but
that have boundaries that do not match exactly. Nodes that are nearly
the same are snapped together, areas covered by more than one polygon
are given to one of them, and narrow gaps between polygons are filled.
In the result, neighboring polygons have the same nodes along their
shared boundary.

## Usage

``` r
# S4 method for class 'SpatVector'
cleanGeom(x, snap=NULL, gap=NULL, overlap="largest", outer=FALSE, method="mapshaper")
```

## Arguments

- x:

  SpatVector of polygons

- snap:

  numeric. Nodes that are within this distance of each other are snapped
  together. In the units of the CRS (i.e. degrees for lon/lat). If
  `NULL`, only differences that are due to the limited precision of the
  numbers are removed. That is also what happens with zero, except that
  there is no snapping at all with `method="geos"`

- gap:

  numeric. Gaps that are narrower than this are filled. In m if the CRS
  is lon/lat, and in the units of the CRS otherwise. If `NULL`, the
  width is estimated from the length of the line segments in `x`. Use
  zero to keep all gaps

- overlap:

  character. Which polygon gets an area that is covered by more than one
  polygon? One of "largest" or "smallest" (by the area of the entire
  geometry), "first" or "last" (by the order in `x`), or "border" (the
  longest shared boundary). "last" is only available with
  `method="mapshaper"`, and "border" only with `method="geos"`

- outer:

  logical. If `TRUE`, narrow cracks that are open to the outside of the
  polygons are also closed. This only works for cracks with several
  nodes along both sides; you can add nodes with
  [`densify`](https://rspatial.github.io/terra/reference/densify.md).
  Ignored if `method="geos"`

- method:

  character. "mapshaper" or "geos". "geos" needs GEOS 3.14 or higher,
  see [`libVersion`](https://rspatial.github.io/terra/reference/gdal.md)

## Details

A gap is added to the polygon that has the longest boundary with it. But
with `method="mapshaper"` a gap between three or more polygons is
divided between them. A hole in a single polygon is also filled if it is
narrower than `gap`.

The two methods measure the width of a gap in a different way, so they
may not fill the same gaps. With `method="geos"` it is the diameter of
the largest circle that fits in the gap, and lon/lat coordinates are
treated as planar; `gap` is then converted to degrees at the equator, so
that gaps in east-west direction seem wider than they are at high
latitudes.

Invalid polygons are first made valid.

Overlaps are always removed. Do not use this method for polygons that
are supposed to overlap, such as species ranges.

A geometry can be removed entirely if it is covered by other polygons,
or if it is very small. There is a warning if that happens. z
coordinates are not kept.

## Value

SpatVector

## References

The algorithms for `method="mapshaper"` are from mapshaper by Matthew
Bloch, <https://github.com/mbloch/mapshaper/>

`method="geos"` uses the GEOS function GEOSCoverageClean,
<https://libgeos.org/>

## See also

[`gaps`](https://rspatial.github.io/terra/reference/gaps.md),
[`snap`](https://rspatial.github.io/terra/reference/topology.md),
[`makeValid`](https://rspatial.github.io/terra/reference/is.valid.md),
[`simplifyGeom`](https://rspatial.github.io/terra/reference/simplify.md),
[`combineGeoms`](https://rspatial.github.io/terra/reference/combineGeoms.md)

## Examples

``` r
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)

# simplifying each polygon separately creates gaps and overlaps
s <- simplifyGeom(v, .02, preserveTopology=1)
x <- cleanGeom(s, gap=3000)

plot(s, col=rainbow(12, alpha=.5))

plot(x, col=rainbow(12, alpha=.5))


# area covered more than once, before and after
sum(expanse(s)) - expanse(aggregate(s))
#> [1] 60140892
sum(expanse(x)) - expanse(aggregate(x))
#> [1] 0
```
