\name{cleanGeom}

\docType{methods}

\alias{cleanGeom}
\alias{cleanGeom,SpatVector-method}

\title{Remove overlaps and small gaps between polygons}

\description{
Improve polygon geometries such that should form a tessalation (no overlaps or narrow gaps), such as administrative areas or parcels, but that have boundaries that do not match exactly. Nodes that are nearly the same are snapped together, areas covered by more than one polygon are given to one of them, and narrow gaps between polygons are filled. In the result, neighboring polygons have the same nodes along their shared boundary.
}

\usage{
\S4method{cleanGeom}{SpatVector}(x, snap=NULL, gap=NULL, overlap="largest", outer=FALSE, method="mapshaper")
}

\arguments{
  \item{x}{SpatVector of polygons}
  \item{snap}{numeric. Nodes that are within this distance of each other are snapped together. In the units of the CRS (i.e. degrees for lon/lat). If \code{NULL}, only differences that are due to the limited precision of the numbers are removed. That is also what happens with zero, except that there is no snapping at all with \code{method="geos"}}
  \item{gap}{numeric. Gaps that are narrower than this are filled. In m if the CRS is lon/lat, and in the units of the CRS otherwise. If \code{NULL}, the width is estimated from the length of the line segments in \code{x}. Use zero to keep all gaps}
  \item{overlap}{character. Which polygon gets an area that is covered by more than one polygon? One of "largest" or "smallest" (by the area of the entire geometry), "first" or "last" (by the order in \code{x}), or "border" (the longest shared boundary). "last" is only available with \code{method="mapshaper"}, and "border" only with \code{method="geos"}}
  \item{outer}{logical. If \code{TRUE}, narrow cracks that are open to the outside of the polygons are also closed. This only works for cracks with several nodes along both sides; you can add nodes with \code{\link{densify}}. Ignored if \code{method="geos"}}
  \item{method}{character. "mapshaper" or "geos". "geos" needs GEOS 3.14 or higher, see \code{\link{libVersion}}}
}

\details{
A gap is added to the polygon that has the longest boundary with it. But with \code{method="mapshaper"} a gap between three or more polygons is divided between them. A hole in a single polygon is also filled if it is narrower than \code{gap}. 

The two methods measure the width of a gap in a different way, so they may not fill the same gaps. With \code{method="geos"} it is the diameter of the largest circle that fits in the gap, and lon/lat coordinates are treated as planar; \code{gap} is then converted to degrees at the equator, so that gaps in east-west direction seem wider than they are at high latitudes.

Invalid polygons are first made valid.

Overlaps are always removed. Do not use this method for polygons that are supposed to overlap, such as species ranges.

A geometry can be removed entirely if it is covered by other polygons, or if it is very small. There is a warning if that happens. z coordinates are not kept.
}

\value{
SpatVector
}

\references{
The algorithms for \code{method="mapshaper"} are from mapshaper by Matthew Bloch, \url{https://github.com/mbloch/mapshaper/}

\code{method="geos"} uses the GEOS function GEOSCoverageClean, \url{https://libgeos.org/}
}

\seealso{\code{\link{gaps}}, \code{\link{snap}}, \code{\link{makeValid}}, \code{\link{simplifyGeom}}, \code{\link{combineGeoms}}}

\examples{
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)

# simplifying each polygon separately creates gaps and overlaps
s <- simplifyGeom(v, .02, preserveTopology=1)
x <- cleanGeom(s, gap=3000)

plot(s, col=rainbow(12, alpha=.5))
plot(x, col=rainbow(12, alpha=.5))

# area covered more than once, before and after
sum(expanse(s)) - expanse(aggregate(s))
sum(expanse(x)) - expanse(aggregate(x))
}

\keyword{methods}
\keyword{spatial}
