\name{simplifyGeom}

\docType{methods}

\alias{simplifyGeom}

\alias{simplifyGeom,SpatVector-method}

\title{ 
simplifyGeom geometries
}

\description{
Reduce the number of nodes used to represent geometries.

By default, boundaries that are shared by geometries are simplified only once, so that neighboring polygons still fit together. With \code{preserveTopology} 0 or 1, each geometry is simplified separately. That can create gaps and overlaps between neighbors.
}

\usage{
\S4method{simplifyGeom}{SpatVector}(x, tolerance=0.1, preserveTopology=3, makeValid=TRUE, 
    algorithm="weighted", fraction=NULL)
}

\arguments{
  \item{x}{SpatVector of lines or polygons}
  \item{tolerance}{numeric. The minimum distance between nodes in units of the crs (i.e. degrees for long/lat). See Details if \code{preserveTopology} is 2 or 3}
  \item{preserveTopology}{integer. One of:

  \code{0} (or \code{FALSE}): topology is not preserved. Small polygons can disappear 

  \code{1} (or \code{TRUE}): the topology of each geometry is preserved, so that valid geometries remain valid. But there can be new gaps and overlaps between geometries

  \code{2}: the topology between geometries is also preserved. Shared boundaries are simplified only once and remain the same. Small polygons can disappear, and that can leave a gap

  \code{3}: as \code{2}, but polygons do not disappear. Small parts of a multi-part polygon still can
  }
  \item{makeValid}{logical. If \code{TRUE}, \code{\link{makeValid}} is run after simplification to assure that the output polygons are valid}
  \item{algorithm}{character. One of "weighted", "visvalingam" or "douglas". Only used if \code{preserveTopology} is 2 or 3. See Details}
  \item{fraction}{numeric between 0 and 1. The fraction of the nodes to keep, as an alternative to \code{tolerance}. Only used if \code{preserveTopology} is 2 or 3. The end points of shared boundaries are always kept, and are not considered in the fraction}
} 

\details{
The algorithms for \code{preserveTopology} 2 and 3 are: 

\itemize{
 \item "visvalingam": Visvalingam-Whyatt. Repeatedly removes the node that forms the triangle with the smallest area with its two neighbors. \code{tolerance} is compared with 0.65 times the square root of that area. 
 \item "weighted": as "visvalingam", but sharp corners are removed sooner, which makes smoother boundaries. 
 \item "douglas": Douglas-Peucker. \code{tolerance} is the maximum distance between the original and the simplified boundary. That is also the algorithm that is used if \code{preserveTopology} is 0 or 1.
}

The same \code{tolerance} can thus give a different number of nodes for different algorithms. With lon/lat coordinates, distances and areas are computed on a sphere, and \code{tolerance} (in degrees) is the distance along the equator.

A boundary is only shared if it has the same nodes in both polygons. If that is not the case, use \code{\link{cleanGeom}} before you use \code{preserveTopology} 2 or 3; otherwise existing gaps and overlaps remain, and may get larger.

After simplification, nodes are put back where boundaries would otherwise cross.

Before version 1.9-70, the default was the same as \code{preserveTopology=1}.
}

\value{
SpatVector
}

\references{
The algorithms for \code{preserveTopology} 2 and 3 are from mapshaper by Matthew Bloch, \url{https://github.com/mbloch/mapshaper/}
}

\seealso{\code{\link{cleanGeom}}, \code{\link{densify}}, \code{\link{sharedPaths}}, \code{\link{gaps}}, \code{\link{is.valid}}}


\examples{
f <- system.file("ex/lux.shp", package="terra")
v <- vect(f)

# no gaps or overlaps
m <- simplifyGeom(v, .02)
plot(m, lwd=5, border="light gray")
nrow(gaps(m))

# simplify each polygon separately
w <- simplifyGeom(v, .02, preserveTopology=1, makeValid=FALSE)
e <- erase(w)
g <- gaps(e)
plot(e, lwd=5, border="light gray")
polys(g, col="red", border="red")

# keep 5 percent of the nodes
k <- simplifyGeom(v, fraction=0.05)
nrow(crds(v))
nrow(crds(k))

# for polygons with boundaries that do not match, first use cleanGeom
x <- simplifyGeom(cleanGeom(w), .05)
}


\keyword{methods}
\keyword{spatial}

