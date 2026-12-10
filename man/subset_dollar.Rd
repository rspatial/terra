\name{subset_dollar}

\alias{$}

\alias{$,SpatRaster-method}
\alias{$,SpatRasterDataset-method}
\alias{$,SpatVector-method}
\alias{$,SpatExtent-method}
\alias{$,SpatVectorCollection-method}

\title{Select a named component from a spatial object}

\description{
Select a single named component using \code{$}. For a \code{SpatRaster}, this extracts a layer; for a \code{SpatVector}, an attribute column; and for a \code{SpatExtent}, a coordinate.
}

\usage{
\S4method{$}{SpatRaster}(x, name)
\S4method{$}{SpatRasterDataset}(x, name)
\S4method{$}{SpatVector}(x, name)
\S4method{$}{SpatVectorCollection}(x, name)
\S4method{$}{SpatExtent}(x, name)
}

\arguments{
  \item{x}{SpatRaster, SpatVector or SpatExtent}
  \item{name}{character. If \code{x} is a SpatRaster: layer name. If \code{x} is a SpatVector: attribute (variable) name. If \code{x} is a SpatExtent: xmin, xmax, ymin or ymax}
}

\value{
If \code{x} is a \code{SpatRaster}: SpatRaster

If \code{x} is a \code{SpatVector}: attribute column

If \code{x} is a \code{SpatExtent}: numeric value
}


\seealso{\code{\link{subset}}, \code{\link{[}}, \code{\link{[[}}, \code{\link{extract}}}

\examples{
### SpatRaster
r <- rast(system.file("ex/logo.tif", package="terra"))
names(r)
r$red

### SpatVector
v <- vect(system.file("ex/lux.shp", package="terra"))
names(v)
v$NAME_1

### SpatExtent
e <- ext(c(0, 2.5, 0, 1.5))
e$xmin
e$xmax
}

\keyword{ spatial }
