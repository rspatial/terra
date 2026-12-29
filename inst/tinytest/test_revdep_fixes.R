
#######################################################################
# Regressions reported via reverse-dependency checks (terra 1.9-22):
#   - SiMRiv / raptr : as(sf, "SpatVector") -> "non-conformable arrays"
#                      because the FULL-polygon 2x2 detection compared
#                      values before checking dimensions.
#   - mapmisc        : terra::project(SpatVector, ...) raised a hard
#                      error when all points became unprojectable
#                      (e.g. projecting the poles into a tilted-
#                      perspective view); should be a warning so that
#                      callers using suppressWarnings() can recover.
#######################################################################

# ------------------------------------------------------------------ #
# Fix 1: as(sf, "SpatVector") on an ordinary polygon must not error  #
#        with "non-conformable arrays"                                #
# ------------------------------------------------------------------ #
if (requireNamespace("sf", quietly = TRUE)) {

	# A polygon whose first ring has > 2 vertices: this is the case
	# that triggered the old "non-conformable arrays" error.
	pol <- sf::st_polygon(list(rbind(
		c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)
	)))
	sfdf <- sf::st_sf(geometry = sf::st_sfc(pol, crs = 4326),
	                  id = 1L)

	v <- methods::as(sfdf, "SpatVector")
	expect_inherits(v, "SpatVector")
	expect_equal(nrow(v), 1L)
	expect_equal(geomtype(v), "polygons")

	# A second sanity check: also works inside rasterize()
	r <- rast(extent = ext(0, 1, 0, 1), nrows = 4, ncols = 4)
	rr <- rasterize(sfdf, r, field = "id")
	expect_inherits(rr, "SpatRaster")

	# ------------------------------------------------------------ #
	# sf encodes the FULL polygon (whole sphere) as a 2x2 matrix.   #
	# All three coercion paths -- sf, sfc, sfg -- must detect this  #
	# and return a global polygon (not error or compare values      #
	# blindly).                                                     #
	# ------------------------------------------------------------ #
	# Not all versions of sf (and the libraries it uses) can read this geometry
	g_sfc <- try(sf::st_as_sfc("POLYGON FULL", crs = "EPSG:4326"), silent=TRUE)
	if (!inherits(g_sfc, "try-error")) {

	# user-reported reproducer: vect(<sfc POLYGON FULL>)
	v_sfc <- vect(g_sfc)
	expect_inherits(v_sfc, "SpatVector")
	expect_equal(nrow(v_sfc), 1L)
	expect_equal(geomtype(v_sfc), "polygons")
	expect_equal(unname(as.vector(ext(v_sfc))), c(-180, 180, -90, 90))

	# wrapped in an sf data frame
	sf_full <- sf::st_sf(geometry = g_sfc, id = 1L)
	v_sf <- vect(sf_full)
	expect_inherits(v_sf, "SpatVector")
	expect_equal(nrow(v_sf), 1L)
	expect_equal(unname(as.vector(ext(v_sf))), c(-180, 180, -90, 90))

	# bare sfg (XY POLYGON)
	v_sfg <- vect(g_sfc[[1]])
	expect_inherits(v_sfg, "SpatVector")
	expect_equal(nrow(v_sfg), 1L)
	expect_equal(unname(as.vector(ext(v_sfg))), c(-180, 180, -90, 90))
	}
}


# ------------------------------------------------------------------ #
# Fix 2: project() must not hard-error when all output coordinates   #
#        are unprojectable; emit a warning instead.                  #
# ------------------------------------------------------------------ #

# A tilted-perspective projection centered far from the poles
# is a setup that will produce NaN for the polar points.
tpers <- "+proj=tpers +h=2000000 +tilt=-15 +lat_0=15 +lon_0=130 +datum=WGS84"
poles <- vect(cbind(c(0, 0), c(90, -90)), crs = "EPSG:4326")

# Old behaviour: error stopping execution.
# New behaviour: warning, project() still returns a SpatVector.
projected <- suppressWarnings(project(poles, tpers))
expect_inherits(projected, "SpatVector")
expect_equal(nrow(projected), 2L)

# When wrapped in withCallingHandlers we should see a warning, not error.
saw_warning <- FALSE
res <- withCallingHandlers(
	project(poles, tpers),
	warning = function(w) {
		saw_warning <<- TRUE
		invokeRestart("muffleWarning")
	}
)
expect_inherits(res, "SpatVector")
expect_true(saw_warning)


#######################################################################
# Regressions reported via reverse-dependency checks (terra 1.9-70)
#######################################################################

# IsoriX, biomod2, RStoolbox, rangr, wingen: wrap with a crs without an EPSG code
r <- rast(nrows=3, ncols=4, xmin=0, xmax=4, ymin=0, ymax=3, vals=1:12, names="it's")
crs(r) <- "+proj=laea +lat_0=50 +lon_0=6"
u <- unwrap(wrap(r))
expect_equal(values(u), values(r))
expect_equal(names(u), names(r))
expect_true(same.crs(u, r))
f <- tempfile(fileext=".rds")
saveRDS(r, f)
expect_equal(values(unwrap(readRDS(f))), values(r))

# rtrend: time in an aux.json file with Windows line endings
f <- tempfile(fileext=".tif")
writeRaster(rast(nrows=2, ncols=2, nlyrs=2, vals=1:8), f)
con <- file(paste0(f, ".aux.json"), "wb")
writeLines(c('{', '"time":["2001-01-01","2002-01-01"],', '"timestep":"days"', '}'), con, sep="\r\n")
close(con)
x <- rast(f)
expect_equal(timeInfo(x)$step, "days")
expect_equal(time(x), as.Date(c("2001-01-01", "2002-01-01")))

# The tests below are for temporary work-arounds. These can be removed when the packages are updated

# gecko: distance to a point without valid coordinates
r <- rast(nrows=5, ncols=5, xmin=0, xmax=5, ymin=0, ymax=5, crs="+proj=longlat")
p <- vect(data.frame(x=NA_real_, y=NA_real_), geom=c("x", "y"), crs="+proj=longlat")
expect_warning(d <- distance(r, p))
expect_true(all(is.na(values(d))))

# mapmisc: no coordinates for points that cannot be projected
p <- vect(cbind(c(130, 0), c(15, 90)), crs="+proj=longlat")
x <- suppressWarnings(project(p, tpers))
expect_equal(nrow(x), 2)
expect_equal(nrow(crds(x)), 1)

# rLakeHabitat: z values that are all zero are dropped, others are kept
p <- vect("POLYGON Z ((0 0 0, 1 0 0, 1 1 0, 0 0 0))", crs="EPSG:4326")
expect_equal(ncol(crds(project(p, "EPSG:3857"))), 2)
p <- vect("POLYGON Z ((0 0 1, 1 0 2, 1 1 3, 0 0 1))", crs="EPSG:4326")
expect_equal(ncol(crds(project(p, "EPSG:3857"))), 3)
