// Copyright (c) 2018-2023  Robert J. Hijmans
//
// This file is part of the "spat" library.
//
// spat is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 2 of the License, or
// (at your option) any later version.
//
// spat is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with spat. If not, see <http://www.gnu.org/licenses/>.


// Topological cleaning and simplification. This file translates a SpatVector to and from the shared
// boundaries ("arcs") that are used by the code in mapshp.cpp, which does the work.
// The alternatives, with GEOS, are SpatVector::coverage_clean and SpatVector::simplify

#include <algorithm>
#include <cmath>
#include <exception>
#include <map>
#include <utility>

#include "spatVector.h"
#include "mapshp.h"


// Twice the area, positive if the ring is clockwise
static double ring_turn(const std::vector<double> &x, const std::vector<double> &y) {
	double a = 0;
	for (size_t i=1; i<x.size(); i++) {
		a += (x[i] - x[0]) * (y[i-1] - y[0]) - (x[i-1] - x[0]) * (y[i] - y[0]);
	}
	return a;
}


// The number of coordinates that can be used: all or, for an empty or missing geometry, none
static size_t check_coordinates(const std::vector<double> &x, const std::vector<double> &y) {
	size_t n = x.size();
	size_t bad = 0;
	for (size_t i=0; i<n; i++) {
		if (!(std::isfinite(x[i]) && std::isfinite(y[i]))) bad++;
	}
	if (bad == n) return 0;
	if (bad > 0) throw std::runtime_error("some coordinates are missing or not finite");
	return n;
}


// false if there is nothing to add
static bool add_line(mapshp::Dataset &d, mapshp::Shape &shape, const std::vector<double> &x, const std::vector<double> &y) {
	if (check_coordinates(x, y) < 2) return false;
	mapshp::Part part;
	part.arcs.push_back(d.arcs.appendPath(x, y));
	shape.parts.push_back(std::move(part));
	return true;
}


static bool add_ring(mapshp::Dataset &d, mapshp::Shape &shape, std::vector<double> x, std::vector<double> y, bool clockwise) {
	size_t n = check_coordinates(x, y);
	if (n == 0) return false;
	if ((x[0] != x[n-1]) || (y[0] != y[n-1])) {
		x.push_back(x[0]);
		y.push_back(y[0]);
	}
	if (x.size() < 4) return false;
	if ((ring_turn(x, y) > 0) != clockwise) {
		std::reverse(x.begin(), x.end());
		std::reverse(y.begin(), y.end());
	}
	mapshp::Part part;
	part.arcs.push_back(d.arcs.appendPath(x, y));
	shape.parts.push_back(std::move(part));
	return true;
}


static mapshp::Dataset vector_to_arcs(SpatVector &v, bool lonlat) {
	mapshp::Dataset d;
	d.arcs.setPlanar(!lonlat);
	mapshp::Layer layer;
	bool is_poly = v.type() == "polygons";
	layer.type = is_poly ? mapshp::GeometryType::Polygon : mapshp::GeometryType::Polyline;
	layer.shapes.reserve(v.size());
	for (SpatGeom &g : v.geoms) {
		mapshp::Shape shape;
		for (SpatPart &p : g.parts) {
			if (!is_poly) {
				add_line(d, shape, p.x, p.y);
				continue;
			}
			int start = shape.parts.size();
			if (!add_ring(d, shape, p.x, p.y, true)) continue;
			shape.groupStarts.push_back(start);
			for (SpatHole &h : p.holes) {
				add_ring(d, shape, h.x, h.y, false);
			}
		}
		shape.multi = shape.groupStarts.size() > 1;
		layer.shapes.push_back(std::move(shape));
	}
	d.layers.push_back(std::move(layer));
	if (!d.arcs.empty()) mapshp::buildTopology(d);
	return d;
}


static SpatGeom arcs_to_geom(const mapshp::ArcCollection &arcs, const mapshp::Shape &shape, SpatGeomType gtype) {
	SpatGeom g(gtype);
	SpatPart part;
	bool have_part = false;
	for (size_t i=0; i<shape.parts.size(); i++) {
		std::vector<double> x, y;
		bool first = true;
		for (int id : shape.parts[i].arcs) {
			arcs.appendPoints(id, x, y, !first, true);
			first = false;
		}
		if (gtype == lines) {
			if (x.size() > 1) g.addPart(SpatPart(x, y));
			continue;
		}
		bool shell = std::find(shape.groupStarts.begin(), shape.groupStarts.end(), (int)i) != shape.groupStarts.end();
		double turn = ring_turn(x, y);
		bool ok = (x.size() > 3) && (shell ? (turn > 0) : (turn < 0));
		if (shell) {
			if (have_part) g.addPart(part);
			have_part = ok;
			if (ok) part = SpatPart(x, y);
		} else if (ok && have_part) {
			part.addHole(x, y);
		}
	}
	if (have_part) g.addPart(part);
	return g;
}


// Set the output: "v" with new geometries, and without the rows for which nothing is left.
// Empty geometries in "v" are kept. If "v" has z coordinates, they should be in "g", or they are dropped,
// with a warning, if keep_z is false. Returns the number of rows that were removed
static size_t replace_geoms(SpatVector &v, const std::vector<SpatGeom> &g, SpatVector &out, bool keep_z) {
	std::vector<bool> na = v.naGeoms();
	std::vector<size_t> rows;
	size_t n = v.size();
	rows.reserve(n);
	out.reserve(n);
	for (size_t i=0; i<n; i++) {
		if (na[i] || v.geoms[i].parts.empty()) {
			out.addGeom(v.geoms[i]);
		} else if (!g[i].parts.empty()) {
			out.addGeom(g[i]);
		} else {
			continue;
		}
		rows.push_back(i);
	}
	if (rows.size() < n) {
		out.df = v.df.subset_rows(rows);
	} else {
		out.df = v.df;
	}
	out.srs = v.srs;
	if (!keep_z && v.has_z()) {
		for (SpatGeom &geom : out.geoms) {
			for (SpatPart &p : geom.parts) {
				p.z.clear();
				for (SpatHole &h : p.holes) h.z.clear();
			}
		}
		out.addWarning("the z coordinates were dropped");
	}
	return n - rows.size();
}


// Simplification only removes nodes, so that the z coordinates can be found in the original geometry
static void copy_z(const SpatGeom &from, SpatGeom &to) {
	std::map<std::pair<double, double>, double> zxy;
	auto add = [&](const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z) {
		if (z.size() != x.size()) return;
		for (size_t i=0; i<x.size(); i++) zxy[{x[i], y[i]}] = z[i];
	};
	for (const SpatPart &p : from.parts) {
		add(p.x, p.y, p.z);
		for (const SpatHole &h : p.holes) add(h.x, h.y, h.z);
	}
	if (zxy.empty()) return;
	auto get = [&](const std::vector<double> &x, const std::vector<double> &y, std::vector<double> &z) {
		z.resize(x.size());
		for (size_t i=0; i<x.size(); i++) {
			auto it = zxy.find({x[i], y[i]});
			z[i] = (it == zxy.end()) ? NAN : it->second;
		}
	};
	for (SpatPart &p : to.parts) {
		get(p.x, p.y, p.z);
		for (SpatHole &h : p.holes) get(h.x, h.y, h.z);
	}
}


static std::vector<SpatGeom> mapshp_clean(SpatVector &v, bool lonlat, double snap, double gap, const std::string &overlap, bool outer) {

	mapshp::CleanOptions opt;
	opt.allowEmpty = true; // the shapes must match the rows of the attributes
	if (overlap == "largest") {
		opt.overlapRule = mapshp::CleanOptions::OverlapRule::MaxArea;
	} else if (overlap == "smallest") {
		opt.overlapRule = mapshp::CleanOptions::OverlapRule::MinArea;
	} else if (overlap == "first") {
		opt.overlapRule = mapshp::CleanOptions::OverlapRule::MinId;
	} else if (overlap == "last") {
		opt.overlapRule = mapshp::CleanOptions::OverlapRule::MaxId;
	} else {
		throw std::runtime_error("overlap='" + overlap + "' is not available for method='mapshaper'");
	}
	if (snap > 0) {
		opt.hasSnapInterval = true;
		opt.snapInterval = snap;
	}
	if (gap >= 0) {
		opt.hasGapWidth = true;
		opt.gapWidth = gap;
	}
	opt.closeOuterGaps = outer && (gap != 0);

	mapshp::Dataset d = vector_to_arcs(v, lonlat);
	if (!d.arcs.empty()) mapshp::cleanDataset(d, opt);
	std::vector<SpatGeom> out;
	out.reserve(v.size());
	for (const mapshp::Shape &shape : d.layers[0].shapes) {
		out.push_back(arcs_to_geom(d.arcs, shape, polygons));
	}
	return out;
}


// snap is in the units of the coordinates; gap is in m for lon/lat. Negative values are used for "not set"
SpatVector SpatVector::clean(double snap, double gap, std::string overlap, bool outer, std::string method) {

	if (empty()) return *this;
	SpatVector out;
	if (type() != "polygons") {
		out.setError("not polygons");
		return out;
	}

	bool lonlat = is_lonlat();
	// both methods want the units of the coordinates, also if these are degrees
	const double unit = lonlat ? mapshp::geom::degreesToMeters(1) : 1;
	if (gap > 0) gap /= unit;

	try {
		SpatVector v = fix_polygons();
		std::vector<SpatGeom> g;
		if (method == "geos") {
			if (gap < 0) {
				// the same estimate for both methods
				mapshp::Dataset d = vector_to_arcs(v, lonlat);
				gap = d.arcs.empty() ? 0 : mapshp::defaultGapWidth(d.layers[0], d.arcs) / unit;
			}
			g = v.coverage_clean(snap, gap, overlap);
		} else {
			g = mapshp_clean(v, lonlat, snap, gap, overlap, outer);
		}
		if (v.hasError()) {
			out.setError(v.getError());
			return out;
		}

		size_t lost = replace_geoms(*this, g, out, false);
		if (lost > 0) {
			out.addWarning(std::to_string(lost) + (lost == 1 ? " geometry was" : " geometries were") + " removed because nothing was left after cleaning");
		}
	} catch (const std::exception &e) {
		SpatVector bad;
		bad.setError(e.what());
		return bad;
	}
	return out;
}


// Simplify boundaries that are shared by geometries only once, so that they remain the same.
// tolerance is in the units of the coordinates. It is not used if fraction, the part of the
// nodes to keep, is not negative
SpatVector SpatVector::simplify_shared(double tolerance, double fraction, std::string algorithm, bool keep) {

	if (empty()) return *this;
	SpatVector out;
	std::string gtype = type();
	if ((gtype != "polygons") && (gtype != "lines")) {
		out.setError("the geometries must be lines or polygons");
		return out;
	}

	mapshp::SimplifyOptions opt;
	if (algorithm == "weighted") {
		opt.method = mapshp::SimplifyOptions::Method::WeightedVisvalingam;
	} else if (algorithm == "visvalingam") {
		opt.method = mapshp::SimplifyOptions::Method::Visvalingam;
	} else if (algorithm == "douglas") {
		opt.method = mapshp::SimplifyOptions::Method::DouglasPeucker;
	} else {
		out.setError("invalid algorithm");
		return out;
	}
	opt.keepShapes = keep;
	bool lonlat = is_lonlat();
	if (fraction >= 0) {
		opt.hasPercentage = true;
		opt.percentage = std::min(fraction, 1.0);
	} else {
		opt.hasInterval = true;
		// mapshp wants m for lon/lat
		opt.interval = lonlat ? mapshp::geom::degreesToMeters(tolerance) : tolerance;
	}

	try {
		mapshp::Dataset d = vector_to_arcs(*this, lonlat);
		if (!d.arcs.empty()) mapshp::simplifyDataset(d, opt);
		std::vector<SpatGeom> g;
		g.reserve(size());
		SpatGeomType gt = (gtype == "lines") ? lines : polygons;
		for (const mapshp::Shape &shape : d.layers[0].shapes) {
			g.push_back(arcs_to_geom(d.arcs, shape, gt));
		}
		if (has_z()) {
			for (size_t i=0; i<g.size(); i++) copy_z(geoms[i], g[i]);
		}
		size_t lost = replace_geoms(*this, g, out, true);
		if (keep && (lost > 0)) {
			out.addWarning(std::to_string(lost) + (lost == 1 ? " geometry was" : " geometries were") + " removed because nothing was left after simplification");
		}
	} catch (const std::exception &e) {
		SpatVector bad;
		bad.setError(e.what());
		return bad;
	}
	return out;
}
