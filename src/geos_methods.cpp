// Copyright (c) 2018-2026  Robert J. Hijmans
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


#include <algorithm>
#include <limits>
#include <map>
#include <set>
#include <numeric>
#include <functional>
#include <unordered_map>
#include <unordered_set>
#include <cmath>
#include <cstdint>
#include <utility>
#include <memory>
#include "lonlatTree.h"
#include "geos_spat.h"
#include "distance.h"
#include "recycle.h"
#include "NA.h"
#include "string_utils.h"
#include "spatNetwork.h"

void callbck(void *item, void *userdata) { // callback function for tree selection
	std::vector<size_t> *ret = (std::vector<size_t> *) userdata;
	ret->push_back(*((size_t *) item));
}

// For each x, the (sorted) index of the y with an extent that intersects with the extent of x
static std::vector<std::vector<size_t>> geos_candidates(const std::vector<GeomPtr> &x, const std::vector<GeomPtr> &y, GEOSContextHandle_t hGEOSCtxt) {
	std::vector<std::vector<size_t>> out(x.size());
	std::vector<size_t> items(y.size());
	TreePtr tree = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
	for (size_t i=0; i<y.size(); i++) {
		items[i] = i;
		if (!GEOSisEmpty_r(hGEOSCtxt, y[i].get())) {
			GEOSSTRtree_insert_r(hGEOSCtxt, tree.get(), y[i].get(), &(items[i]));
		}
	}
	for (size_t i=0; i<x.size(); i++) {
		if (!GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
			GEOSSTRtree_query_r(hGEOSCtxt, tree.get(), x[i].get(), callbck, &(out[i]));
			std::sort(out[i].begin(), out[i].end());
		}
	}
	return out;
}


// Geometries of the requested type, with the attributes of the geometries they were
// derived from. A geometry that has vanished (or that has become of another type, e.g.
// a polygon that has collapsed to a line) is removed, together with its attributes.
// "ids" has the row number in "df" for each geometry.
static SpatVector geoms_with_rows(std::vector<GeomPtr> &g, GEOSContextHandle_t hGEOSCtxt, const std::vector<long> &ids, SpatDataFrame &df, const std::string &gtype) {
	SpatVector out;
	if (!g.empty()) {
		SpatVectorCollection coll = coll_from_geos(g, hGEOSCtxt, ids, false, false);
		if (coll.hasError()) {
			out.setError(coll.getError());
			return out;
		}
		for (size_t i=0; i<coll.size(); i++) {
			SpatVector v = coll.get(i);
			if (gtype.empty() || (v.type() == gtype)) {
				std::vector<long> rows = v.df.iv[0];
				v.df = df.subset_rows(rows);
				return v;
			}
		}
	}
	std::vector<long> none;
	out.df = df.subset_rows(none);
	return out;
}


SpatVector SpatVector::allerretour() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	SpatVector out = vect_from_geos(g, hGEOSCtxt, type());
	return out;
}

SpatVectorCollection SpatVector::bienvenue() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	SpatVectorCollection out = coll_from_geos(g, hGEOSCtxt);
	return out;
}

/*
std::vector<std::string> SpatVector::wkt() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<std::string> out::crop
	out.reserve(g.size());
	char * wkt;
	for (size_t i = 0; i < g.size(); i++) {
		wkt = GEOSGeomToWKT_r(hGEOSCtxt, g[i].get());
		out.push_back(wkt);
	}
	return out;
}
*/

std::vector<std::string> SpatVector::wkt() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<std::string> out;
	out.reserve(g.size());
	GEOSWKTWriter* writer = GEOSWKTWriter_create_r(hGEOSCtxt);
	GEOSWKTWriter_setTrim_r(hGEOSCtxt, writer, 1);
	for (size_t i = 0; i < g.size(); i++) {
		char *wkt = GEOSWKTWriter_write_r(hGEOSCtxt, writer, g[i].get());
		if (wkt) {
			out.push_back(std::string(wkt));
			GEOSFree_r(hGEOSCtxt, wkt);
		} else {
			out.push_back(std::string());
		}
	}
	GEOSWKTWriter_destroy_r(hGEOSCtxt, writer);
	return out;
}



std::vector<std::string> SpatVector::wkb() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<std::string> out;
	out.reserve(g.size());
	GEOSWKBWriter* writer = GEOSWKBWriter_create_r(hGEOSCtxt);
#ifdef GEOS3100
	GEOSWKBWriter_setFlavor_r(hGEOSCtxt, writer, GEOS_WKB_ISO);
#endif
	if (has_z()) {
		GEOSWKBWriter_setOutputDimension_r(hGEOSCtxt, writer, 3);
	}
	size_t len=0;
	for (size_t i=0; i<g.size(); i++) {
		unsigned char *wkb = GEOSWKBWriter_write_r(hGEOSCtxt, writer, g[i].get(), &len);
		std::string s(reinterpret_cast<char const*>(wkb), len);
		out.push_back(s);
		GEOSFree_r(hGEOSCtxt, wkb);
	}
	GEOSWKBWriter_destroy_r(hGEOSCtxt, writer);
	return out;
}

std::vector<std::vector<unsigned char>> SpatVector::wkb_raw() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<std::vector<unsigned char>> out;
	out.reserve(g.size());
	GEOSWKBWriter* writer = GEOSWKBWriter_create_r(hGEOSCtxt);
#ifdef GEOS3100
	GEOSWKBWriter_setFlavor_r(hGEOSCtxt, writer, GEOS_WKB_ISO);
#endif
	if (has_z()) {
		GEOSWKBWriter_setOutputDimension_r(hGEOSCtxt, writer, 3);
	}
	size_t len = 0;
	for (size_t i = 0; i < g.size(); i++) {
		unsigned char *rawbuf = GEOSWKBWriter_write_r(hGEOSCtxt, writer, g[i].get(), &len);
		out.push_back(std::vector<unsigned char>(rawbuf, rawbuf+len));
		GEOSFree_r(hGEOSCtxt, rawbuf);
	}
	GEOSWKBWriter_destroy_r(hGEOSCtxt, writer);
	return out;
}	

std::vector<std::string> SpatVector::hex() {
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<std::string> out;
	out.reserve(g.size());
	GEOSWKBWriter* writer = GEOSWKBWriter_create_r(hGEOSCtxt);
#ifdef GEOS3100
	GEOSWKBWriter_setFlavor_r(hGEOSCtxt, writer, GEOS_WKB_ISO);
#endif
	if (has_z()) {
		GEOSWKBWriter_setOutputDimension_r(hGEOSCtxt, writer, 3);
	}
	size_t len = 0;
	for (size_t i = 0; i < g.size(); i++) {
		unsigned char *hex = GEOSWKBWriter_writeHEX_r(hGEOSCtxt, writer, g[i].get(), &len);
		std::string s( reinterpret_cast<char const*>(hex), len) ;
		out.push_back(s);
		GEOSFree_r(hGEOSCtxt, hex);
	}
	GEOSWKBWriter_destroy_r(hGEOSCtxt, writer);
	return out;
}


SpatVector SpatVector::from_hex(std::vector<std::string> x, std::string srs) {
	GEOSContextScope hGEOSCtxt;
	size_t n = x.size();
	std::vector<GeomPtr> p;
	p.resize(n);
	for (size_t i = 0; i < n; i++) {
		const char* cstr = x[i].c_str();
		size_t len = strlen(cstr);
		const unsigned char *hex = (const unsigned char *) cstr;
		GEOSGeometry* r = GEOSGeomFromHEX_buf_r(hGEOSCtxt, hex, len);
		p[i] = geos_ptr(r, hGEOSCtxt);
	}
	SpatVectorCollection coll = coll_from_geos(p, hGEOSCtxt);
	SpatVector out = coll.get(0);
	if (coll.size() > 1) {
		out.addWarning("not all geometries were transferred, use svc for a geometry collection");
	}
	out.setSRS(srs);
	return out;
}



SpatVectorCollection SpatVectorCollection::from_hex_col(std::vector<std::string> x, std::string srs) {
	GEOSContextScope hGEOSCtxt;
	size_t n = x.size();
	std::vector<GeomPtr> p;
	p.resize(n);
	for (size_t i = 0; i < n; i++) {
		const char* cstr = x[i].c_str();
		size_t len = strlen(cstr);
		const unsigned char *hex = (const unsigned char *) cstr;
		GEOSGeometry* r = GEOSGeomFromHEX_buf_r(hGEOSCtxt, hex, len);
		p[i] = geos_ptr(r, hGEOSCtxt);
	}
	SpatVectorCollection out = coll_from_geos(p, hGEOSCtxt);
	for (size_t i = 0; i < out.size(); i++) {
		out.v[i].setSRS(srs);
	}
	return out;
}



std::vector<bool> SpatVector::geos_isvalid() {
	GEOSContextScope hGEOSCtxt(true);
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<bool> out;
	out.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		char v = GEOSisValid_r(hGEOSCtxt, g[i].get());
		out.push_back(v);
	}
	return {out};
}

std::vector<std::string> SpatVector::geos_isvalid_msg() {
	GEOSContextScope hGEOSCtxt(true);
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<std::string> out;
	out.reserve(2 * g.size());
	for (size_t i = 0; i < g.size(); i++) {
		char v = GEOSisValid_r(hGEOSCtxt, g[i].get());
		std::string valid = {v};
		out.push_back(valid);
		if (!v) {
			char *r = GEOSisValidReason_r(hGEOSCtxt, g[i].get());
			std::string reason = r;
			free(r);
			out.push_back(reason);
		} else {
			out.push_back("");
		}
	}
	return {out};
}


SpatVector SpatVector::make_valid2() {

	SpatVector out;
#ifndef GEOS380
	out.setError("make_valid is not available for GEOS < 3.8");
#else
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);

	size_t n = size();
	std::vector<long> ids;
	ids.reserve(n);
	std::vector<GeomPtr> p;
	p.reserve(n);

	for (size_t i=0; i<n; i++) {
		GEOSGeometry* r = GEOSMakeValid_r(hGEOSCtxt, x[i].get());
		if (r != NULL) {
			if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
				p.push_back(geos_ptr(r, hGEOSCtxt));
				ids.push_back(i);
			} else {
				GEOSGeom_destroy_r(hGEOSCtxt, r);
			}
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, type());
	out.srs = srs;
#endif
	return out;
}


// Make invalid polygons valid. Unlike make_valid2, this keeps all rows, including empty geometries
SpatVector SpatVector::fix_polygons() {
	SpatVector out = *this;
#ifdef GEOS380
	GEOSContextScope hGEOSCtxt(true);
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<long> ids;
	std::vector<GeomPtr> p;
	for (size_t i=0; i<x.size(); i++) {
		if (GEOSisEmpty_r(hGEOSCtxt, x[i].get()) || (GEOSisValid_r(hGEOSCtxt, x[i].get()) == 1)) continue;
		GEOSGeometry* r = GEOSMakeValid_r(hGEOSCtxt, x[i].get());
		if (r != NULL) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
			ids.push_back(i);
		}
	}
	if (p.empty()) return out;
	SpatDataFrame rows;
	std::vector<long> id(size());
	std::iota(id.begin(), id.end(), 0);
	rows.add_column(id, "id");
	SpatVector v = geoms_with_rows(p, hGEOSCtxt, ids, rows, "polygons");
	if (v.hasError()) {
		out.setError(v.getError());
		return out;
	}
	if (v.size() > 0) {
		std::vector<long> r = v.df.as_long(0);
		for (size_t i=0; i<r.size(); i++) {
			out.geoms[r[i]] = v.geoms[i];
		}
		out.computeExtent();
	}
#endif
	return out;
}


// A geometry for each row; without parts if the input is empty or if nothing was left.
// The distances are in the units of the coordinates. snap < 0 uses the GEOS default
std::vector<SpatGeom> SpatVector::coverage_clean(double snap, double gap, std::string overlap) {
	std::vector<SpatGeom> out(size(), SpatGeom(polygons));
#ifndef GEOS3140
	setError("GEOS >= 3.14 is needed for method='geos'");
#else
	int merge;
	if (overlap == "largest") {
		merge = GEOS_MERGE_MAX_AREA;
	} else if (overlap == "smallest") {
		merge = GEOS_MERGE_MIN_AREA;
	} else if (overlap == "first") {
		merge = GEOS_MERGE_MIN_INDEX;
	} else if (overlap == "border") {
		merge = GEOS_MERGE_LONGEST_BORDER;
	} else {
		setError("overlap='" + overlap + "' is not available for method='geos'");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GEOSGeometry*> g;
	std::vector<long> rows;
	for (size_t i=0; i<x.size(); i++) {
		if (!GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
			g.push_back(x[i].release());
			rows.push_back(i);
		}
	}
	if (g.empty()) return out;
	// the collection owns the geometries
	GeomPtr input = geos_ptr(GEOSGeom_createCollection_r(hGEOSCtxt, GEOS_GEOMETRYCOLLECTION, g.data(), g.size()), hGEOSCtxt);

	std::unique_ptr<GEOSCoverageCleanParams, std::function<void(GEOSCoverageCleanParams*)>> par(
		GEOSCoverageCleanParams_create_r(hGEOSCtxt),
		std::bind(GEOSCoverageCleanParams_destroy_r, hGEOSCtxt.hctx, std::placeholders::_1));
	GEOSCoverageCleanParams_setOverlapMergeStrategy_r(hGEOSCtxt, par.get(), merge);
	GEOSCoverageCleanParams_setGapMaximumWidth_r(hGEOSCtxt, par.get(), gap);
	if (snap >= 0) {
		GEOSCoverageCleanParams_setSnappingDistance_r(hGEOSCtxt, par.get(), snap);
	}
	GEOSGeometry* r = GEOSCoverageCleanWithParams_r(hGEOSCtxt, input.get(), par.get());
	if (r == NULL) {
		setError("GEOS could not clean the polygons");
		return out;
	}
	GeomPtr result = geos_ptr(r, hGEOSCtxt);
	int n = GEOSGetNumGeometries_r(hGEOSCtxt, r);
	if (n != (int)rows.size()) {
		setError("GEOS returned an unexpected number of polygons");
		return out;
	}
	std::vector<GeomPtr> p;
	std::vector<long> ids;
	for (int i=0; i<n; i++) {
		const GEOSGeometry* gi = GEOSGetGeometryN_r(hGEOSCtxt, r, i);
		if (GEOSisEmpty_r(hGEOSCtxt, gi)) continue;
		p.push_back(geos_ptr(GEOSGeom_clone_r(hGEOSCtxt, gi), hGEOSCtxt));
		ids.push_back(rows[i]);
	}
	SpatDataFrame d;
	std::vector<long> id(size());
	std::iota(id.begin(), id.end(), 0);
	d.add_column(id, "id");
	SpatVector v = geoms_with_rows(p, hGEOSCtxt, ids, d, "polygons");
	if (v.hasError()) {
		setError(v.getError());
		return out;
	}
	if (v.size() > 0) {
		std::vector<long> row = v.df.as_long(0);
		for (size_t i=0; i<row.size(); i++) {
			out[row[i]] = v.geoms[i];
		}
	}
#endif
	return out;
}


/*
need to find the correct version required 
does not work with 3.4.2 (see #734)
#ifndef GEOS350
	out.setError("GEOS 3.5 required");
#else

SpatVector SpatVector::set_precision(double gridSize) {
	SpatVector out;
	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> p;
	p.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* r = GEOSGeom_setPrecision_r(hGEOSCtxt, g[i].get(), gridSize, 0);
		if (r == NULL) {
			out.setError("something bad happened");
			return out;
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, r);
		}
	}
	if (p.size() > 0) {
		SpatVectorCollection coll = coll_from_geos(p, hGEOSCtxt);
		out = coll.get(0);
		out.df = df;
	}
	out.srs = srs;
	return out;
}
*/


std::vector<std::vector<size_t>> SpatVector::index_2d(SpatVector v) {
	std::vector<std::vector<size_t>> out(2);
	size_t n = std::max(size(), v.size()) * 2;
	out[0].reserve(n);
	out[1].reserve(n);
	size_t k = 0;
	for (size_t i=0; i<size(); i++) {
		for (size_t j=0; j<size(); j++) {
			if (geoms[i].extent.intersects(v.geoms[j].extent)) {
				out[0].push_back(i);
				out[1].push_back(j);
				k++;
				if (k > n) {
					n += std::max(size(), v.size());
					out[0].reserve(n);
					out[1].reserve(n);
				}
			}
		}
	}
	return out;
}


std::vector<std::vector<size_t>> SpatVector::index_sparse(SpatVector v) {
	std::vector<std::vector<size_t>> out(v.size());
	for (size_t i=0; i<size(); i++) {
		for (size_t j=0; j<size(); j++) {
			if (geoms[i].extent.intersects(v.geoms[j].extent)) {
				out[i].push_back(j);
			}
		}
	}
	return out;
}



SpatVector SpatVector::crop(SpatExtent e, bool wrap) {

	SpatVector out;
	if ((e.xmin == e.xmax) || (e.ymin == e.ymax)) {
		return *this;	
	}


#ifndef GEOS350
	out.setError("GEOS 3.5 required for crop");
	return out;
#else
	if (is_lonlat() & wrap) {
		SpatVector first = crop(e, false);
		if ((extent.xmin > -180.001) && (extent.xmax < 180.001)) {
			if ((e.xmin < -180) && (e.xmax < 180)) {
				double xmn = e.xmin + 360;
				if (xmn > -180) {
					if (xmn < e.xmax) xmn = e.xmax;
					SpatExtent e2 = e;
					e2.xmax = 180;
					e2.xmin = xmn;
					SpatVector second = crop(e2, false);
					first = first.append(second, true);
				}
			} else if ((e.xmax > 180) && (e.xmin > -180)) {
				double xmx = -360 + e.xmax;
				if (xmx < 180) {
					if (xmx > e.xmin) xmx = e.xmin;
					SpatExtent e2 = e;
					e2.xmin = -180;
					e2.xmax = xmx;
					SpatVector second = crop(e2, false);
					first = first.append(second, true);
				}
			} 
		}
		return(first);						
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> p;
	p.reserve(g.size());
	std::vector<long> id;
	id.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* r = GEOSClipByRect_r(hGEOSCtxt, g[i].get(), e.xmin, e.ymin, e.xmax, e.ymax);
		if (r == NULL) {
			out.setError("something bad happened");
			return out;
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
			id.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, r);
		}
	}
	if (!p.empty()) {
		SpatVectorCollection coll = coll_from_geos(p, hGEOSCtxt, id);
		out = coll.get(0);
		out.df = df.subset_rows(out.df.iv[0]);
	}

	out.srs = srs;
	return out;
#endif
}




SpatVector SpatVector::make_nodes() {

	SpatVector out;
	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> p;
	p.reserve(g.size());
	std::vector<long> ids;
	ids.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* r = GEOSNode_r(hGEOSCtxt, g[i].get());
		if (r == NULL) {
			out.setError("something bad happened");
			return out;
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
			ids.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, r);
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, "");
	out.srs = srs;
	return out;
}




SpatVector SpatVector::boundary() {

	SpatVector out;
	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> p;
	p.reserve(g.size());
	std::vector<long> ids;
	ids.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* r = GEOSBoundary_r(hGEOSCtxt, g[i].get());
		if (r == NULL) {
			out.setError("something bad happened");
			return out;
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
			ids.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, r);
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, "");
	out.srs = srs;
	return out;
}


SpatVector SpatVector::normalize() {

	SpatVector out;
	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	for (size_t i = 0; i < g.size(); i++) {
		// in place, returns -1 if there is an exception
		if (GEOSNormalize_r(hGEOSCtxt, g[i].get()) == -1) {
			out.setError("cannot normalize");
			return out;
		}
	}
	out = vect_from_geos(g, hGEOSCtxt, type());
	out.df = df;
	out.srs = srs;
	return out;
}



SpatVector SpatVector::line_merge() {

	SpatVector out;
	if (type() != "lines") {
		out.setError("input must be lines");
		return out;
	}

	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> p;
	p.reserve(g.size());
	std::vector<long> ids;
	ids.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* r = GEOSLineMerge_r(hGEOSCtxt, g[i].get());
		if (r == NULL) {
			out.setError("something bad happened");
			return out;
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
			ids.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, r);
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, "");
	out.srs = srs;
	return out;
}



SpatVector SpatVector::simplify(double tolerance, bool preserveTopology) {
	SpatVector out;
	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> p;
	p.reserve(g.size());
	std::vector<long> ids;
	ids.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* r;
		if (preserveTopology) {
			r = GEOSTopologyPreserveSimplify_r(hGEOSCtxt, g[i].get(), tolerance);
		} else {
			r = GEOSSimplify_r(hGEOSCtxt, g[i].get(), tolerance);
		}
		if (r == NULL) {
			out.setError("something bad happened");
			return out;
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
			p.push_back(geos_ptr(r, hGEOSCtxt));
			ids.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, r);
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, type());
	out.srs = srs;
	return out;
}


SpatVector SpatVector::shared_paths(bool index) {

	if (type() == "polygons") {
		SpatVector x = as_lines();
		return x.shared_paths(index);
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);

	size_t s = size();
	std::vector<long> id1, id2;
	std::vector<GeomPtr> p;

	if (!index) {
		// calculate shared paths
		for (size_t i=0; i<(s-1); i++) {
			for (size_t j=(i+1); j<s; j++) {
				GEOSGeometry* r = GEOSSharedPaths_r(hGEOSCtxt, x[i].get(), x[j].get());
				if (r != NULL) {
					if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
						p.push_back(geos_ptr(r, hGEOSCtxt));
						id1.push_back(i+1);
						id2.push_back(j+1);
					} else {
						GEOSGeom_destroy_r(hGEOSCtxt, r);
					}
				}
			}
		}
	} else {
		// use spatial index
		std::vector<size_t> items(x.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < s; i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get()))
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), x[i].get(), &(items[i]));
		}
		for (size_t i = 0; i < s; i++) {
			// pre-select x's using tree:
			std::vector<size_t> tree_sel, sel;
			if (!GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
				GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
			}
			if (! tree_sel.empty()) {
				for (size_t j = 0; j < tree_sel.size(); j++) {
					if (tree_sel[j] > i) {
						GEOSGeometry* r = GEOSSharedPaths_r(hGEOSCtxt, x[i].get(), x[tree_sel[j]].get());
						if (r != NULL) {
							if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
								p.push_back(geos_ptr(r, hGEOSCtxt));
								id1.push_back(i+1);
								id2.push_back(tree_sel[j]+1);
							} else {
								GEOSGeom_destroy_r(hGEOSCtxt, r);
							}
						}
					}
				}
			}
		}
	}

	SpatVector out;
	if (!p.empty()) {
		SpatVectorCollection coll = coll_from_geos(p, hGEOSCtxt, std::vector<long>(), false, false);
		out = coll.get(0);
		out = out.line_merge();
	}
	out.srs = srs;
	out.df.add_column(id1, "id1");
	out.df.add_column(id2, "id2");
	return out;
}


SpatVector SpatVector::shared_paths(SpatVector x, bool index) {

	if (x.type() == "polygons") {
		x = x.as_lines();
	}
	if (type() == "polygons") {
		SpatVector v = as_lines();
		return v.shared_paths(x, index);
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> a = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> b = geos_geoms(&x, hGEOSCtxt);

	size_t sa = size();
	size_t sb = b.size();
	std::vector<long> id1, id2;
	std::vector<GeomPtr> p;

	if (!index) {
		for (size_t i=0; i<sa; i++) {
			for (size_t j=0; j<sb; j++) {
				GEOSGeometry* r = GEOSSharedPaths_r(hGEOSCtxt, a[i].get(), b[j].get());
				if (r != NULL) {
					if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
						p.push_back(geos_ptr(r, hGEOSCtxt));
						id1.push_back(i+1);
						id2.push_back(j+1);
					} else {
						GEOSGeom_destroy_r(hGEOSCtxt, r);
					}
				}
			}
		}
	} else {
		// use spatial index
		std::vector<size_t> items(x.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < sb; i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, b[i].get()))
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), b[i].get(), &(items[i]));
		}
		for (size_t i = 0; i < sa; i++) {
			// pre-select x's using tree:
			std::vector<size_t> tree_sel, sel;
			if (!GEOSisEmpty_r(hGEOSCtxt, a[i].get())) {
				GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), a[i].get(), callbck, &tree_sel);
			}
			if (! tree_sel.empty()) {
				for (size_t j = 0; j < tree_sel.size(); j++) {
					GEOSGeometry* r = GEOSSharedPaths_r(hGEOSCtxt, a[i].get(), b[tree_sel[j]].get());
					if (r != NULL) {
						if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
							p.push_back(geos_ptr(r, hGEOSCtxt));
							id1.push_back(i+1);
							id2.push_back(tree_sel[j]+1);
						} else {
							GEOSGeom_destroy_r(hGEOSCtxt, r);
						}
					}
				}
			}
		}
	}

	SpatVector out;
	if (!p.empty()) {
		SpatVectorCollection coll = coll_from_geos(p, hGEOSCtxt, std::vector<long>(), false, false);
		out = coll.get(0);
		out = out.line_merge();
	}
	out.srs = srs;
	out.df.add_column(id1, "id1");
	out.df.add_column(id2, "id2");
	return out;
}


#ifndef GEOS370
bool find_segments(GEOSContextHandle_t hGEOSCtxt, std::vector<double> &x, std::vector<double> &y, std::vector<double> &cx, std::vector<double> &cy, std::vector<size_t> &si, std::vector<double> &sx, std::vector<double> &sy) {
	return false;
}	
#else
bool find_segments(GEOSContextHandle_t hGEOSCtxt, std::vector<double> &x, std::vector<double> &y, std::vector<double> &cx, std::vector<double> &cy, std::vector<size_t> &si, std::vector<double> &sx, std::vector<double> &sy) {
	size_t n = x.size() - 1;
	size_t m = cx.size() - 1;
	double ix, iy;
	si.resize(0);
	sx.resize(0);
	sy.resize(0);
	for (size_t i=0; i<n; i++) {
		for (size_t j=0; j<m; j++) {
			if (GEOSSegmentIntersection_r(hGEOSCtxt, x[i], y[i], x[i+1], cy[j+1], cx[j], cy[j], cx[j+1], cy[j+1], &ix, &iy) == 1) {
				si.push_back(i);
				sx.push_back(ix);
				sy.push_back(iy);
			}
		}
	}
	return si.size() > 0;
}
#endif

static void get_line_ends(GEOSContextHandle_t hGEOSCtxt, const GEOSGeometry *g, std::set<std::pair<double, double>> &xy) {
	if ((g == NULL) || GEOSisEmpty_r(hGEOSCtxt, g)) return;
	int id = GEOSGeomTypeId_r(hGEOSCtxt, g);
	if ((id == GEOS_POINT) || (id == GEOS_LINESTRING) || (id == GEOS_LINEARRING)) {
		const GEOSCoordSequence *cs = GEOSGeom_getCoordSeq_r(hGEOSCtxt, g);
		unsigned int n = 0;
		if (!GEOSCoordSeq_getSize_r(hGEOSCtxt, cs, &n) || (n == 0)) return;
		for (unsigned int i : {0u, n-1}) {
			double x, y;
			GEOSCoordSeq_getX_r(hGEOSCtxt, cs, i, &x);
			GEOSCoordSeq_getY_r(hGEOSCtxt, cs, i, &y);
			xy.insert(std::make_pair(x, y));
		}
	} else {
		int n = GEOSGetNumGeometries_r(hGEOSCtxt, g);
		for (int i=0; i<n; i++) {
			get_line_ends(hGEOSCtxt, GEOSGetGeometryN_r(hGEOSCtxt, g, i), xy);
		}
	}
}


// Remove the parts of the lines that are shared with the lines in v, and split them where they meet v. 
// The difference alone is not sufficient, because GEOS >= 3.15 joins contiguous lines in overlay output.
SpatVector SpatVector::split_lines(SpatVector v) {

	SpatVector out;
	if ((type() != "lines") || (v.type() != "lines")) {
		out.setError("expected lines");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	v = v.aggregate(true);
	v = v.disaggregate(false);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	std::vector<std::vector<size_t>> cand = geos_candidates(x, y, hGEOSCtxt);

	std::vector<GeomPtr> result;
	std::vector<long> ids;
	std::vector<std::set<std::pair<double, double>>> nodes(x.size());

	for (size_t i = 0; i < x.size(); i++) {
		std::vector<GEOSGeometry*> parts;
		parts.reserve(cand[i].size());
		for (size_t j : cand[i]) {
			parts.push_back(GEOSGeom_clone_r(hGEOSCtxt, y[j].get()));
		}
		GeomPtr yy = geos_ptr(GEOSGeom_createCollection_r(hGEOSCtxt, GEOS_MULTILINESTRING, parts.data(), parts.size()), hGEOSCtxt);
		if (!yy) {
			out.setError("GEOS exception");
			return out;
		}
		GeomPtr dif = geos_ptr(GEOSDifference_r(hGEOSCtxt, x[i].get(), yy.get()), hGEOSCtxt);
		GeomPtr shared = geos_ptr(GEOSIntersection_r(hGEOSCtxt, x[i].get(), yy.get()), hGEOSCtxt);
		if ((!dif) || (!shared)) {
			out.setError("GEOS exception");
			return out;
		}
		if (GEOSisEmpty_r(hGEOSCtxt, dif.get())) continue;
		if (!GEOSisEmpty_r(hGEOSCtxt, shared.get())) {
			get_line_ends(hGEOSCtxt, shared.get(), nodes[i]);
			// for closed lines
			get_line_ends(hGEOSCtxt, x[i].get(), nodes[i]);
		}
		result.push_back(std::move(dif));
		ids.push_back(i);
	}

	if (result.empty()) {
		std::vector<long> none(1, -1);
		return subset_rows(none);
	}

	SpatVectorCollection coll = coll_from_geos(result, hGEOSCtxt, ids, true, false);
	out = coll.get(0);
	out.srs = srs;
	std::vector<long> rows = out.df.iv[0];
	out.df = df.subset_rows(rows);

	for (size_t i=0; i<out.geoms.size(); i++) {
		const std::set<std::pair<double, double>> &nds = nodes[rows[i]];
		if (nds.empty()) continue;
		SpatGeom g;
		g.gtype = lines;
		for (const SpatPart &p : out.geoms[i].parts) {
			size_t start = 0;
			size_t n = p.x.size();
			for (size_t j=1; j<n; j++) {
				if ((j == (n-1)) || (nds.count(std::make_pair(p.x[j], p.y[j])) > 0)) {
					g.addPart(SpatPart(std::vector<double>(p.x.begin()+start, p.x.begin()+j+1),
					                   std::vector<double>(p.y.begin()+start, p.y.begin()+j+1)));
					start = j;
				}
			}
		}
		out.geoms[i] = g;
	}
	return out;
}


/*
SpatVector SpatVector::split_polygons(SpatVector lns) {
		SpatGeom glns;
		glns.gtype = lines;
		glns.setPart(SpatPart(x, y), 0);
		std::vector<double> xln = {180, 180};
		std::vector<double> yln = {-91, 91};
		glns.setPart(SpatPart(xln, yln), 1);
		SpatVector v;
		v.addGeom(glns);
		v = v.line_merge();
		v = v.aggregate(false);
		v = v.polygonize();
		g = v.geoms[0];
*/



SpatVector polygonize_one(const GEOSGeometry* gi, GEOSContextHandle_t hGEOSCtxt) {

	size_t ngeoms = 1;
	std::vector<GeomPtr> p(1);
	SpatVector out;

	GEOSGeometry* r = GEOSPolygonize_r(hGEOSCtxt, &gi, ngeoms);
	if (r == NULL) {
		out.setError("something bad happened");
		return out;
	}
	if (GEOSisEmpty_r(hGEOSCtxt, r)) {
		GEOSGeom_destroy_r(hGEOSCtxt, r);
	} else {
		p[0] = geos_ptr(r, hGEOSCtxt);
		SpatVectorCollection coll = coll_from_geos(p, hGEOSCtxt);
		out = coll.get(0);
		out.aggregate(false);
	}
	return out;
}

SpatVector SpatVector::polygonize() {

	if (type() == "polygons") {
		return *this;
	}

	SpatVector out;
	if (type() == "points") {
		out.setError("cannot make polygons from points (make lines first)");
		return out;
	}

	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);

	const GEOSGeometry* gi = g[0].get();
	out = polygonize_one(gi, hGEOSCtxt);

	for (size_t i = 1; i < g.size(); i++) {
		const GEOSGeometry* gi = g[i].get();
		SpatVector onegeom = polygonize_one(gi, hGEOSCtxt);
		out.addGeom(onegeom.getGeom(0));
	}

	out.srs = srs;
	if (df.nrow() == out.size()) {
		out.df = df;
	}
	return out;
}


SpatVector SpatVector::snap(double tolerance) {

	size_t s = size();
	SpatVector out;
	if (s == 0) {
		return out;
	}

	tolerance = std::max(0.0, tolerance);
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);

	std::vector<long> ids;
	ids.reserve(s);

	std::vector<GeomPtr> p;
	p.reserve(s);

	for (size_t i=0; i<s; i++) {
		for (size_t j=(i+1); j<s; j++) {
			GEOSGeometry* r = GEOSSnap_r(hGEOSCtxt, x[i].get(), x[j].get(), tolerance);
			if (r != NULL) {
				x[i] = geos_ptr(r, hGEOSCtxt);
			}
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
			p.push_back(std::move(x[i]));
			ids.push_back(i);
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, type());
	out.srs = srs;
	return out;
}

SpatVector SpatVector::snapto(SpatVector y, double tolerance) {

	y = y.aggregate(false);
	size_t s = size();

	SpatVector out;
	if (s == 0) {
		return out;
	}

	tolerance = std::max(0.0, tolerance);
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> to = geos_geoms(&y, hGEOSCtxt);

	std::vector<long> ids;
	ids.reserve(s);

	std::vector<GeomPtr> p;
	p.reserve(s);

	GEOSGeometry* gto = to[0].get();
	for (size_t i=0; i<s; i++) {
		GEOSGeometry* r = GEOSSnap_r(hGEOSCtxt, x[i].get(), gto, tolerance);
		if (r != NULL) {
			if (!GEOSisEmpty_r(hGEOSCtxt, r)) {
				p.push_back(geos_ptr(r, hGEOSCtxt));
				ids.push_back(i);
			} else {
				GEOSGeom_destroy_r(hGEOSCtxt, r);
			}
		}
	}
	out = geoms_with_rows(p, hGEOSCtxt, ids, df, type());
	out.srs = srs;
	return out;
}


//GEOSPolygonizer_getCutEdges_r(GEOSContextHandle_t extHandle, const Geometry * const * g, unsigned int ngeoms)

//Geometry * GEOSPolygonize_full_r(GEOSContextHandle_t extHandle, const Geometry* g, Geometry** cuts, Geometry** dangles, Geometry** invalid)


SpatVector SpatVector::crop(SpatVector v) {

	SpatVector out;
	out.srs = srs;
	if (v.empty()) return *this;

	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
//	if ((type() != "polygons") & (type() != "mutlipolygons")) {
	if ((v.type() != "polygons")) {
		v = v.hull("convex");
	} else if (v.nrow() > 1) {
		v = v.aggregate(false);
	}

//	return intersect(v, false);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	std::vector<GeomPtr> result;
	std::vector<long> ids;
	size_t nx = size();
	ids.reserve(nx);

	for (size_t i = 0; i < nx; i++) {
		GEOSGeometry* geom = GEOSIntersection_r(hGEOSCtxt, x[i].get(), y[0].get());
		if (geom == NULL) {
			out.setError("GEOS exception");
			result.clear();
			y.clear();
			x.clear();
			return(out);
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, geom)) {
			result.push_back(geos_ptr(geom, hGEOSCtxt));
			ids.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, geom);
		}
	}

	out = geoms_with_rows(result, hGEOSCtxt, ids, df, type());
	out.srs = srs;
	x.clear();
	y.clear();
	result.clear();
	return out;
}



SpatVector SpatVector::hull(std::string htype, std::string by, double param, bool allowHoles, bool tight) {

	SpatVector out;
	if (nrow() == 0) {
		out.srs = srs;
		return out;
	}

	std::vector<std::string> methods = {"convex", "rectangle", "circle", "concave_ratio", "concave_length"};
	if (std::find(methods.begin(), methods.end(), htype) == methods.end()) {
		out.setError("unknown hull type");
		return out;
	}

	// no aggregation, return with same attributes
	if (by == "_") {
		for (size_t i=0; i<size(); i++) {
			SpatVector x = subset_rows(i);
			x = x.hull(htype, "", param, allowHoles, tight);
			if (x.hasError()) {
				return x;
			}
			if (!x.geoms.empty() && (x.geoms[0].gtype == polygons)) {
				out.addGeom(x.geoms[0]);
			} else {
				SpatGeom g(polygons);
				out.addGeom(g);
			}
		}
		out.df = df;
		out.srs = srs;
		return out;
	}

	if (!by.empty()) {
		SpatVector tmp = aggregate(by, false);
		if (tmp.hasError()) {
			return tmp;
		}
		for (size_t i=0; i<tmp.size(); i++) {
			SpatVector x = tmp.subset_rows(i);
			x = x.hull(htype, "", param, allowHoles, tight);
			if (x.hasError()) {
				return x;
			}
			if (!x.geoms.empty() && (x.geoms[0].gtype == polygons)) {
				out.addGeom(x.geoms[0]);
			} else {
				SpatGeom g(polygons);
				out.addGeom(g);
			}
		}
		out.df = tmp.df;
		out.srs = srs;
		return out;
	}

	out.reserve(size());

/*
	if (is_lonlat()) {
		if ((extent.ymin > -85) && (extent.ymax < 85)) {
			SpatVector tmp = project("+proj=merc", false);
			tmp = tmp.hull(htype, "");
			tmp = tmp.project(srs.wkt, false);
			return tmp;
		}
	}
*/

	SpatVector a = aggregate(false);

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(&a, hGEOSCtxt);
	//std::string vt = type();
	GEOSGeometry* h;
	if (htype == "convex") {
		h = GEOSConvexHull_r(hGEOSCtxt, g[0].get());	
	} else if (htype == "circle") {
	#ifndef GEOS380
		out.setError("GEOS 3.8 required for bounding circle");
		return out;
	#else
		h = GEOSMinimumBoundingCircle_r(hGEOSCtxt, g[0].get(), NULL, NULL);
	#endif
	} else if (htype == "rectangle") {
	#ifndef GEOS361
		out.setError("GEOS 3.6.1 required for rotated rectangle");
		return out;
	#else
		h = GEOSMinimumRotatedRectangle_r(hGEOSCtxt, g[0].get());
	#endif
	} else if (htype == "concave_ratio") {
	#ifndef GEOS3110
		out.setError("GEOS 3.11 required for concave hull");
		return out;
	#else
		h = GEOSConcaveHull_r(hGEOSCtxt, g[0].get(), param, allowHoles);
	#endif
	} else if (htype == "concave_length") {
	#ifndef GEOS3110
		out.setError("GEOS 3.11 required for concave_length hull");
		return out;
	#else
		if (type() == "polygons") {
			h = GEOSConcaveHullOfPolygons_r(hGEOSCtxt, g[0].get(), param, tight, allowHoles);
		} else {
		#ifndef GEOS3120
				out.setError("GEOS 3.12 required for concave_length hull for points and lines");
				return out;
		#else 
				h = GEOSConcaveHullByLength_r(hGEOSCtxt, g[0].get(), param, allowHoles);
		#endif	
		}
	#endif
	} else {
		out.setError("unknown hull type");
		return out;
	}

	std::vector<GeomPtr> b(1);
	b[0] = geos_ptr(h, hGEOSCtxt);
	SpatVectorCollection coll = coll_from_geos(b, hGEOSCtxt);
	out = coll.get(0);
	out.srs = srs;
	return out;

}




SpatVector SpatVector::voronoi(SpatVector bnd, double tolerance, int onlyEdges) {
	SpatVector out;

	if (nrow() == 0) {
		out.addWarning("input SpatVector has no geometries");
		return out;
	}

#ifndef GEOS350
	out.setError("GEOS 3.5 required for voronoi");
	return out;
#else

	GEOSContextScope hGEOSCtxt;
	SpatVector a = aggregate(false);
	std::vector<GeomPtr> g = geos_geoms(&a, hGEOSCtxt);
	GEOSGeometry* v;
	if (bnd.empty()) {
		v = GEOSVoronoiDiagram_r(hGEOSCtxt, g[0].get(), NULL, tolerance, onlyEdges);
	} else {
		if (bnd.type() != "polygons") {
			out.setError("boundary must have a polygon geometry");
			return out;
		}
		std::vector<GeomPtr> ge = geos_geoms(&bnd, hGEOSCtxt);
		v = GEOSVoronoiDiagram_r(hGEOSCtxt, g[0].get(), ge[0].get(), tolerance, onlyEdges);
	}
	if (v == NULL) {
		out.setError("GEOS exception");
		return(out);
	}
	std::vector<GeomPtr> b(1);
	b[0] = geos_ptr(v, hGEOSCtxt);
	SpatVectorCollection coll = coll_from_geos(b, hGEOSCtxt);
	out = coll.get(0);
	out.srs = srs;
	if (!out.hasError()) {
		out = out.disaggregate(false);
		if (!bnd.empty()) {
			SpatDataFrame empty;
			bnd.df = empty;
			out = out.intersect(bnd, true);
		}
		if ((type() == "points") && (!onlyEdges)) {
			std::vector<int> atts = out.relateFirst(*this, "intersects");
			std::vector<size_t> a;
			a.reserve(atts.size());
			for (size_t i=0; i<atts.size(); i++) {
				if (atts[i] >=0) a.push_back(atts[i]);
			}
			if (a.size() == out.size()) {
				out.df = df.subset_rows(a);
			}
		}
	}
	return out;
#endif
}




SpatVector SpatVector::delaunay(double tolerance, int onlyEdges, bool constrained) {
	SpatVector out;
	if (nrow() == 0) {
		out.addWarning("input SpatVector has no geometries");
		return out;
	}

#ifndef GEOS350
	out.setError("GEOS 3.5 required for delaunay");
	return out;
#else 
	GEOSContextScope hGEOSCtxt;
	SpatVector a = aggregate(false);
	std::vector<GeomPtr> g = geos_geoms(&a, hGEOSCtxt);

	GEOSGeometry* v;

 #ifndef GEOS3100
	if (constrained) {
		out.setError("GEOS 3.10 required for constrained delaunay");
		return out;
	}
	v = GEOSDelaunayTriangulation_r(hGEOSCtxt, g[0].get(), tolerance, onlyEdges);
 #else 
	if (constrained) {
		v = GEOSConstrainedDelaunayTriangulation_r(hGEOSCtxt, g[0].get());
	} else {
		v = GEOSDelaunayTriangulation_r(hGEOSCtxt, g[0].get(), tolerance, onlyEdges);
	}	
 #endif
	if (v == NULL) {
		out.setError("GEOS exception");
		return(out);
	}
	std::vector<GeomPtr> b(1);
	b[0] = geos_ptr(v, hGEOSCtxt);
	SpatVectorCollection coll = coll_from_geos(b, hGEOSCtxt);
	out = coll.get(0);
	out.srs = srs;
	if (!out.hasError()) {
		out = out.disaggregate(false);
		// associate with attributes
	}
	return out;
#endif
}



SpatVector SpatVector::buffer(std::vector<double> d, unsigned quadsegs, std::string capstyle, std::string joinstyle, double mitrelimit, bool singlesided) {

//	quadsegs = std::min(quadsegs, (unsigned) 180);
	SpatVector out;
	if (srs.is_empty()) {
		out.addWarning("unknown CRS. Results may be wrong");
	} 
	if (d.empty()) {
		out.setError("no buffer distance provided");
		return out;
	} 

	bool islonlat = is_lonlat();
	if (d.size() == 1 && d[0] == 0) {
		islonlat = false; //faster
	}
	std::string vt = type();
	if (vt == "points" || vt == "lines") {
		for (size_t i=0; i<d.size(); i++) {
			if (d[i] <= 0) {
				out.setError("a negative buffer is only meaningful with polygons");
				return out;
			}
		}
	}
	recycle(d, size());
	if (islonlat) {
		return buffer_lonlat(vt, d, quadsegs);
	}

	GEOSContextScope hGEOSCtxt;

	GEOSBufferParams* bufparms = GEOSBufferParams_create_r(hGEOSCtxt);	
	GEOSBufferParams_setQuadrantSegments_r(hGEOSCtxt, bufparms, quadsegs);
	if (capstyle == "flat") {
		GEOSBufferParams_setEndCapStyle_r(hGEOSCtxt, bufparms, GEOSBUF_CAP_FLAT);
	} else if (capstyle == "square") { 
		GEOSBufferParams_setEndCapStyle_r(hGEOSCtxt, bufparms, GEOSBUF_CAP_SQUARE);
	} else {
		GEOSBufferParams_setEndCapStyle_r(hGEOSCtxt, bufparms, GEOSBUF_CAP_ROUND);
	}
	if (joinstyle == "mitre") {
		GEOSBufferParams_setJoinStyle_r(hGEOSCtxt, bufparms, GEOSBUF_JOIN_MITRE);
	} else if (joinstyle == "bevel") { 
		GEOSBufferParams_setJoinStyle_r(hGEOSCtxt, bufparms, GEOSBUF_JOIN_BEVEL);
	} else {
		GEOSBufferParams_setJoinStyle_r(hGEOSCtxt, bufparms, GEOSBUF_JOIN_ROUND);
	}
	if (!std::isnan(mitrelimit)) { 
		GEOSBufferParams_setMitreLimit_r(hGEOSCtxt, bufparms, mitrelimit);
	}
	if (singlesided) { 
		GEOSBufferParams_setSingleSided_r(hGEOSCtxt, bufparms, 1);
	} 

	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> b(size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* pt = GEOSBufferWithParams_r(hGEOSCtxt, g[i].get(), bufparms, d[i]);		
//		GEOSGeometry* pt = GEOSBuffer_r(hGEOSCtxt, g[i].get(), d[i], quadsegs);
		if (pt == NULL) {
			out.setError("GEOS exception");
			b.clear();
			g.clear();
			GEOSBufferParams_destroy_r(hGEOSCtxt, bufparms);
			return(out);
		}
		b[i] = geos_ptr(pt, hGEOSCtxt);
	}
	const std::vector<long> ids = std::vector<long>();
	SpatVectorCollection coll = coll_from_geos(b, hGEOSCtxt, ids, false);
	b.clear();
	g.clear();
	GEOSBufferParams_destroy_r(hGEOSCtxt, bufparms);
	out = coll.get(0);
	out.srs = srs;
	out.df = df;

// revdep problem with ShapePattern
	if (std::isnan(out.extent.xmin)) {
		SpatVector empty;
		empty.srs = srs;
		return empty;
	}

	return out;
}


// basic version of buffer, for debugging
SpatVector SpatVector::buffer2(std::vector<double> d, unsigned quadsegs) {

	SpatVector out;
	recycle(d, size());
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> b(size());
	for (size_t i = 0; i < g.size(); i++) {

//		Rcpp::Rcout << "buffer " << i;		
		GEOSGeometry* pt = GEOSBuffer_r(hGEOSCtxt, g[i].get(), d[i], (int) quadsegs);
//		Rcpp::Rcout << " done" << std::endl;

		if (pt == NULL) {
			out.setError("GEOS exception");
			return(out);
		}
		b[i] = geos_ptr(pt, hGEOSCtxt);
	}
	SpatVectorCollection coll = coll_from_geos(b, hGEOSCtxt);
	out = coll.get(0);
	out.srs = srs;
	out.df = df;
	return out;
}



SpatVector SpatVector::intersect(SpatVector v, bool values) {

	SpatVector out;
	out.srs = srs;

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	//v = v.aggregate(false);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	std::vector<GeomPtr> result;
//	size_t nx = size();
//	size_t ny = v.size();
	std::vector<size_t> idx, idy;

	std::vector<std::vector<double>> r = which_relate(v, "intersects", true);
	size_t n = r[0].size();
	idx.reserve(n);
	idy.reserve(n);
	for (size_t i=0; i<n; i++) {
		idx.push_back( r[0][i] );
		idy.push_back( r[1][i] );
	}
	r.resize(0);
	std::vector<long> ids;
	ids.reserve(n);


	if (type() == "points") {
//		idx = wr[0];
//		idy = wr[1];

/*		for (size_t j = 0; j < ny; j++) {
			PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, y[j].get()), hGEOSCtxt);
			for (size_t i = 0; i < nx; i++) {
				if (GEOSPreparedIntersects_r(hGEOSCtxt, pr.get(), x[i].get())) {
					idx.push_back(i);
					idy.push_back(j);
				}
			}
		}
*/
		out = subset_rows(idx);

	} else {

		//long k = 0;
		for (size_t i = 0; i < n; i++) {
			GEOSGeometry* geom = GEOSIntersection_r(hGEOSCtxt, x[idx[i]].get(), y[idy[i]].get());
			if (geom == NULL) {
				out.setError("GEOS exception");
				result.clear();
				y.clear();
				x.clear();
				return(out);
			}
			if (!GEOSisEmpty_r(hGEOSCtxt, geom)) {
				result.push_back(geos_ptr(geom, hGEOSCtxt));
				//idx.push_back(i);
				//idy.push_back(j);
				ids.push_back(i);
				//k++;
			} else {
				GEOSGeom_destroy_r(hGEOSCtxt, geom);
			}
		}

	//SpatVectorCollection coll = coll_from_geos(result, hGEOSCtxt);
		if (!result.empty()) {
			SpatVectorCollection coll = coll_from_geos(result, hGEOSCtxt, ids, false, false);
			out = coll.get(0);
			out.srs = srs;
		}
	}
	x.clear();
	y.clear();
	result.clear();

	if (!srs.is_same(v.srs, true)) {
		out.addWarning("different crs");
	}

	if ((type() == "polygons") && (v.type() == "polygons") && (out.type() != "polygons")) {
		// intersection is point or line, return empty
		out = SpatVector();
		out.addWarning("no intersection");
		out.srs = srs;
	}

	SpatDataFrame df1, df2;
	n = out.nrow();
	if (values) {
		if (n < idx.size()) {
			std::vector<size_t> idx2, idy2;
			idx2.reserve(n);
			idy2.reserve(n);
			for (size_t i=0; i<n; i++) {
				idx2.push_back( idx[ out.df.iv[0][i] ]);
				idy2.push_back( idy[ out.df.iv[0][i] ]);
			}
			df1 = df.subset_rows(idx2);
			df2 = v.df.subset_rows(idy2);
		} else {
			df1 = df.subset_rows(idx);
			df2 = v.df.subset_rows(idy);
		}
		if (!df1.cbind(df2)) {
			out.addWarning("could not combine attributes");
		}
	} else {
		if (n < idx.size()) {
			std::vector<size_t> idx2;
			idx2.reserve(n);
			for (size_t i=0; i<n; i++) {
				idx2.push_back( idx[ out.df.iv[0][i] ]);
			}
			df1 = df.subset_rows(idx2);
		} else {
			df1 = df.subset_rows(idx);
		}
	}
	std::vector<std::string> nms = df1.get_names();
	make_unique_names(nms);
	df1.set_names(nms);	
	out.df = df1;
	return out;
}




std::function<char(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *)> getRelateFun(const std::string rel) {
	std::function<char(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *)> rfun;
	if (rel == "equals") {
		rfun = GEOSEquals_r;
//	} else if (rel == "equalidentical") {
//		rfun = GEOSEqualsIdentical_r;
	} else if (rel == "intersects") {
		rfun = GEOSIntersects_r;
	} else if (rel == "disjoint") {
		rfun = GEOSDisjoint_r;
	} else if (rel == "touches") {
		rfun = GEOSTouches_r;
	} else if (rel == "crosses") {
		rfun = GEOSCrosses_r;
	} else if (rel == "within") {
		rfun = GEOSWithin_r;
	} else if (rel == "contains") {
		rfun = GEOSContains_r;
//	} else if (rel == "containsproperly") {
//		rfun = GEOSContainsProperly_r;
	} else if (rel == "overlaps") {
		rfun = GEOSOverlaps_r;
	} else if (rel == "covers") {
		rfun = GEOSCovers_r;
	} else if (rel == "coveredby") {
		rfun = GEOSCoveredBy_r;
	}
	return rfun;
}


std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> getPrepRelateFun(const std::string rel) {
	std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> rfun;
	if (rel == "intersects") {
		rfun = GEOSPreparedIntersects_r;
	} else if (rel == "disjoint") {
		rfun = GEOSPreparedDisjoint_r;
	} else if (rel == "touches") {
		rfun = GEOSPreparedTouches_r;
	} else if (rel == "crosses") {
		rfun = GEOSPreparedCrosses_r;
	} else if (rel == "within") {
		rfun = GEOSPreparedWithin_r;
	} else if (rel == "contains") {
		rfun = GEOSPreparedContains_r;
	} else if (rel == "containsproperly") {
		rfun = GEOSPreparedContainsProperly_r;
	} else if (rel == "overlaps") {
		rfun = GEOSPreparedOverlaps_r;
	} else if (rel == "covers") {
		rfun = GEOSPreparedCovers_r;
	} else if (rel == "coveredby") {
		rfun = GEOSPreparedCoveredBy_r;
	}
	return rfun;
}


// Computes "x[i] relation y[j]" with prepared geometries.
// The x geometries are prepared, unless x has points and y has lines or polygons.
// Preparing a point does not help, so in that case the y geometries are prepared
// (once, when first needed), and the inverse relation is used.
class PreparedRelate {
	public:
		PreparedRelate(const std::vector<GeomPtr> &_x, const std::vector<GeomPtr> &_y, bool _swap, const std::string &relation, GEOSContextHandle_t ctx) : x(_x), y(_y), swap(_swap), hGEOSCtxt(ctx) {
			if (swap) {
				std::string rel = relation;
				if (relation == "within") {
					rel = "contains";
				} else if (relation == "contains") {
					rel = "within";
				} else if (relation == "coveredby") {
					rel = "covers";
				} else if (relation == "covers") {
					rel = "coveredby";
				} // the other relations are symmetrical
				relFun = getPrepRelateFun(rel);
				py.resize(y.size());
			} else {
				relFun = getPrepRelateFun(relation);
			}
		}
		char operator()(size_t i, size_t j) {
			if (swap) {
				if (!py[j]) {
					py[j] = geos_ptr(GEOSPrepare_r(hGEOSCtxt, y[j].get()), hGEOSCtxt);
				}
				return relFun(hGEOSCtxt, py[j].get(), x[i].get());
			}
			if ((!px) || (xi != i)) {
				px = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
				xi = i;
			}
			return relFun(hGEOSCtxt, px.get(), y[j].get());
		}
	private:
		const std::vector<GeomPtr> &x;
		const std::vector<GeomPtr> &y;
		bool swap;
		GEOSContextHandle_t hGEOSCtxt;
		std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun;
		std::vector<PrepGeomPtr> py;
		PrepGeomPtr px;
		size_t xi = 0;
};


int getRel(std::string &relation) {
	int pattern = 1;
	std::string rel = relation;
	std::transform(rel.begin(), rel.end(), rel.begin(), ::tolower);
	std::vector<std::string> f {"rook", "queen", "intersects", "touches", "crosses", "overlaps", "within", "contains", "covers", "coveredby", "disjoint", "equals"}; // tbd: "equalsexact", "equals"
	if (std::find(f.begin(), f.end(), rel) == f.end()) {
		if (relation.size() != 9) {
			pattern = 2;
		} else {
			std::string r = relation;
			for (size_t i=0; i<9; i++) {
				if (!(r.at(i) == 'T' || r.at(i) == 'F' || r.at(i) == '0' || r.at(i) == '1' || r.at(i) == '2' || r.at(i) == '*')) {
					pattern = 2;
					break;
				}
			}
		}
	} else if (rel == "rook") {
		relation = "F***1****";
	} else if (rel == "queen") {
		relation = "F***T****";
	} else {
		pattern = 0;
		relation = rel;
	}
	return pattern;
}


std::vector<int> SpatVector::pointInPolygonPlanar(std::vector<double> &x, std::vector<double> &y) {

	std::vector<int> out;

#ifdef GEOS3120
	size_t ng = size();
	size_t np = x.size();
	out.reserve(np);
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);

	for (size_t i = 0; i < ng; i++) {
		PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, g[i].get()), hGEOSCtxt);
		for (size_t j = 0; j < np; j++) {
			out.push_back( GEOSPreparedIntersectsXY_r(hGEOSCtxt, pr.get(), x[j], y[j]));
		}
	}

# else 
	SpatVector pnts;
	pnts.srs = srs;
	pnts.setPointsGeometry(x, y);
	out = relate(pnts, "intersects", true, true);

# endif

	return out;
}

std::vector<int> SpatVector::relate(SpatVector v, std::string relation, bool prepared, bool index) {

	// this method is redundant with "which_relate")
	std::vector<int> out;
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}
	if ((relation == "FF*FF****") || (relation == "disjoint")) index = false;
	if (relation.substr(0, 5) == "equal") {
		prepared = false;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();

	out.reserve(nx * ny);

	if (!index) {
		out.reserve(nx*ny);
		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					out.push_back( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str()));
				}
			}
		} else if (prepared) {
			std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
			for (size_t i = 0; i < nx; i++) {
				PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
				for (size_t j = 0; j < ny; j++) {
					out.push_back( relFun(hGEOSCtxt, pr.get(), y[j].get()));
				}
			}
		} else {
			std::function<char(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *)> relFun = getRelateFun(relation);
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					out.push_back( relFun(hGEOSCtxt, x[i].get(), y[j].get()));
				}
			}
		}
	} else { // use spatial index
		out.resize(nx*ny);
		std::vector<size_t> items(y.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < y.size(); i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, y[i].get()))
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), y[i].get(), &(items[i]));
		}

		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				// pre-select y's using tree:
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				for (size_t j = 0; j < tree_sel.size(); j++) {
					if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[tree_sel[j]].get(), relation.c_str())) {
						out[i * ny + tree_sel[j]] = 1; //.push_back(tree_sel[j]);
					}
				}
			}
		} else if (prepared) {
			std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
			for (size_t i=0; i<nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				if (! tree_sel.empty()) {
					PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
					for (size_t j=0; j < tree_sel.size(); j++) {
						int r = relFun(hGEOSCtxt, pr.get(), y[tree_sel[j]].get());
						if (r == 2) {
							setError("an exception occurred");
							return out;
						}
						out[i*ny + tree_sel[j]] = r;
					}
				}
			}
		} else {
			std::function<char(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *)> relFun = getRelateFun(relation);
			for (size_t i=0; i<nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				if (! tree_sel.empty()) {
					for (size_t j=0; j < tree_sel.size(); j++) {
						int r = relFun(hGEOSCtxt, x[i].get(), y[tree_sel[j]].get());
						if (r == 2) {
							setError("an exception occurred");
							return out;
						}
						out[i * ny + tree_sel[j]] = r;
					}
				}
			}
		}
	}
	x.clear();
	y.clear();
	return out;
}


std::vector<std::vector<double>> SpatVector::which_relate(SpatVector v, std::string relation, bool narm) {

	bool index=true;
	if ((relation == "FF*FF****") || (relation == "disjoint")) index = false;

	std::vector<std::vector<double>> out(2);
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	out[0].reserve(nx * 1.5);
	out[1].reserve(nx * 1.5);


	if (relation.substr(0, 5) == "equal") {
		std::function<char(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *)> relFun = getRelateFun(relation);
		for (size_t i = 0; i < nx; i++) {
			bool none = !narm;
			for (size_t j = 0; j < ny; j++) {
				if ( relFun(hGEOSCtxt, x[i].get(), y[j].get())) {
					out[0].push_back(i);
					out[1].push_back(j);
					none = false;
				}
			}
			if (none) {
				out[0].push_back(i);
				out[1].push_back(NAN);
			}
		}
	} else if (!index) {
		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				bool none = !narm;
				for (size_t j = 0; j < ny; j++) {
					if ( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str())) {
						out[0].push_back(i);
						out[1].push_back(j);
						none = false;
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		} else {
			PreparedRelate relFun(x, y, (type() == "points") && (v.type() != "points"), relation, hGEOSCtxt);
			for (size_t i = 0; i < nx; i++) {
				bool none = !narm;
				for (size_t j = 0; j < ny; j++) {
					if (relFun(i, j)) {
						out[0].push_back(i);
						out[1].push_back(j);
						none = false;
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		} 
	} else {
		std::vector<size_t> items(y.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < y.size(); i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, y[i].get()))
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), y[i].get(), &(items[i]));
		}

		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				// pre-select y's using tree:
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				bool none = !narm;
				for (size_t j = 0; j < tree_sel.size(); j++) {
					if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[tree_sel[j]].get(), relation.c_str())) {
						out[0].push_back(i);
						out[1].push_back(tree_sel[j]);
						none = false;
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		} else {
			PreparedRelate relFun(x, y, (type() == "points") && (v.type() != "points"), relation, hGEOSCtxt);
			for (size_t i=0; i<nx; i++) {
				// pre-select y
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				bool none = !narm;
				if (! tree_sel.empty()) {
					for (size_t j=0; j < tree_sel.size(); j++) {
						if (relFun(i, tree_sel[j])) {
							out[0].push_back(i);
							out[1].push_back(tree_sel[j]);
							none = false;
						}
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		}
	}
	x.clear();
	y.clear();
	return out;
}



std::vector<std::vector<double>> SpatVector::which_relate(std::string relation, bool narm) {

	bool index=true;
	if ((relation == "FF*FF****") || (relation == "disjoint")) index = false;

	std::vector<std::vector<double>> out(2);
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	size_t nx = size();
	out[0].reserve(nx * 1.5);
	out[1].reserve(nx * 1.5);

	if (relation.substr(0, 5) == "equal") {
		std::function<char(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *)> relFun = getRelateFun(relation);
		for (size_t i = 0; i < nx; i++) {
			bool none = !narm;
			for (size_t j = 0; j < nx; j++) {
				if ( relFun(hGEOSCtxt, x[i].get(), x[j].get())) {
					out[0].push_back(i);
					out[1].push_back(j);
					none = false;
				}
			}
			if (none) {
				out[0].push_back(i);
				out[1].push_back(NAN);
			}
		}
	} else if (!index) {
		if (pattern == 1) {
			for (size_t i=0; i<nx; i++) {
				bool none = !narm;
				for (size_t j=0; j<nx; j++) {
					if ( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), x[j].get(), relation.c_str())) {
						out[0].push_back(i);
						out[1].push_back(j);
						none = false;
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		} else {
			std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
			for (size_t i = 0; i < nx; i++) {
				bool none = !narm;
				PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
				for (size_t j = 0; j < nx; j++) {
					if (relFun(hGEOSCtxt, pr.get(), x[j].get())) {
						out[0].push_back(i);
						out[1].push_back(j);
						none = false;
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		} 
	} else {
		std::vector<size_t> items(x.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < x.size(); i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), x[i].get(), &(items[i]));
			}
		}

		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				bool none = !narm;
				for (size_t j = 0; j < tree_sel.size(); j++) {
					if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), x[tree_sel[j]].get(), relation.c_str())) {
						out[0].push_back(i);
						out[1].push_back(tree_sel[j]);
						none = false;
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		} else {
			std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
			for (size_t i=0; i<nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				bool none = !narm;
				if (! tree_sel.empty()) {
					PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
					for (size_t j=0; j < tree_sel.size(); j++) {
						if (relFun(hGEOSCtxt, pr.get(), x[tree_sel[j]].get())) {
							out[0].push_back(i);
							out[1].push_back(tree_sel[j]);
							none = false;
						}
					}
				}
				if (none) {
					out[0].push_back(i);
					out[1].push_back(NAN);
				}
			}
		}
	}
	x.clear();
	return out;
}



std::vector<int> SpatVector::relate(std::string relation, bool symmetrical) {
	// this method is redundant with "which_relate")

	std::vector<int> out;
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);

	if (symmetrical) {
		size_t s = size();
		size_t n = ((s-1) * s)/2;
		out.reserve(n);
		if (pattern == 1) {
			for (size_t i=0; i<(s-1); i++) {
				for (size_t j=(i+1); j<s; j++) {
					out.push_back( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), x[j].get(), relation.c_str()));
				}
			}
		} else {
			std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
			for (size_t i=0; i<(s-1); i++) {
				PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
				for (size_t j=(i+1); j<s; j++) {
					out.push_back( relFun(hGEOSCtxt, pr.get(), x[j].get()));
				}
			}
		}
	} else {
		size_t nx = size();
		out.reserve(nx*nx);
		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < nx; j++) {
					out.push_back( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), x[j].get(), relation.c_str()));
				}
			}
		} else {
			std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
			for (size_t i = 0; i < nx; i++) {
				PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
				for (size_t j = 0; j < nx; j++) {
					out.push_back( relFun(hGEOSCtxt, pr.get(), x[j].get()));
				}
			}
		}
	}
	return out;
}


/*
std::vector<std::vector<double>> SpatVector::which_relate(SpatVector v, std::string relation) {

	std::vector<std::vector<double>> out(2);
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	out[0].reserve(nx * 1.5);
	out[1].reserve(nx * 1.5);
	if (pattern == 1) {
		for (size_t i=0; i<nx; i++) {
			bool none = true;
			for (size_t j=0; j<ny; j++) {
				if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str())) {
					out[0].push_back(i);
					out[1].push_back(j);
					none = false;
				}
			}
			if (none) {
				out[0].push_back(i);
				out[1].push_back(NAN);
			}
		}
	} else {
		std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
		for (size_t i=0; i<nx; i++) {
			PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
			bool none = true;
			for (size_t j=0; j<ny; j++) {
				if ( relFun(hGEOSCtxt, pr.get(), y[j].get())) {
					out[0].push_back(i);
					out[1].push_back(j);
					none = false;
				}
			}
			if (none) {
				out[0].push_back(i);
				out[1].push_back(NAN);
			}
		}
	}
	return out;
}
*/



/*
std::vector<int> SpatVector::relateFirst(SpatVector v, std::string relation) {

	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		std::vector<int> out;
		return out;
	}
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	std::vector<int> out(nx, -1);
	if (pattern == 1) {
		for (size_t i = 0; i < nx; i++) {
			for (size_t j = 0; j < ny; j++) {
				if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str())) {
					out[i] = j;
					break;
				}
			}
		}
	} else {
		std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);

		for (size_t i = 0; i < nx; i++) {
			PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
			for (size_t j = 0; j < ny; j++) {
				if (relFun(hGEOSCtxt, pr.get(), y[j].get())) {
					out[i] = j;
					break;
				}
			}
		}
	}
	return out;
}
*/


std::vector<int> SpatVector::relateFirst(SpatVector v, std::string relation) {

	bool index=true;
	if ((relation == "FF*FF****") || (relation == "disjoint")) index = false;

	std::vector<int> out;
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	out.resize(nx, -1);

	if (!index) {
		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					if ( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str())) {
						out[i] = j;
						continue;
					}
				}
			}
		} else {
			PreparedRelate relFun(x, y, (type() == "points") && (v.type() != "points"), relation, hGEOSCtxt);
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					if (relFun(i, j)) {
						out[i] = j;
						continue;
					}
				}
			}
		} 
	} else {
		std::vector<size_t> items(y.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < y.size(); i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, y[i].get()))
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), y[i].get(), &(items[i]));
		}

		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				for (size_t j = 0; j < tree_sel.size(); j++) {
					if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[tree_sel[j]].get(), relation.c_str())) {
						out[i] = tree_sel[j];
						continue;
					}
				}
			}
		} else {
			PreparedRelate relFun(x, y, (type() == "points") && (v.type() != "points"), relation, hGEOSCtxt);
			for (size_t i=0; i<nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				if (! tree_sel.empty()) {
					for (size_t j=0; j < tree_sel.size(); j++) {
						if (relFun(i, tree_sel[j])) {
							out[i] = tree_sel[j];
							continue;
						}
					}
				}
			}
		}
	}
	return out;
}


/*
std::vector<bool> SpatVector::is_related(SpatVector v, std::string relation) {

	std::vector<bool> out;
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	out.resize(nx, false);
	if (pattern == 1) {
		for (size_t i = 0; i < nx; i++) {
			for (size_t j = 0; j < ny; j++) {
				bool isrel = GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str());
				if (isrel) {
					out[i] = true;
					continue;
				}
			}
		}
	} else {
		std::function<char(GEOSContextHandle_t, const GEOSPreparedGeometry *, const GEOSGeometry *)> relFun = getPrepRelateFun(relation);
		for (size_t i = 0; i < nx; i++) {
			PrepGeomPtr pr = geos_ptr(GEOSPrepare_r(hGEOSCtxt, x[i].get()), hGEOSCtxt);
			for (size_t j = 0; j < ny; j++) {
				bool isrel = relFun(hGEOSCtxt, pr.get(), y[j].get());
				if (isrel) {
					out[i] = true;
					continue;
				}
			}
		}
	}

	return out;
}
*/



std::vector<bool> SpatVector::is_related(SpatVector v, std::string relation) {

	bool index=true;
	if ((relation == "FF*FF****") || (relation == "disjoint")) index = false;

	std::vector<bool> out;
	int pattern = getRel(relation);
	if (pattern == 2) {
		setError("'" + relation + "'" + " is not a valid relate name or pattern");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	out.resize(nx, false);

	if (!index) {
		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					if ( GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[j].get(), relation.c_str())) {
						out[i] = true;
						break;
					}
				}
			}
		} else {
			PreparedRelate relFun(x, y, (type() == "points") && (v.type() != "points"), relation, hGEOSCtxt);
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					if (relFun(i, j)) {
						out[i] = true;
						break;
					}
				}
			}
		} 
	} else {
		std::vector<size_t> items(y.size());
		TreePtr tree1 = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
		for (size_t i = 0; i < y.size(); i++) {
			items[i] = i;
			if (! GEOSisEmpty_r(hGEOSCtxt, y[i].get()))
				GEOSSTRtree_insert_r(hGEOSCtxt, tree1.get(), y[i].get(), &(items[i]));
		}

		if (pattern == 1) {
			for (size_t i = 0; i < nx; i++) {
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				for (size_t j = 0; j < tree_sel.size(); j++) {
					if (GEOSRelatePattern_r(hGEOSCtxt, x[i].get(), y[tree_sel[j]].get(), relation.c_str())) {
						out[i] = true;
						break;
					}
				}
			}
		} else {
			PreparedRelate relFun(x, y, (type() == "points") && (v.type() != "points"), relation, hGEOSCtxt);
			for (size_t i=0; i<nx; i++) {
				// pre-select y
				std::vector<size_t> tree_sel, sel;
				if (! GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
					GEOSSTRtree_query_r(hGEOSCtxt, tree1.get(), x[i].get(), callbck, &tree_sel);
				}
				if (! tree_sel.empty()) {
					for (size_t j=0; j < tree_sel.size(); j++) {
						if (relFun(i, tree_sel[j])) {
							out[i] = true;
							break;
						}
					}
				}
			}
		}
	}
	x.clear();
	y.clear();
	return out;
}


std::vector<size_t> SpatVector::equals_exact(SpatVector v, double tol) {
	std::vector<size_t> out;
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	out.reserve(nx*ny);
	for (size_t i = 0; i < nx; i++) {
		for (size_t j = 0; j < ny; j++) {
			out.push_back( GEOSEqualsExact_r(hGEOSCtxt, x[i].get(), y[j].get(), tol));
		}
	}
	return out;
}


std::vector<size_t> SpatVector::equals_exact(bool symmetrical, double tol) {
	std::vector<size_t> out;
	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);

	if (symmetrical) {
		size_t s = size();
		size_t n = ((s-1) * s)/2;
		out.reserve(n);
		for (size_t i=0; i<(s-1); i++) {
			for (size_t j=(i+1); j<s; j++) {
				out.push_back( GEOSEqualsExact_r(hGEOSCtxt, x[i].get(), x[j].get(), tol));
			}
		}
	} else {
		size_t nx = size();
		out.reserve(nx*nx);
		for (size_t i = 0; i < nx; i++) {
			for (size_t j = 0; j < nx; j++) {
				out.push_back( GEOSEqualsExact_r(hGEOSCtxt, x[i].get(), x[j].get(), tol));
			}
		}
	}
	return out;
}


SpatVector SpatVector::mask(SpatVector x, bool inverse) {
	std::vector<bool> b = is_related(x, "intersects");
	if (inverse) {
		for (size_t i=0; i<b.size(); i++) {
			b[i] = !b[i];
		}
	}
	std::vector<size_t> r;
	r.reserve(b.size());
	for (size_t i=0; i<b.size(); i++) {
		if (b[i]) r.push_back(i);
	}
	return subset_rows(r);
}


typedef int (* dist_fn)(GEOSContextHandle_t, const GEOSGeometry *, const GEOSGeometry *, double *);

bool get_dist_fun(dist_fn &f, std::string s) {
	if ((s == "Euclidean") || s.empty())
		f = GEOSDistance_r;
	else if (s == "Hausdorff")
		f = GEOSHausdorffDistance_r;
#ifdef GEOS380
	else if (s == "Frechet")
		f = GEOSFrechetDistance_r;
		// GEOSFrechetDistanceDensify_r
#endif
	else {
		return false;
	}
	return true;
}


std::vector<double> SpatVector::geos_distance(SpatVector v, bool parallel, std::string fun, double m) {

	std::vector<double> out;

	dist_fn distfun;
	if (!get_dist_fun(distfun, fun)) {
		setError("invalid distance function");
		return out;
	}

	size_t nx = size();
	size_t ny = v.size();

	GEOSContextScope hGEOSCtxt;

	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);

	double d;

	if (parallel) {
		bool nyone = false;
		if (nx != ny) {
			if (ny == 1) {
				nyone = true;
			} else if ((nx == 1) && (ny > 1)) {
				std::swap(x, y);
				std::swap(nx, ny);
				nyone = true;
			} else {
				setError("SpatVectors have different lengths");
				return out;
			}
		}
		if (nyone) {
			out.reserve(nx);
			for (size_t i = 0; i < nx; i++) {
				if ( distfun(hGEOSCtxt, x[i].get(), y[0].get(), &d)) {
					out.push_back(d);
				} else {
					out.push_back(NAN);
				}
			}
		} else {
			out.reserve(nx);
			for (size_t i = 0; i < nx; i++) {
				if ( distfun(hGEOSCtxt, x[i].get(), y[i].get(), &d)) {
					out.push_back(d);
				} else {
					out.push_back(NAN);
				}
			}
		}
	} else {
		out.reserve(nx*ny);
		for (size_t i = 0; i < nx; i++) {
			for (size_t j = 0; j < ny; j++) {
				if ( distfun(hGEOSCtxt, x[i].get(), y[j].get(), &d)) {
					out.push_back(d);
				} else {
					out.push_back(NAN);
				}
			}
		}
	}
	if (m != 1) {
		for (double &d : out) d *= m;
	}
	return out;
 }

std::vector<double> SpatVector::geos_distance(bool sequential, std::string fun, double m) {

	std::vector<double> out;
	dist_fn distfun;
	if (!get_dist_fun(distfun, fun)) {
		setError("invalid distance function");
		return out;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	size_t s = size();
	double d;
	if (sequential) {
		out.reserve(s);
		out.push_back(0);
		for (size_t i=0; i<(s-1); i++) {
			if ( distfun(hGEOSCtxt, x[i].get(), x[i+1].get(), &d)) {
				out.push_back(d);
			} else {
				out.push_back(NAN);
			}
		}
	} else {
		out.reserve((s-1) * s / 2);
		for (size_t i=0; i<(s-1); i++) {
			for (size_t j=(i+1); j<s; j++) {
				if ( distfun(hGEOSCtxt, x[i].get(), x[j].get(), &d)) {
					out.push_back(d);
				} else {
					out.push_back(NAN);
				}
			}
		}
	}
	if (s == 1) {
		out.push_back(0);
	}
	if (m != 1) {
		for (double &d : out) d *= m;
	}
	return out;
 }


SpatVector SpatVector::unite(SpatVector v) {

	SpatVector out;
	std::string gtp = type();
	if (gtp != v.type()) {
		out.setError("cannot unite different geom types");
		return out;
	}

	if (gtp != "polygons") {
		// should make records unique here. This is now done in R
		return append(v, true);
	}

	out = intersect(v, true);
	if (out.hasError()) {
		return out;
	}
	if (out.nrow() == 0) {
		return append(v, true);
	}

	if (gtp != out.type()) {
		SpatVector empty;
		out = empty;
	}
	SpatVector sdif = symdif(v);
	if (sdif.hasError()) {
		return sdif;
	}
	if ((sdif.nrow() > 0) && (gtp == sdif.type())) {	
		return sdif.append(out, true);
	}
	return out;
}


// The union of polygons, with a single overlay. All boundaries are split where they 
// intersect, and polygonized. After that we find the input polygons that cover each new polygon.
// Returns false if this is not possible
static bool unite_overlay(SpatVector &x, SpatVector &out) {

	size_t n = x.size();
	for (size_t i=0; i<n; i++) {
		for (const SpatPart &p : x.geoms[i].parts) {
			if (p.hasZ()) return false;
		}
	}

	GEOSContextScope hGEOSCtxt(true);
	std::vector<GeomPtr> result;
	std::vector<std::vector<size_t>> covers;

	// GEOS errors are exceptions in R 
	try {
		std::vector<GeomPtr> g = geos_geoms(&x, hGEOSCtxt);
		std::vector<GEOSGeometry*> b;
		b.reserve(n);
		auto cleanup = [&]() {
			for (GEOSGeometry* p : b) GEOSGeom_destroy_r(hGEOSCtxt, p);
			return false;
		};
		for (size_t i=0; i<n; i++) {
			if (GEOSisEmpty_r(hGEOSCtxt, g[i].get()) || (GEOSisValid_r(hGEOSCtxt, g[i].get()) != 1)) {
				return cleanup();
			}
			GEOSGeometry* p = GEOSBoundary_r(hGEOSCtxt, g[i].get());
			if (p == NULL) return cleanup();
			b.push_back(p);
		}
		GeomPtr lns = geos_ptr(GEOSGeom_createCollection_r(hGEOSCtxt, GEOS_GEOMETRYCOLLECTION, b.data(), b.size()), hGEOSCtxt);
		if (!lns) return false;
		lns = geos_ptr(GEOSUnaryUnion_r(hGEOSCtxt, lns.get()), hGEOSCtxt);
		if (!lns) return false;
		const GEOSGeometry* pl = lns.get();
		GeomPtr faces = geos_ptr(GEOSPolygonize_r(hGEOSCtxt, &pl, 1), hGEOSCtxt);
		if (!faces) return false;

		int nf = GEOSGetNumGeometries_r(hGEOSCtxt, faces.get());
		if (nf < 1) return false;
		std::vector<GeomPtr> pts(nf);
		for (int i=0; i<nf; i++) {
			pts[i] = geos_ptr(GEOSPointOnSurface_r(hGEOSCtxt, GEOSGetGeometryN_r(hGEOSCtxt, faces.get(), i)), hGEOSCtxt);
			if (!pts[i]) return false;
		}

		// Group the new polygons by the input polygons that cover them. The ids are in descending 
		// order, such that the output has the same order as when adding the polygons one by one.
		std::map<std::vector<size_t>, std::vector<int>> groups;
		std::vector<std::vector<size_t>> cand = geos_candidates(pts, g, hGEOSCtxt);
		PreparedRelate intersects(pts, g, true, "intersects", hGEOSCtxt);
		for (int i=0; i<nf; i++) {
			std::vector<size_t> ids;
			for (size_t j=cand[i].size(); j>0; j--) {
				char r = intersects(i, cand[i][j-1]);
				if (r == 2) return false;
				if (r) ids.push_back(cand[i][j-1]);
			}
			if (!ids.empty()) groups[ids].push_back(i);
		}

		for (auto &it : groups) {
			std::vector<GEOSGeometry*> parts;
			for (int i : it.second) {
				parts.push_back(GEOSGeom_clone_r(hGEOSCtxt, GEOSGetGeometryN_r(hGEOSCtxt, faces.get(), i)));
			}
			GeomPtr p;
			if (parts.size() == 1) {
				p = geos_ptr(parts[0], hGEOSCtxt);
			} else {
				p = geos_ptr(GEOSGeom_createCollection_r(hGEOSCtxt, GEOS_GEOMETRYCOLLECTION, parts.data(), parts.size()), hGEOSCtxt);
				if (p) p = geos_ptr(GEOSUnaryUnion_r(hGEOSCtxt, p.get()), hGEOSCtxt);
			}
			if (!p) return false;
			result.push_back(std::move(p));
			covers.push_back(it.first);
		}
	} catch (std::exception &e) {
		return false;
	}
	if (result.empty()) return false;

	SpatVectorCollection coll = coll_from_geos(result, hGEOSCtxt);
	out = coll.get(0);
	if (out.size() != covers.size()) return false;
	out.srs = x.srs;
	for (size_t i=0; i<n; i++) {
		std::vector<long> v(covers.size(), 0);
		for (size_t j=0; j<covers.size(); j++) {
			if (std::binary_search(covers[j].rbegin(), covers[j].rend(), i)) v[j] = 1;
		}
		out.df.add_column(v, "id_" + std::to_string(i+1));
	}
	return true;
}


SpatVector SpatVector::unite() {
	int n = size();

	if ((n > 1) && (type() == "polygons")) {
		SpatVector x;
		if (unite_overlay(*this, x)) {
			return x;
		}
	}

	std::vector<long> x(1, 1);
	SpatDataFrame d;
	d.add_column(x, "id_1");
	SpatVector out = subset_rows(0);
	out.df = d;
	for (int i=1; i<n; i++) {
		std::string name = "id_" + std::to_string(i+1);
		SpatDataFrame d;
		d.add_column(x, name);
		SpatVector r = subset_rows(i);
		r.df = d;
		out = out.unite(r);
		if (out.hasError()) {
			return out;
		}
	}

	for (size_t i=0; i<out.df.iv.size(); i++) {
		for (size_t j=0; j<out.df.iv[i].size(); j++) {
			if (out.df.iv[i][j] != 1) {
				out.df.iv[i][j] = 0;
			}
		}
	}

	return out;
}



SpatVector SpatVector::symdif(SpatVector v) {

	if ((type() != "polygons") || (v.type() != "polygons")) {
		SpatVector out;
		out.setError("expected two polygon geometries");
		return out;
	}
	// Use erase_agg, not pairwise erase (#2175).
	SpatVector out = erase_agg(v);
	if (out.hasError()) {
		return out;
	}
	SpatVector ve = v.erase_agg(*this);
	if (ve.hasError()) {
		return ve;
	}
	if ((out.type() == "polygons") && (ve.type() == "polygons")) {
		return out.append(ve, true);
	} else if (ve.type() == "polygons") {
		return ve;
	} else if (out.type() == "polygons") {
		return out;
	} else {
		SpatVector empty;
		return empty;
	} 

/*
	SpatVector out;
	out.srs = srs;

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	std::vector<GeomPtr> result;
	std::vector<unsigned> ids;
	ids.reserve(size());
	size_t nx = size();
	size_t ny = v.size();


	for (size_t i = 0; i < nx; i++) {
		GEOSGeometry* geom = x[i].get();
		for (size_t j = 0; j < ny; j++) {
			geom = GEOSDifference_r(hGEOSCtxt, geom, y[j].get());
			if (geom == NULL) {
				out.setError("GEOS exception");
				return(out);
			}
			if (GEOSisEmpty_r(hGEOSCtxt, geom)) {
				break;
			}
		}
		if (!GEOSisEmpty_r(hGEOSCtxt, geom)) {
			result.push_back(geos_ptr(geom, hGEOSCtxt));
			ids.push_back(i);
		} else {
			GEOSGeom_destroy_r(hGEOSCtxt, geom);
		}
	}

	if (result.size() > 0) {
		SpatVectorCollection coll = coll_from_geos(result, hGEOSCtxt);
		out = coll.get(0);
		out.srs = srs;
		out.df = df.subset_rows(ids);
	}
	if (!srs.is_same(v.srs, true)) {
		out.addWarning("different crs");
	}

	return out.append(v, true);
	*/
}




SpatVector SpatVector::cover(SpatVector v, bool identity, bool expand) {
	if (v.srs.is_empty()) {
		v.srs = srs;
	}
	SpatVector out = erase_agg(v);
	if (identity) {
		SpatVector insect = intersect(v, true);
		out = out.append(insect, true);
		if (expand) {
			v = v.erase_agg(insect);
			out = out.append(v, true);
		}
	} else {
		if (!expand) {
			v = v.crop(*this);
		}
		out = out.append(v, true);
	}
	return out;
}


SpatVector SpatVector::erase_agg(SpatVector v) {

	if ((nrow()==0) || (v.nrow() == 0)) {
		return(*this);
	}


	if ((type() == "points") || (v.type() == "points")) {
		std::vector<bool> b = is_related(v, "intersects");
		std::vector<size_t> r;
		r.reserve(b.size());
		for (size_t i=0; i < b.size(); i++) {
			if (!b[i]) r.push_back(i);
		}
		return subset_rows(r);
	}

	SpatVector out;

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);

// this approach is nicer than the below in ::erase
// but it fails if polys overlap
//	v = v.aggregate(false);

// so we do
	v = v.aggregate(true);
// and then use the parts of the dissolved y that are near x[i]
	v = v.disaggregate(false);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	std::vector<std::vector<size_t>> cand = geos_candidates(x, y, hGEOSCtxt);
	const int mtype = v.type() == "lines" ? GEOS_MULTILINESTRING : GEOS_MULTIPOLYGON;
	std::vector<size_t> rids;
	size_t nx = size();
	std::vector<GeomPtr> result;

	for (size_t i = 0; i < nx; i++) {
		std::vector<GEOSGeometry*> parts;
		parts.reserve(cand[i].size());
		for (size_t j : cand[i]) {
			parts.push_back(GEOSGeom_clone_r(hGEOSCtxt, y[j].get()));
		}
		GeomPtr yy = geos_ptr(GEOSGeom_createCollection_r(hGEOSCtxt, mtype, parts.data(), parts.size()), hGEOSCtxt);
		if (!yy) {
			out.setError("GEOS exception");
			return(out);
		}
		GEOSGeometry* geom = GEOSDifference_r(hGEOSCtxt, x[i].get(), yy.get());
		if (geom == NULL) {
			out.setError("GEOS exception");
			return(out);
		}
		if (GEOSisEmpty_r(hGEOSCtxt, geom)) {
			GEOSGeom_destroy_r(hGEOSCtxt, geom);
		} else {
			result.push_back(geos_ptr(geom, hGEOSCtxt));
			rids.push_back(i);
		}
	}
	if (!result.empty()) {
		// Pass source-row ids (#2179).
		std::vector<long> ids(rids.begin(), rids.end());
		SpatVectorCollection coll = coll_from_geos(result, hGEOSCtxt, ids, true, false);
		out = coll.get(0);
		out.srs = srs;
		out.df = df.subset_rows(out.df.iv[0]);
	} else {
		std::vector<long> none(1, -1);
		out = subset_rows(none);
	}
	if (!srs.is_same(v.srs, true)) {
		out.addWarning("different crs");
	}
	return out;
}



SpatVector SpatVector::erase(SpatVector v) {

	if ((nrow()==0) || (v.nrow() == 0)) {
		return(*this);
	}

	if ((type() == "points") || (v.type() == "points")) {
		std::vector<bool> b = is_related(v, "intersects");
		std::vector<size_t> r;
		r.reserve(b.size());
		for (size_t i=0; i<b.size(); i++) {
			if (!b[i]) r.push_back(i);
		}
		return subset_rows(r);
	}

	SpatVector out;

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	size_t nx = size();
	size_t ny = v.size();
	std::vector<long> rids;
	rids.reserve(nx);

	for (size_t i = 0; i < nx; i++) {
		bool good=true;
		for (size_t j = 0; j < ny; j++) {
			GEOSGeometry* geom = GEOSDifference_r(hGEOSCtxt, x[i].get(), y[j].get());
			if (geom == NULL) {
				out.setError("GEOS exception");
				return(out);
			}
			if (GEOSisEmpty_r(hGEOSCtxt, geom)) {
				GEOSGeom_destroy_r(hGEOSCtxt, geom);
				good = false;
				break;
			}
			x[i] = geos_ptr(geom, hGEOSCtxt);
		}
		if (good) rids.push_back(i);
	}

	if (rids.empty()) {
		std::vector<long> none(1, -1);
		out = subset_rows(none);
	} else {
		std::vector<GeomPtr> kept;
		kept.reserve(rids.size());
		for (size_t k = 0; k < rids.size(); k++) {
			kept.push_back(std::move(x[rids[k]]));
		}
		SpatVectorCollection coll = coll_from_geos(kept, hGEOSCtxt, rids, true, false);
		out = coll.get(0);
		out.srs = srs;
		out.df = df.subset_rows(out.df.iv[0]);
	}
	if (!srs.is_same(v.srs, true)) {
		out.addWarning("different crs");
	}
	return out;
}



/*
SpatVector SpatVector::erase(SpatVector v) {

	if ((type() == "points") || (v.type() == "points")) {
		std::vector<int> b = relateFirst(v, "intersects");
		std::vector<unsigned> r;
		r.reserve(b.size());
		for (size_t i=0; i<b.size(); i++) {
			if (b[i] == -1) r.push_back(i);
		}
		return subset_rows(r);
	}

	SpatVector out;

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);
	std::vector<unsigned> rids;
	size_t nx = size();
	size_t ny = v.size();

	for (size_t i = 0; i < nx; i++) {
		//GEOSGeometry* geom = x[i].get();
		for (size_t j = 0; j < ny; j++) {
			GEOSGeometry* geom = GEOSDifference_r(hGEOSCtxt, x[i].get(), y[j].get());
			if (geom == NULL) {
				out.setError("GEOS exception");
				return(out);
			}
			if (GEOSisEmpty_r(hGEOSCtxt, geom)) {
				GEOSGeom_destroy_r(hGEOSCtxt, geom);
				rids.push_back(i);
				break;
			}
			x[i] = geos_ptr(geom, hGEOSCtxt);
		}
	}

	if (rids.size() < nx) {
		SpatVectorCollection coll = coll_from_geos(x, hGEOSCtxt);
		out = coll.get(0);
		out.df = df;
		out.df.remove_rows(rids);
	}

	if (!srs.is_same(v.srs, true)) {
		out.addWarning("different crs");
	}
	out.srs = srs;

	return out;
}

*/

SpatVector SpatVector::erase(bool sequential) {

	if (nrow()==0) {
		return(*this);
	}

	SpatVector out;

	if (type() != "polygons") {
		out.setError("not polygons");
		return out;
	}
	size_t n = size();
	if (n < 2) {
		return *this;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<size_t> rids;
	// only compare geometries that are near each other
	std::vector<std::vector<size_t>> cand = geos_candidates(x, x, hGEOSCtxt);

	if (sequential) {
		for (size_t i = 0; i < (n-1); i++) {
			for (size_t j : cand[i]) {
				if (j <= i) continue;
				GEOSGeometry* geom = GEOSDifference_r(hGEOSCtxt, x[i].get(), x[j].get());
				if (geom == NULL) {
					out.setError("GEOS exception");
					return(out);
				} else if (GEOSisEmpty_r(hGEOSCtxt, geom)) {
					GEOSGeom_destroy_r(hGEOSCtxt, geom);
					rids.push_back(i);
					break;
				} else {
					x[i] = geos_ptr(geom, hGEOSCtxt);
				}
			}
		}
	} else {
		std::vector<GeomPtr> y = geos_geoms(this, hGEOSCtxt);
		for (size_t i=0; i<n; i++) {
			for (size_t j : cand[i]) {
				if (j == i) continue;
				GEOSGeometry* geom = GEOSDifference_r(hGEOSCtxt, x[i].get(), y[j].get());
				if (geom == NULL) {
					out.setError("GEOS exception");
					return(out);
				} else if (GEOSisEmpty_r(hGEOSCtxt, geom)) {
					GEOSGeom_destroy_r(hGEOSCtxt, geom);
					rids.push_back(i);
					//Rcpp::Rcout << i << std::endl;
					break;
				} else {
					x[i] = geos_ptr(geom, hGEOSCtxt);
				}
			}
		}
	}

	SpatVectorCollection coll = coll_from_geos(x, hGEOSCtxt);
	out = coll.get(0);
	out.srs = srs;
	out.df = df;
	// remove the geometries (and attributes) that were entirely erased
	if (!rids.empty()) {
		out = out.remove_rows(rids);
	}
	//SpatVector last = subset_rows(n-1);
	//out = out.append(last, true);

	return out;
}


SpatVector SpatVector::gaps() {
	SpatVector out;

	if (type() != "polygons") {
		out.setError("not polygons");
		return out;
	}

	size_t n = size();
	if (n < 2) {
		out.srs = srs;
		return out;
	}
	out = aggregate(true);
	return out.get_holes();
/*
	SpatExtent e = extent;
	e.xmin -= 11;
	e.xmax += 10;
	e.ymin -= 10;
	e.ymax += 10;
	SpatVector p(e, "");

	p = p.erase(*this);
	p = p.disaggregate(false);
	double exmin = e.xmin + 1;
	unsigned j;
	for (size_t i=0; i<p.size(); i++) {
		if (p.geoms[i].extent.xmin < exmin) {
			j = i;
			break;
		}
	}
	std::vector<unsigned> r(1, j);
	p.srs = srs;
	return p.remove_rows(r);
*/
}



// also use GEOSPreparedNearestPoints_r()

static void nearest_add_atts(SpatVector &out, std::vector<std::vector<double>> &from, std::vector<long> &id, std::vector<std::vector<double>> &to, std::vector<double> &dist) {
	std::vector<long> fromid(id.size());
	std::iota(fromid.begin(), fromid.end(), 0);
	long longNA = NA<long>::value;
	for (size_t i=0; i<id.size(); i++) {
		if (id[i] < 0) id[i] = longNA;
	}
	out.df.add_column(fromid, "from_id");
	out.df.add_column(from[0], "from_x");
	out.df.add_column(from[1], "from_y");
	out.df.add_column(id, "to_id");
	out.df.add_column(to[0], "to_x");
	out.df.add_column(to[1], "to_y");
	out.df.add_column(dist, "distance");
}


// the nearest points on two geometries. The first point is on a, the second on b
static bool geos_nearest_xy(GEOSContextHandle_t hGEOSCtxt, const GEOSGeometry* a, const GEOSGeometry* b, std::vector<double> &xy) {
	GEOSCoordSequence* csq = GEOSNearestPoints_r(hGEOSCtxt, a, b);
	if (csq == NULL) return false;
	xy.resize(4);
	bool ok = GEOSCoordSeq_getX_r(hGEOSCtxt, csq, 0, &xy[0]) && GEOSCoordSeq_getY_r(hGEOSCtxt, csq, 0, &xy[1])
			&& GEOSCoordSeq_getX_r(hGEOSCtxt, csq, 1, &xy[2]) && GEOSCoordSeq_getY_r(hGEOSCtxt, csq, 1, &xy[3]);
	GEOSCoordSeq_destroy_r(hGEOSCtxt, csq);
	return ok;
}


#ifdef GEOS361
// The nearest y for each x (planar), using a spatial index
class NearestGeom {
	public:
		// within: x and y are the same, and a geometry cannot be nearest to itself
		NearestGeom(const std::vector<GeomPtr> &_y, bool _within, GEOSContextHandle_t ctx) : y(_y), within(_within), hGEOSCtxt(ctx) {
			tree = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
			items.resize(y.size());
			for (size_t i=0; i<y.size(); i++) {
				items[i] = {y[i].get(), i, hGEOSCtxt};
				if (!GEOSisEmpty_r(hGEOSCtxt, y[i].get())) {
					GEOSSTRtree_insert_r(hGEOSCtxt, tree.get(), y[i].get(), &(items[i]));
					size++;
				}
			}
		}
		// If there are ties, the first of the nearest geometries is returned
		bool get(const GEOSGeometry* g, size_t i, long &id, double &dist) {
			id = -1;
			if (size < (within ? 2 : 1)) return true;
			Item item = {g, within ? i : y.size(), hGEOSCtxt};
			const Item *p = (const Item *) GEOSSTRtree_nearest_generic_r(hGEOSCtxt, tree.get(), &item, g, distance, NULL);
			double d, xmin, xmax, ymin, ymax;
			if ((p == NULL) || (p->id == item.id) || (!GEOSDistance_r(hGEOSCtxt, g, p->g, &d))) return false;
			if (!get_extent(g, xmin, xmax, ymin, ymax)) return false;
			// all geometries that could be as near
			double b = d + 1e-9 * std::max(d, std::max(std::max(std::abs(xmin), std::abs(xmax)), std::max(std::abs(ymin), std::abs(ymax))));
			GeomPtr box = geos_ptr(geos_line({xmin-b, xmax+b}, {ymin-b, ymax+b}, hGEOSCtxt), hGEOSCtxt);
			std::vector<size_t> sel;
			GEOSSTRtree_query_r(hGEOSCtxt, tree.get(), box.get(), add_id, &sel);
			std::sort(sel.begin(), sel.end());
			id = p->id;
			dist = d;
			for (size_t j : sel) {
				if ((j == item.id) || (j == (size_t)id)) continue;
				if ((j > (size_t)id) && (dist == 0)) break;
				if (!GEOSDistance_r(hGEOSCtxt, g, y[j].get(), &d)) continue;
				if ((d < dist) || ((d == dist) && (j < (size_t)id))) {
					dist = d;
					id = j;
				}
			}
			return true;
		}
	private:
		struct Item {
			const GEOSGeometry* g;
			size_t id;
			GEOSContextHandle_t ctx;
		};
		static int distance(const void *a, const void *b, double *d, void*) {
			const Item *x = (const Item *) a;
			const Item *y = (const Item *) b;
			if (x->id == y->id) {
				*d = std::numeric_limits<double>::max();
				return 1;
			}
			return GEOSDistance_r(x->ctx, x->g, y->g, d);
		}
		static void add_id(void *item, void *userdata) {
			((std::vector<size_t> *) userdata)->push_back(((const Item *) item)->id);
		}
		bool get_extent(const GEOSGeometry* g, double &xmin, double &xmax, double &ymin, double &ymax) {
			return GEOSGeom_getXMin_r(hGEOSCtxt, g, &xmin) && GEOSGeom_getXMax_r(hGEOSCtxt, g, &xmax) 
				&& GEOSGeom_getYMin_r(hGEOSCtxt, g, &ymin) && GEOSGeom_getYMax_r(hGEOSCtxt, g, &ymax);
		}
		const std::vector<GeomPtr> &y;
		bool within;
		GEOSContextHandle_t hGEOSCtxt;
		size_t size = 0;
		std::vector<Item> items;
		TreePtr tree;
};
#endif


// The nearest other geometry for lines and polygons (or a mix of these with points).
// v is NULL to compare the geometries of x with each other.
// For lon/lat, distances are computed between nodes that are at most 1 km apart. 
static SpatVector nearest_geoms(SpatVector &x, SpatVector *v, bool parallel, bool lonlat, const std::string &method) {

	SpatVector out;
	bool within = v == NULL;
	SpatVector *y = within ? &x : v;
	size_t nx = x.size();
	size_t ny = y->size();
	if (parallel && (nx != ny)) {
		out.setError("SpatVectors do not have the same size");
		return out;
	}

	std::vector<std::vector<double>> from(2, std::vector<double>(nx, NAN));
	std::vector<std::vector<double>> to(2, std::vector<double>(nx, NAN));
	std::vector<double> dist(nx, NAN);
	std::vector<long> id(nx, -1);

	// lon/lat nodes, and the geometry they belong to 
	std::vector<std::vector<std::vector<double>>> xnodes, ynodes;
	if (lonlat) {
		auto get_nodes = [](SpatVector &z, std::vector<std::vector<std::vector<double>>> &nodes) {
			SpatVector d = z.type() == "points" ? z : z.densify(1000, false, false);
			nodes.resize(d.size());
			for (size_t i=0; i<d.size(); i++) {
				nodes[i] = d.getGeom(i).coordinates();
			}
		};
		get_nodes(x, xnodes);
		if (within) {
			ynodes = xnodes;
		} else {
			get_nodes(*y, ynodes);
		}
	}

	// fast approach for planar points
	bool points = (!lonlat) && (x.type() == "points") && (y->type() == "points");
	if (points) {
		from = x.coordinates();
		to = y->coordinates();
		points = (from[0].size() == nx) && (to[0].size() == ny); // no multi-points
		if (points) {
			std::vector<std::vector<double>> py = to;
			to = std::vector<std::vector<double>>(2, std::vector<double>(nx, NAN));
			if (!parallel) {
				const LonLatTree tree(py[0], py[1], "planar");
				std::vector<std::pair<double, size_t>> p;
				for (size_t i=0; i<nx; i++) {
					tree.knearest(from[0][i], from[1][i], 1, std::numeric_limits<double>::infinity(), [&](size_t j) { return within && (i == j); }, p);
					if (p.empty()) continue;
					dist[i] = p[0].first;
					id[i] = p[0].second;
					to[0][i] = py[0][id[i]];
					to[1][i] = py[1][id[i]];
				}
			}
			for (size_t i=0; parallel && (i<nx); i++) {
				if (std::isnan(from[0][i])) continue;
				double dx = py[0][i] - from[0][i];
				double dy = py[1][i] - from[1][i];
				double d = sqrt(dx * dx + dy * dy);
				if (!std::isnan(d)) {
					dist[i] = d;
					id[i] = i;
					to[0][i] = py[0][i];
					to[1][i] = py[1][i];
				}
			}
		} else {
			from = std::vector<std::vector<double>>(2, std::vector<double>(nx, NAN));
			to = from;
		}
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> gx, gy;
	if (!points) {
		gx = geos_geoms(&x, hGEOSCtxt);
		gy = geos_geoms(y, hGEOSCtxt);
	}
	std::vector<double> xy;

	// search tree for the lon/lat nodes of y, and the geometry they belong to
	std::unique_ptr<LonLatTree> ytree;
	std::vector<double> ylon, ylat;
	std::vector<size_t> yid;
	auto get_ytree = [&](size_t start, size_t end) {
		ylon.clear();
		ylat.clear();
		yid.clear();
		for (size_t i=start; i<end; i++) {
			ylon.insert(ylon.end(), ynodes[i][0].begin(), ynodes[i][0].end());
			ylat.insert(ylat.end(), ynodes[i][1].begin(), ynodes[i][1].end());
			yid.resize(ylon.size(), i);
		}
		ytree.reset(new LonLatTree(ylon, ylat, method));
	};
	if (lonlat && (!parallel)) {
		get_ytree(0, ny);
	}

#ifdef GEOS361
	std::unique_ptr<NearestGeom> gtree;
	if ((!points) && (!lonlat) && (!parallel)) {
		gtree.reset(new NearestGeom(gy, within, hGEOSCtxt));
	}
#endif

	for (size_t i=0; (!points) && (i<nx); i++) {
		if (GEOSisEmpty_r(hGEOSCtxt, gx[i].get())) continue;
		size_t start = parallel ? i : 0;
		size_t end = parallel ? i+1 : ny;

#ifdef GEOS361
		if (gtree) {
			if (!gtree->get(gx[i].get(), i, id[i], dist[i])) {
				out.setError("GEOS exception");
				return out;
			}
		} else 
#endif
		if (!lonlat) {
			for (size_t j=start; j<end; j++) {
				if ((within && (i == j)) || GEOSisEmpty_r(hGEOSCtxt, gy[j].get())) continue;
				double d;
				if (!GEOSDistance_r(hGEOSCtxt, gx[i].get(), gy[j].get(), &d)) continue;
				if ((id[i] < 0) || (d < dist[i])) {
					dist[i] = d;
					id[i] = j;
					if (d == 0) break;
				}
			}
		} else {
			const SpatExtent &ex = x.geoms[i].extent;
			for (size_t j=start; j<end; j++) {
				if (within && (i == j)) continue;
				const SpatExtent &ey = y->geoms[j].extent;
				if ((ex.xmin > ey.xmax) || (ex.xmax < ey.xmin) || (ex.ymin > ey.ymax) || (ex.ymax < ey.ymin)) continue;
				if (GEOSIntersects_r(hGEOSCtxt, gx[i].get(), gy[j].get()) == 1) {
					dist[i] = 0;
					id[i] = j;
					break;
				}
			}
			if (id[i] < 0) {
				if (parallel) {
					get_ytree(i, i+1);
				}
				double dmin = std::numeric_limits<double>::infinity();
				std::vector<std::pair<double, size_t>> p;
				for (size_t j=0; j<xnodes[i][0].size(); j++) {
					ytree->knearest(xnodes[i][0][j], xnodes[i][1][j], 1, dmin, [&](size_t k) { return within && (yid[k] == i); }, p);
					if (p.empty() || (!(p[0].first < dmin))) continue;
					dmin = p[0].first;
					dist[i] = dmin;
					id[i] = yid[p[0].second];
					from[0][i] = xnodes[i][0][j];
					from[1][i] = xnodes[i][1][j];
					to[0][i] = ylon[p[0].second];
					to[1][i] = ylat[p[0].second];
				}
				continue;
			}
		}
		if ((id[i] >= 0) && geos_nearest_xy(hGEOSCtxt, gx[i].get(), gy[id[i]].get(), xy)) {
			from[0][i] = xy[0];
			from[1][i] = xy[1];
			to[0][i] = xy[2];
			to[1][i] = xy[3];
		}
	}

	if (!lonlat) { 
		double m = x.srs.to_meter();
		m = std::isnan(m) ? 1 : m;
		for (double &d : dist) d *= m;
	}
	out.srs = x.srs;
	out.setPointsGeometry(to[0], to[1]);
	nearest_add_atts(out, from, id, to, dist);
	return out;
}


SpatVector SpatVector::nearest_point(SpatVector v, bool parallel, const std::string method) {
	SpatVector out;

	if ((size() == 0) || v.empty()) {
		out.setError("empty SpatVector(s)");
		return out;
	}
	if (!srs.is_equal(v.srs)) {
		out.setError("CRSs do not match");
		return out;
	}
	bool lonlat = is_lonlat();
	if (lonlat) {
		std::vector<std::string> methods = {"geo", "cosine", "haversine"};
		if (!is_in_vector(method, methods)) {
			out.setError("invalid distance method");
			return out;
		}
	}

	if (lonlat && (type() == "points") && (v.type() == "points")) {
		out.srs = srs;
		std::vector<double> dist;
		std::vector<long> id;
		std::vector<std::vector<double>> to(2);
		std::vector<std::vector<double>> p = coordinates();
		std::vector<std::vector<double>> pv = v.coordinates();
		nearest_lonlat(id, dist, to[0], to[1], p[0], p[1], pv[0], pv[1], method);
		out.setPointsGeometry(to[0], to[1]);
		nearest_add_atts(out, p, id, to, dist);
		return out;
	}
	return nearest_geoms(*this, &v, parallel, lonlat, method);
}


SpatVector SpatVector::nearest_point(const std::string method) {
	SpatVector out;
	if ((size() == 0)) {
		out.addWarning("empty SpatVector");
		return out;
	}
	if ((size() == 1)) {
		out.setError("single geometry");
		return out;
	}

	bool lonlat = is_lonlat();
	if (lonlat) {
		std::vector<std::string> methods = {"geo", "cosine", "haversine"};
		if (!is_in_vector(method, methods)) {
			out.setError("invalid distance method");
			return out;
		}
	}

	if (lonlat && (type() == "points")) {
		out.srs = srs;
		std::vector<double> dist;
		std::vector<long> id;
		std::vector<std::vector<double>> to(2);
		std::vector<std::vector<double>> p = coordinates();
		nearest_lonlat_self(id, dist, to[0], to[1], p[0], p[1], method);
		out.setPointsGeometry(to[0], to[1]);
		nearest_add_atts(out, p, id, to, dist);
		return out;
	}
	return nearest_geoms(*this, NULL, false, lonlat, method);
}

#ifdef GEOS361

// helper struct for STRtree:
typedef struct { GEOSGeom g; size_t id; } item_g;

int distance_fn(const void *item1, const void *item2, double *distance, void *userdata) {
	return GEOSDistance_r( (GEOSContextHandle_t) userdata, ((item_g *)item1)->g, ((item_g *)item2)->g, distance);
}

std::vector<int> SpatVector::nearest_geometry(SpatVector v) {

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> x = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> y = geos_geoms(&v, hGEOSCtxt);

	TreePtr tree = geos_ptr(GEOSSTRtree_create_r(hGEOSCtxt, 10), hGEOSCtxt);
	std::vector<item_g> items(y.size());
	bool tree_is_empty = true;
	for (size_t i = 0; i < y.size(); i++) {
		items[i].id = i;
		items[i].g = y[i].get();
		if (!GEOSisEmpty_r(hGEOSCtxt, y[i].get())) {
			GEOSSTRtree_insert_r(hGEOSCtxt, tree.get(), y[i].get(), &(items[i]));
			tree_is_empty = false;
		}
	}
	std::vector<int> out;
	if (tree_is_empty) {
		setError("cannot make spatial index");
		return out;
	}

	out.resize(nrow(), -1);
	for (size_t i = 0; i < x.size(); i++) {
		if (!GEOSisEmpty_r(hGEOSCtxt, x[i].get())) {
			item_g item, *ret_item;
			item.id = -99;
			item.g = x[i].get();
			ret_item = (item_g *) GEOSSTRtree_nearest_generic_r(hGEOSCtxt, tree.get(), &item,
					x[i].get(), distance_fn, hGEOSCtxt);
			if (ret_item != NULL) {
				out[i] = ret_item->id; 
			} else {
				setError("GEOS error");
				return out;
			}
		} 
	}

//	SpatVector out = v.subset_rows(sel);
	return out;
}
#else
std::vector<int> SpatVector::nearest_geometry(SpatVector v) {
	setError("you need GEOS 3.6.1 for this method");
	std::vector<int> out;
	return out;
}
#endif // GEOS361


SpatVector SpatVector::cross_dateline(bool &fixed) {
	SpatVector out;
	fixed = false;
	if (type() == "points") {
		return out;
	}
	out.reserve(size());

	for (size_t i=0; i<geoms.size(); i++) {
		if ((geoms[i].size() > 1) &&
			((geoms[i].extent.xmax - geoms[i].extent.xmin) > 180)) {
			SpatGeom g = geoms[i];
			for (size_t j=0; j<g.size(); j++) {
				if (g.parts[j].extent.xmax < 0) {
					for (size_t k=0; k<g.parts[j].x.size(); k++) {
						g.parts[j].x[k] += 360;
					}
					for (size_t k=0; k<g.parts[j].holes.size(); k++) {
						for (size_t m=0; m<g.parts[j].holes[k].x.size(); m++) {
							g.parts[j].holes[k].x[m] += 360;
						}
					}
					g.parts[j].extent.xmin += 360;
					g.parts[j].extent.xmax += 360;
					g.setPart(g.parts[j], j);
					fixed = true;
				}
			}
			out.addGeom(g);
		} else {
			out.addGeom(geoms[i]);
		}
	}
	out.srs = srs;
	out.df = df;
	return out;
}



SpatVector SpatVector::centroid(bool check_lonlat) {

	SpatVector out;
	if (nrow() == 0) {
		out.setError("input has no geometries");
		return out;
	}

	if (check_lonlat && could_be_lonlat()) {
		bool changed = false;
		SpatVector v = cross_dateline(changed);
		if (changed) {
			out = v.centroid(false);
			out.fix_lonlat_overflow();
			return out;
		}
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> b(size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* pt = GEOSGetCentroid_r(hGEOSCtxt, g[i].get());
		if (pt == NULL) {
			out.setError("NULL geom");
			b.clear();
			g.clear();
			return out;
		}
		b[i] = geos_ptr(pt, hGEOSCtxt);
	}
	out = vect_from_geos(b, hGEOSCtxt, "points");
	b.clear();
	g.clear();

	out.srs = srs;
	out.df = df;
	return out;
}


SpatVector SpatVector::point_on_surface(bool check_lonlat) {

	SpatVector out;
	if (nrow() == 0) {
		out.setError("input has no geometries");
		return out;
	}

	if (check_lonlat && could_be_lonlat()) {
		bool changed = false;
		SpatVector v = cross_dateline(changed);
		if (changed) {
			out = v.point_on_surface(false);
			out.fix_lonlat_overflow();
			return out;
		}
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> b(size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* pt = GEOSPointOnSurface_r(hGEOSCtxt, g[i].get());
		if (pt == NULL) {
			out.setError("NULL geom");
			b.clear();
			g.clear();
			return out;
		}
		b[i] = geos_ptr(pt, hGEOSCtxt);
	}
	out = vect_from_geos(b, hGEOSCtxt, "points");
	b.clear();
	g.clear();

	out.srs = srs;
	out.df = df;
	return out;
}



// nearest location on source geometry
static bool corrected_centroid_on_source(SpatVector &np, double &rx, double &ry) {
	if (np.hasError() || (np.nrow() == 0)) return false;
	std::vector<std::vector<double>> nc = np.coordinates();
	if (nc.size() < 2 || nc[0].empty()) return false;
	size_t last = nc[0].size() - 1;
	rx = nc[0][last];
	ry = nc[1][last];
	return true;
}


SpatVector SpatVector::corrected_centroid(bool check_lonlat, bool inside) {

	SpatVector x = centroid(check_lonlat);
	if (x.hasError() || (nrow() == 0)) {
		return x;
	}

	std::string t = type();
	std::vector<std::vector<double>> xy = x.coordinates();
	if (xy.size() < 2) {
		return x;
	}
	std::vector<double> ox = xy[0];
	std::vector<double> oy = xy[1];
	size_t n = size();

	// geodesic distance method
	std::string method = "geo";

	SpatOptions dopt;
	std::vector<double> d = x.distance(*this, true, "m", method, false, dopt);
	std::vector<long> idx;
	if (d.size() == n) {
		for (size_t i = 0; i < n; i++) {
			if (d[i] > 0) idx.push_back((long) i);
		}
	} else {
		// distance test unavailable (should not happen): correct every feature
		idx.resize(n);
		std::iota(idx.begin(), idx.end(), 0L);
	}

	if (!idx.empty()) {
		SpatVector sub_src = subset_rows(idx);
		SpatVector sub_cen = x.subset_rows(idx);
		size_t m = idx.size();

		if (inside && (t == "polygons")) {
			// a guaranteed-interior representative point
			SpatVector pos = sub_src.point_on_surface(check_lonlat);
			if (pos.hasError()) {
				return pos;
			}
			std::vector<std::vector<double>> pxy = pos.coordinates();
			for (size_t k = 0; k < m; k++) {
				ox[idx[k]] = pxy[0][k];
				oy[idx[k]] = pxy[1][k];
			}
		} else if (!is_lonlat()) {
			// planar: one pairwise nearest_point() call for the whole subset
			SpatVector np = sub_cen.nearest_point(sub_src, true, method);
			if (!np.hasError() && (np.size() == m)) {
				for (size_t k = 0; k < m; k++) {
					if (np.geoms[k].parts.empty()) continue;
					const std::vector<double> &lx = np.geoms[k].parts[0].x;
					const std::vector<double> &ly = np.geoms[k].parts[0].y;
					if (lx.empty() || std::isnan(lx.back())) continue;
					ox[idx[k]] = lx.back();
					oy[idx[k]] = ly.back();
				}
			}
		} else {
			for (size_t k = 0; k < m; k++) {
				SpatVector ci = sub_cen.subset_rows((long) k);
				SpatVector gi = sub_src.subset_rows((long) k);
				SpatVector np = ci.nearest_point(gi, false, method);
				double rx, ry;
				if (corrected_centroid_on_source(np, rx, ry)) {
					ox[idx[k]] = rx;
					oy[idx[k]] = ry;
				}
			}
		}
	}

	SpatVector out;
	out.setPointsGeometry(ox, oy);
	out.srs = srs;
	out.df = df;
	return out;
}


// Distance from each point in the furthest location on the edge of the geometries in p. 
std::vector<std::vector<double>> SpatVector::furthest_distance(SpatVector x, bool pairwise, std::string unit, SpatOptions &opt) {

	std::vector<std::vector<double>> out(3);

	if (srs.is_empty() && x.srs.is_empty()) {
		addWarning("unknown CRSs. Results can be wrong");
	} else if (!srs.is_same(x.srs, false)) {
		setError("CRSs do not match");
		return out;
	}

	size_t npt = size();      // query points
	size_t ngeo = x.size();   // other geometries
	if ((npt == 0) || (ngeo == 0)) {
		setError("empty SpatVector");
		return out;
	}

	bool lonlat = is_lonlat();
	double m = 1;
	if (!srs.m_dist(m, lonlat, unit)) {
		setError("invalid unit");
		return out;
	}
	if (pairwise && (npt != ngeo) && (npt > 1) && (ngeo > 1)) {
		setError("for pairwise computation the number of geometries must match, or one should have a single geometry");
		return out;
	}

	SpatVector gsrc = x;
	if (lonlat && (x.type() != "points")) {
		// densify the geometries
		SpatExtent e = x.getExtent();
		double diag = distance_lonlat(e.xmin, e.ymin, e.xmax, e.ymax);
		double interval = diag / 10000.0;
		if (!(interval > 0)) interval = 1;
		gsrc = x.densify(interval, true, false);
		if (gsrc.hasError()) { setError(gsrc.getError()); return out; }
	}
	SpatVector gpts = (x.type() == "points") ? gsrc : gsrc.as_points(true, false);
	SpatVector qpts = (type() == "points") ? *this : as_points(true, false);
	if (gpts.hasError()) { setError(gpts.getError()); return out; }
	if (qpts.hasError()) { setError(qpts.getError()); return out; }

	auto furthest = [&](std::vector<std::vector<double>> &qc, std::vector<std::vector<double>> &gc) -> double {
		if (qc.size() < 2 || gc.size() < 2 || qc[0].empty() || gc[0].empty()) {
			return NAN;
		}
		if (!lonlat) {
			std::vector<double> d = pointdistance(qc[0], qc[1], gc[0], gc[1], false, m, false, "geo");
			if (d.empty()) return NAN;
			return *std::max_element(d.begin(), d.end());
		}
		// lon/lat: get the furthest candidate with haversine but return the exact geodesic
		std::vector<double> d = pointdistance(qc[0], qc[1], gc[0], gc[1], false, m, true, "haversine");
		if (d.empty()) return NAN;
		size_t szs = gc[0].size();
		size_t amax = std::max_element(d.begin(), d.end()) - d.begin();
		size_t qi = amax / szs;   // pointdistance() output is query-major: i*szs + j
		size_t gj = amax % szs;
		return distLonlat(qc[0][qi], qc[1][qi], gc[0][gj], gc[1][gj]) * m;
	};

	if (pairwise) {
		size_t n = std::max(npt, ngeo);
		out[0].reserve(n);
		for (size_t i = 0; i < n; i++) {
			SpatVector qi = qpts.subset_rows((long) (npt == 1 ? 0 : i));
			SpatVector gi = gpts.subset_rows((long) (ngeo == 1 ? 0 : i));
			std::vector<std::vector<double>> qc = qi.coordinates();
			std::vector<std::vector<double>> gc = gi.coordinates();
			out[0].push_back(furthest(qc, gc));
		}
	} else {
		size_t total = npt * ngeo;
		out[0].reserve(total);
		out[1].reserve(total);
		out[2].reserve(total);
		for (size_t i = 0; i < npt; i++) {
			SpatVector qi = qpts.subset_rows((long) i);
			std::vector<std::vector<double>> qc = qi.coordinates();
			for (size_t j = 0; j < ngeo; j++) {
				SpatVector gj = gpts.subset_rows((long) j);
				std::vector<std::vector<double>> gc = gj.coordinates();
				out[0].push_back((double) i);   // point index (in *this)
				out[1].push_back((double) j);   // geometry index (in x)
				out[2].push_back(furthest(qc, gc));
			}
		}
	}
	return out;
}


// Move points onto the edge of their corresponding line/polygon if not on or inside it
SpatVector SpatVector::snap_to(SpatVector x, bool paired, SpatOptions &opt) {

	SpatVector out;
	const std::string method = "haversine";

	if (type() != "points") {
		out.setError("input SpatVector must have point geometry");
		return out;
	}
	std::string xt = x.type();
	if ((xt != "polygons") && (xt != "lines")) {
		out.setError("target must have line or polygon geometry");
		return out;
	}

	bool warn_crs = false;
	if (srs.is_empty() && x.srs.is_empty()) {
		warn_crs = true;
	} else if (!srs.is_same(x.srs, false)) {
		out.setError("CRSs do not match");
		return out;
	}

	size_t n = size();
	size_t nx = x.size();
	if ((n == 0) || (nx == 0)) {
		return *this;
	}
	if (paired && (nx != n) && (nx != 1)) {
		out.setError("for paired snapping the number of points and geometries must match (or 'x' must be a single geometry)");
		return out;
	}

	std::vector<std::vector<double>> xy = coordinates();
	if (xy.size() < 2) {
		return *this;
	}
	std::vector<double> ox = xy[0];
	std::vector<double> oy = xy[1];

	// Find the points that need to move 
	std::vector<long> idx;
	std::vector<long> gidx;
	if (paired) {
		SpatOptions dopt;
		std::vector<double> d = distance(x, true, "m", method, false, dopt);
		if (d.size() == n) {
			for (size_t i = 0; i < n; i++) {
				if (d[i] > 0) {
					idx.push_back((long) i);
					gidx.push_back((long) (nx == 1 ? 0 : i));
				}
			}
		} else {
			for (size_t i = 0; i < n; i++) {
				idx.push_back((long) i);
				gidx.push_back((long) (nx == 1 ? 0 : i));
			}
		}
	} else {
		// topological (CRS independent) "is the point outside all geometries?"
		std::vector<int> rel = relateFirst(x, "intersects");
		if (hasError()) { out.setError(getError()); return out; }
		if (rel.size() == n) {
			for (size_t i = 0; i < n; i++) {
				if (rel[i] < 0) idx.push_back((long) i);
			}
		} else {
			for (size_t i = 0; i < n; i++) idx.push_back((long) i);
		}
	}

	if (!idx.empty()) {
		SpatVector sub_pts = subset_rows(idx);
		size_t m = idx.size();

		if (!is_lonlat()) {
			SpatVector np = paired ? sub_pts.nearest_point(x.subset_rows(gidx), true, method)
			                       : sub_pts.nearest_point(x, false, method);
			if (!np.hasError() && (np.size() == m)) {
				for (size_t k = 0; k < m; k++) {
					if (np.geoms[k].parts.empty()) continue;
					const std::vector<double> &lx = np.geoms[k].parts[0].x;
					const std::vector<double> &ly = np.geoms[k].parts[0].y;
					if (lx.empty() || std::isnan(lx.back())) continue;
					ox[idx[k]] = lx.back();
					oy[idx[k]] = ly.back();
				}
			}
		} else if (paired) {
			SpatVector sub_geo = x.subset_rows(gidx);
			for (size_t k = 0; k < m; k++) {
				SpatVector pi = sub_pts.subset_rows((long) k);
				SpatVector gi = sub_geo.subset_rows((long) k);
				SpatVector np = pi.nearest_point(gi, false, method);
				double rx, ry;
				if (corrected_centroid_on_source(np, rx, ry)) {
					ox[idx[k]] = rx;
					oy[idx[k]] = ry;
				}
			}
		} else {
			SpatVector np = sub_pts.nearest_point(x, false, method);
			if (!np.hasError() && (np.nrow() == m)) {
				std::vector<std::vector<double>> nc = np.coordinates();
				if (nc.size() >= 2) {
					for (size_t k = 0; k < m; k++) {
						ox[idx[k]] = nc[0][k];
						oy[idx[k]] = nc[1][k];
					}
				}
			}
		}
	}

	out.setPointsGeometry(ox, oy);
	out.srs = srs;
	out.df = df;
	if (warn_crs) out.addWarning("unknown CRSs. Results can be wrong");
	return out;
}


SpatVector SpatVector::unaryunion() {
	SpatVector out;

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> gout(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* u = GEOSUnaryUnion_r(hGEOSCtxt, g[i].get());
		if (u == NULL) {
			out.setError("NULL geom");
			gout.clear();
			g.clear();
			return out;
		}
		gout[i] = geos_ptr(u, hGEOSCtxt);
	}
	SpatVectorCollection coll = coll_from_geos(gout, hGEOSCtxt);
	gout.clear();
	g.clear();
	out = coll.get(0);
	out.srs = srs;
	return out;
}


/*
bool geos_buffer(GEOSContextHandle_t hGEOSCtxt, std::vector<GeomPtr> &g, double dist, unsigned nQuadSegs) {
	std::vector<GeomPtr> g(size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* pt = GEOSBuffer_r(hGEOSCtxt, g[i].get(), dist, nQuadSegs);
		if (pt == NULL) {
			return false;
		}
		g[i] = geos_ptr(pt, hGEOSCtxt);
	}
	return true;
}
*/



SpatVector SpatVector::width() {

	SpatVector tmp;

#ifndef GEOS361
	tmp.setError("GEOS 3.6.1 required for width");
	return tmp;
#else

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> gout(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* w = GEOSMinimumWidth_r(hGEOSCtxt, g[i].get());
		if (w == NULL) {
			tmp.setError("found NULL geom");
			return tmp;
		}
		gout[i] = geos_ptr(w, hGEOSCtxt);
	}
	SpatVectorCollection coll = coll_from_geos(gout, hGEOSCtxt);
	tmp = coll.get(0);
	tmp.srs = srs;
	return tmp;

#endif
}

SpatVector SpatVector::clearance() {
	SpatVector tmp;
#ifndef GEOS361
	tmp.setError("GEOS 3.6 required for clearance");
	return tmp;
#else

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	std::vector<GeomPtr> gout(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		GEOSGeometry* w = GEOSMinimumClearanceLine_r(hGEOSCtxt, g[i].get());
		if (w == NULL) {
			tmp.setError("NULL geom");
			gout.clear();
			g.clear();
			return tmp;
		}
		gout[i] = geos_ptr(w, hGEOSCtxt);
	}
	SpatVectorCollection coll = coll_from_geos(gout, hGEOSCtxt);
	gout.clear();
	g.clear();
	tmp = coll.get(0);
	tmp.srs = srs;
	return tmp;

#endif
}


bool SpatPart::is_CCW() {
#ifndef GEOS370
	return true;
#else
	GEOSContextScope hGEOSCtxt;
	GEOSCoordSequence *pseq;
	size_t n = size();
	pseq = GEOSCoordSeq_create_r(hGEOSCtxt, n, 2);
	for (size_t i = 0; i < n; i++) {
		GEOSCoordSeq_setX_r(hGEOSCtxt, pseq, i, x[i]);
		GEOSCoordSeq_setY_r(hGEOSCtxt, pseq, i, y[i]);
	}
	char is_ccw;
	bool success = GEOSCoordSeq_isCCW_r(hGEOSCtxt, pseq, &is_ccw);
	GEOSCoordSeq_destroy_r(hGEOSCtxt, pseq);
	if (success) {
		return is_ccw != 0;
	} else {
		return true;
	}
#endif
}



void SpatVector::make_CCW() {
	#ifndef GEOS370
		setError("GEOS >= 3.7 needed for CCW");
		return;
	#else
	size_t n = size();
	if (n == 0) return;
	if (type() != "polygons") return;
	for (size_t i=0; i<n; i++) {
		for (size_t j=0; j<geoms[i].parts.size(); j++) {
			if (!geoms[i].parts[j].is_CCW()) {
				std::reverse(geoms[i].parts[j].x.begin(), geoms[i].parts[j].x.end());
				std::reverse(geoms[i].parts[j].y.begin(), geoms[i].parts[j].y.end());
				for (size_t k=0; k<geoms[i].parts[j].nHoles(); k++) {
					std::reverse(geoms[i].parts[j].holes[k].x.begin(), geoms[i].parts[j].holes[k].x.end());
					std::reverse(geoms[i].parts[j].holes[k].y.begin(), geoms[i].parts[j].holes[k].y.end());
				}
			}
		}
	}
	#endif
}


// Move the vertices of lines that are within distance `snap` of each other to the same location.
// The end points of the lines go first. Other vertices are not moved to vertices of the same line
// (unless these are end points) such that the shape of a line does not get simplified.
static void coalesce_line_vertices(SpatVector &v, double snap) {

	struct SnapPoint { double x, y; size_t geom; bool isend; };
	std::map<std::pair<double, double>, std::vector<SnapPoint>> grid;

	auto snap_vertex = [&](double &x, double &y, size_t geom, bool isend) {
		if (!std::isfinite(x) || !std::isfinite(y)) return;
		double cx = std::floor(x / snap);
		double cy = std::floor(y / snap);
		double best = snap;
		const SnapPoint *p = nullptr;
		for (int i = -1; i <= 1; i++) {
			for (int j = -1; j <= 1; j++) {
				auto it = grid.find(std::make_pair(cx + i, cy + j));
				if (it == grid.end()) continue;
				for (const SnapPoint &s : it->second) {
					if (!(isend || s.isend || (s.geom != geom))) continue;
					double d = std::hypot(s.x - x, s.y - y);
					if ((d < best) || ((d == best) && (p == nullptr))) {
						best = d;
						p = &s;
					}
				}
			}
		}
		if (p != nullptr) {
			x = p->x;
			y = p->y;
		} else {
			grid[std::make_pair(cx, cy)].push_back({x, y, geom, isend});
		}
	};

	for (size_t i = 0; i < v.geoms.size(); i++) {
		for (SpatPart &p : v.geoms[i].parts) {
			if (p.x.empty()) continue;
			snap_vertex(p.x.front(), p.y.front(), i, true);
			snap_vertex(p.x.back(), p.y.back(), i, true);
		}
	}
	for (size_t i = 0; i < v.geoms.size(); i++) {
		std::vector<SpatPart> parts;
		for (SpatPart &p : v.geoms[i].parts) {
			std::vector<double> x, y;
			size_t n = p.x.size();
			for (size_t j = 0; j < n; j++) {
				if ((j > 0) && ((j + 1) < n)) snap_vertex(p.x[j], p.y[j], i, false);
				if (x.empty() || (p.x[j] != x.back()) || (p.y[j] != y.back())) {
					x.push_back(p.x[j]);
					y.push_back(p.y[j]);
				}
			}
			// lines that are shorter than snap can disappear
			if (x.size() > 1) parts.push_back(SpatPart(x, y));
		}
		if (parts.empty()) {
			v.geoms[i] = SpatGeom(lines);
		} else {
			SpatGeom g(parts[0], lines);
			for (size_t j = 1; j < parts.size(); j++) g.addPart(parts[j]);
			v.geoms[i] = g;
		}
	}
}


// Build a SpatNetwork from a SpatVector of lines.
SpatNetwork SpatVector::as_network(double snap, bool merge, bool directed, bool weighted) {
	SpatNetwork net;
	net.srs = srs;
	net.directed = directed;

	if (size() == 0) {
		return net;
	}
	if (type() != "lines") {
		net.setError("input must be a SpatVector of lines");
		return net;
	}

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(this, hGEOSCtxt);
	if (g.empty()) {
		net.setError("no input geometries");
		return net;
	}

	// 2. Optional snap: coalesce the vertices that are within `snap` of each other, and then
	//    replace each input with snap(input, all-merged, snap). GEOSSnap does not move vertices that are
	//    also in the reference geometry, it only inserts vertices into segments.
	if (snap > 0.0) {
		SpatVector sv = *this;
		coalesce_line_vertices(sv, snap);
		g = geos_geoms(&sv, hGEOSCtxt);
		// Build a single reference geometry to snap against.
		std::vector<GEOSGeometry*> raw;
		raw.reserve(g.size());
		for (size_t i = 0; i < g.size(); i++) raw.push_back(g[i].get());
		GEOSGeometry *coll = GEOSGeom_createCollection_r(
			hGEOSCtxt, GEOS_MULTILINESTRING, raw.data(), (unsigned) raw.size());
		// raw pointers are now owned by `coll`; release ownership from g.
		for (size_t i = 0; i < g.size(); i++) {
			(void) g[i].release();
		}
		GEOSGeometry *unioned = GEOSUnaryUnion_r(hGEOSCtxt, coll);
		GEOSGeom_destroy_r(hGEOSCtxt, coll);
		if (unioned == NULL) {
			net.setError("snap union failed");
			return net;
		}
		// Re-build per-feature geoms (we lost the originals to the
		// collection above), then snap each to `unioned`.
		g = geos_geoms(&sv, hGEOSCtxt);
		for (size_t i = 0; i < g.size(); i++) {
			GEOSGeometry *snapped = GEOSSnap_r(hGEOSCtxt, g[i].get(), unioned, snap);
			if (snapped != NULL) {
				g[i] = geos_ptr(snapped, hGEOSCtxt);
			}
		}
		GEOSGeom_destroy_r(hGEOSCtxt, unioned);
	}

	// 3. Build a MULTILINESTRING from the per-feature geoms. We need to
	//    duplicate each so we can keep the originals for source attribution.
	std::vector<GeomPtr> g_for_attr;
	g_for_attr.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		if (g[i].get() == NULL) {
			g_for_attr.push_back(GeomPtr());
			continue;
		}
		GEOSGeometry *clone = GEOSGeom_clone_r(hGEOSCtxt, g[i].get());
		if (clone != NULL) g_for_attr.push_back(geos_ptr(clone, hGEOSCtxt));
		else g_for_attr.push_back(GeomPtr());
	}

	std::vector<GEOSGeometry*> mlraw;
	mlraw.reserve(g.size());
	for (size_t i = 0; i < g.size(); i++) {
		if (g[i].get() == NULL) continue;
		// transfer ownership of g[i] to the collection
		mlraw.push_back(g[i].release());
	}
	if (mlraw.empty()) {
		net.setError("no usable input geometries");
		return net;
	}
	GEOSGeometry *bigml = GEOSGeom_createCollection_r(
		hGEOSCtxt, GEOS_MULTILINESTRING, mlraw.data(), (unsigned) mlraw.size());
	if (bigml == NULL) {
		// Ownership of mlraw entries is undefined on failure; defensively
		// destroy them ourselves.
		for (auto p : mlraw) {
			if (p) GEOSGeom_destroy_r(hGEOSCtxt, p);
		}
		net.setError("could not build MULTILINESTRING");
		return net;
	}

	// 4. Node the lines
	GEOSGeometry *noded = NULL;
#ifdef GEOS3150
	// GEOS >= 3.15 joins contiguous linestrings in overlay/union output, whatever 
	// their direction. GEOSNode keeps them separate, and keeps their direction.
	noded = GEOSNode_r(hGEOSCtxt, bigml);
	if (noded == NULL) {
		noded = GEOSUnaryUnion_r(hGEOSCtxt, bigml);
		if (directed) {
			net.addWarning("noding failed; the direction of some edges may be wrong");
		}
	}
#else
	noded = GEOSUnaryUnion_r(hGEOSCtxt, bigml);
#endif
	GEOSGeom_destroy_r(hGEOSCtxt, bigml);
	if (noded == NULL) {
		net.setError("noding failed");
		return net;
	}

	// 5. Optional line-merge: stitch chains of degree-2 connections back
	//    into single linestrings, so only true junctions remain as nodes. 
	//    In a directed network, lines with opposing directions cannot be stitched together.
#ifndef GEOS3110
	if (merge && directed) {
		net.addWarning("merge=TRUE is ignored for directed networks; that requires GEOS >= 3.11");
		merge = false;
	}
#endif
	if (merge) {
#ifdef GEOS3110
		GEOSGeometry *merged = directed ? GEOSLineMergeDirected_r(hGEOSCtxt, noded)
		                                : GEOSLineMerge_r(hGEOSCtxt, noded);
#else
		GEOSGeometry *merged = GEOSLineMerge_r(hGEOSCtxt, noded);
#endif
		if (merged != NULL) {
			GEOSGeom_destroy_r(hGEOSCtxt, noded);
			noded = merged;
		}
		// On failure we silently keep the un-merged result; the network
		// will still be correct, just with extra degree-2 nodes.
	}

	// Helper to walk the (possibly Multi-) result as a list of
	// LINESTRINGs.
	auto each_linestring = [&](GEOSGeometry *root,
		std::function<void(const GEOSGeometry*)> fn) {
		int gid = GEOSGeomTypeId_r(hGEOSCtxt, root);
		if (gid == GEOS_LINESTRING) {
			fn(root);
		} else {
			int nsub = GEOSGetNumGeometries_r(hGEOSCtxt, root);
			for (int i = 0; i < nsub; i++) {
				const GEOSGeometry *sub = GEOSGetGeometryN_r(hGEOSCtxt, root, i);
				int sid = GEOSGeomTypeId_r(hGEOSCtxt, sub);
				if (sid == GEOS_LINESTRING) fn(sub);
			}
		}
	};

	// 6. Collect node coordinates and edges.
	// Quantize node coords by tolerance to handle floating-point noise.
	// derive a small tolerance from the bounding box
	SpatExtent e = getExtent();
	double dx = e.xmax - e.xmin, dy = e.ymax - e.ymin;
	double scale = std::max(std::abs(dx), std::abs(dy));
	if (scale == 0.0 || !std::isfinite(scale)) scale = 1.0;
	// the quantized coordinates must fit in 64 bits
	double maxc = std::max(std::max(std::abs(e.xmin), std::abs(e.xmax)), std::max(std::abs(e.ymin), std::abs(e.ymax)));
	if (!std::isfinite(maxc)) maxc = 1.0;
	double tol = std::max(scale * 1e-12, maxc * 1e-15);
	// nodes that are within this distance are the same
	double node_tol = std::max(snap, tol);

	// Hash a 2D quantized coordinate pair into a 64-bit key. We use a
	// pair-keyed map (rather than packing both axes into one integer)
	// because typical lon/lat extents at tol = 1e-12 produce 50+ bit
	// quantized indices that do not fit in 32 bits per axis.
	struct PairHash {
		size_t operator()(const std::pair<int64_t,int64_t> &p) const noexcept {
			uint64_t h = (uint64_t) p.first * 0x9e3779b97f4a7c15ULL;
			h ^= (uint64_t) p.second + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
			return (size_t) h;
		}
	};
	std::unordered_multimap<std::pair<int64_t,int64_t>, size_t, PairHash> nodemap;

	auto qkey = [&](double x, double y) -> std::pair<int64_t,int64_t> {
		return std::make_pair((int64_t) std::llround(x / tol),
		                      (int64_t) std::llround(y / tol));
	};

	auto add_node = [&](double x, double y) -> size_t {
		// Two points within `node_tol` can be in adjacent grid cells.
		std::pair<int64_t,int64_t> k = std::make_pair((int64_t) std::llround(x / node_tol),
		                                              (int64_t) std::llround(y / node_tol));
		size_t id = net.node_x.size();
		double best = node_tol;
		bool found = false;
		for (int64_t i = -1; i <= 1; i++) {
			for (int64_t j = -1; j <= 1; j++) {
				auto rng = nodemap.equal_range(std::make_pair(k.first + i, k.second + j));
				for (auto it = rng.first; it != rng.second; ++it) {
					double d = std::hypot(net.node_x[it->second] - x, net.node_y[it->second] - y);
					if ((d < best) || ((d == best) && (!found || (it->second < id)))) {
						best = d;
						id = it->second;
						found = true;
					}
				}
			}
		}
		if (found) return id;
		net.node_x.push_back(x);
		net.node_y.push_back(y);
		nodemap.emplace(k, id);
		return id;
	};

	// GEOS >= 3.15 merges contiguous linestrings in overlay/union output (used if GEOSNode fails)
	// the noded result no longer breaks at the endpoints of the input segments. 
	// If merge=false, these must remain nodes.
	// collect the (possibly snapped) input endpoints so edges can be split at them below. 
	std::unordered_set<std::pair<int64_t,int64_t>, PairHash> input_endpoints;
	if (!merge) {
		for (size_t k = 0; k < g_for_attr.size(); k++) {
			if (g_for_attr[k].get() == NULL) continue;
			each_linestring(g_for_attr[k].get(), [&](const GEOSGeometry *ls) {
				const GEOSCoordSequence *cs = GEOSGeom_getCoordSeq_r(hGEOSCtxt, ls);
				unsigned int npts = 0;
				if (!GEOSCoordSeq_getSize_r(hGEOSCtxt, cs, &npts) || npts < 1) return;
				double x, y;
				GEOSCoordSeq_getX_r(hGEOSCtxt, cs, 0, &x);
				GEOSCoordSeq_getY_r(hGEOSCtxt, cs, 0, &y);
				input_endpoints.insert(qkey(x, y));
				GEOSCoordSeq_getX_r(hGEOSCtxt, cs, npts - 1, &x);
				GEOSCoordSeq_getY_r(hGEOSCtxt, cs, npts - 1, &y);
				input_endpoints.insert(qkey(x, y));
			});
		}
	}

	auto add_edge = [&](std::vector<double> xs, std::vector<double> ys) {
		if (xs.size() < 2) return;
		// GEOSNode keeps lines without length
		bool haslen = false;
		for (size_t i = 1; (i < xs.size()) && (!haslen); i++) {
			haslen = (xs[i] != xs[0]) || (ys[i] != ys[0]);
		}
		if (!haslen) return;
		size_t a = add_node(xs.front(), ys.front());
		size_t b = add_node(xs.back(),  ys.back());
		if (snap > 0.0) {
			if (a == b) {
				// pieces that collapsed to a node
				double len = 0.0;
				for (size_t i = 1; i < xs.size(); i++) len += std::hypot(xs[i] - xs[i-1], ys[i] - ys[i-1]);
				if (len <= 2 * snap) return;
			}
			// the edge must start and end at the nodes
			xs.front() = net.node_x[a];
			ys.front() = net.node_y[a];
			xs.back()  = net.node_x[b];
			ys.back()  = net.node_y[b];
		}
		net.edge_from.push_back(a);
		net.edge_to.push_back(b);
		net.edge_x.push_back(std::move(xs));
		net.edge_y.push_back(std::move(ys));
		net.edge_source.push_back(-1);  // resolved below
	};

	each_linestring(noded, [&](const GEOSGeometry *ls) {
		const GEOSCoordSequence *cs = GEOSGeom_getCoordSeq_r(hGEOSCtxt, ls);
		unsigned int npts = 0;
		if (!GEOSCoordSeq_getSize_r(hGEOSCtxt, cs, &npts) || npts < 2) return;
		std::vector<double> xs(npts), ys(npts);
		for (unsigned int p = 0; p < npts; p++) {
			GEOSCoordSeq_getX_r(hGEOSCtxt, cs, p, &xs[p]);
			GEOSCoordSeq_getY_r(hGEOSCtxt, cs, p, &ys[p]);
		}
		if (input_endpoints.empty()) {
			add_edge(std::move(xs), std::move(ys));
			return;
		}
		// merge=FALSE: split at interior vertices that are input endpoints
		size_t start = 0;
		for (size_t p = 1; p + 1 < xs.size(); p++) {
			if (input_endpoints.count(qkey(xs[p], ys[p]))) {
				add_edge(std::vector<double>(xs.begin() + start, xs.begin() + p + 1),
				         std::vector<double>(ys.begin() + start, ys.begin() + p + 1));
				start = p;
			}
		}
		add_edge(std::vector<double>(xs.begin() + start, xs.end()),
		         std::vector<double>(ys.begin() + start, ys.end()));
	});

	GEOSGeom_destroy_r(hGEOSCtxt, noded);

	// 7. Source attribution by midpoint distance.
	// We do not need an STRtree for typical road-network sizes; a linear
	// scan that skips the features that are too far away (by extent) is
	// simple and deterministic. The first of the nearest features wins.
	double cover_tol = std::max(snap, tol * 100.0);
	double ext_tol = cover_tol + 2 * snap;
	for (size_t i = 0; i < net.edge_from.size(); i++) {
		const std::vector<double> &xs = net.edge_x[i];
		const std::vector<double> &ys = net.edge_y[i];
		// Use the geometric midpoint along the polyline.
		double L = 0.0;
		std::vector<double> seg(xs.size(), 0.0);
		for (size_t j = 1; j < xs.size(); j++) {
			double dx = xs[j] - xs[j-1], dy = ys[j] - ys[j-1];
			seg[j] = std::sqrt(dx*dx + dy*dy);
			L += seg[j];
		}
		double half = L * 0.5;
		double acc = 0.0;
		double mx = xs.front(), my = ys.front();
		for (size_t j = 1; j < xs.size(); j++) {
			if (acc + seg[j] >= half) {
				double t = seg[j] > 0 ? (half - acc) / seg[j] : 0.0;
				mx = xs[j-1] + t * (xs[j] - xs[j-1]);
				my = ys[j-1] + t * (ys[j] - ys[j-1]);
				break;
			}
			acc += seg[j];
		}

		// Build a GEOS POINT for the midpoint.
		GEOSCoordSequence *cs = GEOSCoordSeq_create_r(hGEOSCtxt, 1, 2);
		GEOSCoordSeq_setX_r(hGEOSCtxt, cs, 0, mx);
		GEOSCoordSeq_setY_r(hGEOSCtxt, cs, 0, my);
		GEOSGeometry *pt = GEOSGeom_createPoint_r(hGEOSCtxt, cs);
		if (pt == NULL) continue;

		long winner = -1;
		double best = cover_tol;
		for (size_t k = 0; k < g_for_attr.size(); k++) {
			if (g_for_attr[k].get() == NULL) continue;
			const SpatExtent &ek = geoms[k].extent;
			if ((mx < (ek.xmin - ext_tol)) || (mx > (ek.xmax + ext_tol)) ||
			    (my < (ek.ymin - ext_tol)) || (my > (ek.ymax + ext_tol))) continue;
			double dist = 0.0;
			if (GEOSDistance_r(hGEOSCtxt, pt, g_for_attr[k].get(), &dist)) {
				if ((winner < 0) ? (dist <= best) : (dist < (best - tol * 100.0))) {
					winner = (long) k;
					best = dist;
					if (best <= (tol * 100.0)) break;
				}
			}
		}
		GEOSGeom_destroy_r(hGEOSCtxt, pt);
		net.edge_source[i] = winner;
	}

	// Forward attributes from the source SpatVector. If any edge could
	// not be attributed (rare; degenerate inputs), skip forwarding and
	// warn — the source_id column on edges() always lets the user
	// join attributes manually via the input data.frame.
	bool any_unattr = false;
	for (size_t i = 0; i < net.edge_source.size(); i++) {
		if (net.edge_source[i] < 0) { any_unattr = true; break; }
	}
	if (df.ncol() > 0) {
		if (any_unattr) {
			net.addWarning(
				"some edges could not be attributed to a source feature; "
				"per-edge source attributes were not forwarded. "
				"Use the source_id column on edges() (-1 for unattributed) "
				"to join attributes from the input SpatVector."
			);
		} else {
			std::vector<size_t> rows;
			rows.reserve(net.edge_source.size());
			for (size_t i = 0; i < net.edge_source.size(); i++) {
				rows.push_back((size_t) net.edge_source[i]);
			}
			net.edge_df = df.subset_rows(rows);
		}
	}

	// 8. Geometric edge lengths (lon/lat-aware) and default weights.
	net.compute_edge_lengths();
	if (weighted) {
		net.edge_weight = net.edge_length;
		net.weighted = true;
	}

	net.computeExtent();
	return net;
}

