// Copyright (c) 2018-2026 :: Robert J. Hijmans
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
// You should have received a copy of the GNU General Public LicenseT
// along with spat. If not, see <http://www.gnu.org/licenses/>.

#include "spatVector.h"
#include <numeric>
#include "string_utils.h"
#include "math_utils.h"
#include "vecmath.h"
#include "recycle.h"
#include <unordered_map>

#ifdef useGDAL
	#include "crs.h"
#endif


SpatHole::SpatHole() {}

SpatHole::SpatHole(std::vector<double> X, std::vector<double> Y) {
	x = X; y = Y;
	extent.xmin = *std::min_element(X.begin(), X.end());
	extent.xmax = *std::max_element(X.begin(), X.end());
	extent.ymin = *std::min_element(Y.begin(), Y.end());
	extent.ymax = *std::max_element(Y.begin(), Y.end());
}

SpatHole::SpatHole(std::vector<double> X, std::vector<double> Y, std::vector<double> Z) {
	x = X; y = Y;
	if (!Z.empty() && (Z.size() == X.size())) {
		z = Z;
	}
	extent.xmin = *std::min_element(X.begin(), X.end());
	extent.xmax = *std::max_element(X.begin(), X.end());
	extent.ymin = *std::min_element(Y.begin(), Y.end());
	extent.ymax = *std::max_element(Y.begin(), Y.end());
}

bool SpatPart::addHole(std::vector<double> X, std::vector<double> Y) {
	SpatHole h(X, Y);
	holes.push_back(h);
	// check if inside pol?
	return true;
}

bool SpatPart::addHole(std::vector<double> X, std::vector<double> Y, std::vector<double> Z) {
	SpatHole h(X, Y, Z);
	holes.push_back(h);
	return true;
}


bool SpatPart::addHole(SpatHole h) {
	holes.push_back(h);
	// check if inside pol?
	return true;
}


SpatPart::SpatPart() {}

SpatPart::SpatPart(double X, double Y) {
	x.push_back(X);
	y.push_back(Y);
	extent.xmin = X;
	extent.xmax = X;
	extent.ymin = Y;
	extent.ymax = Y;
}

SpatPart::SpatPart(double X, double Y, double Z) {
	x.push_back(X);
	y.push_back(Y);
	z.push_back(Z);
	extent.xmin = X;
	extent.xmax = X;
	extent.ymin = Y;
	extent.ymax = Y;
}

SpatPart::SpatPart(std::vector<double> X, std::vector<double> Y) {
	x = X; y = Y;
	if ((x.size() > 0) && (y.size() > 0)) {
		extent.xmin = *std::min_element(X.begin(), X.end());
		extent.xmax = *std::max_element(X.begin(), X.end());
		extent.ymin = *std::min_element(Y.begin(), Y.end());
		extent.ymax = *std::max_element(Y.begin(), Y.end());
	}
}

SpatPart::SpatPart(std::vector<double> X, std::vector<double> Y, std::vector<double> Z) {
	x = X; y = Y;
	if (!Z.empty() && (Z.size() == X.size())) {
		z = Z;
	}
	if ((x.size() > 0) && (y.size() > 0)) {
		extent.xmin = *std::min_element(X.begin(), X.end());
		extent.xmax = *std::max_element(X.begin(), X.end());
		extent.ymin = *std::min_element(Y.begin(), Y.end());
		extent.ymax = *std::max_element(Y.begin(), Y.end());
	}
}


size_t SpatPart::ncoords() {
	size_t ncrds = x.size();
	size_t nh = holes.size();
	for (size_t k=0; k < nh; k++) {
		ncrds += holes[k].x.size();
	}
	return ncrds;
}


SpatGeom::SpatGeom() {}

SpatGeom::SpatGeom(SpatPart p, SpatGeomType type) {
	parts = {p};
	gtype = type;
	extent = p.extent;
}

SpatGeom::SpatGeom(SpatGeomType g) {
	gtype = g;
}

bool SpatGeom::unite(SpatGeom g) {
	if (parts.empty()) {
		parts = g.parts;
		extent = g.extent;
	} else {
		parts.insert(parts.end(), g.parts.begin(), g.parts.end());
		extent.unite(g.extent);
	}
	return true;
}


bool SpatGeom::addPart(SpatPart p) {
	parts.push_back(p);
	if (parts.size() > 1) {
		extent.unite(p.extent);
	} else {
		extent = p.extent;
	}
	return true;
}


bool SpatGeom::addHole(SpatHole h) {
	long i = parts.size()-1;
	if (i > -1) {
		parts[i].addHole(h);
		return true;
	} else {
		return false;
	}
}


bool SpatGeom::setPart(SpatPart p, size_t i) {
	parts[i] = p;
	extent = parts[0].extent;
	for (size_t j=1; j<parts.size(); j++) {
		extent.unite(parts[j].extent);
	}
	return true;
}

bool SpatGeom::reSetPart(SpatPart p) {
	parts.resize(1);
	parts[0] = p;
	extent = p.extent;
	return true;
}



SpatPart SpatGeom::getPart(size_t i) {
	return parts[i];
}


size_t SpatGeom::ncoords() {
	size_t ncrds = 0;
	size_t np = parts.size();
	for (size_t j=0; j<np; j++) {
		ncrds += parts[j].x.size();
		if (parts[j].hasHoles()) {
			size_t nh = parts[j].holes.size();
			for (size_t k=0; k < nh; k++) {
				ncrds += parts[j].holes[k].x.size();
			}
		}
	}
	return ncrds;
}


std::vector<std::vector<double>> SpatGeom::coordinates() {
	std::vector<std::vector<double>> out(2);
	size_t np = size();
	size_t ncrds = ncoords();
	out[0].reserve(ncrds);
	out[1].reserve(ncrds);
	for (size_t j=0; j<np; j++) {
		out[0].insert(out[0].end(), parts[j].x.begin(), parts[j].x.end());
		out[1].insert(out[1].end(), parts[j].y.begin(), parts[j].y.end());
		if (parts[j].hasHoles()) {
			size_t nh =  parts[j].nHoles();
			for (size_t k=0; k < nh; k++) {
				out[0].insert(out[0].end(), parts[j].holes[k].x.begin(), parts[j].holes[k].x.end());
				out[1].insert(out[1].end(), parts[j].holes[k].y.begin(), parts[j].holes[k].y.end());
			}
		}
	}
	return out;
}

void SpatGeom::computeExtent() {
	bool first = true;
	for (size_t i=0; i<parts.size(); i++) {
		if (parts[i].x.empty()) continue;
		SpatExtent e;
		e.xmin = *std::min_element(parts[i].x.begin(), parts[i].x.end());
		e.xmax = *std::max_element(parts[i].x.begin(), parts[i].x.end());
		e.ymin = *std::min_element(parts[i].y.begin(), parts[i].y.end());
		e.ymax = *std::max_element(parts[i].y.begin(), parts[i].y.end());
		if (first) {
			extent = e;
			first = false;
		} else {
			extent.unite(e);
		}
	}
}



SpatVector::SpatVector() {
	extent.xmin = NAN;
	extent.xmax = NAN;
	extent.ymin = NAN;
	extent.ymax = NAN;

	srs.proj4 = "";
	srs.wkt = "";

//	srs.proj4 = "+proj=longlat +datum=WGS84";
//	srs.wkt = "GEOGCRS[\"WGS 84\", DATUM[\"World Geodetic System 1984\", ELLIPSOID[\"WGS 84\",6378137,298.257223563, LENGTHUNIT[\"metre\",1]]], PRIMEM[\"Greenwich\",0, ANGLEUNIT[\"degree\",0.0174532925199433]], CS[ellipsoidal,2], AXIS[\"geodetic latitude (Lat)\",north, ORDER[1], ANGLEUNIT[\"degree\",0.0174532925199433]], AXIS[\"geodetic longitude (Lon)\",east, ORDER[2], ANGLEUNIT[\"degree\",0.0174532925199433]], USAGE[ SCOPE[\"Horizontal component of 3D system.\"], AREA[\"World.\"], BBOX[-90,-180,90,180]], ID[\"EPSG\",4326]]";
}

SpatVector::SpatVector(SpatGeom g) {
	extent.xmin = NAN;
	extent.xmax = NAN;
	extent.ymin = NAN;
	extent.ymax = NAN;
	addGeom(g);
}



/*
SpatVector::SpatVector(const SpatVector &x) {
	srs = x.srs;
	df = SpatDataFrame(x.df);
}
*/

SpatVector::SpatVector(SpatExtent e, std::string crs) {
	std::vector<double> x = { e.xmin, e.xmin, e.xmax, e.xmax, e.xmin };
	std::vector<double> y = { e.ymin, e.ymax, e.ymax, e.ymin, e.ymin };
	SpatPart p(x, y);
	SpatGeom g(p, polygons);
	setGeom(g);
	setSRS( {crs});
}

SpatVector::SpatVector(std::vector<double> x, std::vector<double> y, SpatGeomType g, std::string crs) {
	if (x.empty()) return;

	if (g == points) {
		SpatPart p(x[0], y[0]);
		SpatGeom geom(p, g);
		setGeom(geom);
		for (size_t i=1; i<x.size(); i++) {
			SpatPart p(x[i], y[i]);
			geom.setPart(p, 0);
			addGeom(geom);
		}
	} else {
		SpatPart p(x, y);
		SpatGeom geom(p, g);
		setGeom(geom);
	}
	setSRS( {crs} );
}

std::vector<double> SpatVector::getDv(size_t i) {
	return df.getD(i);
}

std::vector<long> SpatVector::getIv(size_t i){
	return df.getI(i);
}

std::vector<std::string> SpatVector::getSv(size_t i){
	return df.getS(i);
}

std::vector<size_t> SpatVector::getItype(){
	return df.itype;
}

std::vector<size_t> SpatVector::getIplace(){
	return df.iplace;
}


std::vector<std::string> SpatVector::get_names(){
	return df.get_names();
}

void SpatVector::set_names(std::vector<std::string> s){
	df.set_names(s);
}

size_t SpatVector::ncol() {
	return df.ncol();
}

size_t SpatVector::nrow() {
	return geoms.size();
}

size_t SpatVector::size() {
	return geoms.size();
}

bool SpatVector::empty() {
	return geoms.empty();
}

bool SpatVector::is_multipoint() {
	if (type() != "points") return false;
	for (size_t i=0; i<geoms.size(); i++) {
		if (geoms[i].parts.empty()) continue;
		if ((geoms[i].parts.size() > 1) || (geoms[i].parts[0].x.size() > 1)) {
			return true;
		}
	}
	return false;
}

bool SpatVector::is_lonlat() {
	if (srs.is_lonlat()) {
		SpatExtent e = getExtent();
		if ((e.xmin < -361) || (e.xmax > 361) || (e.ymin < -90.001) || (e.ymax > 90.001)) {
			addWarning("coordinates are out of range for lon/lat");
		}
		return true;
	}
	return false;
}


bool SpatVector::could_be_lonlat() {
	if (srs.is_lonlat()) return true;
	SpatExtent e = getExtent();
	return srs.could_be_lonlat(e);
}


SpatExtent SpatVector::getExtent(){
	return extent;
}


/*
void SpatVector::setPRJ(std::string PRJ){
	crs[0] = PRJ;
}

std::string SpatVector::getPRJ(){
	return crs[0];
}
*/

std::string SpatVector::type(){
	if (size() == 0) {
		return "none";
	} else {
		size_t n = size();
		for (size_t i = 0; i<n; i++) {
			if (geoms[i].gtype != null) {	
				if (geoms[i].gtype == points) {
					return "points";
				} else if (geoms[i].gtype == lines) {
					return "lines";
				} else if (geoms[i].gtype == polygons) {
					return "polygons";
				}
			}
		}
		return("none");
	}
}



SpatGeom SpatVector::getGeom(size_t i) {
	return geoms[i];
}

bool SpatVector::addGeom(SpatGeom p) {
	geoms.push_back(p);
	if (p.empty()) return true;
	if (std::isnan(extent.xmin)) {
		extent = p.extent;
	} else {
		extent.unite(p.extent);
	}
	return true;
}


bool SpatVector::setGeom(SpatGeom p) {
	geoms.resize(1);
	geoms[0] = p;
	extent = p.extent;
	return true;
}

void SpatVector::reserve(size_t n) {
	geoms.reserve(n);
}


void SpatVector::computeExtent() {
	if (geoms.empty()) return;
	extent = SpatExtent(NAN, NAN, NAN, NAN);
	for (size_t i=0; i<geoms.size(); i++) {
		// the extent of an empty geometry is not meaningful
		if (geoms[i].empty()) continue;
		extent.unite(geoms[i].extent);
	}
}

std::vector<size_t> SpatVector::nullGeoms(){
	std::vector<size_t> ids;
	for (size_t i=0; i<geoms.size(); i++) {
		if (geoms[i].gtype == null) {
			ids.push_back(i);
		}
	}
	return ids;
}

std::vector<bool> SpatVector::naGeoms(){
	std::vector<bool> nas(geoms.size(), true);
	for (size_t i=0; i<geoms.size(); i++) {
		if (geoms[i].gtype == null) continue;
		for (size_t j=0; j<geoms[i].parts.size(); j++) {
			for (size_t k=0; k<geoms[i].parts[j].x.size(); k++) {
				nas[i] = false;
				if (std::isnan(geoms[i].parts[j].x[k]) || 
						std::isnan(geoms[i].parts[j].y[k])) {
					nas[i] = true;
					goto contin;
				}
			}
			// check holes
		}
		contin: {};
	}
	return nas;
}


bool SpatVector::replaceGeom(SpatGeom p, size_t i) {
	if (i < geoms.size()) {
		if ((geoms[i].extent.xmin == extent.xmin) || (geoms[i].extent.xmax == extent.xmax) ||
			(geoms[i].extent.ymin == extent.ymin) || (geoms[i].extent.ymax == extent.ymax)) {
			geoms[i] = p;
			computeExtent();
		} else {
			geoms[i] = p;
		}
	} else {
		return false;
	}
	return true;
}


size_t SpatVector::nxy() {
	size_t n = 0;
	for (size_t i=0; i < size(); i++) {
		SpatGeom g = getGeom(i);
		if (g.empty()) {
			n++; // empty
		}
		for (size_t j=0; j < g.size(); j++) {
			SpatPart p = g.getPart(j);
			n += p.x.size();
			if (p.hasHoles()) {
				for (size_t k=0; k < p.nHoles(); k++) {
					SpatHole h = p.getHole(k);
					n += h.x.size();
				}
			}
		}
	}
	return n;
}

/*
std::vector<std::vector<double>> SpatVector::coordinates() {
	std::vector<std::vector<double>> out(2);
	for (size_t i=0; i < size(); i++) {
		SpatGeom g = getGeom(i);
		for (size_t j=0; j < g.size(); j++) {
			SpatPart p = g.getPart(j);
			for (size_t q=0; q < p.x.size(); q++) {
				out[0].push_back( p.x[q] );
				out[1].push_back( p.y[q] );
			}
			if (p.hasHoles()) {
				for (size_t k=0; k < p.nHoles(); k++) {
					SpatHole h = p.getHole(k);
					for (size_t q=0; q < h.x.size(); q++) {
						out[0].push_back( h.x[q] );
						out[1].push_back( h.y[q] );
					}
				}
			}
		}
	}
	return out;
}
*/


size_t SpatVector::ncoords() {
	size_t ncrds = 0;
	size_t ng = geoms.size();
	for (size_t i=0; i<ng; i++) {
		size_t np = geoms[i].parts.size();
		for (size_t j=0; j<np; j++) {
			ncrds += geoms[i].parts[j].x.size();
			if (geoms[i].parts[j].hasHoles()) {
				for (size_t k=0; k < geoms[i].parts[j].nHoles(); k++) {
					ncrds += geoms[i].parts[j].holes[k].x.size();
				}
			}
		}
	}
	return ncrds;
}

size_t SpatVector::nparts(bool holes) {
	size_t totnp = 0;
	size_t ng = geoms.size();
	for (size_t i=0; i<ng; i++) {
		size_t np = geoms[i].parts.size();
		totnp += np;
		if (holes) {
			for (size_t j=0; j<np; j++) {
				totnp += geoms[i].parts[j].nHoles();
			}
		}
	}
	return totnp;
}

size_t SpatVector::nnodes(bool holes) {
	size_t totn = 0;
	size_t ng = geoms.size();
	for (size_t i=0; i<ng; i++) {
		size_t np = geoms[i].parts.size();
		for (size_t j=0; j<np; j++) {
			totn += geoms[i].parts[j].x.size();
			if (holes) {
				for (size_t k=0; k<geoms[i].parts[j].nHoles(); k++) {
					totn += geoms[i].parts[j].holes[k].x.size();
				}
			}
		}
	}
	return totn;
}


std::vector<std::vector<double>> SpatVector::coordinates() {
	bool usez = has_z();
	std::vector<std::vector<double>> out(usez ? 3 : 2);
	size_t ncrds = ncoords();
	out[0].reserve(ncrds);
	out[1].reserve(ncrds);
	if (usez) out[2].reserve(ncrds);
	size_t ng = size();
	for (size_t i=0; i<ng; i++) {
		size_t np = geoms[i].size();
		for (size_t j=0; j<np; j++) {
			out[0].insert(out[0].end(), geoms[i].parts[j].x.begin(), geoms[i].parts[j].x.end());
			out[1].insert(out[1].end(), geoms[i].parts[j].y.begin(), geoms[i].parts[j].y.end());
			if (usez) {
				if (geoms[i].parts[j].hasZ() && (geoms[i].parts[j].z.size() == geoms[i].parts[j].x.size())) {
					out[2].insert(out[2].end(), geoms[i].parts[j].z.begin(), geoms[i].parts[j].z.end());
				} else {
					out[2].insert(out[2].end(), geoms[i].parts[j].x.size(), NAN);
				}
			}
			if (geoms[i].parts[j].hasHoles()) {
				size_t nh = geoms[i].parts[j].nHoles();
				for (size_t k=0; k < nh; k++) {
					out[0].insert(out[0].end(), geoms[i].parts[j].holes[k].x.begin(), geoms[i].parts[j].holes[k].x.end());
					out[1].insert(out[1].end(), geoms[i].parts[j].holes[k].y.begin(), geoms[i].parts[j].holes[k].y.end());
					if (usez) {
						if (geoms[i].parts[j].holes[k].hasZ() && (geoms[i].parts[j].holes[k].z.size() == geoms[i].parts[j].holes[k].x.size())) {
							out[2].insert(out[2].end(), geoms[i].parts[j].holes[k].z.begin(), geoms[i].parts[j].holes[k].z.end());
						} else {
							out[2].insert(out[2].end(), geoms[i].parts[j].holes[k].x.size(), NAN);
						}
					}
				}
			}
		}
	}
	return out;
}


SpatDataFrame SpatVector::getGeometryDF() {

	bool usez = has_z();
	SpatDataFrame out;
	out.add_column(1, "geom");
	out.add_column(1, "part");
	out.add_column(0, "x");
	out.add_column(0, "y");
	out.add_column(1, "hole");
	if (usez) {
		out.add_column(0, "z");
	}

	size_t n = nxy();
	out.resize_rows(n);

	size_t idx = 0;
	for (size_t i=0; i < size(); i++) {
		SpatGeom g = getGeom(i);
		if (g.empty()) { // empty
			out.iv[0][idx] = i+1;
			out.iv[1][idx] = 1;
			out.dv[0][idx] = NAN;
			out.dv[1][idx] = NAN;
			out.iv[2][idx] = 0;
			if (usez) out.dv[2][idx] = NAN;
			idx++;
		}

		for (size_t j=0; j < g.size(); j++) {
			SpatPart p = g.getPart(j);
			bool pz = usez && p.hasZ() && (p.z.size() == p.x.size());
			for (size_t q=0; q < p.x.size(); q++) {
				out.iv[0][idx] = i+1;
				out.iv[1][idx] = j+1;
				out.dv[0][idx] = p.x[q];
				out.dv[1][idx] = p.y[q];
				out.iv[2][idx] = 0;
				if (usez) out.dv[2][idx] = pz ? p.z[q] : NAN;
				idx++;
			}
			if (p.hasHoles()) {
				for (size_t k=0; k < p.nHoles(); k++) {
					SpatHole h = p.getHole(k);
					bool hz = usez && h.hasZ() && (h.z.size() == h.x.size());
					for (size_t q=0; q < h.x.size(); q++) {
						out.iv[0][idx] = i+1;
						out.iv[1][idx] = j+1;
						out.dv[0][idx] = h.x[q];
						out.dv[1][idx] = h.y[q];
						out.iv[2][idx] = k+1;
						if (usez) out.dv[2][idx] = hz ? h.z[q] : NAN;
						idx++;
					}
				}
			}
		}
	}
	return out;
}



std::vector<std::vector<double>> SpatVector::getGeometry() {

	bool usez = has_z();
	size_t n = nxy();
	std::vector<std::vector<double>> out(usez ? 6 : 5);
	for (size_t i=0; i<out.size(); i++) {
		out[i].reserve(n);
	}
	for (size_t i=0; i < size(); i++) {
		SpatGeom g = getGeom(i);
		if (g.empty()) { // empty
			out[0].push_back(i+1);
			out[1].push_back(1);
			out[2].push_back(NAN);
			out[3].push_back(NAN);
			out[4].push_back(0);
			if (usez) out[5].push_back(NAN);
			continue;
		}

		for (size_t j=0; j < g.size(); j++) {
			SpatPart p = g.getPart(j);
			bool pz = usez && p.hasZ() && (p.z.size() == p.x.size());
			for (size_t q=0; q < p.x.size(); q++) {
				out[0].push_back(i+1);
				out[1].push_back(j+1);
				out[2].push_back(p.x[q]);
				out[3].push_back(p.y[q]);
				out[4].push_back(0);
				if (usez) out[5].push_back(pz ? p.z[q] : NAN);
			}
			if (p.hasHoles()) {
				for (size_t k=0; k < p.nHoles(); k++) {
					SpatHole h = p.getHole(k);
					bool hz = usez && h.hasZ() && (h.z.size() == h.x.size());
					for (size_t q=0; q < h.x.size(); q++) {
						out[0].push_back(i+1);
						out[1].push_back(j+1);
						out[2].push_back(h.x[q]);
						out[3].push_back(h.y[q]);
						out[4].push_back(k+1);
						if (usez) out[5].push_back(hz ? h.z[q] : NAN);
					}
				}
			}
		}
	}
	return out;
}

std::string nice_string(const double &x) {
	std::string s = std::to_string(x);
	s.erase(s.find_last_not_of('0') + 1, std::string::npos);
	s.erase(s.find_last_not_of('.') + 1, std::string::npos);
	return s;
}

// also see SpatVector::wkt
// need to fix handling of NULLs

std::vector<std::string> SpatVector::getGeometryWKT() {

	std::vector<std::string> out(size());
	std::string wkt;
	for (size_t i=0; i < size(); i++) {
		SpatGeom g = getGeom(i);
		size_t n = g.size();
		if (g.gtype == points) {
			if (n > 1) {
				wkt = "MULTIPOINT ";
			} else {
				wkt = "POINT ";
			}
		} else if (g.gtype == lines) {
			if (n > 1) {
				wkt = "MULTILINESTRING ";
			} else {
				wkt = "LINESTRING ";
			}
		} else if (g.gtype == polygons) {
			if (n > 1) {
				wkt = "MULTIPOLYGON ";
			} else {
				wkt = "POLYGON ";
			}
		}

		if ((g.gtype == points) && (n == 1) && std::isnan(g.parts[0].x[0])) {
			out[i] = "POINT EMPTY";
			continue;
		}

		if (n == 0) {
			if (g.gtype == null) wkt = "GEOMETRYCOLLECTION ";
			wkt += "EMPTY";
			out[i] = wkt;
			continue;
		}

		if ((g.gtype == polygons) | (n > 1)) {
			wkt += '(';
		}

		for (size_t j=0; j < n; j++) {
			SpatPart p = g.getPart(j);
			if (j>0) wkt += ',';

			if ((g.gtype == polygons) & (n > 1)) {
				wkt += '(';
			}

			wkt += "(" + nice_string(p.x[0]) + " " + nice_string(p.y[0]);
			for (size_t q=1; q < p.x.size(); q++) {
				wkt += ", " + nice_string(p.x[q]) + " " + nice_string(p.y[q]);
			}
			wkt += ')';
			if (p.hasHoles()) {
				for (size_t k=0; k < p.nHoles(); k++) {
					SpatHole h = p.getHole(k);
					wkt += ",(" + nice_string(h.x[0]) + " " + nice_string(h.y[0]);
					for (size_t q=1; q < h.x.size(); q++) {
						wkt += ", " + nice_string(h.x[q]) + " " + nice_string(h.y[q]);
					}
					wkt += ')';
				}
			}
			if ((g.gtype == polygons) & (n > 1)) {
				wkt += ')';
			}
		}
		if ((g.gtype == polygons) | (n > 1)) {
			wkt += ')';
		}
		out[i] = wkt;
	}
	return out;
}



SpatGeomType SpatVector::getGType(std::string &type) {
	if (type == "points") { return points; }
	else if (type == "lines") { return lines; }
	else if (type == "polygons") { return polygons; }
	else { return null; }
}


// each point of a multipoint geometry is a part (as when read from a file)
static void add_point_parts(SpatGeom &g, const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z) {
	bool usez = z.size() == x.size();
	for (size_t i=0; i<x.size(); i++) {
		if (usez) {
			g.addPart(SpatPart(x[i], y[i], z[i]));
		} else {
			g.addPart(SpatPart(x[i], y[i]));
		}
	}
}


void SpatVector::setGeometry(std::string type, std::vector<size_t> gid, std::vector<size_t> part, std::vector<double> x, std::vector<double> y, std::vector<size_t> hole, std::vector<double> z) {

// it is assumed that values are sorted by gid, part, hole
	size_t lastgeom = gid[0];
	size_t lastpart = part[0];
	size_t lasthole = hole[0];
	bool isHole = lasthole > 0;
	bool isPoly = type == "polygons";
	bool usez = !z.empty() && (z.size() == x.size());

	std::vector<double> X, Y, Z;
	SpatGeom g;
	g.gtype = getGType(type);

	for (size_t i=0; i<gid.size(); i++) {
		if ((lastgeom != gid[i]) || (lastpart != part[i]) || (isPoly && (lasthole != hole[i]))) {
			if (X.empty()) {
				SpatPart p(NAN, NAN);
				g.addPart(p);
			} else {
				if (g.gtype == polygons) {
					if ((X[0] != X[X.size()-1]) || (Y[0] != Y[Y.size()-1])) {
						X.push_back(X[0]);
						Y.push_back(Y[0]);
						if (usez) Z.push_back(Z[0]);
					}
					if (isHole) {
						if (usez) {
							SpatHole h(X, Y, Z);
							g.addHole(h);
						} else {
							SpatHole h(X, Y);
							g.addHole(h);
						}
					} else {
						if (usez) {
							SpatPart p(X, Y, Z);
							g.addPart(p);
						} else {
							SpatPart p(X, Y);
							g.addPart(p);
						}
					}
				} else if (g.gtype == points) {
					add_point_parts(g, X, Y, Z);
				} else {
					if (usez) {
						SpatPart p(X, Y, Z);
						g.addPart(p);
					} else {
						SpatPart p(X, Y);
						g.addPart(p);
					}
				}
			}
			lastpart = part[i];
            lasthole = hole[i];
            isHole = lasthole > 0;
			X.resize(0);
			Y.resize(0);
			Z.resize(0);
			if (lastgeom != gid[i]) {
				addGeom(g);
				g.parts.resize(0);
				lastgeom = gid[i];
			}
		}
        if (!(std::isnan(x[i]) || std::isnan(y[i]))) {
			X.push_back(x[i]);
			Y.push_back(y[i]);
			if (usez) Z.push_back(z[i]);
		}
	}

	if (X.empty()) {
		SpatPart p(NAN, NAN);
		g.addPart(p);
	} else {
		if (g.gtype == polygons) {
			if ((X[0] != X[X.size()-1]) || (Y[0] != Y[Y.size()-1])) {
				X.push_back(X[0]);
				Y.push_back(Y[0]);
				if (usez) Z.push_back(Z[0]);
			}
			if (isHole) {
				if (usez) {
					SpatHole h(X, Y, Z);
					g.addHole(h);
				} else {
					SpatHole h(X, Y);
					g.addHole(h);
				}
			} else {
				if (usez) {
					SpatPart p(X, Y, Z);
					g.addPart(p);
				} else {
					SpatPart p(X, Y);
					g.addPart(p);
				}
			}
		} else if (g.gtype == points) {
			add_point_parts(g, X, Y, Z);
        } else {
			if (usez) {
				SpatPart p(X, Y, Z);
				g.addPart(p);
			} else {
				SpatPart p(X, Y);
				g.addPart(p);
			}
		}
	}
	addGeom(g);
}

/*
void SpatVector::setPointsGeometry(std::vector<double> &x, std::vector<double> &y) {
	size_t n = x.size();
	if (n == 0) return;
	reserve(n);
	SpatGeom g;
	g.gtype = points;
	SpatPart p(x[0],y[0]);
	g.addPart(p);;
	for (size_t i=0; i<n; i++) {
		g.parts[0].x[0] = x[i];
		g.parts[0].y[0] = y[i];
		g.extent.xmin = x[i];
		g.extent.xmax = x[i];
		g.extent.ymin = y[i];
		g.extent.ymax = y[i];
		geoms.push_back(g);
	}
	extent.xmin = vmin(x, true);
	extent.xmax = vmax(x, true);
	extent.ymin = vmin(y, true);
	extent.ymax = vmax(y, true);
}
*/

void SpatVector::setPointsGeometry(std::vector<double> &x, std::vector<double> &y) {
	size_t n = x.size();
	//reserve(n)
	if (n == 0) return;
	SpatGeom g;
	g.gtype = points;
	SpatPart p(x[0],y[0]);
	g.addPart(p);
	geoms.resize(n, g);
	for (size_t i=1; i<n; i++) {
		geoms[i].parts[0].x[0] = x[i];
		geoms[i].parts[0].y[0] = y[i];
		geoms[i].extent.xmin = x[i];
		geoms[i].extent.xmax = x[i];
		geoms[i].extent.ymin = y[i];
		geoms[i].extent.ymax = y[i];
	}
	extent.xmin = vmin(x, true);
	extent.xmax = vmax(x, true);
	extent.ymin = vmin(y, true);
	extent.ymax = vmax(y, true);
}


void SpatVector::setPointsGeometry(std::vector<double> &x, std::vector<double> &y, std::vector<double> &z) {
	size_t n = x.size();
	if (n == 0) return;
	if (z.empty() || (z.size() != n)) {
		setPointsGeometry(x, y);
		return;
	}
	SpatGeom g;
	g.gtype = points;
	SpatPart p(x[0], y[0], z[0]);
	g.addPart(p);
	geoms.resize(n, g);
	for (size_t i=1; i<n; i++) {
		geoms[i].parts[0].x[0] = x[i];
		geoms[i].parts[0].y[0] = y[i];
		geoms[i].parts[0].z[0] = z[i];
		geoms[i].extent.xmin = x[i];
		geoms[i].extent.xmax = x[i];
		geoms[i].extent.ymin = y[i];
		geoms[i].extent.ymax = y[i];
	}
	extent.xmin = vmin(x, true);
	extent.xmax = vmax(x, true);
	extent.ymin = vmin(y, true);
	extent.ymax = vmax(y, true);
}


bool SpatVector::has_z() {
	for (size_t i=0; i<geoms.size(); i++) {
		for (size_t j=0; j<geoms[i].parts.size(); j++) {
			if (geoms[i].parts[j].hasZ()) return true;
			for (size_t k=0; k<geoms[i].parts[j].holes.size(); k++) {
				if (geoms[i].parts[j].holes[k].hasZ()) return true;
			}
		}
	}
	return false;
}



void SpatVector::setPointsDF(SpatDataFrame &x, std::vector<size_t> geo, std::string crs, bool keepgeom) {
	if (x.nrow() == 0) return;
	if ((x.itype[geo[0]] != 0) || (x.itype[geo[1]] != 0)) {
		setError("coordinates must be numeric");
		return;
	}
	if (geo[0] == geo[1]) {
		setError("x and y coordinates are the same variable");
		return;
	}
	setPointsGeometry(x.dv[x.iplace[geo[0]]], x.dv[x.iplace[geo[1]]]);
	setSRS( {crs} );
	if (!keepgeom) {
		if (geo[0] > geo[1]) {
			x.remove_column(geo[0]);
			x.remove_column(geo[1]);
		} else {
			x.remove_column(geo[1]);
			x.remove_column(geo[0]);
		}
	}
	df = x;
}

void SpatVector::setLinesStartEnd(std::vector<double> &x, std::string crs) {
	size_t n = x.size() / 4;
	if (n == 0) return;
	size_t n2 = 2 * n;
	size_t n3 = 3 * n;
	SpatGeom g;
	g.gtype = lines;
	SpatPart p({x[0], x[n]},{x[n2], x[n3]});
	g.addPart(p);
	geoms.resize(n, g);
	for (size_t i=1; i<n; i++) {
		geoms[i].parts[0].x[0] = x[i];
		geoms[i].parts[0].x[1] = x[i+n];
		geoms[i].parts[0].y[0] = x[i+n2];
		geoms[i].parts[0].y[1] = x[i+n3];
		geoms[i].extent.xmin = *std::min_element(geoms[i].parts[0].x.begin(), geoms[i].parts[0].x.end());
		geoms[i].extent.xmax = *std::max_element(geoms[i].parts[0].x.begin(), geoms[i].parts[0].x.end());
		geoms[i].extent.ymin = *std::min_element(geoms[i].parts[0].y.begin(), geoms[i].parts[0].y.end());
		geoms[i].extent.ymax = *std::max_element(geoms[i].parts[0].y.begin(), geoms[i].parts[0].y.end());
	}
	computeExtent();
	setSRS( {crs} );
}




SpatVector SpatVector::subset_rows(std::vector<long> range) {

	SpatVector out;
	long n = nrow();
	std::vector<size_t> r;
	r.reserve(range.size());
	for (size_t i=0; i<range.size(); i++) {
		if ((range[i] >= 0) && (range[i] < n)) {
			r.push_back(range[i]);
		}
	}

	out.reserve(r.size());
	for (size_t i=0; i < r.size(); i++) {
		out.addGeom( geoms[r[i]] );
	}
	out.srs = srs;
	out.df = df.subset_rows(r);
	return out;
}


SpatVector SpatVector::subset_rows(std::vector<size_t> range) {

	SpatVector out;
	size_t n = nrow();
	std::vector<size_t> r;
	out.reserve(r.size());
	for (size_t i=0; i<range.size(); i++) {
		if (range[i] < n) {
			r.push_back(range[i]);
		}
	}

	for (size_t i=0; i < r.size(); i++) {
		out.addGeom( geoms[r[i]] );
	}
	out.srs = srs;
	out.df = df.subset_rows(r);
	return out;
}




SpatVector SpatVector::subset_rows(long i) {
	std::vector<long> range(1, i);
	return subset_rows(range);
}


SpatVector SpatVector::remove_rows(std::vector<size_t> range) {

	std::sort(range.begin(), range.end());
	range.erase(std::unique(range.begin(), range.end()), range.end());
	std::reverse(range.begin(), range.end());
	std::vector<size_t> id(size());
	std::iota(id.begin(), id.end(), 0);
	size_t n = size();
	for (size_t i=0; i<range.size(); i++) {
		if (range[i] < n) {
			id.erase(id.begin()+range[i]);
		}
	}
	SpatVector out = subset_rows(id);
	return out;
}




SpatVector SpatVector::subset_cols(std::vector<long> range) {
	long nc = ncol();
	std::vector<size_t> valid;
	valid.reserve(range.size());
	for (size_t i=0; i<range.size(); i++) {
		if ((range[i] >= 0) && (range[i] < nc)) {
			valid.push_back(range[i]);
		}
	}
	SpatVector out = *this;
	out.df = df.subset_cols(valid);
	return out;
}


SpatVector SpatVector::subset_cols(long i) {
	if (i < 0) {
		SpatVector out;
		out.geoms = geoms;
		out.srs = srs;
		return out;
	}
	std::vector<long> range = {i};
	return subset_cols(range);
}


SpatVector SpatVector::append(SpatVector x, bool ingnorecrs) {
	if (size() == 0) return x;
	if (x.empty()) return *this;

	SpatVector out;
	std::string gtype = type();
	std::string xtype = x.type();
	if ((gtype != xtype) && (gtype != "none") && (xtype != "none")) {
		out.setError("geom types do not match");
		return out;
	}

	if (!(ingnorecrs)) {
		if (!srs.is_same(x.srs, true)) {
			out.setError("append: crs does not match");
			return out;
		}
	}
	out = *this;
	out.reserve(out.size() + x.size());

	for (size_t i=0; i<x.size(); i++) {
		out.addGeom(x.getGeom(i));
	}
	if ((df.nrow() == 0) && (x.df.nrow() == 0)) {
		return out;
	}
	if ((df.nrow() > 0) && (x.df.nrow() > 0)) {
		out.df.rbind(x.df);
		return out;
	}
	if (x.df.nrow() == 0) {
		out.df.add_rows(x.size());
	} else {
		std::vector<size_t> i;
		out.df = x.df.subset_rows(i);
		out.df.add_rows(size());
		out.df.rbind(x.df);
	}
	return out;
}



SpatVector SpatVector::cbind(SpatDataFrame d) {
	if (nrow() != d.nrow()) {
		SpatVector out;
		out.setError("nrow does not match");
		return out;
	}
	SpatVector out = *this;
	if (!out.df.cbind(d)) {
		out.setError("cbind failed");
	}
	return out;
}



SpatVector SpatVector::as_points(bool multi, bool skiplast) {
	if (geoms.empty()) {
		SpatVector v = *this;
		v.addWarning("input has no geometries");
		return v;
	}

	// the first geometry can be empty
	std::string gtype = type();
	if ((gtype == "points") || (gtype == "none")) {
		SpatVector v = *this;
		v.addWarning("returning a copy");
		return v;
	}

	SpatVector v = *this;

	if (gtype == "lines") {
		for (size_t i=0; i < v.geoms.size(); i++) {
			SpatGeom g;
			g.gtype = points;
			for (size_t j=0; j<geoms[i].parts.size(); j++) {
				SpatPart p = geoms[i].parts[j];
				if (!p.empty()) {
					size_t n = p.size();
					bool pz = p.hasZ() && (p.z.size() == n);
					for (size_t k=0; k<n; k++) {
						if (pz) {
							g.addPart(SpatPart(p.x[k], p.y[k], p.z[k]));
						} else {
							g.addPart(SpatPart(p.x[k], p.y[k]));
						}
					}
				}
			}
			v.geoms[i] = g;
		}
	} else {
		size_t skip=skiplast;
		for (size_t i=0; i < v.geoms.size(); i++) {
			SpatGeom g;
			g.gtype = points;
			for (size_t j=0; j<geoms[i].parts.size(); j++) {
				SpatPart p = geoms[i].parts[j];
				if (!p.empty()) {
					size_t n = p.size() - skip;
					bool pz = p.hasZ() && (p.z.size() == p.size());
					for (size_t k=0; k<n; k++) {
						if (pz) {
							g.addPart(SpatPart(p.x[k], p.y[k], p.z[k]));
						} else {
							g.addPart(SpatPart(p.x[k], p.y[k]));
						}
					}
					if (p.hasHoles()) {
						size_t nh = p.nHoles();
						for (size_t h=0; h<nh; h++) {
							size_t hn = p.holes[h].size()-skip;
							bool hz = p.holes[h].hasZ() && (p.holes[h].z.size() == p.holes[h].size());
							for (size_t k=0; k<hn; k++) {
								if (hz) {
									g.addPart(SpatPart(p.holes[h].x[k], p.holes[h].y[k], p.holes[h].z[k]));
								} else {
									g.addPart(SpatPart(p.holes[h].x[k], p.holes[h].y[k]));
								}
							}
						}
					}
				}
			}
			v.geoms[i] = g;
		}
	}
	if (multi) {
		v.df = df;
	} else {
		v = v.disaggregate(false);
	}
	return(v);
}

SpatVector SpatVector::as_lines() {
	SpatVector v;

	std::string gtype = type();
	if ((gtype == "none") || (gtype == "lines")) {
		return *this;
	}

	if (gtype == "points") {
		if (is_multipoint()) {
			v = *this;
			for (size_t i=0; i<size(); i++) {
				if (geoms[i].empty()) continue;
				// one line for each multipoint
				std::vector<double> x, y, z;
				for (size_t j=0; j<geoms[i].parts.size(); j++) {
					const SpatPart &p = geoms[i].parts[j];
					x.insert(x.end(), p.x.begin(), p.x.end());
					y.insert(y.end(), p.y.begin(), p.y.end());
					z.insert(z.end(), p.z.begin(), p.z.end());
				}
				v.geoms[i] = SpatGeom(SpatPart(x, y, z), lines);
			}
		} else {
			std::vector<double> x, y;
			x.reserve(size());
			y.reserve(size());
			for (size_t i=0; i<size(); i++) {
				if (geoms[i].empty()) continue;
				x.push_back(geoms[i].parts[0].x[0]);
				y.push_back(geoms[i].parts[0].y[0]);
			}
			SpatPart p(x, y);
			SpatGeom g(p, lines)	;
			v.setGeom(g);
			v.srs = srs;
		}
		return v;
	}
/*
		for (int i=geoms.size()-1; i >=0; i--) {
			if (v.geoms[i].parts.size() > 1) {
				for (size_t j=1; j<v.geoms[i].parts.size(); j++) {
					v.geoms[i].parts[0].x.push_back(v.geoms[i].parts[j].x[0]);
					v.geoms[i].parts[0].y.push_back(v.geoms[i].parts[j].y[0]);
					v.geoms[i].gtype = lines;
				}
				v.geoms[i].parts.resize(1);
			} else {
				v.geoms.erase(v.geoms.begin()+i);
			}
		}
		return v;
	}
*/
	// polygons
	v = *this;
	for (size_t i=0; i<size(); i++) {
		for (size_t j=0; j < v.geoms[i].size(); j++) {
			SpatPart p = v.geoms[i].parts[j];
			if (p.hasHoles()) {
				for (size_t k=0; k < p.nHoles(); k++) {
					SpatHole h = p.getHole(k);
					SpatPart pp(h.x, h.y, h.z);
					v.geoms[i].addPart(pp);
				}
				p.holes.resize(0);
				v.geoms[i].parts[j] = p;
			}
		}
		if (v.geoms[i].gtype != null) v.geoms[i].gtype = lines;
	}
	v.df = df;
	return(v);
}


void vecround(std::vector<double> &x, int digits) {
	for (double& d : x) d = roundn(d, digits);
}

void remove_duplicates(std::vector<double> &x, std::vector<double> &y, std::vector<double> &z, int digits) {
	if (digits > -1) {
		vecround(x, digits);
		vecround(y, digits);
	}
	if (x.size() < 2) return;
	bool hasz = z.size() == x.size();
	for (size_t i = x.size() - 1; i > 0; i--) {
		if ((x[i] == x[i-1]) && (y[i] == y[i-1])) {
			x.erase(x.begin()+i);
			y.erase(y.begin()+i);
			if (hasz) z.erase(z.begin()+i);
		}
	}
}


void SpatGeom::remove_duplicate_nodes(int digits) {
	if (parts.empty()) return;
	// Each geometry type has a different minimum-vertex requirement
	// for a part. We must not silently drop valid lines (which only
	// need 2 vertices) just because polygons need 4 to close a ring.
	size_t min_part = 1;
	if (gtype == lines)         min_part = 2;
	else if (gtype == polygons) min_part = 4;

	// Walk the parts list backward so erases below `i` don't shift the
	// iteration, and start at parts.size()-1 inclusive (down to 0). We
	// can't use a size_t loop for that (it would underflow), so iterate
	// `i = parts.size() ... 1` and use `idx = i - 1`.
	for (size_t i = parts.size(); i > 0; i--) {
		size_t idx = i - 1;
		remove_duplicates(parts[idx].x, parts[idx].y, parts[idx].z, digits);
		if (parts[idx].x.size() < min_part) {
			parts.erase(parts.begin() + idx);
			continue;
		}
		if (parts[idx].hasHoles()) {
			// Same backward-iteration pattern for the holes list. A
			// hole is always a ring, so the threshold is 4 regardless
			// of the outer geometry type.
			for (size_t k = parts[idx].nHoles(); k > 0; k--) {
				size_t hidx = k - 1;
				remove_duplicates(parts[idx].holes[hidx].x,
				                  parts[idx].holes[hidx].y,
				                  parts[idx].holes[hidx].z, digits);
				if (parts[idx].holes[hidx].x.size() < 4) {
					parts[idx].holes.erase(parts[idx].holes.begin() + hidx);
				}
			}
		}
	}
}


SpatVector SpatVector::remove_duplicate_nodes(int digits) {
	SpatVector v = *this;
	if (geoms.empty() || (type() == "points")) {
		v.addWarning("returning a copy");
		return v;
	}
	for (size_t i=0; i<size(); i++) {
		v.geoms[i].remove_duplicate_nodes(digits);
	}
	return(v);
}


SpatVectorCollection::SpatVectorCollection() {}

SpatVector SpatVectorCollection::append() {
	SpatVector out;
	size_t n = size();
	if (n < 1) {
		out.setError("no data in collection");
		return out;
	}
	out = v[0];
	std::string gtype = out.type();
	for (size_t i=1; i<n; i++) {
		if (v[i].empty()) continue;
		if (out.empty()) {
			out = v[i];
			gtype = out.type();
			continue;
		}
		std::string vtype = v[i].type();
		if (gtype == "none") {
			// only empty geometries so far
			gtype = vtype;
		} else if ((vtype != gtype) && (vtype != "none")) {
			out.setError("all SpatVectors must have the same geometry type");
			return out;
		}
		//too much copying
		//out = out.append(v[i], true);

		out.geoms.insert(out.geoms.end(), v[i].geoms.begin(), v[i].geoms.end());
		out.extent.unite(v[i].extent);

		if ((out.df.nrow() == 0) && (v[i].df.nrow() == 0)) {
			continue;
		}
		if ((out.df.nrow() > 0) && (v[i].df.nrow() > 0)) {
			out.df.rbind(v[i].df);
			continue;
		}
		if (v[i].df.nrow() == 0) {
			out.df.add_rows(v[i].size());
		} else {
			std::vector<size_t> r0;
			out.df = v[i].df.subset_rows(r0);
			out.df.add_rows(out.size()-v[i].size());
			out.df.rbind(v[i].df);
		}
	}
	return out;
}

bool SpatVectorCollection::setNames(std::vector<std::string> nms, bool make_valid) {
	recycle(nms, size());
	names = nms;
	return true;
}


SpatVector SpatVector::round(int digits) {
	SpatVector out = *this;
	size_t ng = out.size();
	for (size_t i=0; i<ng; i++) {
		size_t np = out.geoms[i].size();
		for (size_t j=0; j<np; j++) {
			vecround(out.geoms[i].parts[j].x, digits);
			vecround(out.geoms[i].parts[j].y, digits);
			if (out.geoms[i].parts[j].hasHoles()) {
				size_t nh = out.geoms[i].parts[j].holes.size();
				for (size_t k=0; k<nh; k++) {
					vecround(out.geoms[i].parts[j].holes[k].x, digits);
					vecround(out.geoms[i].parts[j].holes[k].y, digits);
				}
			}
		}
		out.geoms[i].computeExtent();
	}
	out.computeExtent();
	return(out);
}


SpatVector SpatVector::normalize_longitude() {
	SpatVector out = *this;
	SpatExtent e = {180, 361, -91, 91};
	SpatVector x = out.crop(e, false);
	if (x.nrow() > 0) {
		x = x.shift(-360, 0);
		SpatVector v(e, "");
		out = out.erase(v);
		out = out.append(x, true);
	}
	e = {-360, -180, -91, 91};
	x = out.crop(e, false);
	if (x.nrow() > 0) {
		x = x.shift(360, 0);
		SpatVector v(e, "");
		out = out.erase(v);
		out = out.append(x, true);
	}
	return out;
}


SpatVector SpatVector::rotate_longitude(double longitude, bool left) {
	SpatVector out = *this;
	size_t ng = out.size();
	for (size_t i=0; i<ng; i++) {
		size_t np = out.geoms[i].size();
		for (size_t j=0; j<np; j++) {
			size_t nx = out.geoms[i].parts[j].x.size();
			if (left) {
				for (size_t k=0; k<nx; k++) {
					if (out.geoms[i].parts[j].x[k] > longitude) {
						out.geoms[i].parts[j].x[k] = out.geoms[i].parts[j].x[k] - 360;
					}
				}
			} else {
				for (size_t k=0; k<nx; k++) {
					if (out.geoms[i].parts[j].x[k] < longitude) {
						out.geoms[i].parts[j].x[k] = out.geoms[i].parts[j].x[k] + 360;
					}
				}
			}
			if (out.geoms[i].parts[j].hasHoles()) {
				size_t nh = out.geoms[i].parts[j].holes.size();
				for (size_t k=0; k<nh; k++) {
					size_t nx = out.geoms[i].parts[j].holes[k].x.size();
					if (left) {
						for (size_t h=0; h<nx; h++) {
							if (out.geoms[i].parts[j].holes[k].x[h] > longitude) {
								out.geoms[i].parts[j].holes[k].x[h] = out.geoms[i].parts[j].holes[k].x[h] - 360;
							} 
						}
					} else {
						for (size_t h=0; h<nx; h++) {
							if (out.geoms[i].parts[j].holes[k].x[h] < longitude) {
								out.geoms[i].parts[j].holes[k].x[h] = out.geoms[i].parts[j].holes[k].x[h] + 360;
							} 
						}
					}
				}
			}
		}
		out.geoms[i].computeExtent();
	}
	out.computeExtent();
	return(out);
}


std::vector<std::vector<std::vector<double>>> SpatVector::linesList() {
	size_t ni = nrow();
	std::vector<std::vector<std::vector<double>>> out(ni);
	for (size_t i=0; i < ni; i++) {
		SpatGeom g = getGeom(i);
		size_t nj = g.size();
		if (nj == 0) { // empty
			continue;
		}
		out[i].resize(2);
		size_t ncr = g.ncoords()+nj-1;
		out[i][0].reserve(ncr);
		out[i][1].reserve(ncr);
		for (size_t j=0; j<nj; j++) {
			if (j > 0) {
				out[i][0].push_back(NAN);
				out[i][1].push_back(NAN);
			}
			out[i][0].insert(out[i][0].end(), g.parts[j].x.begin(), g.parts[j].x.end());
			out[i][1].insert(out[i][1].end(), g.parts[j].y.begin(), g.parts[j].y.end());
		}
	}
	return out;
}


std::vector<std::vector<double>> SpatVector::linesNA() {
	size_t ni = nrow();
	size_t n = ncoords() + ni;
	std::vector<std::vector<double>> out(2);
	out[0].reserve(n);
	out[1].reserve(n);
	for (size_t i=0; i < ni; i++) {
		SpatGeom g = getGeom(i);
		size_t nj = g.size();
		for (size_t j=0; j<nj; j++) {
			out[0].insert(out[0].end(), g.parts[j].x.begin(), g.parts[j].x.end());
			out[1].insert(out[1].end(), g.parts[j].y.begin(), g.parts[j].y.end());
			out[0].push_back(NAN);
			out[1].push_back(NAN);
			size_t nk = g.parts[j].nHoles();
			for (size_t k=0; k<nk ; k++) {
				out[0].insert(out[0].end(), g.parts[j].holes[k].x.begin(), g.parts[j].holes[k].x.end());
				out[1].insert(out[1].end(), g.parts[j].holes[k].y.begin(), g.parts[j].holes[k].y.end());
				out[0].push_back(NAN);
				out[1].push_back(NAN);
			}
		}
	}
	if (!out[0].empty()) {
		out[0].pop_back();
		out[1].pop_back();
	}
	return out;
}


std::vector<std::vector<std::vector<std::vector<double>>>> SpatVector::polygonsList() {
	size_t ni = nrow();
	std::vector<std::vector<std::vector<std::vector<double>>>> out(ni);
	for (size_t i=0; i < ni; i++) {
		SpatGeom g = getGeom(i);
		size_t nj = g.size();
		if (nj == 0) { // empty
			continue;
		}
		out[i].resize(nj);
		for (size_t j=0; j<nj; j++) {
			out[i][j].resize(2);
			size_t nk = g.parts[j].nHoles();
			if (nk > 0) {
				size_t ncr = g.parts[j].ncoords()+nk;
				out[i][j][0].reserve(ncr);
				out[i][j][1].reserve(ncr);
				out[i][j][0].insert(out[i][j][0].end(), g.parts[j].x.begin(), g.parts[j].x.end());
				out[i][j][1].insert(out[i][j][1].end(), g.parts[j].y.begin(), g.parts[j].y.end());
				for (size_t k=0; k<nk ; k++) {
					out[i][j][0].push_back(NAN);
					out[i][j][1].push_back(NAN);
					out[i][j][0].insert(out[i][j][0].end(), g.parts[j].holes[k].x.begin(), g.parts[j].holes[k].x.end());
					out[i][j][1].insert(out[i][j][1].end(), g.parts[j].holes[k].y.begin(), g.parts[j].holes[k].y.end());
				}
			} else {
				out[i][j][0] = g.parts[j].x;
				out[i][j][1] = g.parts[j].y;
			}
		}
	}
	return out;
}



