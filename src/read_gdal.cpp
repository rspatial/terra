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


#include <stdexcept>
#include <algorithm>
#include <stdint.h>
#include <cmath>
#include <cstdlib>
#include <cerrno>
#include <cstring>
#include <cctype>
#include <limits>
#include <vector>
//#include <regex>

//#include "spatRaster.h"
#include "spatRasterMultiple.h"

#include "vecmath.h"
#include "file_utils.h"
#include "string_utils.h"
#include "spatTime.h"
#include "recycle.h"
#include "gdalio.h"

//#include "NA.h"

#include "gdal_priv.h"
#include "gdal_compat.h"
#include "cpl_conv.h" // for CPLMalloc()
#include "cpl_string.h"
#include "ogr_spatialref.h"

#include "gdal_rat.h"
//#include "hdr.h"

#if GDAL_VERSION_MAJOR >= 3
#include "proj.h"
#endif


void SpatRaster::gdalogrproj_init(std::string path) {
    GDALAllRegister();
    OGRRegisterAll();
	//GDALregistred = true;
#if GDAL_VERSION_MAJOR >= 3
 #ifdef PROJ_6
	if (!path.empty()) {
		const char *cp = path.c_str();
		proj_context_set_search_paths(PJ_DEFAULT_CTX, 1, &cp);
	}
 #endif
 #ifdef PROJ_71
	#ifndef __EMSCRIPTEN__
		proj_context_set_enable_network(PJ_DEFAULT_CTX, 1);
	#endif
 #endif
#endif

}



/*
bool GetTime(std::string filename, std::vector<int64_t> &time, std::string &timestep, size_t nl) {
	filename += ".time";
	if (!file_exists(filename)) {
		return false;
	}
	std::vector<std::string> s = read_text(filename);
	if (nl != (s.size()-1)) return false;
	time.reserve(nl);
	timestep = s[0];
	for (size_t i=0; i<nl; i++) {
		time.push_back( parse_time(s[i+1]) );
	}
	return true;
}

bool GetUnits(std::string filename, std::vector<std::string> &units, size_t nl) {
	filename += ".unit";
	if (!file_exists(filename)) {
		return false;
	}
	units = read_text(filename);
	if (nl != units.size()) return false;
	return true;
}
*/

bool ncdf_good_ends(std::string const &s) {
	std::vector<std::string> end = {"_bnds", "_bounds", "lat", "lon", "longitude", "latitude"};
	for (size_t i=0; i<end.size(); i++) {
		if (s.length() >= end[i].length()) {
			if (s.compare(s.length() - end[i].length(), s.length(), end[i]) == 0) {
				return false;
			}
		}
	}
	if (s == "x" || s == "y" || s == "northing" || s == "easting") {
		return false;
	}
	return true;
}

// the strings in a json array, e.g. ["a","b,c"]
static std::vector<std::string> json_strings(const std::string &s) {
	std::vector<std::string> out;
	std::string cur;
	bool open = false;
	size_t start = s.find('[');
	if (start == std::string::npos) return out;
	for (size_t i=(start+1); i<s.size(); i++) {
		if (open) {
			if ((s[i] == '\\') && ((i+1) < s.size()) && ((s[i+1] == '"') || (s[i+1] == '\\'))) {
				cur += s[++i];
			} else if (s[i] == '"') {
				out.push_back(cur);
				cur.clear();
				open = false;
			} else {
				cur += s[i];
			}
		} else if (s[i] == '"') {
			open = true;
		} else if (s[i] == ']') {
			break;
		}
	}
	return out;
}


bool read_aux_json(std::string filename, std::vector<int64_t> &time, std::string &timestep, std::string &calendar, std::vector<std::string> &units, size_t nlyr) {
	filename += ".aux.json";
	if (!file_exists(filename)) return false;
	std::vector<std::string> s = read_text(filename);
	// files with Windows line endings
	for (std::string &line : s) {
		if (!line.empty() && (line.back() == '\r')) line.pop_back();
	}
	int itime=-1, istep=-1, iunit=-1, ical=-1;
	for (size_t i=0; i<s.size(); i++) {
		std::vector<std::string> x = strsplit_first(s[i], ":");
		if (x.size() != 2) continue;
		x[0].erase(std::remove(x[0].begin(), x[0].end(), '\"'), x[0].end());
		if (x[0] == "time") itime = i;
		if (x[0] == "timestep") istep = i;
		if (x[0] == "calendar") ical = i;
		if (x[0] == "unit") iunit = i;
	}
	if (itime >= 0) {
		try {
			std::string cal;
			if (ical >= 0) {
				std::vector<std::string> x = strsplit_first(s[ical], ":");
				if (x.size() == 2) {
					x = strsplit(x[1], ",");
					unquote(x[0]);
					cal = normalize_calendar(x[0]);
				}
			}
			std::vector<std::string> x = strsplit_first(s[itime], "[");
			if (x.size() == 2) {
				x = strsplit(x[1], "]");
				x = strsplit(x[0], ",");
				std::vector<int64_t> tm;
				for (size_t i=0; i<x.size(); i++) {
					unquote(x[i]);
					tm.push_back( parse_time(x[i], cal) );
				}
				if (tm.size() == nlyr) {
					time = tm;
					calendar = cal;
				}
			}
			if ((istep >= 0) && !time.empty()) {
				std::vector<std::string> x = strsplit_first(s[istep], ":");
				if (x.size() == 2) {
					x = strsplit(x[1], ",");
					unquote(x[0]);
					timestep = x[0];
				}
			}
		} catch(...) {}
	}
	if (iunit >= 0) {
		std::vector<std::string> x = json_strings(s[iunit]);
		if (x.size() == nlyr) {
			units = x;
		}
	}
	return false;
}


void prints(std::vector<std::string> x) {
#ifdef useRcpp
	for (size_t i=0; i<x.size(); i++) {Rcpp::Rcout << x[i] << " ";}
	Rcpp::Rcout << "\n";
#endif
}


bool GetRAT(GDALRasterAttributeTable *pRAT, SpatCategories &cats, const std::string &driver) {

/*
	const char *GFU_type_string[] = {"GFT_Integer", "GFT_Real","GFT_String"};
	const char *GFU_usage_string[] = {"GFU_Generic", "GFU_PixelCount", "GFU_Name", "GFU_Min",
		"GFU_Max", "GFU_MinMax", "GFU_Red", "GFU_Green", "GFU_Blue", "GFU_Alpha", "GFU_RedMin",
		"GFU_GreenMin", "GFU_BlueMin", "GFU_AlphaMin", "GFU_RedMax", "GFU_GreenMax", "GFU_BlueMax",
		"GFU_AlphaMax", "GFU_MaxCount"};
	std::vector<std::string> GFT_type;
	std::vector<std::string> GFT_usage;
*/

//	auto tabtype = pRAT->GetTableType(); perhaps check for "GRTT_ATHEMATIC" #1845

	size_t nc = (int) pRAT->GetColumnCount();
	size_t nr = (int) pRAT->GetRowCount();

	std::vector<std::string> ss = {"histogram", "count", "pixel count", "red", "green", "blue", "alpha", "opacity", "r", "g", "b", "a"};

	std::vector<std::string> ratnms;
	std::vector<int> id, id2;

	bool hasvalue=false;
	for (size_t i=0; i<nc; i++) {
		std::string name = pRAT->GetNameOfCol(i);
		ratnms.push_back(name);
		lowercase(name);
		if (!hasvalue && ((name == "value") || (name == "pixel value") || (name == "id") || (name == "ids"))) {
			id.insert(id.begin(), i);
			hasvalue = true;
		} else {
			int k = where_in_vector(name, ss, false);
			if (k >= 0) {
				id2.push_back(i);
			} else {
				id.push_back(i);
			}
		}
	}
	bool good_rat = true;
	size_t sid = id.size();
//	Rcpp::Rcout << hasvalue << " " << sid << std::endl;
	if ((hasvalue && sid == 1) || ((!hasvalue) && sid == 0)) {
// #790 avoid having just "count" or "histogram". return false for #1845
		good_rat = false;
		return false;
	}
	id.insert(id.end(), id2.begin(), id2.end());

	if (driver == "AIG") {
		std::vector<std::string> compnms = {"ID", "VALUE", "COUNT"};
		if ((id.size() == 3) && (ratnms == compnms)) {
			cats.index = -1;
			return false;
		}
	}

	if (!hasvalue) {
// more checking would be needed if there are indeed cases
// where there simply is no index variable which is what is assumed now
// based on the naming of the variables
//		std::string name = pRAT->GetNameOfCol(0);
//		GDALRATFieldType nc_type = pRAT->GetTypeOfCol(0);
//		if ((nc_type == GFT_Integer) || (nc_type == GFT_Real)) {
//			good_rat = true;
//		} else {
			std::vector<long> vid(nr);
			std::iota(vid.begin(), vid.end(), 0);
			cats.d.add_column(vid, "value");
//		}
	}

	int first_string = -1;

	for (size_t k=0; k<id.size(); k++) {
		size_t i = id[k];
		std::string name = pRAT->GetNameOfCol(i);
		GDALRATFieldType nc_type = pRAT->GetTypeOfCol(i);
//		GFT_type.push_back(GFU_type_string[nc_types[i]]);
//		GDALRATFieldUsage nc_usage = pRAT->GetUsageOfCol(i);
//		GFT_usage.push_back(GFU_usage_string[nc_usages[i]]);

		if (nc_type == GFT_Integer) {
			std::vector<long> d(nr);
			for (size_t j=0; j<nr; j++) {
				d[j] = (int) pRAT->GetValueAsInt(j, i);
			}
			cats.d.add_column(d, name);
		} else if (nc_type == GFT_Real) {
			std::vector<double> d(nr);
			for (size_t j=0; j<nr; j++) {
				d[j] = (double) pRAT->GetValueAsDouble(j, i);
			}
			cats.d.add_column(d, name);
		} else if (nc_type == GFT_String) {
			std::vector<std::string> d(nr);
			for (size_t j=0; j<nr; j++) {
				d[j] = (std::string) pRAT->GetValueAsString(j, i);
			}
			if (first_string < 0) first_string = cats.d.ncol();
			cats.d.add_column(d, name);
		}
	}	
	if (cats.d.nrow() == 0) {
		return false;
	}
	cats.index = good_rat ? (first_string >= 0 ? first_string :(cats.d.ncol() > 1 ? 1 : 0)) : -1;
	return true;
}


bool GetVAT(std::string filename, SpatCategories &vat) {

	filename += ".vat.dbf";
	if (!file_exists(filename)) {
		return false;
	}

	SpatVector v, fvct;
	std::vector<double> fext;

	v.read(filename, "", "", fext, fvct, false, "", "", {}); 
	if (v.df.nrow() == 0) return false;


	std::vector<std::string> nms = v.df.get_names();
	std::vector<std::string> ss = {"count", "histogram"};

	std::vector<size_t> rng;
	rng.reserve(nms.size());

	for (size_t i=0; i<nms.size(); i++) {
		int j = where_in_vector(nms[i], ss, true);
		if (j < 0) rng.push_back(i);
	}

	if (rng.size() > 1) {
		vat.d = v.df.subset_cols(rng);
//		vat.d.names[0] = "ID";
		vat.index = 1;
		std::string sc = vat.d.names[1];
		lowercase(sc);
		if (sc == "count") {
			if (rng.size() == 2) {
				return false;
			} else {
				vat.index = 2;
			}
		}
		return true;
	}
	return false;
}


SpatDataFrame GetCOLdf(GDALColorTable *pCT) {

	SpatDataFrame out;
	size_t nc = (int) pCT->GetColorEntryCount();

	out.add_column(1, "value");
	out.add_column(1, "red");
	out.add_column(1, "green");
	out.add_column(1, "blue");
	out.add_column(1, "alpha");
	out.reserve(nc);

	for (size_t i=0; i<nc; i++) {
		const GDALColorEntry * col = pCT->GetColorEntry(i);
		out.iv[0].push_back(i);
		out.iv[1].push_back(col->c1);
		out.iv[2].push_back(col->c2);
		out.iv[3].push_back(col->c3);
		out.iv[4].push_back(col->c4);
	}
	return(out);
}

bool getIntFromDoubleCol(std::vector<double> & dv, std::vector<long> &iv) {
	double dmn = vmin(dv, true);
	if (dmn < 0) return false;
	double dmx = vmax(dv, true);
	if (dmx > 255) {
		return false;
	}
	iv.resize(0);
	iv.reserve(dv.size());
	if (dmx <= 1) {
		for (size_t i=0; i<dv.size(); i++) {
			iv.push_back( dv[i] * 255 );
		}
	} else {
		for (size_t i=0; i<dv.size(); i++) {
			iv.push_back( dv[i] );
		}
	}
	return true;
}

bool setIntCol(SpatDataFrame &d, SpatDataFrame &out, int k, std::string name) {
	if (d.itype[k] == 0) {
		std::vector<long> iv;
		size_t j = d.iplace[k];
		if (getIntFromDoubleCol(d.dv[j], iv)) {
			out.add_column(iv, name);
		} else {
			return false;
		}
	} else if (d.itype[k] == 1) {
		size_t j = d.iplace[k];
		long dmn = vmin(d.iv[j], true);
		if (dmn < 0) return false;
		long dmx = vmax(d.iv[j], true);
		if (dmx > 255) return false;
		out.add_column(d.iv[j], name);
	} else {
		return false;
	}
	return true;
}


bool colsFromRat(SpatDataFrame &d, SpatDataFrame &out) {

	if ((d.nrow() == 0) || (d.ncol() == 0)) {
		return false;
	}

	std::vector<std::string> ss = d.get_names();
	for (size_t i=0; i<ss.size(); i++) {
		lowercase(ss[i]);
	}
//	int k = where_in_vector("value", ss, true);
//	if (k >= 0) {
	int k = 0;  
	size_t j = d.iplace[k];

	if (d.itype[k] == 1) {
		out.add_column(d.iv[j], "value");
	} else if (d.itype[k] == 0) {
		std::vector<long> x;
		x.reserve(d.nrow());
		for (size_t i=0; i<d.nrow(); i++) {
			x.push_back(d.dv[j][i]);
		}
		out.add_column(x, "value");
	} else {
		return false;
	}

	std::vector<std::string> cols1 = {"red", "green", "blue"};
	std::vector<std::string> cols2 = {"r", "g", "b"};
	for (size_t i=0; i<3; i++) {
		int k = where_in_vector(cols1[i], ss, true);
		if (k >= 0) {
			if (!setIntCol(d, out, k, cols1[i])) return false;
		} else {
			int k = where_in_vector(cols2[i], ss, true);
			if (k >= 0) {
				if (!setIntCol(d, out, k, cols1[i])) return false;
			} else {
				return false;
			}
		}
	}
	k = where_in_vector("alpha", ss, true);
	if (k >= 0) {
		setIntCol(d, out, k, "alpha");
	} else {
		int k = where_in_vector("transparency", ss, true);
		if (k >= 0) {
			setIntCol(d, out, k, "alpha");
		} else {
			int k = where_in_vector("opacity", ss, true);
			if (k >= 0) {
				setIntCol(d, out, k, "alpha");
			}
		}
	}
	if (out.ncol() < 5) { // no (valid) alpha
		std::vector<long> a(out.nrow(), 255);
		out.add_column(a, "alpha");
	}
	return true;
}


/*
SpatDataFrame GetColFromRAT(SpatDataFrame &rat) {

	SpatDataFrame out;
	size_t nr = rat.nrow();
	if (nr > 256) return out;
	std::vector<std::string> nms = rat.get_names();
	int red = where_in_vector("red", nms, false);
	int green = where_in_vector("green", nms, false);
	int blue = where_in_vector("blue", nms, false);
	int alpha = where_in_vector("alpha", nms, true);
	std::vector<unsigned> r {(unsigned)red, (unsigned)green, (unsigned)blue};
	if (alpha >= 0) {
		r.push_back(alpha);
	}
	out = rat.subset_cols(r);
	if (alpha < 0) {
		std::vector<long> a(nr, 255);
		out.add_column(a, "alpha");
	}
	out.names = {"red", "green", "blue", "alpha"};
	return out;
}
*/

static bool meta_item(const std::vector<std::string> &items, const std::string &key, std::string &val) {
	const std::string pfx = key + "=";
	for (size_t i = 0; i < items.size(); i++) {
		if (items[i].compare(0, pfx.size(), pfx) == 0) {
			val = items[i].substr(pfx.size());
			return true;
		}
	}
	return false;
}


static std::vector<std::string> split_ws(const std::string &s) {
	std::vector<std::string> out;
	size_t i = 0;
	while (i < s.size()) {
		while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) i++;
		if (i >= s.size()) break;
		size_t j = i;
		while (j < s.size() && !std::isspace(static_cast<unsigned char>(s[j]))) j++;
		out.push_back(s.substr(i, j - i));
		i = j;
	}
	return out;
}


static std::vector<std::string> split_sep(const std::string &s, char sep) {
	std::vector<std::string> out;
	std::string cur;
	for (size_t i = 0; i < s.size(); i++) {
		if (s[i] == sep) {
			out.push_back(cur);
			cur.clear();
		} else {
			cur.push_back(s[i]);
		}
	}
	out.push_back(cur);
	return out;
}


static bool parse_flag_values(const std::string &in, std::vector<double> &out) {
	std::string s = in;
	lrtrim(s);
	if (s.size() >= 2 && s.front() == '{' && s.back() == '}') {
		s = s.substr(1, s.size() - 2);
	}
	out.clear();
	size_t i = 0;
	while (i < s.size()) {
		while (i < s.size() && (s[i] == ',' || std::isspace(static_cast<unsigned char>(s[i])))) i++;
		if (i >= s.size()) break;
		size_t j = i;
		while (j < s.size() && s[j] != ',' && !std::isspace(static_cast<unsigned char>(s[j]))) j++;
		std::string tok = s.substr(i, j - i);
		char *end = nullptr;
		double v = std::strtod(tok.c_str(), &end);
		if (end == tok.c_str() || end == nullptr || *end != '\0' || !std::isfinite(v)) {
			return false;
		}
		out.push_back(v);
		i = j;
	}
	return !out.empty();
}


// CF flag_values / flag_meanings. flag_masks is a bitfield, not categories.
// terra_labels keeps labels that are not legal CF tokens (joined by ASCII unit separator).
bool categories_from_cf_flags(const std::vector<double> &vals, const std::string &meanings, const std::string &terra_labels, const std::string &colname, const std::string &labtype, SpatCategories &out) {
	if (vals.empty()) return false;

	const double lo = static_cast<double>(std::numeric_limits<int>::min());
	const double hi = static_cast<double>(std::numeric_limits<int>::max());
	std::vector<long> ids(vals.size());
	for (size_t i = 0; i < vals.size(); i++) {
		double r = std::round(vals[i]);
		if (!std::isfinite(r) || r < lo || r > hi) return false;
		ids[i] = static_cast<long>(r);
	}
	std::vector<long> sorted = ids;
	std::sort(sorted.begin(), sorted.end());
	if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) return false;

	std::vector<std::string> labs;
	if (!terra_labels.empty()) {
		labs = split_sep(terra_labels, '\x1f');
		if (labs.size() != ids.size()) labs.clear();
	}
	if (labs.size() != ids.size()) {
		labs = split_ws(meanings);
	}
	if (labs.size() != ids.size()) return false;

	std::string cn = colname.empty() ? "label" : colname;
	out = SpatCategories();
	out.d.add_column(ids, "value");
	if (labtype == "integer" || labtype == "numeric") {
		bool ok = true;
		if (labtype == "integer") {
			std::vector<long> n(labs.size());
			for (size_t i = 0; i < labs.size() && ok; i++) {
				char *end = nullptr;
				errno = 0;
				long v = std::strtol(labs[i].c_str(), &end, 10);
				if (end == labs[i].c_str() || end == nullptr || *end != '\0' || errno == ERANGE) ok = false;
				else n[i] = v;
			}
			if (ok) out.d.add_column(n, cn);
		} else {
			std::vector<double> n(labs.size());
			for (size_t i = 0; i < labs.size() && ok; i++) {
				char *end = nullptr;
				double v = std::strtod(labs[i].c_str(), &end);
				if (end == labs[i].c_str() || end == nullptr || *end != '\0' || !std::isfinite(v)) ok = false;
				else n[i] = v;
			}
			if (ok) out.d.add_column(n, cn);
		}
		if (!ok) out.d.add_column(labs, cn);
	} else {
		out.d.add_column(labs, cn);
	}
	out.index = 1;
	return true;
}


static bool cf_flags_from_items(const std::vector<std::string> &items, SpatCategories &out) {
	std::string dummy;
	if (meta_item(items, "flag_masks", dummy)) return false;
	std::string fv, fm;
	if (!meta_item(items, "flag_values", fv)) return false;
	if (!meta_item(items, "flag_meanings", fm)) return false;
	std::vector<double> vals;
	if (!parse_flag_values(fv, vals)) return false;
	std::string tlabels, col, typ;
	meta_item(items, "terra_labels", tlabels);
	meta_item(items, "terra_category", col);
	meta_item(items, "terra_category_type", typ);
	return categories_from_cf_flags(vals, fm, tlabels, col, typ, out);
}


static bool cf_flags_from_dataset(const std::vector<std::string> &dataset, const std::string &var, SpatCategories &out) {
	if (var.empty()) return false;
	const char *keys[] = {"flag_values", "flag_meanings", "flag_masks", "terra_labels", "terra_category", "terra_category_type"};
	std::vector<std::string> items;
	for (size_t k = 0; k < 6; k++) {
		std::string val;
		if (meta_item(dataset, var + "#" + keys[k], val)) {
			items.push_back(std::string(keys[k]) + "=" + val);
		}
	}
	return cf_flags_from_items(items, out);
}


SpatCategories GetCategories(char **pCat, std::string name) {
	long n = CSLCount(pCat);

	SpatCategories scat;

	std::vector<long> id;
	std::vector<std::string> nms;
	id.reserve(n);
	nms.reserve(n);

	for (long i = 0; i<n; i++) {
		const char *field = CSLGetField(pCat, i);
		std::string s = field;
		if (!s.empty()) {
			id.push_back(i);
			nms.push_back(field);
		}
	}

	scat.d.add_column(id, "value");
	name = name.empty() ? "category" : name;
	scat.d.add_column(nms, name);
	scat.index = 1;
	return(scat);
}


std::string strend(std::string f, size_t n) {
	n = std::min(n, f.length());
	std::string end = f.substr(f.length() - n);
	return end;
}

std::string basename_sds(std::string f) {
	const size_t i = f.find_last_of("\\/");
	if (std::string::npos != i) {
		f.erase(0, i + 1);
	}
	// this may be incorrect of the variable name includes a ":" ?
	const size_t j = f.find_last_of(':');
	if (std::string::npos != j) {
		f.erase(0, j + 1);
	}

	std::string end = strend(f, 3);
	if ((end == ".h5") || (end == ".nc")) {
		f.erase( f.end()-3, f.end() );
	} else if (strend(f, 4) == ".hdf")  {
		f.erase( f.end()-4, f.end() );
	}
	f.erase(std::remove(f.begin(), f.end(), '"'), f.end());

/*
	f = std::regex_replace(f, std::regex("\\.h5$"), "");
	f = std::regex_replace(f, std::regex("\\.hdf$"), "");
	f = std::regex_replace(f, std::regex("\\.nc$"), "");
	f = std::regex_replace(f, std::regex("\""), "");
*/
	return f;
}

std::string getDsWKT(GDALDataset *poDataset) {
	std::string wkt = "";
#if GDAL_VERSION_MAJOR >= 3
	const OGRSpatialReference *srs = poDataset->GetSpatialRef();
	if (srs == NULL) return wkt;
	char *cp;
	const char *options[3] = { "MULTILINE=YES", "FORMAT=WKT2", NULL };
	OGRErr err = srs->exportToWkt(&cp, options);
	if (err == OGRERR_NONE) {
		wkt = std::string(cp);
	}
	CPLFree(cp);

#else
	if (poDataset->GetProjectionRef() != NULL) {
		char *cp;
		OGRSpatialReference oSRS(poDataset->GetProjectionRef());

#if GDAL_VERSION_MAJOR >= 3
		const char *options[3] = { "MULTILINE=NO", "FORMAT=WKT2", NULL };
		OGRErr err = oSRS.exportToWkt(&cp, options);
#else
		OGRErr err = oSRS.exportToWkt(&cp);
#endif
		if (err == OGRERR_NONE) {
			wkt = std::string(cp);
		}
        CPLFree(cp);
	}
#endif
	return wkt;
}

std::string getDsPRJ(GDALDataset *poDataset) {
	std::string prj = "";
#if GDAL_VERSION_MAJOR >= 3
	const OGRSpatialReference *srs = poDataset->GetSpatialRef();
	if (srs == NULL) return prj;
	char *cp;
	OGRErr err = srs->exportToProj4(&cp);
	if (err == OGRERR_NONE) {
		prj = std::string(cp);
	}
        CPLFree(cp);
#else
	if( poDataset->GetProjectionRef() != NULL ) {
		OGRSpatialReference oSRS(poDataset->GetProjectionRef());
		char *pszPRJ = NULL;
		oSRS.exportToProj4(&pszPRJ);
		prj = pszPRJ;
	}
#endif
	return prj;
}


inline std::string dtypename(const std::string &d) {
	if (d == "Float64") return "FLT8S";
	if (d == "Float32") return "FLT4S";
	if (d == "Int64") return "INT8S";
	if (d == "Int32") return "INT4S";
	if (d == "Int16") return "INT2S";
	if (d == "Int8") return "INT1S";
	if (d == "UInt64") return "INT8U";
	if (d == "UInt32") return "INT4U";
	if (d == "UInt16") return "INT2U";
	if (d == "Byte") return "INT1U";
	return "FLT4S";
}


void get_tags(std::vector<std::string> meta, std::string prefix,  std::vector<std::string> &name, std::vector<std::string> &value) {
	if (!meta.empty()) {
		for (size_t i=0; i<meta.size(); i++) {
			size_t tagpos = meta[i].find(prefix);
			if (tagpos == 0) {
				size_t pos = meta[i].find('=');
				if (pos != std::string::npos) {
					std::string mn = meta[i].substr(prefix.size(), pos-tagpos-prefix.size());
					if (!((mn == "_FillValue") || (mn == "grid_mapping") || (mn == "Conventions") || (mn == "created_by") || (mn == "created_date"))) {
						name.push_back(mn);
						value.push_back(meta[i].substr(pos+1, meta[i].length()));
					}
				}
			}
		}
	}

}



// NETCDF:"/path/file.nc":var -> path + var 
static bool split_file_array(const std::string &uri, std::string &filename, std::string &arrayname) {
	static const char pfx[] = "NETCDF:\"";
	const size_t plen = sizeof(pfx) - 1;
	if (uri.size() < plen + 3) {
		return false;
	}
	if (uri.compare(0, plen, pfx) != 0) {
		return false;
	}
	size_t q = uri.find('"', plen);
	if (q == std::string::npos || q + 2 >= uri.size() || uri[q + 1] != ':') {
		return false;
	}
	filename = uri.substr(plen, q - plen);
	arrayname = uri.substr(q + 2);
	return !filename.empty() && !arrayname.empty();
}


std::vector<std::string> get_metadata(std::string filename, std::vector<std::string> options) {
	std::vector<std::string> metadata;
	GDALDatasetGuard poDataset(openGDAL(filename, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_VERBOSE_ERROR, {}, options));
    if( !poDataset )  {
		return metadata;
	}
	CSLConstList m = poDataset->GetMetadata();
	if (m) {
		while (*m != nullptr) {
			metadata.push_back(*m++);
		}
	}
	return metadata;
}


SpatRasterStack::SpatRasterStack(std::string fname, std::vector<int> ids, bool useids, std::vector<std::string> options, bool noflip, bool guessCRS, std::vector<std::string> domains, size_t md) {

    GDALDatasetGuard poDataset(openGDAL(fname, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_VERBOSE_ERROR, {}, {}));
    if( !poDataset )  {
		if (looks_like_gdal_dsn(fname)) {
			setError("cannot read from " + fname);
		} else if (!file_exists(fname)) {
			setError("file does not exist: " + fname);
		} else {
			setError("cannot read from " + fname );
		}
		return;
	}

	std::string delim = "NAME=";
	CSLConstList metadata = poDataset->GetMetadata("SUBDATASETS");

	if (metadata == NULL) {
		poDataset.close();
		SpatRaster sub;
		bool ok = sub.constructFromFile(fname, {-1}, {""}, {}, options, {}, false, guessCRS, domains, md);
		if (ok) {
			std::string sname = sub.source[0].source_name;
			push_back(sub, sname, sub.source[0].source_name_long, sub.source[0].getUnit(0), true);
		}
		return;
	}

	std::vector<std::string> meta;
    for (size_t i=0; metadata[i] != NULL; i++) {
		meta.push_back(metadata[i]);
	}

	if (!useids) {
		ids.resize(meta.size());
		std::iota(ids.begin(), ids.end(), 0);
	}
	int idssz = ids.size();
	int metsz = meta.size();

	if (metsz == 0) {
		setError("file does not consist of subdatasets");
	} else {
		for (int i=0; i<idssz; i++) {
			if ((ids[i] < 0) || ((2*ids[i]) >= metsz)) {
				continue;
			}
			std::string s = meta[ids[i]*2];
			if (ncdf_good_ends(s)) {
				size_t pos = s.find(delim);
				if (pos != std::string::npos) {
					s.erase(0, pos + delim.length());
					SpatRaster sub;
					bool ok = false;
					if (md > 0) {
						std::string mf, an;
						if (split_file_array(s, mf, an)) {
							SpatRaster trym;
							if (trym.constructFromFileMulti(mf, {-1}, {an}, {}, options, {}, false, guessCRS, domains)) {
								sub = trym;
								ok = true;
							}
						}
					}
					if (!ok) {
						ok = sub.constructFromFile(s, {-1}, {""}, {}, options, {}, false, guessCRS, domains, md);
					}
					if (ok) {
						std::string sname = sub.source[0].source_name.empty() ? basename_sds(s) : sub.source[0].source_name;
						if (!push_back(sub, sname, sub.source[0].source_name_long, sub.source[0].getUnit(0), true)) {
							addWarning("skipped (different geometry): " + s);
						}
					} else {
						addWarning("skipped (fail): " + s);
					}
				}
			}
		}
	}
	meta.resize(0);
	CSLConstList m = poDataset->GetMetadata();
	if (m) {
		while (*m != nullptr) {
			meta.push_back(*m++);
		}
	}
	poDataset.close();

	std::vector<std::string> tagnames, tagvalues;
//	get_tags(meta, "NC_GLOBAL#TAG_", tagnames, tagvalues);
	get_tags(meta, "NC_GLOBAL#", tagnames, tagvalues);
	for (size_t i=0; i<tagnames.size(); i++) addTag(tagnames[i], tagvalues[i], "GLOBAL");

}


SpatRasterCollection::SpatRasterCollection(std::string fname, std::vector<int> ids, bool useids, std::vector<std::string> options, bool noflip, bool guessCRS, std::vector<std::string> domains) {

//	std::vector<std::string> ops;
    GDALDatasetGuard poDataset(openGDAL(fname, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_VERBOSE_ERROR, {}, {}));
    if( !poDataset )  {
		if (looks_like_gdal_dsn(fname)) {
			setError("cannot read from " + fname);
		} else if (!file_exists(fname)) {
			setError("file does not exist: " + fname);
		} else {
			setError("cannot read from " + fname );
		}
		return;
	}

	std::string delim = "NAME=";
	CSLConstList metadata = poDataset->GetMetadata("SUBDATASETS");

	if (metadata == NULL) {
		poDataset.close();
		SpatRaster sub;
		if (sub.constructFromFile(fname, {-1}, {""}, {}, options, {}, false, guessCRS, domains, 0)) {
			std::string sname = sub.source[0].source_name;
			push_back(sub, sname);
		}
		return;
	}

	std::vector<std::string> meta;
    for (size_t i=0; metadata[i] != NULL; i++) {
		meta.push_back(metadata[i]);
	}

	if (!useids) {
		ids.resize(meta.size());
		std::iota(ids.begin(), ids.end(), 0);
	}
	int idssz = ids.size();
	int metsz = meta.size();

	if (metsz == 0) {
		setError("file does not consist of subdatasets");
	} else {
		for (int i=0; i<idssz; i++) {
			if ((ids[i] < 0) || ((2*ids[i]) >= metsz)) {
				continue;
			}
			std::string s = meta[ids[i]*2];
			size_t pos = s.find(delim);
			if (pos != std::string::npos) {
				s.erase(0, pos + delim.length());
				SpatRaster sub;
				if (sub.constructFromFile(s, {-1}, {""}, {}, options, {}, false, guessCRS, domains, 0)) {
					push_back(sub, basename_sds(s));
				} else {
					addWarning("skipped (fail): " + s);
				}
			}
		}
	}
	meta.resize(0);
	CSLConstList m = poDataset->GetMetadata();
	if (m) {
		while (*m != nullptr) {
			meta.push_back(*m++);
		}
	}
	poDataset.close();

	std::vector<std::string> tagnames, tagvalues;
//	get_tags(meta, "NC_GLOBAL#TAG_", tagnames, tagvalues);
	get_tags(meta, "NC_GLOBAL#", tagnames, tagvalues);
	for (size_t i=0; i<tagnames.size(); i++) addTag(tagnames[i], tagvalues[i], "GLOBAL");

}


SpatRasterCollection::SpatRasterCollection(std::vector<std::string> fnames, std::vector<std::string> options, bool noflip, bool guessCRS, std::vector<std::string> domains, bool group) {

// group=true : groups files with same geometry

	std::vector<SpatRaster> rasters;
	rasters.reserve(fnames.size());
	std::vector<std::string> sources;
	sources.reserve(fnames.size());

	for (size_t i=0; i<fnames.size(); i++) {
		SpatRaster sub;
		if (sub.constructFromFile(fnames[i], {-1}, {""}, {}, options, {}, noflip, guessCRS, domains, 0)) {
			rasters.push_back(sub);
			sources.push_back(fnames[i]);
		} else {
			addWarning("skipped (could not open): " + fnames[i]);
		}
	}

	if (!group) {
		for (size_t i=0; i<rasters.size(); i++) {
			std::string nm = rasters[i].source.empty() ? basename_noext(sources[i]) : rasters[i].source[0].source_name;
			push_back(rasters[i], nm);
		}
		return;
	}

	std::vector<size_t> leaders;
	std::vector<std::vector<size_t>> groups;
	leaders.reserve(rasters.size());
	groups.reserve(rasters.size());

	for (size_t i=0; i<rasters.size(); i++) {
		bool matched = false;
		for (size_t g=0; g<leaders.size(); g++) {
			SpatRaster probe = rasters[leaders[g]].deepCopy();
			// lyrs=false, crs=true, tol=0, warncrs=false,
			// ext=true, rowcol=true, res=true
			if (probe.compare_geom(rasters[i], false, true, 0.0, false, true, true, true)) {
				groups[g].push_back(i);
				matched = true;
				break;
			}
		}
		if (!matched) {
			leaders.push_back(i);
			groups.push_back(std::vector<size_t>{i});
		}
	}

	SpatOptions opt;
	for (size_t g=0; g<groups.size(); g++) {
		std::vector<size_t> &idxs = groups[g];
		if (idxs.size() == 1) {
			SpatRaster &r0 = rasters[idxs[0]];
			std::string nm = r0.source.empty() ? basename_noext(sources[idxs[0]]) : r0.source[0].source_name;
			push_back(r0, nm);
			continue;
		}
		SpatRaster combined = rasters[idxs[0]];
		for (size_t k=1; k<idxs.size(); k++) {
			combined.addSource(rasters[idxs[k]], false, opt);
		}
		// Default name: shared dirname's basename when all files in the
		// group sit in the same folder (typical "tile per folder" layout).
		std::string dir0 = dirname(sources[idxs[0]]);
		bool sameDir = !dir0.empty() && dir0 != ".";
		for (size_t k=1; sameDir && k<idxs.size(); k++) {
			if (dirname(sources[idxs[k]]) != dir0) sameDir = false;
		}
		std::string gname;
		if (sameDir) {
			gname = basename(dir0);
		} else {
			gname = basename_noext(sources[idxs[0]]);
		}
		push_back(combined, gname);
	}
}


/*
SpatRaster SpatRaster::fromFiles(std::vector<std::string> fname, std::vector<int> subds, std::vector<std::string> subdsname, std::vector<std::string> drivers, std::vector<std::string> options) {
	SpatRaster out;
	out.constructFromFile(fname[0], subds, subdsname, options);
	if (out.hasError()) return out;
	SpatOptions opt;
	for (size_t i=1; i<fname.size(); i++) {
		SpatRaster r;
		bool ok = r.constructFromFile(fname[i], subds, subdsname, drivers, options);
		if (r.msg.has_warning) {
			out.addWarning(r.msg.warnings[0]);
		}
		if (ok) {
			out.addSource(r, false, opt);
			if (r.msg.has_error) {
				out.setError(r.msg.error);
				return out;
			}
		} else {
			if (r.msg.has_error) {
				out.setError(r.msg.error);
			}
			return out;
		}
	}
	return out;
}

*/

bool getGCPs(GDALDataset *poDataset, SpatRasterSource &s) {
	int n = poDataset->GetGCPCount();
//	Rcpp::Rcout << "n GCP " << n << std::endl;
	if (n == 0) return false;
	const GDAL_GCP *gcp;
	gcp	= poDataset->GetGCPs();

	double adfGeoTransform[6];
	if (GDALGCPsToGeoTransform(n, gcp, adfGeoTransform, true)) {
		//for (size_t i=0; i<6; i++) {
		//	Rcpp::Rcout << adfGeoTransform[i] << " ";
		//}
		//Rcpp::Rcout << std::endl;
		double xmin = adfGeoTransform[0]; /* left x */
		double xmax = xmin + adfGeoTransform[1] * s.ncol; /* w-e resolution */
		if (xmin > xmax) {
			std::swap(xmin, xmax);			
		}
		double ymax = adfGeoTransform[3]; // top y
		double ymin = ymax + s.nrow * adfGeoTransform[5];
		if (adfGeoTransform[5] > 0) {
			s.flipped = true;
			std::swap(ymin, ymax);
		}
		SpatExtent e(xmin, xmax, ymin, ymax);
		s.extent = e;
		if (adfGeoTransform[2] != 0 || adfGeoTransform[4] != 0) {
			s.rotated = true;
		}
		return true;
	}
	return false;
}


// Read GEOLOCATION metadata and/or GCPs for swath / curvilinear files to have a CRS 
// for project()/warp without requiring set.crs() (#1175).
static void fill_geolocation(GDALDataset *poDataset, SpatRasterSource &s) {
	s.has_geolocation = false;
	s.has_gcps = false;
	s.geoloc_srs.clear();
	s.geoloc_x.clear();
	s.geoloc_y.clear();

	if (poDataset == NULL) return;

	CSLConstList md = GDALGetMetadata((GDALDatasetH)poDataset, "GEOLOCATION");
	if (md == NULL || CSLCount(md) == 0) {
		GDALRasterBandH b = GDALGetRasterBand((GDALDatasetH)poDataset, 1);
		if (b != NULL) {
			md = GDALGetMetadata(b, "GEOLOCATION");
		}
	}
	if (md != NULL && CSLCount(md) > 0) {
		s.has_geolocation = true;
		const char *srs = CSLFetchNameValue(md, "SRS");
		if (srs != NULL && strlen(srs) > 0) {
			s.geoloc_srs = srs;
		}
		const char *xd = CSLFetchNameValue(md, "X_DATASET");
		if (xd != NULL) s.geoloc_x = xd;
		const char *yd = CSLFetchNameValue(md, "Y_DATASET");
		if (yd != NULL) s.geoloc_y = yd;
	}

	if (poDataset->GetGCPCount() > 0) {
		s.has_gcps = true;
		if (s.geoloc_srs.empty()) {
			const char *gcp_wkt = poDataset->GetGCPProjection();
			if (gcp_wkt != NULL && strlen(gcp_wkt) > 0) {
				s.geoloc_srs = gcp_wkt;
			}
#if GDAL_VERSION_MAJOR >= 3
			else {
				const OGRSpatialReference *gcp_srs = poDataset->GetGCPSpatialRef();
				if (gcp_srs != NULL) {
					char *cp = NULL;
					const char *options[3] = { "MULTILINE=YES", "FORMAT=WKT2", NULL };
					if (gcp_srs->exportToWkt(&cp, options) == OGRERR_NONE && cp != NULL) {
						s.geoloc_srs = cp;
					}
					CPLFree(cp);
				}
			}
#endif
		}
	}
}


// MD builds extent from 1D dim coordinates (half-cell padded). Index dims
// (0..n-1) become ~(-0.5, n-0.5). Classic fallback with no GT is (0, n).
// A TEMPO-style L3 grid has real lon/lat extent; do not warn (#2208).
static bool extent_looks_like_indices(const SpatRasterSource &s) {
	if (s.ncol == 0 || s.nrow == 0) return true;
	auto near = [](double a, double b) {
		return std::fabs(a - b) <= 1e-6;
	};
	auto axis_is_index = [&](double a, double b, double n) {
		return (near(a, 0) && near(b, n)) ||
		       (near(a, -0.5) && near(b, n - 0.5)) ||
		       (near(a, 0.5) && near(b, n + 0.5));
	};
	return axis_is_index(s.extent.xmin, s.extent.xmax, (double)s.ncol) &&
	       axis_is_index(s.extent.ymin, s.extent.ymax, (double)s.nrow);
}

static bool sources_have_coord_extent(const SpatRaster &r) {
	for (size_t i=0; i<r.source.size(); i++) {
		if (!extent_looks_like_indices(r.source[i])) {
			return true;
		}
	}
	return false;
}


// Copy GEOLOCATION / GCP fields onto multidim sources and, if CRS is still
// empty, apply geoloc_srs. The multidim API does not expose GDAL's classic
// GEOLOCATION domain, so we read it from a classic 2D dataset handle (#1175).
static void apply_geolocation_to_sources(SpatRaster &r, SpatRasterSource &geo, bool warn_no_gt) {
	if (!geo.has_geolocation && !geo.has_gcps) return;
	bool any_crs = false;
	for (size_t i=0; i<r.source.size(); i++) {
		r.source[i].has_geolocation = geo.has_geolocation;
		r.source[i].has_gcps = geo.has_gcps;
		r.source[i].geoloc_srs = geo.geoloc_srs;
		r.source[i].geoloc_x = geo.geoloc_x;
		r.source[i].geoloc_y = geo.geoloc_y;
		if (r.source[i].srs.is_empty() && !geo.geoloc_srs.empty()) {
			std::string msg;
			if (r.source[i].srs.set(geo.geoloc_srs, msg)) {
				r.source[i].parameters_changed = true;
				any_crs = true;
			} else if (!msg.empty()) {
				r.addWarning(msg);
			}
		}
	}
	if (warn_no_gt && (geo.has_geolocation || any_crs)) {
		r.addWarning("file has no georeference; using geolocation arrays (use project/rectify to georeference)");
	}
}


static void fill_geolocation_after_multidim(SpatRaster &r, GDALDataset *poDataset,
		const std::string &md_fname, const std::vector<std::string> &drivers,
		const std::vector<std::string> &options, bool has_2d_gt) {
	// Parent grouped netCDF has no bands, so has_2d_gt is false even when MD
	// already built a regular lon/lat grid from 1D coordinates (#2208).
	const bool warn_no_gt = !has_2d_gt && !sources_have_coord_extent(r);
	SpatRasterSource geo;
	if (poDataset != NULL && poDataset->GetRasterCount() > 0) {
		fill_geolocation(poDataset, geo);
	}
	// Parent NetCDF open has no bands; probe the classic subdataset for each source.
	// Skip sources that already have CF-detected geolocation (avoids noisy failures
	// for /vsicurl/ on Windows where classic netCDF cannot open).
	// Only NETCDF: subdataset names are valid here. HDF-EOS (and other
	// multidim drivers) would fail that open once per array (#2162).
	bool try_netcdf_subds = (poDataset == NULL);
	if (poDataset != NULL) {
		GDALDriver *drv = poDataset->GetDriver();
		if (drv != NULL && EQUAL(drv->GetDescription(), "netCDF")) {
			try_netcdf_subds = true;
		}
	}
	if (!try_netcdf_subds) {
		apply_geolocation_to_sources(r, geo, warn_no_gt);
		return;
	}
	if (!geo.has_geolocation && !geo.has_gcps && !r.source.empty()) {
		bool need_probe = false;
		for (size_t i=0; i<r.source.size(); i++) {
			if (!r.source[i].has_geolocation && !r.source[i].has_gcps) {
				need_probe = true;
				break;
			}
		}
		if (!need_probe) return;

		gdal_capture_messages_begin();
		for (size_t i=0; i<r.source.size(); i++) {
			if (r.source[i].has_geolocation || r.source[i].has_gcps) continue;
			std::string an = r.source[i].m_arrayname;
			if (an.empty()) continue;
			if (an[0] != '/') an = "/" + an;
			std::string dsn = "NETCDF:\"" + md_fname + "\":" + an;
			GDALDatasetGuard sub(openGDAL(dsn, GDAL_OF_RASTER | GDAL_OF_READONLY, drivers, options));
			if (!sub) continue;
			SpatRasterSource g;
			fill_geolocation(sub.ptr(), g);
			sub.close();
			if (g.has_geolocation || g.has_gcps) {
				r.source[i].has_geolocation = g.has_geolocation;
				r.source[i].has_gcps = g.has_gcps;
				r.source[i].geoloc_srs = g.geoloc_srs;
				r.source[i].geoloc_x = g.geoloc_x;
				r.source[i].geoloc_y = g.geoloc_y;
				if (r.source[i].srs.is_empty() && !g.geoloc_srs.empty()) {
					std::string msg;
					if (r.source[i].srs.set(g.geoloc_srs, msg)) {
						r.source[i].parameters_changed = true;
					} else if (!msg.empty()) {
						r.addWarning(msg);
					}
				}
				if (warn_no_gt && g.has_geolocation) {
					geo.has_geolocation = true; // for a single warning below
				}
			}
		}
		gdal_capture_messages_end(false);
		if (geo.has_geolocation && warn_no_gt) {
			r.addWarning("no geotransform; using GDAL geolocation arrays (project/rectify to georeference)");
		}
		return;
	}
	apply_geolocation_to_sources(r, geo, warn_no_gt);
}


#if GDAL_VERSION_NUM >= GDAL_COMPUTE_VERSION(3, 12, 3) && GDAL_VERSION_NUM < GDAL_COMPUTE_VERSION(3, 13, 2)

// Path inside a NETCDF:"file":var dataset name, or fname itself.
static std::string nc_filename_for_md(std::string f) {
	const std::string pfx = "NETCDF:";
	if (f.size() <= pfx.size() || f.compare(0, pfx.size(), pfx) != 0) {
		return f;
	}
	f.erase(0, pfx.size());
	if (!f.empty() && (f[0] == '"' || f[0] == '\'')) {
		char q = f[0];
		size_t end = f.find(q, 1);
		if (end != std::string::npos) {
			return f.substr(1, end - 1);
		}
	}
	size_t colon = f.rfind(':');
	if (colon != std::string::npos && colon > 1) {
		return f.substr(0, colon);
	}
	return f;
}


static bool nc_is_y_name(const std::string &nm) {
	std::string n = lower_case(nm);
	return n == "latitude" || n == "lat" || n == "y" || n == "northing";
}


// True when a 1D Y coordinate decreases, i.e. the array is already stored north-up.
static bool nc_y_decreases(const std::string &fname) {
	std::string path = nc_filename_for_md(fname);
	std::unique_ptr<GDALDataset> ds;
	{
		CPLErrorHandlerGuard errGuard;
		ds.reset(GDALDataset::Open(path.c_str(), GDAL_OF_MULTIDIM_RASTER | GDAL_OF_READONLY));
	}
	if (!ds) return false;
	auto root = ds->GetRootGroup();
	if (!root) return false;

	std::vector<std::shared_ptr<GDALMDArray>> arrays;
	for (const std::string &nm : root->GetMDArrayNames(nullptr)) {
		auto ar = root->OpenMDArray(nm);
		if (ar) arrays.push_back(ar);
	}
	auto dt = GDALExtendedDataType::Create(GDT_Float64);
	for (const auto &ar : arrays) {
		for (const auto &dim : ar->GetDimensions()) {
			if (!dim) continue;
			bool ydim = dim->GetType() == "HORIZONTAL_Y" || nc_is_y_name(dim->GetName());
			if (!ydim) continue;
			auto iv = dim->GetIndexingVariable();
			if (!iv) continue;
			GUInt64 n = 0;
			auto ivdims = iv->GetDimensions();
			if (ivdims.size() == 1) n = ivdims[0]->GetSize();
			if (n < 2) continue;
			double v[2];
			GUInt64 start0 = 0;
			GUInt64 start1 = n - 1;
			size_t count = 1;
			if (!iv->Read(&start0, &count, nullptr, nullptr, dt, &v[0])) continue;
			if (!iv->Read(&start1, &count, nullptr, nullptr, dt, &v[1])) continue;
			return v[0] > v[1];
		}
	}
	return false;
}


// GDAL looks up "GeoTransform" case-insensitively. terra writes "geotransform".
static bool nc_geotransform_attr_matches(const std::vector<std::string> &md, const double *gt) {
	for (size_t i = 0; i < md.size(); i++) {
		size_t eq = md[i].find('=');
		if (eq == std::string::npos) continue;
		std::string key = lower_case(md[i].substr(0, eq));
		size_t hash = key.rfind('#');
		std::string name = (hash == std::string::npos) ? key : key.substr(hash + 1);
		if (name != "geotransform") continue;
		const char *p = md[i].c_str() + eq + 1;
		double got[6];
		bool ok = true;
		for (int k = 0; k < 6; k++) {
			char *end = nullptr;
			while (*p && std::isspace(static_cast<unsigned char>(*p))) p++;
			got[k] = std::strtod(p, &end);
			if (end == p) { ok = false; break; }
			p = end;
		}
		if (!ok) continue;
		bool match = true;
		for (int k = 0; k < 6; k++) {
			double tol = 1e-6 * std::max(1.0, std::abs(gt[k]));
			if (std::abs(got[k] - gt[k]) > tol) match = false;
		}
		if (match) return true;
	}
	return false;
}

#endif


bool SpatRaster::constructFromFile(std::string fname, std::vector<int> subds, std::vector<std::string> subdsname, std::vector<std::string> drivers, std::vector<std::string> options, std::vector<int> dims, bool noflip, bool guessCRS, std::vector<std::string> domains, size_t multi) {

	// sf (and raster→terra load order) can replace CPL's error handler after
	// terra::.gdalinit. Push terra's handler for this open so filters such as
	// the #2161 "Array data type is not convertible" suppress still apply.
	TerraGDALErrorHandlerScope gdal_err_scope;

	if (fname == "WCS:") {
		// for https://github.com/rspatial/terra/issues/1505
		setError("no raster data in WCS:");
		return false;
	}

	bool apply_so = true;
	std::vector<std::string> clean_ops = options;
	size_t opsz = options.size();
	if (opsz > 0) {
		if (options[opsz-1] == "so=false") {
			apply_so = false;
			clean_ops.resize(opsz-1);
		}
	}

#if GDAL_VERSION_NUM >= 3040000
	const bool md_probe = (multi >= 1);
	if (md_probe) gdal_capture_messages_begin();
#endif
	// Classic-open GDAL diagnostics kept when the open fails and md may retry.
	std::vector<std::string> classic_gdal_msgs;

	GDALDatasetGuard poDataset(openGDAL(fname, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_VERBOSE_ERROR, drivers, clean_ops));

#if GDAL_VERSION_NUM >= 3040000
	// Successful classic open: replay buffered messages. Failed open: hold them
	// so they can be attached to the final error if the multidim retry also fails (#2185).
	if (md_probe) {
		if (poDataset) {
			gdal_capture_messages_end(true);
		} else {
			classic_gdal_msgs = gdal_capture_messages_end_take();
		}
	}
#endif

    if( !poDataset )  {
#if GDAL_VERSION_NUM >= 3040000
		if (multi >= 1) {
			std::string md_fname = fname;
			std::vector<std::string> md_subname = subdsname;
			std::string p, v;
			if (split_dsn_subname(fname, p, v)) {
				md_fname = p;
				if (md_subname.empty() || md_subname[0].empty()) {
					md_subname = {v};
				}
			}
			msg.clearError();
			if (constructFromFileMulti(md_fname, subds, md_subname, drivers, options, dims, noflip, guessCRS, domains)) {
				// Classic open failed (e.g. netCDF+/vsicurl/ on Windows); still try
				// to upgrade CF-detected geolocation from a classic subdataset when possible.
				fill_geolocation_after_multidim(*this, NULL, md_fname, drivers, clean_ops, false);
				return true;
			}
			msg.clearError();
		}
#endif
		std::string gdal_detail;
		if (!classic_gdal_msgs.empty()) {
			gdal_detail = "\n       (GDAL) ";
			for (size_t i = 0; i < classic_gdal_msgs.size(); i++) {
				if (i > 0) gdal_detail += "; ";
				gdal_detail += classic_gdal_msgs[i];
			}
			//gdal_detail += ")";
		}
		if (looks_like_gdal_dsn(fname)) {
			setError("cannot open this file as a SpatRaster: " + fname + gdal_detail);
		} else if (!file_exists(fname) && classic_gdal_msgs.empty()) {
			setError("file does not exist: " + fname);
		} else if (!file_exists(fname)) {
			// Remote / VSI open often fails without a local path; prefer GDAL's reason (#2185)
			setError("cannot open this file as a SpatRaster: " + fname + gdal_detail);
		} else {
			setError("cannot open this file as a SpatRaster: " + fname + gdal_detail);
		}
		return false;
	}

	GDALDriver *poDriver = poDataset->GetDriver();
	std::string gdrv = poDriver->GetDescription();

#if GDAL_VERSION_NUM >= 3040000
	// ZARR:"file":/temp:{10}:{0} does not work on the multidim API
	bool classic_view = (fname.find(":{") != std::string::npos);
	for (size_t i=0; (!classic_view) && i<subdsname.size(); i++) {
		if (subdsname[i].find('{') != std::string::npos) classic_view = true;
	}
	if ((multi >= 1) && (gdrv != "VRT") && (!classic_view)) {
		std::string md_fname = fname;
		std::vector<std::string> md_subname = subdsname;
		{
			std::string p, v;
			if (split_dsn_subname(fname, p, v)) {
				md_fname = p;
				if (md_subname.empty() || md_subname[0].empty()) {
					md_subname = {v};
				}
			}
		}

		// The 2D driver applies projection-specific coordinate conversions 
		double adfGT[6] = {0,1,0,0,0,1};
		bool has_2d_gt = (poDataset->GetRasterCount() > 0) &&
		                 (poDataset->GetGeoTransform(adfGT) == CE_None);

		auto override_extent_from_2d_gt = [&]() {
			if (!has_2d_gt) return;
			if (source.empty()) return;
			double xmin = adfGT[0];
			double xmax = xmin + adfGT[1] * source[0].ncol;
			if (xmin > xmax) std::swap(xmin, xmax);
			double ymax = adfGT[3];
			double ymin = ymax + adfGT[5] * source[0].nrow;
			bool flipped = false;
			if (adfGT[5] > 0) {
				flipped = true;
				std::swap(ymin, ymax);
			}
			bool rotated = (adfGT[2] != 0 || adfGT[4] != 0);
			for (size_t si = 0; si < source.size(); si++) {
				// The 2D driver uses the last dimension for the columns and the one before
				// it for the rows. That is not right for, e.g., an array with (lon, lat)
				if (!source[si].m_dims.empty()) {
					size_t nd = source[si].m_ndims;
					if ((source[si].m_dims[0] + 1 != nd) || (source[si].m_dims[1] + 2 != nd)) continue;
				}
				// GRIB classic: 0-360 to -180-180 with pixel rewrap. MD keeps 0-360
				// pixel order (#2178); shift columns when adopting classic extent.
				if (gdrv == "GRIB") {
					double md_xmin = source[si].extent.xmin;
					double md_xmax = source[si].extent.xmax;
					if (md_xmin > -1.0 && md_xmin < 2.0 && md_xmax > 350.0 && xmin < -170.0) {
						double xres = (md_xmax - md_xmin) / (double) source[si].ncol;
						if (xres > 0) {
							size_t wrap = (size_t) ((md_xmin - xmin) / xres + 1e-9);
							if (source[si].ncol > 0) {
								wrap %= source[si].ncol;
							}
							source[si].m_x_wrap = wrap;
						}
					}
				}
				source[si].extent = SpatExtent(xmin, xmax, ymin, ymax);
				if (flipped) {
					source[si].flipped = true;
				}
				if (rotated) {
					source[si].rotated = true;
				}
			}
		};

		// multi == 1: user explicitly asked for the multidim API (md = TRUE)
		//   -> on failure, warn and fall back to the classic driver.
		// multi >= 2: default / auto (md = NULL)
		//   -> on failure, silently fall back to the classic driver.
		const bool md_explicit = (multi == 1);
		if (gdrv == "netCDF") {
			if (constructFromFileMulti(md_fname, subds, md_subname, drivers, options, dims, noflip, guessCRS, domains) ){
				override_extent_from_2d_gt();
				fill_geolocation_after_multidim(*this, poDataset.ptr(), md_fname, drivers, clean_ops, has_2d_gt);
				return true;
			}
			msg.clearError();
		}
		const char* pszMetadata = poDriver->GetMetadataItem(GDAL_DCAP_MULTIDIM_RASTER);
		if (pszMetadata != nullptr && EQUAL(pszMetadata, "YES")) {	
			if (constructFromFileMulti(md_fname, subds, md_subname, drivers, options, dims, noflip, guessCRS, domains) ){
				override_extent_from_2d_gt();
				fill_geolocation_after_multidim(*this, poDataset.ptr(), md_fname, drivers, clean_ops, has_2d_gt);
				return true;
			} else {
				if (md_explicit) {
					addWarning("cannot open this file with the multidim API: " + fname);
				}
				msg.clearError();
			}
		} else if (md_explicit) {
			addWarning("this driver (" + gdrv + ") does not support the multidim API: " + fname);
		}
	}
#endif

	int nl = poDataset->GetRasterCount();

	CSLConstList metasds = poDataset->GetMetadata("SUBDATASETS");

	// for now, JPEG only, if the root has (RGB) bands and a optional SUBDATASET
	// use by default the root so GeoTransform / worldfile / CRS apply. see #918 
	// unless nl==0, for other drivers (ncdf) this should be an option (collapse=true -> constructFromSDS)
	if (metasds != NULL) {
		bool explicit_sds = (!subds.empty() && (subds[0] >= 0)) ||
			(!subdsname.empty() && !subdsname[0].empty());
		bool jpeg_use_root = (lower_case(gdrv) == "jpeg") && (nl > 0) && !explicit_sds;
		bool force_sds = (nl == 0) || !jpeg_use_root;
		if (force_sds) {
			std::vector<std::string> meta;
			for (size_t i=0; metasds[i] != NULL; i++) {
				meta.push_back(metasds[i]);
			}
			poDataset.close();
			return constructFromSDS(fname, meta, subds, subdsname, options, gdrv, noflip, guessCRS, domains);
		}
		// else: JPEG with bands and no subdataset request — keep poDataset as main raster
	} else if (nl==0) {
		setError("no raster data in " + fname);
		return false;
	}

	for (size_t i=0; i<domains.size(); i++) {
	  CSLConstList meterra = poDataset->GetMetadata(domains[i].c_str());
		if (meterra != NULL) {
			std::vector<std::string> meta;
			for (size_t j=0; meterra[j] != NULL; j++) {
				std::string s = meterra[j];
				size_t pos = s.find('=');
				if (pos != std::string::npos) {
					std::string name = s.substr(0, pos);
					std::string value = s.substr(pos+1); 
					addTag(name, value, domains[i]);
				}
			}
		}
	}

	SpatRasterSource s;

	CSLConstList metasrc = poDataset->GetMetadata();
	while (metasrc != nullptr && *metasrc != nullptr) {
		s.smdata.push_back(*metasrc++);
	}
	s.ncol = poDataset->GetRasterXSize();
	s.nrow = poDataset->GetRasterYSize();
	s.nlyr = nl;
	s.nlyrfile = nl;
	s.resize(nl);

	s.flipped = false;
	s.rotated = false;
	fill_geolocation(poDataset.ptr(), s);
	double adfGeoTransform[6];

	bool hasExtent = true;
	if (poDataset->GetGeoTransform( adfGeoTransform ) == CE_None) {

		double xmin = adfGeoTransform[0]; /* left x */
		double xmax = xmin + adfGeoTransform[1] * s.ncol; /* w-e resolution */
		//xmax = roundn(xmax, 9);
		double ymax = adfGeoTransform[3]; // top y
		double ymin = ymax + s.nrow * adfGeoTransform[5];
		//ymin = roundn(ymin, 9);

		if (adfGeoTransform[5] > 0) {
			std::swap(ymin, ymax);
			s.extset = true;
			s.flipped = true;
		}
#if GDAL_VERSION_NUM >= GDAL_COMPUTE_VERSION(3, 12, 3) && GDAL_VERSION_NUM < GDAL_COMPUTE_VERSION(3, 13, 2)
		// GDAL 3.12.3 through 3.13.1 force the classic netCDF driver bottom-up
		// when a GeoTransform attribute agrees with the dimension variables.
		// Files whose Y coordinate already decreases (north-up storage, as
		// writeCDF writes) are then upside down. GDAL 3.13.2 sets bottom-up
		// from whether the file is GDAL's own CF layout, which these files are
		// not. Undo the flip only in the versions that still force it (#2212).
		else if (gdrv == "netCDF" && adfGeoTransform[5] < 0 &&
		         adfGeoTransform[2] == 0 && adfGeoTransform[4] == 0 &&
		         nc_geotransform_attr_matches(s.smdata, adfGeoTransform) &&
		         nc_y_decreases(fname)) {
			s.flipped = true;
		}
#endif
		// normalize for rotated rasters
		if (xmin > xmax) { // gt[1]<0
			std::swap(xmin, xmax);
		}
		if (ymin > ymax) {
			std::swap(ymin, ymax);
		}

		SpatExtent e(xmin, xmax, ymin, ymax);
		s.extent = e;

		if (adfGeoTransform[2] != 0 || adfGeoTransform[4] != 0) {
			s.rotated = true;
			addWarning("the data in this file are rotated. Use 'rectify' to fix that");
		}
	} else if (getGCPs(poDataset.ptr(), s)) {
		if (s.rotated) {
			addWarning("the data in this file are rotated. Use 'rectify' to fix that");
		}
	} else {
		bool warn=true;
		hasExtent = false;
		// GetGeoTransform failed: GDAL still fills adfGeoTransform with the
		// default (0,1,0,0,0,1) where gt[5]==1. Do not treat that as a
		// flipped south-up raster (it broke project() for GEOLOCATION swaths).
		SpatExtent e(0, s.ncol, 0, s.nrow);
		s.extent = e;

		if (s.has_geolocation) {
			addWarning("no geotransform; using GDAL geolocation arrays (project/rectify to georeference)");
			warn = false;
		} else if ((gdrv=="netCDF") || (gdrv == "HDF5")) {
			#ifndef standalone
			setMessage("ncdf extent");
			warn = false;
			#else
			addWarning("unknown extent. Cells not equally spaced?");
			warn = false;
			#endif
		}
		if (warn) {
			addWarning("unknown extent");
		}
	}

	s.memory = false;
	s.filename = fname;
	s.open_ops = clean_ops;
	//s.open_drivers = {gdrv}; // failed for some hdf
	s.open_drivers = drivers;
	//s.driver = "gdal";

/*
	if( poDataset->GetProjectionRef() != NULL ) {
		OGRSpatialReference oSRS(poDataset->GetProjectionRef());
		char *pszPRJ = NULL;
		oSRS.exportToProj4(&pszPRJ);
		s.crs = pszPRJ;
	} else {
		s.crs = "";
	}
*/
	std::string crs = getDsWKT(poDataset.ptr());

	if (crs.empty() && !s.geoloc_srs.empty()) {
		// Prefer SRS from GEOLOCATION domain or GCP projection (#1175)
		crs = s.geoloc_srs;
		s.parameters_changed = true;
	} else if (crs.empty()) {
		if (guessCRS && hasExtent && s.extent.xmin >= -180.1 && s.extent.xmax <= 360.1 && s.extent.ymin >= -90.1 && s.extent.ymax <= 90.1) {
			crs = "OGC:CRS84";
			s.parameters_changed = true;
		} else {
			crs = "";
		}
	}

	std::string msg;
	if (!s.srs.set(crs, msg)) {
		addWarning(msg);
	}

	GDALRasterBand  *poBand;
	//int nBlockXSize, nBlockYSize;
	double adfMinMax[2];
	int bGotMin, bGotMax;

//	s.layers.resize(1);
//	std::string unit = "";

	s.source_name = basename_noext(fname);
	std::vector<std::vector<std::string>> bandmeta(s.nlyr);
	bool getCols = s.nlyr == 3;
	std::vector<unsigned> rgb_lyrs(3, -99);

	s.hasUnit = true;
	s.hasTime = true;
	std::vector<std::string> datm, unts;
	datm.reserve(s.nlyr);
	unts.reserve(s.nlyr);

	int bs1, bs2;
	for (size_t i = 0; i < s.nlyr; i++) {

		poBand = poDataset->GetRasterBand(i+1);

		if (s.hasTime) {
			const char* dtm = poBand->GetMetadataItem("DATE_TIME");
			if (dtm != NULL) {
				datm.push_back(dtm);
				if (i == 0) {
					const char* dcal = poBand->GetMetadataItem("CALENDAR");
					if (dcal != NULL) {
						s.calendar = normalize_calendar(dcal);
					}
				}
			} else {
				s.hasTime = false;
			}
		}
		if (s.hasUnit) {
			const char* ut = poBand->GetMetadataItem("UNIT");
			if (ut != NULL) {
				unts.push_back(ut);
			} else {
				s.hasUnit = false;
			}
		}

		// if ((gdrv=="netCDF") || (gdrv == "HDF5") || (gdrv == "GRIB") || (gdrv == "GTiff")) {
		  CSLConstList m = poBand->GetMetadata();
			while (m != nullptr && *m != nullptr) {
				bandmeta[i].push_back(*m++);
			}
			//for (size_t j = 0; j<bandmeta[i].size(); j++) {
			//	Rcpp::Rcout << bandmeta[i][j] << std::endl;
			//}

			CSLConstList meterra = poBand->GetMetadata("USER_TAGS");
			if (meterra != NULL) {
//				std::vector<std::string> meta;
				for (size_t j=0; meterra[j] != NULL; j++) {
					std::string ms = meterra[j];
					size_t pos = ms.find('=');
					if (pos != std::string::npos) {
						std::string name = ms.substr(0, pos);
						std::string value = ms.substr(pos+1); 
						s.addLyrTag(i, name, value);
					}
				}
			}
		// }

		int success;
		if (!s.hasFileNA) {
			double naflag = poBand->GetNoDataValue(&success);
			if (success && naflagValidForType(poBand->GetRasterDataType(), naflag)) {
				s.hasFileNA = true;
				s.fileNAflag = naflag;
			}
		}

		adfMinMax[0] = poBand->GetMinimum( &bGotMin );
		adfMinMax[1] = poBand->GetMaximum( &bGotMax );

		double lscale = 1, loffset = 0;
		if (apply_so) {
			double offset = poBand->GetOffset(&success);
			if (success && (offset != 0)) {
				loffset = offset;
			}
			double scale = poBand->GetScale(&success);
			if (success && (scale != 1)) {
				lscale = scale;
			}
		}
		s.setScaleOffset(i, lscale, loffset);
		if (s.getHasScaleOffset(i)) {
			adfMinMax[0] = adfMinMax[0] * lscale + loffset;
			adfMinMax[1] = adfMinMax[1] * lscale + loffset;
			if (lscale < 0) std::swap(adfMinMax[0], adfMinMax[1]);
		}

		if( (bGotMin && bGotMax) ) {
			s.setRange(i, adfMinMax[0], adfMinMax[1]);
		}

		poBand->GetBlockSize(&bs1, &bs2);
		s.setBlockSize(i, bs2, bs1);
		s.dtype = dtypename(GDALGetDataTypeName(poBand->GetRasterDataType()));


		//if( poBand->GetOverviewCount() > 0 ) printf( "Band has %d overviews.\n", poBand->GetOverviewCount() );

		if (getCols) {
			if (poBand->GetColorInterpretation() == GCI_RedBand) {
				rgb_lyrs[0] = i;
			} else if (poBand->GetColorInterpretation() == GCI_GreenBand) {
				rgb_lyrs[1] = i;
			} else if (poBand->GetColorInterpretation() == GCI_BlueBand) {
				rgb_lyrs[2] = i;
			}
		}
		GDALColorTable *ct = poBand->GetColorTable();
		if( ct != NULL ) {
			s.setCol(i, GetCOLdf(ct));
		}

		std::string bandname = poBand->GetDescription();

		char **cat = poBand->GetCategoryNames();
		if (cat != NULL)	{
			SpatCategories scat = GetCategories(cat, bandname);
			s.setCat(i, scat);
		}

		SpatCategories crat;
		//bool found_rat = false;

		if (!s.hasCat(i)) {
			GDALRasterAttributeTable *rat = poBand->GetDefaultRAT();
			if (rat != NULL) {
				if (GetRAT(rat, crat, gdrv)) {
					s.setCat(i, crat);
//				} else {
//					found_rat = false;
				}
			}
		}
		//	} else {
		//		s.cats[i].d.cbind(crat.d); // needs more checking.
		//	} else {

		if (!s.hasCat(i)) {
			if (GetVAT(fname, crat)) {
				s.setCat(i, crat);
				//found_rat = true;
			}
		}

		if ((!s.hasCol(i)) && s.hasCat(i)) {
			SpatDataFrame ratcols;
			if (colsFromRat(crat.d, ratcols)) {
				s.setCol(i, ratcols);
			}
		}

		std::string nm = "";
		if (s.hasCat(i)) {
			SpatCategories icat = s.getCat(i);
			if ((icat.index >= 0) && (icat.index < (int)icat.d.ncol())) {
				std::vector<std::string> nms = icat.d.get_names();
				nm = nms[icat.index];
			}
		}

		if (nm.empty()) {
			if (!bandname.empty()) {
				nm = bandname;
			} else if (s.nlyr > 1) {
				nm = s.source_name + "_" + std::to_string(i+1);
			} else {
				nm = basename_noext(fname) ;
			}
		}

		std::string dtype = GDALGetDataTypeName(poBand->GetRasterDataType());
		if ((!s.getHasScaleOffset(i)) && (in_string(dtype, "Int") || (dtype == "Byte"))) {
			s.setValueType(i, 1);
		}
		s.setName(i, nm);
	}

	if (s.hasTime) {

		if (datm[0].find('T') != std::string::npos) {
			s.timestep = "seconds";
		} else {
			// backwards compatibility
			if (datm[0].length() == 4) {
				s.timestep = "years";
			} else if (datm[0].length() == 7) {
				if (datm[0].substr(0, 5) == "0000-") {
					s.timestep = "months";					
				} else {
					s.timestep = "yearmonths";
				}
			} else if (datm[0].length() == 10) {
			// current formats, always xxxx-xx-xx where possible
				if (datm[0].substr(7, 3) == "-00") {
					if (datm[0].substr(4, 3) == "-00") {
						s.timestep = "years";
					} else if (datm[0].substr(0, 4) == "0000") {
						s.timestep = "months";		
					} else {
						s.timestep = "yearmonths";
					}
				} else {
					s.timestep = "days";
				}
			}
		}
		for (size_t i=0; i<datm.size(); i++) {
			s.setTime(i, parse_time(datm[i], s.calendar));
		}


// try units from json
		if (unts.empty()) {
			std::vector<int64_t> timestamps;
			std::string timestep="raw";
			std::string calendar;
			try {
				read_aux_json(fname, timestamps, timestep, calendar, unts, s.nlyr);
			} catch(...) {
				unts.resize(0);
			}
			if (!unts.empty()) {
				s.hasUnit = true;
			}
		}


	} else {

		std::vector<int64_t> timestamps;
		std::string timestep="raw";
		std::string calendar;
//		std::vector<std::string> units;
		if (unts.empty()) {
			try {
				read_aux_json(fname, timestamps, timestep, calendar, unts, s.nlyr);
			} catch(...) {
				timestamps.resize(0);
				unts.resize(0);
				addWarning("could not parse aux.json");
			}
			if (!timestamps.empty()) {
				s.time = timestamps;
				s.timestep = timestep;
				s.calendar = calendar;
				s.hasTime = true;
			}
			if (!unts.empty()) {
				s.hasUnit = true;
			}
		}
	}
	if (s.hasUnit) {
		s.unit = unts;
	}


	msg = "";
	std::vector<std::string> metadata;

	if ((gdrv=="netCDF") || (gdrv == "HDF5"))  {

		CSLConstList m = poDataset->GetMetadata();
		if (m) {
			while (*m != nullptr) {
				metadata.push_back(*m++);
			}
		}
		s.set_names_time_ncdf(metadata, bandmeta, msg);

		if (s.srs.is_empty() && guessCRS) {

			bool lat = false;
			bool lon = false;
			for (size_t i=0; i<metadata.size(); i++) {				
				if (!lat) lat = metadata[i].find("long_name=latitude") != std::string::npos;
				if (!lon) lon = metadata[i].find("long_name=longitude") != std::string::npos;
			}
			if (lon && lat && s.extent.ymin > -91 && s.extent.ymax < 91 && s.extent.xmin > -361  && s.extent.xmax < 361) {
				if (s.srs.set("OGC:CRS84", msg)) {
					s.parameters_changed = true;
				}
			}
		}
	} else if (gdrv == "GRIB") {	
		s.set_names_time_grib(bandmeta, msg);
	} else if (gdrv == "GTiff") {	
	// needs to get its own generic one 
	//	s.set_names_time_tif(bandmeta, msg);
	}
	// CF flag_values / flag_meanings are metadata, not category names or a RAT.
	for (size_t i = 0; i < s.nlyr && i < bandmeta.size(); i++) {
		if (s.hasCat(i)) continue;
		SpatCategories scat;
		bool got = cf_flags_from_items(bandmeta[i], scat);
		if (!got) {
			std::string var;
			if (meta_item(bandmeta[i], "NETCDF_VARNAME", var)) {
				got = cf_flags_from_dataset(s.smdata, var, scat);
			}
		}
		if (got) s.setCat(i, scat);
	}

	s.bmdata = bandmeta;
	if (msg.size() > 1) {
		addWarning(msg);
	}

	poDataset.close();
	s.hasValues = true;
	setSource(s);

	if ((!metadata.empty())) {
		std::vector<std::string> tagnames, tagvalues;
//		std::string stag = s.source_name + "#TAG_";
		std::string stag = s.source_name + "#";
		get_tags(metadata, stag, tagnames, tagvalues);
		for (size_t i=0; i<tagnames.size(); i++) addTag(tagnames[i], tagvalues[i], gdrv);

	}
	if (getCols) {
		setRGB(rgb_lyrs[0], rgb_lyrs[1], rgb_lyrs[2], -99, "rgb");
	}

	return true;
}


bool SpatRaster::sourceHasFileNA() {
	for (size_t i=0; i<source.size(); i++) {
		if (source[i].hasFileNA) {
			return true;
		}
	}
	return false;
}


bool SpatRaster::readStartGDAL(size_t src) {

    GDALDataset *poDataset = openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY, source[src].open_drivers, source[src].open_ops);


    if( poDataset == NULL )  {
		size_t ncolon = std::count(source[src].filename.begin(), source[src].filename.end(), ':');
		if ((ncolon < 2) && (!file_exists(source[src].filename ))) {
			setError("file does not exist: " + source[src].filename);
		} else {
			if (source[src].filename.substr(0, 4) == "HDF4") {
				setError("cannot read from " + source[src].filename + "\n(Only 32 open datasets allowed with HDF4)");
			} else {
				setError("cannot read from " + source[src].filename);
			}
		}
		return false;
	}

    source[src].gdalconnection = poDataset;
	source[src].open_read = true;
	return(true);
}

bool SpatRaster::readStopGDAL(size_t src) {
	if (source[src].gdalconnection != NULL) {
		GDALClose( (GDALDatasetH) source[src].gdalconnection);
		source[src].gdalconnection = NULL;
	}
	source[src].open_read = false;
	return true;
}



void NAso(std::vector<double> &d, size_t n, const std::vector<double> &flags, const std::vector<double> &scale, const std::vector<double>  &offset, const std::vector<bool> &haveso, const bool haveUserNAflag, const double userNAflag, size_t data_offset = 0){
	size_t nl = flags.size();
	double na = NAN;

	for (size_t i=0; i<nl; i++) {
		size_t start = data_offset + i*n;
		if (!std::isnan(flags[i])) {
			double flag = flags[i];
			// a hack to avoid problems with double derived from float - double comparison
			if (flag < -3.4e+37) {
				flag = -3.4e+37;
				for (size_t j=start; j<(start+n); j++) {
					if (d[j] < flag) {
						d[j] = NAN;
					}
				}
			} else {
				std::replace(d.begin()+start, d.begin()+start+n, flag, na);
			}
		}

		if (haveso[i]) {
			for (size_t j=start; j<(start+n); j++) {
				d[j] = d[j] * scale[i] + offset[i];
			}
		}
	}
	if (haveUserNAflag) {
		std::replace(d.begin()+data_offset, d.begin()+data_offset+n*nl, userNAflag, na);
	}
}


void vflip(std::vector<double> &v, const size_t &ncell, const size_t &nrows, const size_t &ncols, const size_t &nl, size_t data_offset) {
	for (size_t i=0; i<nl; i++) {
		size_t off = data_offset + i*ncell;
		size_t nr = nrows/2;
		for (size_t j=0; j<nr; j++) {
			size_t d1 = off + j * ncols;
			size_t d2 = off + (nrows-j-1) * ncols;
			std::vector<double> r(v.begin()+d1, v.begin()+d1+ncols);
			std::copy(v.begin()+d2, v.begin()+d2+ncols, v.begin()+d1);
			std::copy(r.begin(), r.end(), v.begin()+d2);
		}
	}
}


void SpatRaster::readChunkGDAL(std::vector<double> &data, size_t src, size_t row, size_t nrows, size_t col, size_t ncols) {

	if (source[src].is_multidim) {
		readChunkMulti(data, src, row, nrows, col, ncols);
		return;
	}
	std::vector<double> errout;
	if (source[src].rotated) {
		setError("cannot read from rotated files. First use 'rectify'");
		return;
	}

	if (!(source[src].open_read || source[src].open_write)) {
		setError("the file is not open for reading");
		return;
	}




	if (source[src].hasWindow) { // ignoring the expanded case.
		row = row + source[src].window.off_row;
		col = col + source[src].window.off_col;
	}
	if (source[src].flipped) {
		row = (source[src].hasWindow ? source[src].window.full_nrow : nrow()) - row - nrows;
	}

	size_t ncell = ncols * nrows;
	size_t nl = source[src].nlyr;
	size_t old_size = data.size();
	data.resize(old_size + ncell * nl);

	std::vector<int> panBandMap;
	if (!source[src].in_order(true)) {
		panBandMap.reserve(nl);
		for (size_t i=0; i < nl; i++) {
			panBandMap.push_back(source[src].layers[i]+1);
		}
	}

	CPLErr err;
	if (panBandMap.empty()) {
		err = source[src].gdalconnection->RasterIO(GF_Read, col, row, ncols, nrows, data.data() + old_size, ncols, nrows, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
	} else {
		err = source[src].gdalconnection->RasterIO(GF_Read, col, row, ncols, nrows, data.data() + old_size, ncols, nrows, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
	}

	if (err != CE_None ) {
		data.resize(old_size);
		setError("cannot read values");
		return;
	}

	int hasNA;
	std::vector<double> naflags(nl, NAN);
	GDALRasterBand *poBand;
	for (size_t i=0; i<nl; i++) {
		poBand = source[src].gdalconnection->GetRasterBand(source[src].layers[i]+1);
		double naflag = poBand->GetNoDataValue(&hasNA);
		if (hasNA) naflags[i] = naflag;
	}
	NAso(data, ncell, naflags, source[src].scale, source[src].offset, source[src].has_scale_offset, source[src].hasNAflag, source[src].NAflag, old_size);

	if (source[src].flipped) {
		vflip(data, ncell, nrows, ncols, nl, old_size);
	}
}




std::vector<double> SpatRaster::readValuesGDAL(size_t src, size_t row, size_t nrows, size_t col, size_t ncols, int lyr) {

	if (source[src].is_multidim) {
		return readValuesMulti(src, row, nrows, col, ncols, lyr);
	}

	std::vector<double> errout;
	if (source[src].rotated) {
		setError("cannot read from rotated files. First use 'rectify'");
		return errout;
	}

	if (source[src].hasWindow) { // ignoring the expanded case.
		row = row + source[src].window.off_row;
		col = col + source[src].window.off_col;
	}
	if (source[src].flipped) {
		row = (source[src].hasWindow ? source[src].window.full_nrow : nrow()) - row - nrows;
	}

    GDALDatasetGuard poDataset(openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY, source[src].open_drivers, source[src].open_ops));

    if( !poDataset )  {
		if (!file_exists(source[src].filename )) {
			setError("file does not exist: " + source[src].filename);
		} else {
			setError("cannot read from " + source[src].filename  );
		}
		return errout;
	}

	GDALRasterBand *poBand;

	size_t ncell = ncols * nrows;
	size_t nl;
	std::vector<int> panBandMap;
	if (lyr < 0) {
		nl = source[src].nlyr;
		if (!source[src].in_order(true)) {
			panBandMap.reserve(nl);
			for (size_t i=0; i < nl; i++) {
				panBandMap.push_back(source[src].layers[i]+1);
			}
		}
	} else {
		nl = 1;
		panBandMap.push_back(source[src].layers[lyr]+1);
	}

	std::vector<double> out(ncell*nl);
	int hasNA;
	std::vector<double> naflags(nl, NAN);
	CPLErr err = CE_None;
	if (panBandMap.empty()) {
		err = poDataset->RasterIO(GF_Read, col, row, ncols, nrows, &out[0], ncols, nrows, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
	} else {
		err = poDataset->RasterIO(GF_Read, col, row, ncols, nrows, &out[0], ncols, nrows, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
	}

	if (err == CE_None ) {
		size_t off = lyr < 0 ? 0 : lyr;
		std::vector<double> scl(nl), offs(nl);
		std::vector<bool> hasso(nl);
		for (size_t i=0; i<nl; i++) {
			poBand = poDataset->GetRasterBand(source[src].layers[i+off]+1);
			double naf = poBand->GetNoDataValue(&hasNA);
			if (hasNA)  naflags[i] = naf;
			scl[i] = source[src].scale[i+off];
			offs[i] = source[src].offset[i+off];
			hasso[i] = source[src].has_scale_offset[i+off];
		}
		NAso(out, ncell, naflags, scl, offs, hasso, source[src].hasNAflag, source[src].NAflag);
	}

	poDataset.close();
	if (err != CE_None ) {
		setError("cannot read values");
		return errout;
	}

	if (source[src].flipped) {
		vflip(out, ncell, nrows, ncols, nl);
	}
	return out;
}



std::vector<double> SpatRaster::readGDALsample(size_t src, size_t srows, size_t scols, bool overview) {

	if (source[src].is_multidim) {
		return readSampleMulti(src, srows, scols, overview);
	}

	std::vector<double> errout;
	if (source[src].rotated) {
		setError("cannot read from rotated files. First use 'rectify'");
		return errout;
	}

	size_t row =0, col=0, nrows=nrow(), ncols=ncol();
	if (source[src].hasWindow) {
		row = row + source[src].window.off_row;
		col = col + source[src].window.off_col;
		srows = std::min(srows, nrows);
		scols = std::min(scols, ncols);
		if (source[src].flipped) {
			row = source[src].window.full_nrow - row - nrows;
		}
	}

	std::vector<std::string> openops = source[src].open_ops;

	#if GDAL_VERSION_NUM < 3030000
	// do nothing
	#else 
	if (!overview) {
		openops.push_back("OVERVIEW_LEVEL=NONE");
	}
	#endif

    GDALDatasetGuard poDataset(openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY, source[src].open_drivers, openops));

    if( !poDataset )  {
		if (!file_exists(source[src].filename )) {
			setError("file does not exist: " + source[src].filename);
		} else {
			setError("cannot read from " + source[src].filename  );
		}
		return errout;
	}

	size_t ncell = scols * srows;
	size_t nl = source[src].nlyr;
	std::vector<double> out(ncell*nl);
	int hasNA;
	CPLErr err = CE_None;

	std::vector<double> naflags(nl, NAN);

	std::vector<int> panBandMap;
	if (!source[src].in_order(true)) {
		panBandMap.reserve(nl);
		for (size_t i=0; i < nl; i++) {
			panBandMap.push_back(source[src].layers[i]+1);
		}
	}
/*
	if (panBandMap.size() > 0) {
		err = poDataset->RasterIO(GF_Read, col, row, ncols, nrows, &out[0], scols, srows, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
	} else {
		err = poDataset->RasterIO(GF_Read, col, row, ncols, nrows, &out[0], scols, srows, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
	}
*/

	if (panBandMap.empty()) {
		err = poDataset->RasterIO(GF_Read, col, row, ncols, nrows, &out[0], scols, srows, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
	} else {
		err = poDataset->RasterIO(GF_Read, col, row, ncols, nrows, &out[0], scols, srows, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
	}

	if (err == CE_None ) {
		GDALRasterBand *poBand;
		for (size_t i=0; i<nl; i++) {
			poBand = poDataset->GetRasterBand(source[src].layers[i]+1);
			double naflag = poBand->GetNoDataValue(&hasNA);
			if (hasNA)  naflags[i] = naflag;
		}
		NAso(out, ncell, naflags, source[src].scale, source[src].offset, source[src].has_scale_offset, source[src].hasNAflag, source[src].NAflag);
	}


/*
	for (size_t i=0; i < nl; i++) {
		poBand = poDataset->GetRasterBand(source[src].layers[i] + 1);
		size_t off = i * ncell;
		err = poBand->RasterIO(GF_Read, 0, 0, ncol(), nrow(), &out[off], scols, srows, GDT_Float64, 0, 0);
		if (err != CE_None ) { break; }
		double naflag = poBand->GetNoDataValue(&hasNA);
		if (!hasNA) { naflag = NAN; }
		setNAso(out, off, ncell, naflag, source[src].scale[i], source[src].offset[i], source[src].has_scale_offset[i]);
	}
*/

	poDataset.close();
	if (err != CE_None ) {
		setError("cannot read values");
		return errout;
	}

	if (source[src].flipped) {
		vflip(out, ncell, srows, scols, nl);
	}

	return out;
}


void SpatRaster::readRowColGDAL(size_t src, std::vector<std::vector<double>> &out, size_t outstart, std::vector<int64_t> &frows, const std::vector<int64_t> &cols) {


	if (source[src].is_multidim) {
		readRowColMulti(src, out, outstart, frows, cols);
		return;
	}


	if (source[src].rotated) {
		setError("cannot read from rotated files. First use 'rectify'");
		return;
	}
	size_t n = frows.size();
	if (n < 1) {
		addWarning("nothing to extract");
		return;
	}
	// do not change the input, it may be used for the next source
	std::vector<int64_t> rows = frows;

    GDALDatasetGuard poDataset(openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY, source[src].open_drivers, source[src].open_ops));

    if( !poDataset )  {
		if (!file_exists(source[src].filename )) {
			setError("file does not exist: " + source[src].filename);
		} else {
			setError("cannot read from " + source[src].filename  );
		}
		return;
	}

	std::vector<size_t> lyrs = source[src].layers;
	size_t nl = lyrs.size();
	size_t outend = outstart + nl;

	size_t fnr = (source[src].hasWindow ? source[src].window.full_nrow : nrow()) - 1;
	if (source[src].flipped) {
		for (size_t i=0; i<n; i++) {
			rows[i] = fnr - rows[i];
		}
	}

	std::vector<int> panBandMap;
	if (!source[src].in_order(true)) {
		panBandMap.reserve(nl);
		for (size_t i=0; i < nl; i++) {
			panBandMap.push_back(lyrs[i]+1);
		}
	}

	for (size_t i=outstart; i<outend; i++) {
		out[i] = std::vector<double> (n, NAN);
	}


	int64_t nr1 = nrow()-1;
	int64_t nc1 = ncol()-1;
	if (source[src].hasWindow) {
		nr1 = source[src].window.full_nrow - 1;
		nc1 = source[src].window.full_ncol - 1;
	}

	CPLErr err = CE_None;
	std::vector<double> value(nl);

	if (panBandMap.empty()) {
		for (size_t i=0; i < n; i++) {
			if ((cols[i] < 0) || (cols[i] > nc1) || (rows[i] < 0) || (rows[i] > nr1) ) continue;
			err = poDataset->RasterIO(GF_Read, cols[i], rows[i], 1, 1, &value[0], 1, 1, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
			if (err == CE_None) {
				for (size_t j=0; j<nl; j++) {
					out[outstart+j][i] = value[j];
				}
			} else {
				break;
			}
		}
	} else {
		for (size_t i=0; i < n; i++) {
			if ((cols[i] < 0) || (cols[i] > nc1) || (rows[i] < 0) || (rows[i] > nr1) ) continue;
			err = poDataset->RasterIO(GF_Read, cols[i], rows[i], 1, 1, &value[0], 1, 1, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
			if (err == CE_None) {
				for (size_t j=0; j<nl; j++) {
					out[outstart+j][i] = value[j];
				}
			} else {
				break;
			}
		}
	}
		//std::vector<double> naflags(nl, NAN);

	if (err == CE_None) {
		int hasNA;
		GDALRasterBand *poBand;
		for (size_t i=0; i<nl; i++) {
			poBand = poDataset->GetRasterBand(lyrs[i]+1);
			double naflag = poBand->GetNoDataValue(&hasNA);
			if (!hasNA) naflag = NAN;
			NAso(out[outstart+i], n, {naflag}, {source[src].scale[i]}, {source[src].offset[i]}, {source[src].has_scale_offset[i]}, source[src].hasNAflag, source[src].NAflag);
		}
	}
	poDataset.close();
	if (err != CE_None ) {
		setError("cannot read values");
		return;
	}


}


/*
std::vector<std::vector<double>> SpatRaster::readRowColGDAL(size_t src, std::vector<int64_t> &rows, const std::vector<int64_t> &cols) {

	std::vector<std::vector<double>> errout;
	if (source[src].rotated) {
		setError("cannot read from rotated files. First use 'rectify'");
		return errout;
	}

    GDALDatasetGuard poDataset(openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY, source[src].open_drivers, source[src].open_ops));

    if( !poDataset )  {
		if (!file_exists(source[src].filename )) {
			setError("file does not exist: " + source[src].filename);
		} else {
			setError("cannot read from " + source[src].filename  );
		}
		return errout;
	}

	GDALRasterBand *poBand;

	std::vector<size_t> lyrs = source[src].layers;
	size_t nl = lyrs.size();
	size_t n = rows.size();

	size_t fnr = nrow() - 1;
	if (source[src].flipped) {
		for (size_t i=0; i<n; i++) {
			rows[i] = fnr - rows[i];
		}
	}

	std::vector<int> panBandMap;
	if (!source[src].in_order(true)) {
		panBandMap.reserve(nl);
		for (size_t i=0; i < nl; i++) {
			panBandMap.push_back(lyrs[i]+1);
		}
	}

	std::vector<double> out(n * nl, NAN);
	CPLErr err = CE_None;
	for (size_t i=0; i < n; i++) {
		if ((cols[i] < 0) || (rows[i] < 0)) continue;
		if (panBandMap.empty()) {
			err = poDataset->RasterIO(GF_Read, cols[i], rows[i], 1, 1, &out[i*nl], 1, 1, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
		} else {
			err = poDataset->RasterIO(GF_Read, cols[i], rows[i], 1, 1, &out[i*nl], 1, 1, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
		}
		if (err != CE_None ) {
			break;x`
		}
	}

	if (err == CE_None ) {
		std::vector<double> naflags(nl, NAN);
		int hasNA;
		for (size_t i=0; i<nl; i++) {
			poBand = poDataset->GetRasterBand(lyrs[i]+1);
			double naflag = poBand->GetNoDataValue(&hasNA);
			if (hasNA)  naflags[i] = naflag;
		}
		NAso(out, n, naflags, source[src].scale, source[src].offset, source[src].has_scale_offset, source[src].hasNAflag, source[src].NAflag);
	}

	poDataset.close();
	if (err != CE_None ) {
		setError("cannot read values");
		return errout;
	}


	size_t nr = rows.size();
	std::vector<std::vector<double>> r(nl, std::vector<double> (nr));
	for (size_t i=0; i<nr; i++) {
		for (size_t j=0; j<nl; j++) {
			size_t k = (i*nl) + j;
			r[j][i] = out[k];
		}
	}
	return r;
}
*/

/*
std::vector<double> SpatRaster::readRowColGDALFlat(size_t src, std::vector<int64_t> &rows, const std::vector<int64_t> &cols) {

	std::vector<double> errout;
	if (source[src].rotated) {
		setError("cannot read from rotated files. First use 'rectify'");
		return errout;
	}

    GDALDatasetGuard poDataset(openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY, source[src].open_drivers, source[src].open_ops));

    if( !poDataset )  {
		if (!file_exists(source[src].filename )) {
			setError("file does not exist: " + source[src].filename);
		} else {
			setError("cannot read from " + source[src].filename  );
		}
		return errout;
	}

	GDALRasterBand *poBand;

	std::vector<size_t> lyrs = source[src].layers;
	size_t nl = lyrs.size();
	size_t n = rows.size();

	size_t fnr = nrow() - 1;
	if (source[src].flipped) {
		for (size_t i=0; i<n; i++) {
			rows[i] = fnr - rows[i];
		}
	}

	std::vector<int> panBandMap;
	if (!source[src].in_order(true)) {
		panBandMap.reserve(nl);
		for (size_t i=0; i < nl; i++) {
			panBandMap.push_back(lyrs[i]+1);
		}
	}

	std::vector<double> out(n * nl, NAN);
	CPLErr err = CE_None;
	for (size_t j=0; j < n; j++) {
		if ((cols[j] < 0) || (rows[j] < 0)) continue;
		if (panBandMap.empty()) {
			err = poDataset->RasterIO(GF_Read, cols[j], rows[j], 1, 1, &out[j*nl], 1, 1, GDT_Float64, nl, NULL, 0, 0, 0, NULL);
		} else {
			err = poDataset->RasterIO(GF_Read, cols[j], rows[j], 1, 1, &out[j*nl], 1, 1, GDT_Float64, nl, &panBandMap[0], 0, 0, 0, NULL);
		}
		if (err != CE_None ) {
			break;
		}
	}

	if (err == CE_None ) {
		std::vector<double> naflags(nl, NAN);
		int hasNA;
		for (size_t i=0; i<nl; i++) {
			poBand = poDataset->GetRasterBand(lyrs[i]+1);
			double naflag = poBand->GetNoDataValue(&hasNA);
			if (hasNA)  naflags[i] = naflag;
		}
		NAso(out, n, naflags, source[src].scale, source[src].offset, source[src].has_scale_offset, source[src].hasNAflag, source[src].NAflag);
	}

	poDataset.close();
	if (err != CE_None ) {
		setError("cannot read values");
		return errout;
	}

	return out;
}
*/


// ncdf


void ncdf_pick_most(std::vector<std::string> &sd, std::vector<std::string> &varname, std::vector<std::string> &longname, std::vector<int> &dim1, std::vector<int> &dim2) {
	if (sd.size() < 2) return;
	std::vector<int> ud = dim1;
	std::sort(ud.begin(), ud.end());
	ud.erase(std::unique(ud.begin(), ud.end()), ud.end());
	if (ud.size() > 1) {
		std::vector<std::string> tmpsd, tmpvarname, tmplongname;
		std::vector<int> tmpdim1, tmpdim2;
		int mx = ud[ud.size()-1];
		for (size_t i=0; i<sd.size(); i++) {
			if (dim1[i] == mx) {
				tmpsd.push_back(sd[i]);
				tmpvarname.push_back(varname[i]);
				tmplongname.push_back(longname[i]);
				tmpdim1.push_back(dim1[i]);
				tmpdim2.push_back(dim2[i]);
			}
		}
		sd = tmpsd;
		varname = tmpvarname;
		longname = tmplongname;
		dim1 = tmpdim1;
		dim2 = tmpdim2;
	}
}



bool SpatRaster::constructFromSDS(std::string filename, std::vector<std::string> meta, std::vector<int> subds, std::vector<std::string> subdsname, std::vector<std::string> options, std::string driver, bool noflip, bool guessCRS, std::vector<std::string> domains) {

	bool ncdf = driver =="netCDF";
	bool gtiff = driver == "GTiff";

	std::vector<std::vector<std::string>> info = parse_metadata_sds(meta);
	int n = info[0].size();

	if (gtiff && (subds[0] < 0) && (subdsname.empty() || subdsname[0].empty())) {
		subds.resize(n);
		std::iota(subds.begin(), subds.end(), 0);
	}
	std::vector<std::string> sd, varname, srcname;

// std::vector<unsigned> varnl;
// for selection based on nlyr

	if (info[0].empty()) {
		return false;
	}
	// select sds by index
	if ((!subds.empty() && (subds[0] >= 0))) {
		for (size_t i=0; i<subds.size(); i++) {
			if (subds[i] >=0 && subds[i] < n) {
				sd.push_back(info[0][subds[i]]);
				varname.push_back(info[1][subds[i]]);
			} else {
				std::string emsg = std::to_string(subds[i]+1) + " is not valid. There are " + std::to_string(info[0].size()) + " subdatasets\n";
				setError(emsg);
				return false;
			}
		}
	// select by name
	} else if (!subdsname.empty() && !subdsname[0].empty()) {
		for (size_t i=0; i<subdsname.size(); i++) {
			int w = where_in_vector(subdsname[i], info[1], false);
			if (w >= 0) {
				sd.push_back(info[0][w]);
				varname.push_back(info[1][w]);
			} else {
				std::string emsg = concatenate(info[1], ", ");
				emsg = subdsname[i] + " not found. Choose one of:\n" + emsg;
				setError(emsg);
				return false;
			}
		}

	// select all
	} else {
		// eliminate sources based on names like "*_bnds" and "lat"
		std::vector<int> rows, cols;
		for (size_t i=0; i<info[1].size(); i++) {
			if (ncdf_good_ends(info[1][i])) {
				sd.push_back(info[0][i]);
				varname.push_back(info[1][i]);
				srcname.push_back(info[2][i]);
				try {
					rows.push_back(std::stol(info[3][i]));
				} catch(...) {
					rows.push_back(0);					
				}
				try {
					cols.push_back(std::stol(info[4][i]));
				} catch(...) {
					cols.push_back(0);					
				}
			}
		}
		if (sd.empty()) { // all were removed
			std::vector<size_t> nl(n);
			for (size_t i=0; i<nl.size(); i++) {
				nl[i] = stol(info[5][i]);
			}
			size_t mxnl = *max_element(nl.begin(), nl.end());
			for (size_t i=0; i<nl.size(); i++) {
				if (nl[i] == mxnl) {
					sd.push_back(info[0][i]);
					varname.push_back(info[1][i]);
					srcname.push_back(info[2][i]);
					rows.push_back(std::stol(info[3][i]));
					cols.push_back(std::stol(info[4][i]));
				}
			}
		}
		// pick the ones with most rows and then cols
		// to avoid picking the 1 or 2 "row" datasets
		ncdf_pick_most(sd, varname, srcname, rows, cols);
		ncdf_pick_most(sd, varname, srcname, cols, rows);
	}

	std::vector<size_t> srcnl;
	size_t cnt;

    for (cnt=0; cnt < sd.size(); cnt++) {
		if (constructFromFile(sd[cnt], {-1}, {""}, {}, options, {}, noflip, guessCRS, domains, 0)) break;
	}
	if (cnt >= sd.size()) {
		if (!hasError()) setError("cannot read the sub-datasets of " + filename);
		return false;
	}
	msg.clearError(); // of the sub-datasets that were skipped
//	source[0].source_name = srcname[cnt];

	std::vector<std::string> skipped(varname.begin(), varname.begin()+cnt);
	std::vector<std::string> used;
	srcnl.push_back(nlyr());
	used.push_back(varname[cnt]);
	SpatRaster out;
	SpatOptions opt;
    for (size_t i=(cnt+1); i < sd.size(); i++) {
//		printf( "%s\n", sd[i].c_str() );
		bool success = out.constructFromFile(sd[i], {-1}, {""}, {}, options, {}, noflip, guessCRS, domains, 0);
		if (success) {
			if (out.compare_geom(*this, false, false, 0.1)) {
//				out.source	[0].source_name = srcname[i];
				addSource(out, false, opt);
				srcnl.push_back(out.nlyr());
				used.push_back(varname[i]);
			} else {
				skipped.push_back(varname[i]);
			}
		} else {
			skipped.push_back(varname[i]);
		}
	}

	if (!skipped.empty()) {
		std::string s="skipped sub-datasets (see 'describe(sds=TRUE)'):\n" + skipped[0];
		for (size_t i=1; i<skipped.size(); i++) {
			s += ", " + skipped[i];
			if ((i%3) == 0) s += '\n';
		}
		addWarning(s);
	}

	if (!(ncdf || gtiff)) {
		std::vector<std::string> lyrnames;
		for (size_t i=0; i<used.size(); i++) {
			std::vector<std::string> nms = { basename(used[i]) };
			recycle(nms, srcnl[i]);
			make_unique_names(nms);
			lyrnames.insert(lyrnames.end(), nms.begin(), nms.end());
		}
		if (!lyrnames.empty()) {
			setNames(lyrnames, false);
		}
	}

	size_t opsz = options.size();
	if (opsz > 0) {
		if (options[opsz-1] == "so=false") {
			options.resize(opsz-1);
		}
	}

	std::vector<std::string> metadata = get_metadata(filename, options);
	if (!metadata.empty()) {
		std::vector<std::string> tagnames, tagvalues;
//		get_tags(metadata, "NC_GLOBAL#TAG_", tagnames, tagvalues);
		get_tags(metadata, "NC_GLOBAL#", tagnames, tagvalues);
		for (size_t i=0; i<tagnames.size(); i++) {
			std::string mn = tagnames[i];
			if (!((mn == "_FillValue") || (mn == "grid_mapping") || (mn == "Conventions") || (mn == "created_by") || (mn == "created_date"))) {
				addTag(tagnames[i], tagvalues[i], driver);
			}
		}
	}

	return true;
}



std::vector<int64_t> ncdf_str2int64v(std::string s, std::string delim) {
	std::vector<int64_t> out;
	size_t pos = 0;
	while ((pos = s.find(delim)) != std::string::npos) {
		std::string v = s.substr(0, pos);
		s.erase(0, pos + 1);
		out.push_back(std::stoll(v));
	}
	out.push_back(std::stoll(s));
	return out;
}


bool get_long(std::string input, long &output) {
    try  {
		output = std::stol(input);
		return true;
    } catch (...)  {
		return false;
    }
}


bool get_double(std::string input, double &output) {
    try {
		output = std::stod(input);
		return true;
    } catch (...)  {
		return false;
    }
}


std::vector<int64_t> ncdf_time(const std::vector<std::string> &metadata, std::vector<std::string> vals, std::string &step, std::string &tcal, std::string &msg) {

	std::vector<int64_t> out, bad;
	tcal = "";
	if (vals.empty()) {
		step = "";
		return out;
	}

	std::vector<double> raw;
	raw.reserve(vals.size());
	for (size_t i=0; i<vals.size(); i++) {

		double dval;
		if (get_double(vals[i], dval)) {
			raw.push_back(dval);
		} else {
			step = "";
			return out;
		}
	}

	bool fu=false;
	bool fc=false;
	std::string origin;
	std::string calendar = "standard";
	for (size_t i=0; i<metadata.size(); i++) {

		if (!fc) {
			std::string pattern = "time#calendar=";
			std::size_t found = metadata[i].find(pattern);
			if (found != std::string::npos) {
				calendar = metadata[i];
				calendar.erase(calendar.begin(), calendar.begin()+pattern.size());
				fc = true;
			}
		}
		if (!fu) {
			std::string pattern = "time#units=";
			std::size_t found = metadata[i].find(pattern);
			if (found != std::string::npos) {
				origin = metadata[i];
				origin.erase(origin.begin(), origin.begin()+pattern.size());
				fu = true;
			}
		}
		if (fc & fu) break;
	}

	bool years = false;
	bool yearsbp = false;
	bool yearmonths = false;
	bool months = false;
	bool days = false;
	bool hours = false;
	bool minutes = false;
	bool seconds = false;
	bool foundorigin = false;

	if (fu) {
		lowercase(origin);
		origin = normalize_time_units(origin);
		if ((origin.find("seconds")) != std::string::npos) {
			seconds = true;
		} else if ((origin.find("minutes")) != std::string::npos) {
			minutes = true;
		} else if ((origin.find("hours")) != std::string::npos) {
			hours = true;
		} else if ((origin.find("days")) != std::string::npos) {
			days = true;
		} else if ((origin.find("months since")) != std::string::npos) {
			yearmonths = true;
		} else if ((origin.find("months")) != std::string::npos) {
			months = true;
			foundorigin = true;
		} else if ((origin.find("years before present")) != std::string::npos) {
			yearsbp = true;
			foundorigin = true;
		} else if ((origin.find("years")) != std::string::npos) {
			years = true;
		}
		if (!foundorigin) {
			size_t pos;		
			if ((pos = origin.find("from")) != std::string::npos) {
				origin.erase(0, pos + 5);
				foundorigin = true;
			} else if ((pos = origin.find("since")) != std::string::npos) {
				origin.erase(0, pos + 6);
				foundorigin = true;
			}
		}
	}

	if (foundorigin) {

		step = "seconds";
		out.reserve(raw.size());
		std::string cal = "366";
		tcal = normalize_calendar(calendar);
		if (calendar == "360_day" || calendar == "360 day") {
			cal = "360";
		} else if (calendar == "noleap" || calendar == "365_day" || calendar == "365 day") {
			cal = "365";		
		} else if (calendar =="gregorian" || calendar =="proleptic_gregorian" || calendar=="standard" || calendar == "julian") {
			cal = "366";
		} else if (!(months || years || yearmonths || yearsbp)) {
			//cal = "366";
			msg = "unknown calendar (assuming standard): " + calendar;			
		}

		// CF "standard" calendar is mixed Julian/Gregorian.  When the
		// origin is before 1582-10-15 the raw offsets are Julian-counted
		// but get_time() uses proleptic Gregorian.  Correct here.
		if (cal == "366" && calendar != "proleptic_gregorian") {
			std::vector<int> ymd0 = getymd(origin);
			long corr = standard_cal_correction(ymd0[0], ymd0[1], ymd0[2]);
			if (corr != 0) {
				double corr_unit = 0;
				if (days)          corr_unit = corr;
				else if (hours)    corr_unit = corr * 24.0;
				else if (minutes)  corr_unit = corr * 1440.0;
				else if (seconds)  corr_unit = corr * 86400.0;
				for (size_t i = 0; i < raw.size(); i++) {
					raw[i] -= corr_unit;
				}
			}
		}

		if (days || hours || minutes || seconds) {
			std::string unt = days ? "days" : (hours ? "hours" : (minutes ? "minutes" : "seconds"));
			out = times_since(origin, raw, unt, tcal);
			if (days) {
				step = "days";
			} else if (tcal == "360_day") {
				// use dates if there is no time of day
				if (std::all_of(out.begin(), out.end(), [](int64_t t) { return t % 86400 == 0; })) step = "days";
			}
		} else if (years) {
			step = "years";
			int syear = getyear(origin);
			for (size_t i=0; i<raw.size(); i++) out.push_back(get_time(syear+raw[i], 6, 30, 0, 0, 0, tcal));
		} else if (yearsbp) {
			step = "years";
			int syear = 1950;
			for (size_t i=0; i<raw.size(); i++) out.push_back(get_time(syear+raw[i], 6, 30, 0, 0, 0, tcal));
		} else if (yearmonths) {
			step = "yearmonths";
			int syear = getyear(origin);
			int smonth = getymd(origin)[1];
			for (size_t i=0; i<raw.size(); i++) out.push_back(time_from_month(syear, smonth, raw[i], tcal));
		} else if (months) {
			step = "months";
			// check for 0..11 range
			int zero = vmin(raw, true) == 0.0;
			for (size_t i=0; i<raw.size(); i++) {
				unsigned m = std::ceil(raw[i] + zero);
				out.push_back(get_time(1970, m, 15, 0, 0, 0));
			}
		} else {
			step = "raw";
			for (size_t i=0; i<raw.size(); i++) out.push_back(raw[i]);
		}

		// "days since ..." with fractional offsets (e.g. sub-daily) is still
		// stored as epoch seconds; report timestep "seconds" so full date-time
		// is used (not Date-only day semantics).
		if (step == "days" && raw.size() == out.size()) {
			for (size_t i = 0; i < raw.size(); i++) {
				double fr = raw[i] - std::floor(raw[i]);
				if (fr > 1e-6 && fr < 1.0 - 1e-6) {
					step = "seconds";
					break;
				}
			}
		}
	}
	if (step == "months" || step == "raw") tcal = "";

	return out;
}




//NETCDF_DIM_k=0
//NETCDF_DIM_tile=0
//NETCDF_DIM_time=0
//NETCDF_VARNAME=NVEL



void ncdf_names(const std::vector<std::vector<std::string>> &m, std::vector<std::vector<std::string>> &out, std::vector<double> &depth, bool &has_depth, std::string &depth_name) {

	out.resize(3);
	if (m.empty()) return;

	std::string vname, lname, units = "";
	std::vector<std::string> b = m[0];
	for (size_t j=0; j<b.size(); j++) {
		size_t pos = b[j].find("NETCDF_VARNAME");
		if (pos != std::string::npos) {
			vname = b[j].erase(0, pos+15);
			continue;
		}
		pos = b[j].find("units=");
		if (pos != std::string::npos) {
			units = b[j].erase(0, pos+6);
			continue;
		}
		pos = b[j].find("long_name=");
		if (pos != std::string::npos) {
			lname = b[j].erase(0, pos+10);
			continue;
		}
		pos = b[j].find("standard_name=");
		if (pos != std::string::npos) {
			if (lname.empty()) {
				lname = b[j].erase(0, pos+14);
			}
		}
	}
	out[2] = {vname, lname, units};

// the below could be found analytically, but this is easy and safe
	for (size_t i=0; i<m.size(); i++) {
		std::string dim;
		b = m[i];
		for (size_t j=0; j<b.size(); j++) {
			size_t pos = b[j].find("NETCDF_DIM_");
			if (pos != std::string::npos) {
				size_t pos = b[j].find("NETCDF_DIM_time");
				if (pos != std::string::npos) {
					out[0].push_back( b[j].erase(0, pos+16) );
				} else {
					dim += b[j].erase(0, pos+11);
				}
			}
		}
		size_t pos = dim.find('=');
		double v;
		if (pos != std::string::npos) {
			if (i == 0) {
				depth_name = dim.substr(1, pos-1);
			}
			std::string dim2 = dim;
			dim2.erase(0, pos+1);
			try {
				v = std::stod(dim2);
			} catch(...) {
				v = NAN;
				has_depth = false;
			}	
			depth.push_back(v);
		} else {
			has_depth = false;
		}
		out[1].push_back(vname + dim);
	}

	return;
}


void SpatRasterSource::set_names_time_ncdf(std::vector<std::string> metadata, std::vector<std::vector<std::string>> bandmeta, std::string &msg) {

	if (bandmeta.empty()) return;

/*
	for (size_t i=0; i<bandmeta.size(); i++) {
		for (size_t j=0; j < bandmeta[i].size(); j++) {
			Rcpp::Rcout << bandmeta[i][j] << " ";
		}
		Rcpp::Rcout << std::endl;
	}
*/

	std::vector<std::vector<std::string>> nms;
	std::vector<double> mdepth;
	bool hasdepth = true;
	ncdf_names(bandmeta, nms, mdepth, hasdepth, depthname);


/*
	for (size_t i=0; i<nms.size(); i++) {
		for (size_t j=0; j<nms[i].size(); j++) {
			Rcpp::Rcout << nms[i][j] << " ";
		}
		Rcpp::Rcout << std::endl;
	}
*/

	if (hasdepth) {
		depth = mdepth;
		hasDepth = true;
		std::string pattern = depthname+"#units=";
		for (size_t i=0; i<metadata.size(); i++) {
			std::size_t found = metadata[i].find(pattern);
			if (found != std::string::npos) {
				depthunit = metadata[i];
				depthunit.erase(depthunit.begin(), depthunit.begin()+pattern.size());
				break;
			}
		}
	}

	if (!nms[1].empty()) {
		names = nms[1];
		make_unique_names(names);
	}
	source_name = nms[2][0];
	source_name_long = nms[2][1];

	if (!hasUnit) {
		if (nms[2][2].empty()) {
			unit = {""};
			hasUnit = false;
		} else {
			unit = {nms[2][2]};
			hasUnit = true;
		}
		recycle(unit, nlyr);
	}

	if (!nms[0].empty()) {
		std::string step, tcal;
		std::vector<int64_t> x;
		try {
			x = ncdf_time(metadata, nms[0], step, tcal, msg);
			if (x.size() == nlyr) {
				time = x;
				timestep = step;
				calendar = tcal;
				hasTime = true;
			}
		} catch(...) {
			msg = "could not extract time scale";
		}
	}
}




std::vector<std::vector<std::string>> grib_names(const std::vector<std::vector<std::string>> &m) {

	std::vector<std::vector<std::string>> out(4);
	if (m.empty()) return out;

	bool ft1 = false;
	bool ft2 = false;

	for (size_t i=0; i<m.size(); i++) {

		std::string comm, time1, time2, units = "";

		for (size_t j=0; j<m[i].size(); j++) {

			size_t pos = m[i][j].find("GRIB_COMMENT=");
			if (pos != std::string::npos) {
				comm = m[i][j];
				comm.erase(0, pos+13);
				lrtrim(comm);
				continue;
			}
			pos = m[i][j].find("GRIB_UNIT=");
			if (pos != std::string::npos) {
				units = m[i][j];
				units.erase(0, pos+10);
				str_replace(units, "[", "");
				str_replace(units, "]", "");
				lrtrim(units);
				continue;
			}
			pos = m[i][j].find("GRIB_VALID_TIME=");
			if (pos != std::string::npos) {
				std::string tmp = m[i][j];
				tmp.erase(0, pos+16);
				pos = tmp.find("sec");
				if (pos != std::string::npos) {
					tmp.erase(tmp.begin()+pos, tmp.end());
				}
				time1 = tmp;
				ft1 = true;
				continue;
			}
			pos = m[i][j].find("TIME=");
			if (pos != std::string::npos) {
				std::string tmp = m[i][j];
				tmp.erase(0, pos+5);
				pos = tmp.find("sec");
				if (pos != std::string::npos) {
					tmp.erase(tmp.begin()+pos, tmp.end());
				}
				time2 = tmp;
				ft2 = true;
			}
		}
		out[0].push_back(comm);
		out[1].push_back(units);
		out[2].push_back(time1);
		out[3].push_back(time2);
	}

	if (!ft1) {
		if (ft2) {
			out[2] = out[3];
		}
	}
	out.resize(3);
	return out;
}



void SpatRasterSource::set_names_time_grib(std::vector<std::vector<std::string>> bandmeta, std::string &msg) {

	if (bandmeta.empty()) return;

	std::vector<std::vector<std::string>> nms = grib_names(bandmeta);

	if (nms[0].size() != names.size()) return;

	for (size_t i=0; i<names.size(); i++) {
		names[i] += "; " + nms[0][i];
		str_replace(names[i], "0[-] ", "");
		str_replace_all(names[i], "\"", "");
	}

	if (nms[1].size() == nms[0].size()) {
		unit = {nms[1]};
		for (size_t i=0; i<unit.size(); i++) {
			if (!unit[i].empty()) hasUnit = true;
		}
	}

	bool hastime = false;
	std::vector<int64_t> tm;
	if (nms[2].size() == nms[0].size()) {
		hastime = true;
		int64_t tim;
		for (size_t i=0; i<nms[2].size(); i++) {
			if (nms[2][i].empty()) {
				hastime = false;
				break;
			}
			try {
				tim = std::stoll(nms[2][i]);
			} catch(...) {
				hastime = false;
				break;
			}
			tm.push_back(tim);
		}
	}

	if (hastime) {
		time = tm;
		timestep = "seconds";
		hasTime = true;
	}

}



std::vector<std::vector<std::string>> tiff_names(const std::vector<std::vector<std::string>> &m) {

	std::vector<std::vector<std::string>> out(4);
	if (m.empty()) return out;

	for (size_t i=0; i<m.size(); i++) {

		std::string time, units = "";
		bool keepgoing = false;

		for (size_t j=0; j<m[i].size(); j++) {			
			size_t pos = m[i][j].find("UNIT=");
			if (pos == std::string::npos) {
				pos = m[i][j].find("unit=");
			}	
			if (pos != std::string::npos) {
				units = m[i][j];
				units.erase(0, pos+5);
				str_replace(units, "[", "");
				str_replace(units, "]", "");
				lrtrim(units);
				keepgoing = true;
				continue;
			}
			pos = m[i][j].find("TIME=");
			if (pos == std::string::npos) {
				pos = m[i][j].find("time=");
			}	
			if (pos != std::string::npos) {
				std::string tmp = m[i][j];
				tmp.erase(0, pos+5);
				pos = tmp.find("sec");
				if (pos != std::string::npos) {
					tmp.erase(tmp.begin()+pos, tmp.end());
				}
				time = tmp;
				keepgoing = true;
			}
			if (!keepgoing) return out;
		}
		out[1].push_back(units);
		out[2].push_back(time);
	}

	return out;
}


void SpatRasterSource::set_names_time_tif(std::vector<std::vector<std::string>> bandmeta, std::string &msg) {

	if (bandmeta.empty()) return;

	std::vector<std::vector<std::string>> nms = tiff_names(bandmeta);

	if (nms[1].size() == nlyr) {
		unit = {nms[0]};
	}

	bool hastime = false;
	std::vector<int64_t> tm;
	if (nms[1].size() == nlyr) {
		hastime = true;
		int64_t tim;
		for (size_t i=0; i<nms[1].size(); i++) {
			if (nms[1][i].empty()) {
				hastime = false;
				break;
			}
			try {
				tim = std::stoll(nms[1][i]);
			} catch(...) {
				hastime = false;
				break;
			}
			tm.push_back(tim);
		}
	}

	if (hastime) {
		time = tm;
		timestep = "seconds";
		hasTime = true;
	}

}

