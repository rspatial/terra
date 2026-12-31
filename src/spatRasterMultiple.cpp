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

#include "spatRasterMultiple.h"
#include "string_utils.h"
#include "file_utils.h"
#include "spatTime.h"
#include "vecmath.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>


SpatRasterCollection SpatRasterCollection::deepCopy() { return *this; }

SpatRasterCollection::SpatRasterCollection(size_t n) { ds.resize(n); };

size_t SpatRasterCollection::size() { return ds.size(); }
bool SpatRasterCollection::empty() { return ds.empty(); }

void SpatRasterCollection::resize(size_t n) { ds.resize(n); }

void SpatRasterCollection::push_back(SpatRaster r, std::string name) { 
/*
	if (ds.size() == 0) {
		extent = r.getExtent();
	} else {
		extent.unite(r.getExtent());
	}
*/
	ds.push_back(r);
	names.push_back(name);	
}


void SpatRasterCollection::replace(size_t i, SpatRaster x, bool setname) {
	if (i >= ds.size()) {
		setError("invalid index");
		return;
	}
	ds[i] = x;
	if (setname) {
		names[i] = x.getNames()[0];
	}
}


bool SpatRasterCollection::readStop() {
	for (size_t i = 0; i < ds.size(); i++) {
		ds[i].readStop();
	}
	return true;
}

bool SpatRasterCollection::readStart() {
	for (size_t i = 0; i < ds.size(); i++) {
		if (!ds[i].readStart()) {
			setError(ds[i].getError());
			for (size_t j = 0; j < i; j++) ds[j].readStop();
			return false;
		}
	}
	return true;
}




SpatExtent SpatRasterCollection::getExtent() { 
	SpatExtent e;
	if (ds.empty()) {
		e = SpatExtent();
	} else {
		e = ds[0].getExtent();
		for (size_t i=1; i<ds.size(); i++) {
			e.unite(ds[i].getExtent());
		}
	}
	return e;
}


std::vector<int> SpatRasterCollection::getValueType(bool unique) {
	std::vector<int> d;

	for (size_t i=0; i<ds.size(); i++) {
		std::vector<int> dd = ds[i].getValueType(false);		
		d.insert(d.end(), dd.begin(), dd.end());
	}
	if (unique) {
		std::sort(d.begin(), d.end());
		d.erase(std::unique(d.begin(), d.end()), d.end());	
	}
	return(d);
}



/*
void SpatRasterCollection::setExtent() { 
	if (ds.size() == 0) {
		extent = SpatExtent();
		return;
	} else {
		extent = ds[0].getExtent();
	}
	for (size_t i=1; i<ds.size(); i++) {
		extent.unite(ds[i].getExtent());
	}
}

SpatExtent SpatRasterCollection::getExtent() { 
	return extent;
}
*/

void SpatRasterCollection::erase(size_t i) { 
	if (i < ds.size()) {
		ds.erase(ds.begin()+i);
//		setExtent();
	}
}


std::string SpatRasterCollection::make_vrt(std::vector<std::string> options, bool reverse, SpatOptions &opt) {

	std::string outfile = opt.get_filename();
	if (outfile.empty()) {
		outfile = tempFile(opt.get_tempdir(), opt.tmpfile, ".vrt");
	} else if (file_exists(outfile) && (!opt.get_overwrite())) {
		setError("output file exists. You can use 'overwrite=TRUE' to overwrite it");
		return("");
	}
	opt.set_filenames({outfile});

	std::vector<std::string> ff;
	ff.reserve(size());

	SpatOptions xopt(opt);
	for (size_t i=0; i<size(); i++) {
//		if (!ds[i].hasValues()) continue;
		std::vector<std::string> f = ds[i].filenames();
		// do not use the file if "ds[i]" is not the same as the file
		SpatRasterSource &src = ds[i].source[0];
		if ((ds[i].nsrc() == 1) && (f[0] != "") && src.in_order(true) && (!src.extset) && (!src.flipped) && (!src.hasWindow)) {
			ff.push_back(f[0]);
		} else {
			std::string tmpf = tempFile(xopt.get_tempdir(), xopt.tmpfile, "_temp_raster.tif");
			xopt.set_filenames({tmpf});
			SpatRaster out;
			if (ds[i].hasValues()) {
				out = ds[i].writeRaster(xopt);
			} else {
				out = ds[i].init(std::vector<double>{NAN}, false, xopt);
			}
			if (out.hasError()) {
				setError(out.getError());
				return "";
			}
			ff.push_back(tmpf);
		}
	}
	SpatRaster tmp;
	if (reverse) std::reverse(ff.begin(), ff.end());
	return tmp.make_vrt(ff, options, opt);
}


void SpatRasterCollection::readBlock(SpatRaster &r, std::vector<std::vector<double>> &v, BlockSize bs, size_t i, std::vector<size_t> use, SpatOptions opt){

	if ((bs.row[i] + bs.nrows[i]) > r.nrow()) {
		setError("invalid rows/columns");
		return;
	}
	if (bs.nrows[i]==0) {
		return;
	}
	SpatExtent re = r.getExtent();
	double yres = r.yres();
	double ymx = re.ymax - bs.row[i] * yres;
	double ymn = re.ymax - (bs.row[i] + bs.nrows[i]) * yres;
	SpatExtent e = {re.xmin, re.xmax, ymn, ymx};
	SpatRasterCollection x = crop(e, "near", true, use, opt);
	if (x.hasError()) {
		setError(x.getError());
		return;
	}
	v.resize(x.size());
	for (size_t i=0; i< x.size(); i++) {
		x.ds[i].readValues(v[i], 0, x.ds[i].nrow(), 0, x.ds[i].ncol());
	}
}



SpatRasterCollection SpatRasterCollection::crop(SpatExtent e, std::string snap, bool expand, std::vector<size_t> use, SpatOptions &opt) {

	SpatRasterCollection out;
	if ( !e.valid() ) {
		out.setError("invalid extent");
		return out;
	}
	if (!e.valid_notempty()) {
		out.setError("cannot crop with an empty extent");
		return out;
	}
	SpatOptions ops(opt);
	if (use.empty()) {
		for (size_t i=0; i<size(); i++) {
			SpatExtent xe = e.intersect(ds[i].getExtent());
			if (xe.valid_notempty()) {
				SpatRaster r = ds[i].crop(e, snap, expand, ops);
				if (r.hasError()) {
					out.setError(r.getError());
					return out;
				} 
				out.push_back(r, "");
			}
		}
	} else {
		for (size_t i=0; i<use.size(); i++) {
			SpatExtent xe = e.intersect(ds[use[i]].getExtent());
			if (xe.valid_notempty()) {
				SpatRaster r = ds[use[i]].crop(e, snap, expand, ops);
				if (r.hasError()) {
					out.setError(r.getError());
					return out;
				}
				out.push_back(r, "");
			}
		}
	}
	return out;
}


SpatRasterCollection SpatRasterCollection::cropmask(SpatVector v, std::string snap, bool touches, bool expand, std::vector<size_t> use, SpatOptions &opt) {
	SpatRasterCollection out;

	SpatExtent e = v.extent;
	if ( !e.valid() ) {
		out.setError("invalid extent");
		return out;
	}
	if ((e.xmin == e.xmax) && (e.ymin == e.ymax)) {
		out.setError("cannot crop with an empty extent");
		return out;
	}
	SpatOptions ops(opt);
	if (use.empty()) {
		for (size_t i=0; i<size(); i++) {
			SpatExtent xe = e.intersect(ds[i].getExtent());
			if (xe.valid()) {
				SpatRaster x = ds[i].cropmask(v, snap, touches, expand, ops);
				out.push_back(x.source[0], names[i]);
			}
		}
	} else {
		for (size_t i=0; i<use.size(); i++) {
			SpatExtent xe = e.intersect(ds[use[i]].getExtent());
			if (xe.valid()) {
				SpatRaster r = ds[use[i]].cropmask(v, snap, touches, expand, ops);
				out.push_back(r.source[0], names[use[i]]);
			}
		}
	}
	return out;
}

std::vector<size_t> SpatRasterCollection::dims() {
	size_t n = ds.size();
	size_t n2 = 2 * n;
	std::vector<size_t> out(n * 3);
	for (size_t i=0; i<n; i++) {
		out[i]    = ds[i].nrow();
		out[i+n]  = ds[i].ncol();
		out[i+n2] = ds[i].nlyr();
	}
	return out;
};

std::vector<std::string> SpatRasterCollection::get_names() {
	return names;
};
void SpatRasterCollection::set_names(std::vector<std::string> nms) {
	if (nms.size() == ds.size()) {
		names = nms;
	}
}

std::vector<std::string> SpatRasterCollection::filenames() {
	size_t n =0;
	for (size_t i=0; i<ds.size(); i++) { 
		n += ds[i].nlyr();
	}
	std::vector<std::string> names;
	names.reserve(n);
	for (size_t i=0; i<ds.size(); i++) { 
		std::vector<std::string> n = ds[i].filenames();
		names.insert(names.end(), n.begin(), n.end());
	}
	return names;
};



bool SpatRasterCollection::addTag(std::string name, std::string value, std::string domain) {
	lrtrim(name);
	lrtrim(value);
	if (value == "") {
		return removeTag(name, domain);
	} else if (name != "") {
		if (tags.size() == 0) {
			tags.resize(3);
		}
		for (size_t i =0; i<tags[0].size(); i++) {
			if ((tags[0][i] == domain) && (tags[1][i] == name)) {
				tags[2][i] = value;
				return true;
			}
		}
		tags[0].push_back(domain);
		tags[1].push_back(name);
		tags[2].push_back(value);
		return true;
	} 
	return false;
}


bool SpatRasterCollection::removeTag(std::string name, std::string domain) {
	if (tags.size() == 0) return true;
	for (size_t i =0; i<tags[0].size(); i++) {
		if ((tags[0][i] == domain) && (tags[1][i] == name)) {
			tags[0].erase(tags[0].begin()+i);
			tags[1].erase(tags[1].begin()+i);
			tags[2].erase(tags[2].begin()+i);
			return true;
		}
	}
	return false;
}


std::string SpatRasterCollection::getTag(std::string name, std::string domain) {
	if (tags.empty()) return "";
	for (size_t i =0; i<tags[0].size(); i++) {
		if ((tags[0][i] == domain) && (tags[1][i] == name)) {
			return tags[2][i];
		}
	}
	return "";
}

std::vector<std::vector<std::string>> SpatRasterCollection::getTags() {
	return tags;
}



/////////////////////////////////////////////////

SpatRasterStack SpatRasterStack::deepCopy() { return *this; }


SpatRasterStack::SpatRasterStack(SpatRaster r, std::string name, std::string longname, std::string unit, bool warn) { 
	push_back(r, name, longname, unit, warn); 
};


std::vector<double> SpatRasterStack::resolution() {
	if (ds.empty()) {
		return {NAN, NAN};
	} else {
		return ds[0].resolution();
	}
}
SpatExtent SpatRasterStack::getExtent() {
	if (ds.empty()) {
		return SpatExtent();
	} else {
		return ds[0].getExtent();
	}
}

std::vector<std::string> SpatRasterStack::get_names() {
	return names;
};
void SpatRasterStack::set_names(std::vector<std::string> nms) {
	if (nms.size() == ds.size()) {
		names = nms;
	}
}
std::vector<std::string> SpatRasterStack::get_longnames() {
	return long_names;
};
void SpatRasterStack::set_longnames(std::vector<std::string> nms) {
	if (nms.size() == ds.size()) {
		long_names = nms;
	}
}
std::vector<std::string> SpatRasterStack::get_units() {
	return units;
};
void SpatRasterStack::set_units(std::vector<std::string> u) {
	if (u.size() == ds.size()) {
		units = u;
	}
}

void SpatRasterStack::set_layernames(std::vector<std::string> nms, long id) {
	if (id < 0) {
		for (size_t i=0; i<ds.size(); i++) {
			if (ds[i].nlyr() != nms.size()) {
				setError("length of names does not match the number of layers");
			} else {
				ds[i].setNames(nms);
			}
		}
	} else {
		if (ds[id].nlyr() != nms.size()) {
			setError("length of names does not match the number of layers");
		} else {
			ds[id].setNames(nms);
		}
	}
}

std::vector<std::vector<std::string>> SpatRasterStack::get_layernames() {
	size_t nd = ds.size();
	std::vector<std::vector<std::string>> out(nd);
	for (size_t i = 0; i<nd; i++) {
		out[i] = ds[i].getNames();
	}		
	return out;
}



std::vector<std::string> SpatRasterStack::filenames() {
	size_t n =0;
	for (size_t i=0; i<ds.size(); i++) { 
		n += ds[i].nlyr();
	}
	std::vector<std::string> names;
	names.reserve(n);
	for (size_t i=0; i<ds.size(); i++) { 
		std::vector<std::string> n = ds[i].filenames();
		names.insert(names.end(), n.begin(), n.end());
	}
	return names;
};

//bool SpatRasterStack::readStart() {
//	for (auto& x : ds) { if (!x.readStart()) return false; }
//	return true;
//}

bool SpatRasterStack::readStart() {
	for (size_t i=0; i<ds.size(); i++) {
		if (!ds[i].readStart()) {
			for (size_t j=0; j<i; j++) ds[j].readStop();
			return false;
		}
	}
	return true;
}

bool SpatRasterStack::readStop() {
	for (auto& x : ds) { if (!x.readStop()) return false; }
	return true;
}

bool SpatRasterStack::readAll() {
  for (auto& x : ds) { if (!x.readAll()) return false; }
  return true;
}

size_t SpatRasterStack::nsds() {
	return ds.size();
}
size_t SpatRasterStack::nrow() {
	if (ds.empty()) {
		return 0;
	} else {
		return ds[0].nrow();
	}
}
size_t SpatRasterStack::ncol() {
	if (ds.empty()) {
		return 0;
	} else {
		return ds[0].ncol();
	}
}
std::vector<size_t> SpatRasterStack::nlyr() {
	std::vector<size_t> out;
	if (!ds.empty()) {
		out.reserve(ds.size());
		for (size_t i=0; i<ds.size(); i++) {
			out.push_back(ds[i].nlyr());
		}
	} 
	return out;
}

std::string SpatRasterStack::getSRS(std::string s) {
	if (ds.empty()) {
		return "";
	} else {
		return ds[0].getSRS(s);
	}
}

bool SpatRasterStack::push_back(SpatRaster r, std::string name, std::string longname, std::string unit, bool warn) { 
	if (!ds.empty()) {
		if (!r.compare_geom(ds[0], false, false, true, true, true, false, true)) {
//		if (!ds[0].compare_geom(r, false, false, true, true, false, false)) {
			if (warn) {
				addWarning(r.msg.getError() +" (" + name + ")");
				return true;
			} else {
				setError(r.msg.getError() +" (" + name + ")");
				return false;
			}
		}
	}
	ds.push_back(r);
	names.push_back(name);
	long_names.push_back(longname);
	units.push_back(unit);
	if (r.hasWarning()) {
		for (size_t i=0; i<r.msg.warnings.size(); i++) {
			addWarning(r.msg.warnings[i]);
		}
	}
	if (r.hasError()) {
		setError(r.msg.getError());
		return false;
	}
	return true;
};

size_t SpatRasterStack::size() { return ds.size(); }
bool SpatRasterStack::empty() { return ds.empty(); }
void SpatRasterStack::resize(size_t n) { 
	if (n < ds.size()) {
		ds.resize(n); 
		names.resize(n);
		long_names.resize(n);
		units.resize(n);
	}
}
void SpatRasterStack::erase(size_t i) { 
	if (i < ds.size()) {
		ds.erase(ds.begin()+i); 
		names.erase(names.begin()+i);
		long_names.erase(long_names.begin()+i);
		units.erase(units.begin()+i);
	}	
}


SpatRaster SpatRasterStack::getsds(size_t i) {
	if (i < ds.size()) {
		return(ds[i]); 
	} else {
		SpatRaster out;
		out.setError("invalid index");
		return out;
	}
}

SpatRasterStack SpatRasterStack::subset(std::vector<size_t> x) {
	SpatRasterStack out;
	for (size_t i=0; i<x.size(); i++) {
		size_t j = x[i];
		if (j < ds.size()) {
			out.push_back(ds[j], names[j], long_names[j], units[j], true);
		} 				
	} 
	return out;
}

SpatRasterStack SpatRasterStack::crop(SpatExtent e, std::string snap, bool expand, SpatOptions &opt) {
	SpatRasterStack out;
	std::vector<std::string> ff = opt.get_filenames();
	if (ff.size() != ds.size()) {
		opt.set_filenames({""});
		opt.ncopies *= ds.size();
	}
	for (size_t i=0; i<ds.size(); i++) {
		out.push_back(ds[i].crop(e, snap, expand, opt), names[i], long_names[i], units[i], true);
		if (hasError()) {
			return(out);
		}
	}
	return out;
}

void SpatRasterStack::replace(size_t i, SpatRaster x, bool setname) {
	if (i > (ds.size()-1)) {
		setError("invalid index");
		return;				
	}
	if (ds.empty()) {
		setError("cannot replace on empty stack");
		return;
	}
	if (!ds[0].compare_geom(x, false, false, true, true, false, false)) {
		setError("extent does not match");
		return;
	}

	ds[i] = x;
//  for clause for #1604
	if (setname) {
		names[i] = x.getNames()[0];
		long_names[i] = x.getLongSourceNames()[0];
		units[i] = x.getUnit()[0];
	}
}

SpatRaster SpatRasterStack::collapse() {
	SpatRaster out;

	if (!ds.empty()) {
		out = ds[0];
		for (size_t i=1; i<ds.size(); i++) {
			for (size_t j=0; j<ds[i].source.size(); j++) {
				out.source.push_back(ds[i].source[j]);
			}
		}
	} 
	out.user_tags = tags;
	return out;
}



bool SpatRasterStack::addTag(std::string name, std::string value, std::string domain) {
	lrtrim(name);
	lrtrim(value);
	if (value == "") {
		return removeTag(name, domain);
	} else if (name != "") {
		if (tags.size() == 0) {
			tags.resize(3);
		}
		for (size_t i =0; i<tags[0].size(); i++) {
			if ((tags[0][i] == domain) && (tags[1][i] == name)) {
				tags[2][i] = value;
				return true;
			}
		}
		tags[0].push_back(domain);
		tags[1].push_back(name);
		tags[2].push_back(value);
		return true;
	} 
	return false;
}


bool SpatRasterStack::removeTag(std::string name, std::string domain) {
	if (tags.size() == 0) return true;
	for (size_t i =0; i<tags[0].size(); i++) {
		if ((tags[0][i] == domain) && (tags[1][i] == name)) {
			tags[0].erase(tags[0].begin()+i);
			tags[1].erase(tags[1].begin()+i);
			tags[2].erase(tags[2].begin()+i);
			return true;
		}
	}
	return false;
}


std::string SpatRasterStack::getTag(std::string name, std::string domain) {
	if (tags.empty()) return "";
	for (size_t i =0; i<tags[0].size(); i++) {
		if ((tags[0][i] == domain) && (tags[1][i] == name)) {
			return tags[2][i];
		}
	}
	return "";
}

std::vector<std::vector<std::string>> SpatRasterStack::getTags() {
	return tags;
}


// ---- time of layers ----------------------------------------------------------

// Get and set the time of layers in different units, and methods that use the
// time stamps: tapp, fillTime, and mergeTime.
//
// Time is stored as the number of seconds since 1970-01-01 in the calendar of
// the raster (see spatTime.cpp). For a time zone other than UTC, "offset" has
// the number of seconds between local time and UTC (one number for each layer),
// because the time zone data are not available here. It is empty for UTC, and it
// is ignored if the calendar is not standard.


static const int64_t DAYSECS = 86400;

static inline int64_t floor_div(int64_t a, int64_t b) {
	int64_t q = a / b;
	if ((a % b != 0) && ((a < 0) != (b < 0))) q--;
	return q;
}

static std::string pad_number(int64_t x, int width) {
	char buf[32];
	std::snprintf(buf, sizeof(buf), "%0*lld", width, (long long)x);
	return std::string(buf);
}

static void add_offset(std::vector<int64_t> &x, const std::vector<double> &offset) {
	if (offset.empty()) return;
	for (size_t i=0; i<x.size(); i++) {
		double d = offset[i % offset.size()];
		if ((!is_na_time(x[i])) && std::isfinite(d)) x[i] += (int64_t) std::llround(d);
	}
}

// is it possible to get this type of time from what is stored?
static std::string cannot_extract(const std::string &format, const std::string &step) {
	bool ok = true;
	if (format == "seconds") {
		ok = step == "seconds";
	} else if (format == "days") {
		ok = (step == "seconds") || (step == "days");
	} else if (format == "yearmonths") {
		ok = (step != "months") && (step != "years");
	} else if (format == "years") {
		ok = step != "months";
	} else if (format == "months") {
		ok = step != "years";
	} else if (format != "raw") {
		return "not a valid time format: " + format;
	}
	if (ok) return "";
	if ((format == "months") || (format == "years")) {
		return "cannot extract " + format + " from " + step + "-time";
	}
	return "cannot extract " + format + " from this type of time data";
}


// seconds: seconds since 1970-01-01 in UTC and in the standard calendar
// days: days since 1970-01-01 in the standard calendar
// years: 2001; months: 1 to 12; yearmonths: 2001.5 is July 2001
// raw: the numbers as stored
// The default is the time step of the raster. Missing values are NAN
std::vector<double> SpatRaster::timeValues(std::string format, std::vector<double> offset) {

	std::vector<double> out(nlyr(), NAN);
	if (!hasTime()) return out;
	std::string step = getTimeStep();
	if (format.empty()) format = step.empty() ? "raw" : step;
	std::string msg = cannot_extract(format, step);
	if (!msg.empty()) {
		setError(msg);
		return out;
	}

	std::vector<int64_t> x = getTime();
	if (format == "raw") {
		for (size_t i=0; i<x.size(); i++) {
			if (!is_na_time(x[i])) out[i] = x[i];
		}
		return out;
	}

	std::string cal = getCalendar();
	if ((format == "seconds") || (format == "days")) {
		if (convert_calendar(x, cal, "")) {
			addWarning("some dates of the " + cal + " calendar do not exist in the standard calendar.\nThe last day of the month is used instead. See time(x, 'text') for the original dates");
		}
		if (format == "seconds") {
			for (size_t i=0; i<x.size(); i++) {
				if (!is_na_time(x[i])) out[i] = x[i];
			}
		} else {
			if (cal.empty()) add_offset(x, offset);
			for (size_t i=0; i<x.size(); i++) {
				if (!is_na_time(x[i])) out[i] = floor_div(x[i], DAYSECS);
			}
		}
		return out;
	}

	if (cal.empty()) add_offset(x, offset);
	for (size_t i=0; i<x.size(); i++) {
		if (is_na_time(x[i])) continue;
		std::vector<int> d = get_date(x[i], cal);
		if (format == "years") {
			out[i] = d[0];
		} else if (format == "months") {
			out[i] = d[1];
		} else {
			out[i] = d[0] + (d[1] - 1) / 12.0;
		}
	}
	return out;
}


// The exact dates (that may not exist in the standard calendar) as text.
// Missing values are empty strings
std::vector<std::string> SpatRaster::timeText(std::string step, std::vector<double> offset) {

	std::vector<std::string> out(nlyr());
	if (!hasTime()) return out;
	if (step.empty()) step = getTimeStep();
	std::vector<int64_t> x = getTime();
	std::string cal = getCalendar();
	if (cal.empty() && (step != "raw")) add_offset(x, offset);
	for (size_t i=0; i<x.size(); i++) {
		if (is_na_time(x[i])) continue;
		if (step == "raw" || step.empty()) {
			out[i] = std::to_string(x[i]);
			continue;
		}
		std::vector<int> d = get_date(x[i], cal);
		if (step == "months") {
			out[i] = pad_number(d[1], 2);
			continue;
		}
		out[i] = pad_number(d[0], 4);
		if (step == "years") continue;
		out[i] += "-" + pad_number(d[1], 2);
		if (step == "yearmonths") continue;
		out[i] += "-" + pad_number(d[2], 2);
		if (step == "seconds") {
			out[i] += " " + pad_number(d[3], 2) + ":" + pad_number(d[4], 2) + ":" + pad_number(d[5], 2);
		}
	}
	return out;
}


// Interpret values as time.
// type: "seconds" or "days" (since 1970-01-01), "yearmon" (2001.5 is July 2001) or
//   "number" (years, months, or yyyymm for yearmonths, depending on step)
// step: the time step to use. If it is empty, it is derived from type
// Returns false, with an error message, if that is not possible
static bool interpret_time(const std::vector<double> &value, const std::string &type, std::string &step,
			const std::vector<double> &offset, std::vector<int64_t> &out, std::string &msg) {

	size_t n = value.size();
	out.resize(n);

	// the middle of a month
	auto midmonth = [](double year, int month) {
		return (int64_t) get_time((long)std::floor(year), (unsigned)month, 15, 12, 0, 0);
	};

	if (type == "number") {
		if ((step == "years") || (step == "months") || (step == "yearmonths")) {
			for (size_t i=0; i<n; i++) {
				double y = 1970;
				double m = 6;
				if (step == "years") {
					y = value[i];
				} else {
					m = value[i];
					if (step == "months") {
						m = std::floor(m);
					} else {
						y = std::floor(value[i] / 100);
						m = y == 0 ? 0 : value[i] - y * 100;
					}
					if ((m < 1) || (m > 12) || (m != std::floor(m))) {
						msg = "months should be between 1 and 12";
						return false;
					}
				}
				out[i] = midmonth(y, (int)m);
			}
		} else {
			if (step.empty() || (step == "seconds")) step = "raw";
			for (size_t i=0; i<n; i++) out[i] = value[i];
		}
		return true;
	}

	std::vector<int64_t> local;
	if (type == "yearmon") {
		for (size_t i=0; i<n; i++) {
			double y = std::floor(value[i]);
			out[i] = midmonth(y, (int)std::round(12 * (value[i] - y) + 1));
		}
		local = out;
		if (step.empty() || (step == "seconds")) step = "yearmonths";
	} else {
		double m = type == "days" ? (double)DAYSECS : 1.0;
		for (size_t i=0; i<n; i++) out[i] = value[i] * m;
		local = out;
		add_offset(local, offset);
		if (step.empty() || (step == "seconds")) step = type;
	}

	if ((step == "years") || (step == "months") || (step == "yearmonths")) {
		for (size_t i=0; i<n; i++) {
			std::vector<int> d = get_date(local[i]);
			out[i] = midmonth(step == "months" ? 1970 : d[0], step == "years" ? 6 : d[1]);
		}
	}
	return true;
}


bool SpatRaster::setTimeValues(std::vector<double> value, std::string type, std::string step, std::string zone, std::string calendar, std::vector<double> offset) {

	if (value.size() != nlyr()) {
		setError("the number of time values does not match the number of layers");
		return false;
	}
	calendar = normalize_calendar(calendar);

	size_t nas = 0;
	for (double d : value) nas += std::isnan(d);
	if (nas > 0) {
		if (!calendar.empty()) {
			setError("NAs are not allowed in time values");
			return false;
		}
		if (nas < value.size()) {
			setError("NAs are not allowed in time values (unless they are all NA)");
			return false;
		}
		return setTime({}, "remove", "", "");
	}

	std::vector<int64_t> tm;
	std::string msg;
	if (!interpret_time(value, type, step, offset, tm, msg)) {
		setError(msg);
		return false;
	}

	if (!calendar.empty()) {
		if ((step == "raw") || (step == "months")) {
			setError("a calendar cannot be used with time step '" + step + "'");
			return false;
		}
		if ((step == "seconds") && (normalize_time_zone(zone) != "UTC")) {
			setError("the time zone must be UTC if a calendar is used");
			return false;
		}
		if (convert_calendar(tm, "", calendar)) {
			addWarning("some dates do not exist in the " + calendar + " calendar. The last day of the month is used instead");
		}
		zone = "UTC";
	}
	if (!setTime(tm, step, zone, calendar)) {
		setError("cannot set these values");
		return false;
	}
	return true;
}


static bool read_int(const std::string &s, size_t &pos, size_t minlen, size_t maxlen, int &x) {
	size_t start = pos;
	long v = 0;
	while ((pos < s.size()) && ((pos - start) < maxlen) && (s[pos] >= '0') && (s[pos] <= '9')) {
		v = v * 10 + (s[pos] - '0');
		pos++;
	}
	x = v;
	return (pos - start) >= minlen;
}

// "yyyy-mm-dd", "yyyy-mm-dd hh:mm", or "yyyy-mm-dd hh:mm:ss" (or with a T for the space)
static bool read_date(std::string s, std::vector<int> &d, bool &has_time) {
	size_t b = s.find_first_not_of(" \t\r\n");
	if (b == std::string::npos) return false;
	s = s.substr(b, s.find_last_not_of(" \t\r\n") - b + 1);
	d = std::vector<int>(6, 0);
	size_t pos = 0;
	bool negative = s[0] == '-';
	if (negative) pos++;
	if (!read_int(s, pos, 1, 9, d[0])) return false;
	if (negative) d[0] = -d[0];
	if ((pos >= s.size()) || (s[pos++] != '-')) return false;
	if (!read_int(s, pos, 1, 2, d[1])) return false;
	if ((pos >= s.size()) || (s[pos++] != '-')) return false;
	if (!read_int(s, pos, 1, 2, d[2])) return false;
	if (pos == s.size()) return true;
	has_time = true;
	if ((s[pos] != ' ') && (s[pos] != 'T')) return false;
	pos++;
	if (!read_int(s, pos, 1, 2, d[3])) return false;
	if ((pos >= s.size()) || (s[pos++] != ':')) return false;
	if (!read_int(s, pos, 2, 2, d[4])) return false;
	if (pos == s.size()) return true;
	if (s[pos++] != ':') return false;
	if (!read_int(s, pos, 2, 2, d[5])) return false;
	return pos == s.size();
}


bool SpatRaster::setTimeText(std::vector<std::string> value, std::string step, std::string calendar) {
	if (value.size() != nlyr()) {
		setError("the number of time values does not match the number of layers");
		return false;
	}
	std::vector<int> parts;
	parts.reserve(value.size() * 6);
	bool has_time = false;
	for (size_t i=0; i<value.size(); i++) {
		std::vector<int> d;
		if (!read_date(value[i], d, has_time)) {
			setError("text must be formatted as 'yyyy-mm-dd' or 'yyyy-mm-dd hh:mm:ss'");
			return false;
		}
		parts.insert(parts.end(), d.begin(), d.end());
	}
	std::vector<int64_t> tm = dates_to_time(parts, calendar);
	for (size_t i=0; i<tm.size(); i++) {
		if (is_na_time(tm[i])) {
			setError("'" + value[i] + "' is not a valid date in this calendar");
			return false;
		}
	}
	if (step.empty()) step = has_time ? "seconds" : "days";
	if (!setTime(tm, step, "UTC", calendar)) {
		setError("cannot set these values");
		return false;
	}
	return true;
}


// ISO 8601 week of the year, and the year that the week belongs to.
// d is the number of days since 1970-01-01 (a Thursday)
static void iso_week(int64_t d, int64_t &year, int64_t &week) {
	int64_t thursday = d - ((d + 3) - floor_div(d + 3, 7) * 7) + 3;
	year = get_date(thursday * DAYSECS)[0];
	week = (thursday - get_time(year, 1, 1, 0, 0, 0) / DAYSECS) / 7 + 1;
}


// A label for the time period of each layer. Layers with the same label are in
// the same period
std::vector<std::string> SpatRaster::timeIndex(std::string step, std::vector<double> offset) {

	std::vector<std::string> out;
	static const std::map<std::string, std::string> prefixes = {
		{"years", "y_"}, {"months", "m_"}, {"dekads", "dekad_"}, {"weeks", "week_"},
		{"days", "d_"}, {"doy", "doy_"}, {"yearmonths", "ym_"}, {"yeardekads", "yd_"},
		{"yearweeks", "yw_"}, {"7days", "d7_"}, {"10days", "d10_"}, {"15days", "d15_"}
	};
	auto it = prefixes.find(step);
	if (it == prefixes.end()) {
		setError("invalid time step. Use one of: years, months, dekads, weeks, days, doy, yearmonths, yeardekads, yearweeks, 7days, 10days, 15days");
		return out;
	}
	std::string prefix = it->second;
	if (!hasTime()) {
		setError("x has no time stamps");
		return out;
	}
	std::string cal = getCalendar();
	bool weeks = (step == "weeks") || (step == "yearweeks");
	if (weeks && (cal == "360_day")) {
		setError("'" + step + "' are not defined for the " + cal + " calendar. You can use '7days' instead");
		return out;
	}
	bool ymd = (step == "years") || (step == "months") || (step == "yearmonths");
	std::string msg = cannot_extract(ymd ? step : "days", getTimeStep());
	if (!msg.empty()) {
		setError(msg);
		return out;
	}

	std::vector<int64_t> x = getTime();
	for (int64_t d : x) {
		if (is_na_time(d)) {
			setError("NA in time values");
			return out;
		}
	}
	if (cal.empty()) add_offset(x, offset);

	out.reserve(x.size());
	for (size_t i=0; i<x.size(); i++) {
		std::string s;
		std::vector<int> d = get_date(x[i], cal);
		if (step == "years") {
			s = std::to_string(d[0]);
		} else if (step == "months") {
			s = std::to_string(d[1]);
		} else if (step == "yearmonths") {
			s = pad_number(d[0], 4) + pad_number(d[1], 2);
		} else if (step == "days") {
			s = pad_number(d[0], 4) + "-" + pad_number(d[1], 2) + "-" + pad_number(d[2], 2);
		} else if (weeks) {
			int64_t year, week;
			int64_t day = cal.empty() ? floor_div(x[i], DAYSECS) : (int64_t)get_time(d[0], d[1], d[2], 0, 0, 0) / DAYSECS;
			iso_week(day, year, week);
			s = pad_number(week, 2);
			if (step == "yearweeks") s = pad_number(year, 4) + s;
		} else {
			int64_t doy = floor_div(x[i] - get_time(d[0], 1, 1, 0, 0, 0, cal), DAYSECS); // zero-based
			if (step == "doy") {
				s = pad_number(doy + 1, 3);
			} else if (step == "7days") {
				s = std::to_string(doy / 7 + 1);
			} else if (step == "15days") {
				s = std::to_string(doy / 15 + 1);
			} else if (step == "yeardekads") {
				s = pad_number(d[0], 4) + pad_number(doy / 10 + 1, 2);
			} else { // dekads, 10days
				s = std::to_string(doy / 10 + 1);
			}
		}
		out.push_back(prefix + s);
	}
	return out;
}


// apply a function to the layers of each time period
SpatRaster SpatRaster::tapp(std::string step, std::string fun, bool narm, std::vector<double> offset, SpatOptions &opt) {

	std::vector<std::string> labels = timeIndex(step, offset);
	if (hasError()) {
		SpatRaster out = geometry(1);
		out.setError(getError());
		return out;
	}
	std::vector<int64_t> x = getTime();
	std::map<std::string, size_t> id;
	std::vector<size_t> ind;
	std::vector<std::string> nms;
	std::vector<int64_t> tm;
	for (size_t i=0; i<labels.size(); i++) {
		auto it = id.find(labels[i]);
		if (it == id.end()) {
			it = id.insert({labels[i], id.size() + 1}).first;
			nms.push_back(labels[i]);
			tm.push_back(x[i]);
		}
		ind.push_back(it->second);
	}
	std::string cal;
	if ((step == "years") || (step == "months") || (step == "yearmonths") || (step == "days")) {
		if (step != "months") cal = getCalendar();
	} else {
		tm.resize(0);
		step = "";
	}
	return apply(ind, fun, narm, nms, tm, step, getTimeZone(), cal, opt);
}


// Numbers in the unit of the time step, such that layers can be ordered and
// compared: seconds, days, months or years (or as stored).
static std::vector<int64_t> time_to_axis(const std::vector<int64_t> &x, const std::string &step, const std::string &cal) {
	std::vector<int64_t> out(x);
	for (int64_t &d : out) {
		if (is_na_time(d)) continue;
		if (step == "days") {
			d = floor_div(d, DAYSECS);
		} else if (step == "years") {
			d = get_date(d, cal)[0];
		} else if (step == "months") {
			d = get_date(d, cal)[1];
		} else if (step == "yearmonths") {
			std::vector<int> p = get_date(d, cal);
			d = (int64_t)p[0] * 12 + p[1] - 1;
		}
	}
	return out;
}

static int64_t axis_to_time(int64_t d, const std::string &step, const std::string &cal) {
	if (step == "days") return d * DAYSECS;
	if (step == "years") return get_time(d, 6, 15, 12, 0, 0, cal);
	if (step == "months") return get_time(1970, d, 15, 12, 0, 0, cal);
	if (step == "yearmonths") {
		int64_t year = floor_div(d, 12);
		return get_time(year, d - year * 12 + 1, 15, 12, 0, 0, cal);
	}
	return d;
}

static std::string check_axis(std::vector<int64_t> x) {
	std::sort(x.begin(), x.end());
	if ((!x.empty()) && is_na_time(x[0])) return "NA in time values";
	if (std::adjacent_find(x.begin(), x.end()) != x.end()) return "duplicate time values";
	return "";
}

static std::vector<size_t> time_order(const std::vector<int64_t> &x) {
	std::vector<size_t> p(x.size());
	std::iota(p.begin(), p.end(), 0);
	std::sort(p.begin(), p.end(), [&](size_t a, size_t b) { return x[a] < x[b]; });
	return p;
}


// Insert empty layers to get a constant time step
SpatRaster SpatRaster::fillTime(SpatOptions &opt) {

	SpatRaster out = geometry(1);
	if (!hasTime()) {
		out.setError("x has no time stamps");
		return out;
	}
	std::string step = getTimeStep();
	std::string cal = getCalendar();
	std::string zone = getTimeZone();
	std::vector<int64_t> tm = getTime();
	std::vector<int64_t> x = time_to_axis(tm, step, cal);
	std::string msg = check_axis(x);
	if (!msg.empty()) {
		out.setError(msg);
		return out;
	}

	std::vector<size_t> ord = time_order(x);
	bool sorted = std::is_sorted(ord.begin(), ord.end());

	// the largest step such that no layers are lost
	int64_t delta = 0;
	for (size_t i=1; i<ord.size(); i++) {
		int64_t a = x[ord[i]] - x[ord[i-1]];
		while (a != 0) {
			int64_t b = delta % a;
			delta = a;
			a = b;
		}
	}
	size_t n = 1;
	if (delta > 0) {
		int64_t nn = (x[ord.back()] - x[ord[0]]) / delta + 1;
		if (nn > 1000000) {
			out.setError("the time steps are too irregular. This would create " + std::to_string(nn) + " layers");
			return out;
		}
		n = nn;
	}

	SpatOptions xopt(opt);
	size_t nl = nlyr();
	bool fill = n > nl;
	std::vector<size_t> lyrs;
	std::vector<int64_t> newtime;
	lyrs.reserve(n);
	newtime.reserve(n);
	size_t j = 0;
	for (size_t i=0; i<n; i++) {
		int64_t d = x[ord[0]] + (int64_t)i * delta;
		if (x[ord[j]] == d) {
			lyrs.push_back(ord[j]);
			newtime.push_back(tm[ord[j]]);
			if (j < (nl-1)) j++;
		} else {
			lyrs.push_back(nl);
			newtime.push_back(axis_to_time(d, step, cal));
		}
	}
	if (fill) {
		SpatRaster r = geometry(1);
		if (hasValues()) {
			std::vector<double> na = {NAN};
			r = r.init(na, xopt);
			if (r.hasError()) return r;
		}
		SpatRaster y = deepCopy();
		y.source.insert(y.source.end(), r.source.begin(), r.source.end());
		out = y.subset(lyrs, xopt);
	} else {
		out = subset(lyrs, xopt);
	}
	if (out.hasError()) return out;
	if (!out.setTime(newtime, step, zone, cal)) {
		out.setError("cannot set time");
		return out;
	}
	if (!opt.get_filename().empty()) {
		out = out.writeRaster(opt);
	}
	if (!sorted) {
		out.addWarning("sorting layers");
	}
	return out;
}


// Match the time stamps of the SpatRasters. The first vector has the unique
// times (as stored). Then follows a vector for each SpatRaster with the
// (one-based) layer for each time, or zero if there is no such layer
std::vector<std::vector<double>> SpatRasterStack::matchTime(std::string &step, std::string &zone, std::string &cal) {

	std::vector<std::vector<double>> out;
	size_t n = ds.size();
	if (n == 0) {
		setError("empty SpatRasterDataset");
		return out;
	}
	bool samecal = true;
	step = ds[0].getTimeStep();
	zone = ds[0].getTimeZone();
	cal = ds[0].getCalendar();
	for (size_t i=0; i<n; i++) {
		if (!ds[i].hasTime()) {
			setError("NA in time values");
			return out;
		}
		if (i > 0) {
			std::string s = ds[i].getTimeStep();
			if (step != s) {
				step = unify_time_step(step, s);
				if (step.empty()) {
					setError("the SpatRasters have incompatible time steps");
					return out;
				}
			}
			zone = unify_time_zone(zone, ds[i].getTimeZone());
			samecal = samecal && (cal == ds[i].getCalendar());
		}
	}
	if (!samecal) {
		addWarning("the time data use different calendars and were converted to the standard calendar");
		cal = "";
	}

	std::map<int64_t, std::pair<int64_t, std::vector<size_t>>> tab;
	std::vector<bool> unsorted(n, false);
	for (size_t i=0; i<n; i++) {
		std::vector<int64_t> tm = samecal ? ds[i].getTime() : ds[i].getStandardTime();
		std::vector<int64_t> x = time_to_axis(tm, step, cal);
		std::string msg = check_axis(x);
		if (!msg.empty()) {
			setError(msg);
			return out;
		}
		unsorted[i] = !std::is_sorted(x.begin(), x.end());
		for (size_t j=0; j<x.size(); j++) {
			auto it = tab.find(x[j]);
			if (it == tab.end()) {
				it = tab.insert({x[j], {tm[j], std::vector<size_t>(n, 0)}}).first;
			}
			it->second.second[i] = j + 1;
		}
	}
	if (std::find(unsorted.begin(), unsorted.end(), true) != unsorted.end()) {
		std::string s;
		for (size_t i=0; i<n; i++) {
			if (unsorted[i]) s += (s.empty() ? "" : ", ") + std::to_string(i+1);
		}
		addWarning("sorting layers of SpatRaster: " + s);
	}

	out.resize(n + 1);
	for (auto const &p : tab) {
		out[0].push_back(p.second.first);
		for (size_t i=0; i<n; i++) out[i+1].push_back(p.second.second[i]);
	}
	return out;
}

std::vector<std::vector<double>> SpatRasterStack::timeTable() {
	std::string step, zone, cal;
	return matchTime(step, zone, cal);
}


// Set the unique times to a SpatRaster with a layer for each of them
SpatRaster SpatRasterStack::setMergedTime(SpatRaster x) {
	SpatRaster out = x.deepCopy();
	std::string step, zone, cal;
	std::vector<std::vector<double>> tab = matchTime(step, zone, cal);
	getWarnings(); // these were also given by timeTable
	if (hasError()) {
		out.setError(getError());
		return out;
	}
	std::vector<int64_t> tm(tab[0].begin(), tab[0].end());
	if (!out.setTime(tm, step, zone, cal)) {
		out.setError("cannot set time");
	}
	return out;
}


// A single time series. "fun" is used if there are multiple layers for a time
SpatRaster SpatRasterStack::mergeTime(std::string fun, bool narm, SpatOptions &opt) {

	SpatRaster out;
	std::string step, zone, cal;
	std::vector<std::vector<double>> tab = matchTime(step, zone, cal);
	if (hasError()) {
		out.setError(getError());
		return out;
	}
	if (!haveFun(fun)) {
		out.setError("unknown function argument");
		return out;
	}

	size_t n = ds.size();
	size_t nt = tab[0].size();
	SpatOptions xopt(opt);
	std::vector<SpatRasterSource> src;

	// runs of times that are available for the same SpatRasters
	size_t start = 0;
	while (start < nt) {
		size_t end = start + 1;
		for (; end < nt; end++) {
			bool same = true;
			for (size_t i=1; i<=n; i++) {
				if ((tab[i][end] > 0) != (tab[i][start] > 0)) {
					same = false;
					break;
				}
			}
			if (!same) break;
		}
		SpatRasterStack s;
		SpatRaster r;
		for (size_t i=0; i<n; i++) {
			if (tab[i+1][start] == 0) continue;
			std::vector<size_t> lyrs;
			for (size_t j=start; j<end; j++) lyrs.push_back(tab[i+1][j] - 1);
			r = ds[i].subset(lyrs, xopt);
			if (r.hasError()) return r;
			s.ds.push_back(r);
		}
		if (s.ds.size() > 1) {
			s.names.resize(s.ds.size());
			s.long_names.resize(s.ds.size());
			s.units.resize(s.ds.size());
			r = s.summary(fun, narm, xopt);
			if (r.hasError()) return r;
		}
		src.insert(src.end(), r.source.begin(), r.source.end());
		start = end;
	}

	out.source = src;
	std::vector<int64_t> tm(tab[0].begin(), tab[0].end());
	if (!out.setTime(tm, step, zone, cal)) {
		out.setError("cannot set time");
		return out;
	}
	if (!opt.get_filename().empty()) {
		out = out.writeRaster(opt);
	}
	for (std::string &w : getWarnings()) out.addWarning(w);
	return out;
}
