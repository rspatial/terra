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

#include "spatDataframe.h"
#include <vector>
#include <algorithm>
#include <string>
#include "NA.h"
#include "string_utils.h"
#include "sort.h"


SpatDataFrame::SpatDataFrame() {}

SpatDataFrame SpatDataFrame::skeleton() {
	SpatDataFrame out;
	out.names  = names;
	out.itype  = itype;
	out.iplace = iplace;
	out.dv = std::vector<std::vector<double>>(dv.size());
	out.iv = std::vector<std::vector<long>>(iv.size());
	out.sv = std::vector<std::vector<std::string>>(sv.size());
	out.bv = std::vector<std::vector<int8_t>>(bv.size());
	out.tv = std::vector<SpatTime_v>(tv.size());
	out.fv = std::vector<SpatFactor>(fv.size());
	for (size_t i=0; i<tv.size(); i++) {
		out.tv[i].step = tv[i].step;
		out.tv[i].zone = tv[i].zone;
	}
	for (size_t i=0; i<fv.size(); i++) {
		out.fv[i].labels = fv[i].labels;
		out.fv[i].ordered = fv[i].ordered;
	}
	return out;
}


std::vector<double> SpatDataFrame::getD(size_t i) {
	size_t j = iplace[i];
	return dv[j];
}

double SpatDataFrame::getDvalue(size_t i, size_t j) const {
	j = iplace[j];
	return dv[j][i];
}

std::vector<long> SpatDataFrame::getI(size_t i) {
	size_t j = iplace[i];
	return iv[j];
}


long SpatDataFrame::getIvalue(size_t i, size_t j) const {
	j = iplace[j];
	return iv[j][i];
}


std::vector<std::string> SpatDataFrame::getS(size_t i) {
	size_t j = iplace[i];
	return sv[j];
}

std::string SpatDataFrame::getSvalue(size_t i, size_t j) const {
	j = iplace[j];
	return sv[j][i];
}

std::vector<int8_t> SpatDataFrame::getB(size_t i) {
	size_t j = iplace[i];
	return bv[j];
}

int8_t SpatDataFrame::getBvalue(size_t i, size_t j) const {
	j = iplace[j];
	return bv[j][i];
}

SpatTime_v SpatDataFrame::getT(size_t i) {
	size_t j = iplace[i];
	return tv[j];
}

SpatTime_t SpatDataFrame::getTvalue(size_t i, size_t j) const {
	j = iplace[j];
	return tv[j].x[i];
}

SpatFactor SpatDataFrame::getF(size_t i) const {
	size_t j = iplace[i];
	return fv[j];
}

SpatFactor SpatDataFrame::getFvalue(size_t i, size_t j) {
	j = iplace[j];
	return fv[j].subset({i});
}

SpatDataFrame SpatDataFrame::subset_rows(size_t i) {
	std::vector<size_t> r = { i };
	return subset_rows(r);
}


SpatDataFrame SpatDataFrame::subset_rows(std::vector<size_t> range) {

	SpatDataFrame out;
	size_t n = nrow();
	std::vector<size_t> r;
	r.reserve(range.size());
	for (size_t i=0; i<range.size(); i++) {
		if ((range[i] >= 0) && (range[i] < n)) {
			r.push_back(range[i]);
		}
	}

	out.names = names;
	out.itype = itype;
	out.iplace = iplace;

	out.dv.resize(dv.size());
	out.iv.resize(iv.size());
	out.sv.resize(sv.size());
	out.bv.resize(bv.size());
	out.tv.resize(tv.size());
	out.fv.resize(fv.size());
	out.reserve(r.size());

	for (size_t i=0; i < r.size(); i++) {
		for (size_t j=0; j < dv.size(); j++) {
			out.dv[j].push_back(dv[j][r[i]]);
		}
		for (size_t j=0; j < iv.size(); j++) {
			out.iv[j].push_back(iv[j][r[i]]);
		}
		for (size_t j=0; j < sv.size(); j++) {
			out.sv[j].push_back(sv[j][r[i]]);
		}
		for (size_t j=0; j < bv.size(); j++) {
			out.bv[j].push_back(bv[j][r[i]]);
		}
		for (size_t j=0; j < fv.size(); j++) {
			out.fv[j].v.push_back(fv[j].v[r[i]]);
		}
		for (size_t j=0; j < tv.size(); j++) {
			out.tv[j].x.push_back(tv[j].x[r[i]]);
		}
	}
	for (size_t j=0; j < fv.size(); j++) {
		out.fv[j].labels = fv[j].labels;
		out.fv[j].ordered = fv[j].ordered;
	}
	for (size_t j=0; j < tv.size(); j++) {
		out.tv[j].step = tv[j].step;
		out.tv[j].zone = tv[j].zone;
	}

	return out;
}


SpatDataFrame SpatDataFrame::subset_rows(std::vector<long> range) {
	std::vector<size_t> r(range.begin(), range.end());
	return subset_rows(r);
}


SpatDataFrame SpatDataFrame::subset_cols(size_t i) {
	std::vector<size_t> c = { i };
	return subset_cols(c);
}

SpatDataFrame SpatDataFrame::subset_cols(std::vector<size_t> range) {
	SpatDataFrame out;
	size_t dcnt=0;
	size_t icnt=0;
	size_t scnt=0;
	size_t bcnt=0;
	size_t tcnt=0;
	size_t fcnt=0;
	for (size_t i=0; i < range.size(); i++) {
		if (range[i] < 0 || range[i] >= ncol()) {
			out.setError("invalid column");
			return out;
		}
		size_t j = range[i];
		size_t p = iplace[j];
		out.names.push_back(names[j]);
		if (itype[j] == 0) {
			out.dv.push_back(dv[p]);
			out.iplace.push_back(dcnt);
			out.itype.push_back(0);
			dcnt++;
		} else if (itype[j] == 1) {
			out.iv.push_back(iv[p]);
			out.iplace.push_back(icnt);
			out.itype.push_back(1);
			icnt++;
		} else if (itype[j] == 2) {
			out.sv.push_back(sv[p]);
			out.iplace.push_back(scnt);
			out.itype.push_back(2);
			scnt++;
		} else if (itype[j] == 3) {
			out.bv.push_back(bv[p]);
			out.iplace.push_back(bcnt);
			out.itype.push_back(3);
			bcnt++;
		} else if (itype[j] == 4) {
			out.tv.push_back(tv[p]);
			out.iplace.push_back(tcnt);
			out.itype.push_back(4);
			tcnt++;
		} else { //if (itype[j] == 5) {
			out.fv.push_back(fv[p]);
			out.iplace.push_back(fcnt);
			out.itype.push_back(5);
			fcnt++;
		}
	}
	return out;
}


size_t SpatDataFrame::ncol() const {
	return itype.size();
}


size_t SpatDataFrame::nrow() const {
	size_t n;
	if (itype.empty()) {
		n = 0;
	} else {
		if (itype[0] == 0) {
			n = dv[0].size();
		} else if (itype[0] == 1) {
			n = iv[0].size();
		} else if (itype[0] == 2) {
			n = sv[0].size();
		} else if (itype[0] == 3) {
			n = bv[0].size();
		} else if (itype[0] == 4) {
			n = tv[0].size();
		} else { //if (itype[0] == 5) {
			n = fv[0].size();
		}
	}
	return n;
}




void SpatDataFrame::add_row() {
	for (size_t i=0; i < dv.size(); i++) {
		dv[i].push_back(NAN);
	}
	for (size_t i=0; i < iv.size(); i++) {
		iv[i].push_back(NAL);
	}
	for (size_t i=0; i < sv.size(); i++) {
		sv[i].push_back(NAS);
	}
	for (size_t i=0; i < bv.size(); i++) {
		bv[i].push_back(2);
	}
	for (size_t i=0; i < tv.size(); i++) {
		tv[i].push_back(NAT);
	}
	for (size_t i=0; i < fv.size(); i++) {
		fv[i].push_back(0);
	}
}


void SpatDataFrame::add_rows(size_t n) {
	size_t s = nrow() + n;
	for (size_t i=0; i < dv.size(); i++) {
		dv[i].resize(s, NAN);
	}
	long longNA = NA<long>::value;
	for (size_t i=0; i < iv.size(); i++) {
		iv[i].resize(s, longNA);
	}
	for (size_t i=0; i < sv.size(); i++) {
		sv[i].resize(s, NAS);
	}
	for (size_t i=0; i < bv.size(); i++) {
		bv[i].resize(s, 2);
	}
	SpatTime_t timeNA = NA<SpatTime_t>::value;
	for (size_t i=0; i < tv.size(); i++) {
		tv[i].resize(s, timeNA);
	}
	for (size_t i=0; i < fv.size(); i++) {
		fv[i].resize(s, 0);
	}
}


void SpatDataFrame::reserve(size_t n) {
	for (size_t i=0; i<dv.size(); i++) {
		dv[i].reserve(n);
	}
	for (size_t i=0; i<iv.size(); i++) {
		iv[i].reserve(n);
	}
	for (size_t i=0; i<sv.size(); i++) {
		sv[i].reserve(n);
	}
	for (size_t i=0; i<bv.size(); i++) {
		bv[i].reserve(n);
	}
	for (size_t i=0; i<tv.size(); i++) {
		tv[i].reserve(n);
	}
	for (size_t i=0; i<fv.size(); i++) {
		fv[i].reserve(n);
	}
}

void SpatDataFrame::resize_rows(size_t n) {
	for (size_t i=0; i<dv.size(); i++) {
		dv[i].resize(n, NAN);
	}
	long longNA = NA<long>::value;
	for (size_t i=0; i<iv.size(); i++) {
		iv[i].resize(n, longNA);
	}
	for (size_t i=0; i<sv.size(); i++) {
		sv[i].resize(n, NAS);
	}
	for (size_t i=0; i<bv.size(); i++) {
		bv[i].resize(n, 2);
	}
	SpatTime_t timeNA = NA<SpatTime_t>::value;
	for (size_t i=0; i<tv.size(); i++) {
		tv[i].resize(n, timeNA);
	}
	for (size_t i=0; i<fv.size(); i++) {
		fv[i].resize(n, 0);
	}
}

void SpatDataFrame::remove_rows(std::vector<size_t> r) {
	if (r.empty()) return;
	//sort(r.begin(), r.end(), std::greater<size_t>());
	sort(r.begin(), r.end());
	r.erase(std::unique(r.begin(), r.end()), r.end());
	std::reverse(r.begin(), r.end());

	for (size_t j=0; j<r.size(); j++) {
		for (size_t i=0; i<dv.size(); i++) {
			dv[i].erase(dv[i].begin() + r[j]);
		}
		for (size_t i=0; i<iv.size(); i++) {
			iv[i].erase(iv[i].begin() +r[j]);
		}
		for (size_t i=0; i<sv.size(); i++) {
			sv[i].erase(sv[i].begin() +r[j]);
		}
		for (size_t i=0; i<bv.size(); i++) {
			bv[i].erase(bv[i].begin() +r[j]);
		}
		for (size_t i=0; i<tv.size(); i++) {
			tv[i].x.erase(tv[i].x.begin() +r[j]);
		}
		for (size_t i=0; i<fv.size(); i++) {
			fv[i].v.erase(fv[i].v.begin() +r[j]);
		}
	}
}



void SpatDataFrame::resize_cols(size_t n) {
	if (n < ncol()) {
		itype.resize(n);
		iplace.resize(n);
	} else {
		setError("you can only resize to fewer columns");
	}
}


bool SpatDataFrame::remove_column(int i) {

	if ((i < 0) || ((size_t)i >= ncol())) {
		return false;
	}
	size_t dtype = itype[i];
	size_t place = iplace[i];

	size_t ii = i;
	if (ii < (iplace.size()-1)) {
		for (size_t j=i+1; j<iplace.size(); j++) {
			if (itype[j] == dtype) {
				iplace[j]--;
			}
		}
	}

	names.erase(names.begin()+i);
	itype.erase(itype.begin()+i);
	iplace.erase(iplace.begin()+i);
	if (dtype == 0) {
		dv.erase(dv.begin()+place);
	} else if (dtype == 1) {
		iv.erase(iv.begin()+place);
	} else if (dtype == 2) {
		sv.erase(sv.begin()+place);
	} else if (dtype == 3) {
		bv.erase(bv.begin()+place);
	} else if (dtype == 4) {
		tv.erase(tv.begin()+place);
	} else {
		fv.erase(fv.begin()+place);
	}
	return true;
}

bool SpatDataFrame::remove_column(std::string field) {
	int i = where_in_vector(field, names, false);
	return remove_column(i);
}


bool SpatDataFrame::add_column(std::vector<double> x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(dv.size());
	itype.push_back(0);
	names.push_back(name);
	dv.push_back(x);
	return true;
}



bool SpatDataFrame::add_column(std::vector<long> x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(iv.size());
	itype.push_back(1);
	names.push_back(name);
	iv.push_back(x);
	return true;
}

bool SpatDataFrame::add_column(std::vector<int> x, std::string name) {
	std::vector<long> v(x.begin(), x.end());
	return add_column(v, name);
}


bool SpatDataFrame::add_column(std::vector<std::string> x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(sv.size());
	itype.push_back(2);
	names.push_back(name);
	sv.push_back(x);
	return true;
}

bool SpatDataFrame::add_column(std::vector<int8_t> x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(bv.size());
	itype.push_back(3);
	names.push_back(name);
	bv.push_back(x);
	return true;
}


bool SpatDataFrame::add_column_bool(std::vector<int> x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(bv.size());
	itype.push_back(3);
	names.push_back(name);
	std::vector<int8_t> b;
	b.reserve(x.size());
	for (size_t i=0; i<x.size(); i++){
		if ((x[i] == 0)|| (x[i]==1)) {
			b.push_back(x[i]);
		} else {
			b.push_back(2);
		}
	}
	bv.push_back(b);
	return true;
}

bool SpatDataFrame::add_column_bool(std::vector<bool> x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(bv.size());
	itype.push_back(3);
	names.push_back(name);
	std::vector<int8_t> b;
	b.reserve(x.size());
	for (size_t i=0; i<x.size(); i++){
		b.push_back(x[i]);
	}
	bv.push_back(b);
	return true;
}

bool SpatDataFrame::add_column_time(std::vector<SpatTime_t> x, std::string name, std::string step="seconds", std::string zone="") {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(tv.size());
	itype.push_back(4);
	names.push_back(name);
	SpatTime_v v;
	v.x = x;
	v.zone=zone;
	v.step=step;
	tv.push_back(v);
	return true;
}


bool SpatDataFrame::add_column(SpatTime_v x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(tv.size());
	itype.push_back(4);
	names.push_back(name);
	tv.push_back(x);
	return true;
}

bool SpatDataFrame::add_column(SpatFactor x, std::string name) {
	size_t nr = nrow();
	if ((nr != 0) & (nr != x.size())) return false;
	iplace.push_back(fv.size());
	itype.push_back(5);
	names.push_back(name);
	fv.push_back(x);
	return true;
}


void SpatDataFrame::add_column(unsigned dtype, std::string name) {
	size_t nr = nrow();
	if (dtype == 0) {
		std::vector<double> dins(nr, NAN);
		iplace.push_back(dv.size());
		dv.push_back(dins);
	} else if (dtype == 1) {
		long longNA = NA<long>::value;
		std::vector<long> iins(nr, longNA);
		iplace.push_back(iv.size());
		iv.push_back(iins);
	} else if (dtype == 2) {
		std::vector<std::string> sins(nr, NAS);
		iplace.push_back(sv.size());
		sv.push_back(sins);
	} else if (dtype == 3) {
		std::vector<int8_t> bins(nr, 2);
		iplace.push_back(bv.size());
		bv.push_back(bins);
	} else if (dtype == 4) {
		SpatTime_t timeNA = NA<SpatTime_t>::value;
		SpatTime_v tins;
		tins.resize(nr, timeNA);
		iplace.push_back(tv.size());
		tv.push_back(tins);
	} else {
		SpatFactor fins(nr, 0);
		iplace.push_back(fv.size());
		fv.push_back(fins);
	}
	itype.push_back(dtype);
	names.push_back(name);
}

bool SpatDataFrame::cbind(SpatDataFrame &x) {
	size_t nc = x.ncol();
	std::vector<std::string> nms = x.names;
	for (size_t i=0; i<nc; i++) {
		if (x.itype[i] == 0) {
			std::vector<double> d = x.getD(i);
			if (!add_column(d, nms[i])) return false;
		} else if (x.itype[i] == 1) {
			std::vector<long> d = x.getI(i);
			if (!add_column(d, nms[i])) return false;
		} else if (x.itype[i] == 2) {
			std::vector<std::string> d = x.getS(i);
			if (!add_column(d, nms[i])) return false;
		} else if (x.itype[i] == 3) {
			std::vector<int8_t> d = x.getB(i);
			if (!add_column(d, nms[i])) return false;
		} else if (x.itype[i] == 4) {
			SpatTime_v d = x.getT(i);
			if (!add_column(d, nms[i])) return false;
		} else {
			SpatFactor d = x.getF(i);
			if (!add_column(d, nms[i])) return false;
		}
	}
	return true;
}


// append the values of a factor. The levels do not need to be the same
static void append_factor(SpatFactor &f, const SpatFactor &x) {
	if (f.labels == x.labels) {
		f.ordered = f.ordered && x.ordered;
		f.v.insert(f.v.end(), x.v.begin(), x.v.end());
		return;
	}
	if (f.labels.empty()) {
		f.ordered = x.ordered;
	} else if (!x.labels.empty()) {
		f.ordered = false;
	}
	// zero is NA
	std::vector<size_t> id(x.labels.size()+1, 0);
	for (size_t i=0; i<x.labels.size(); i++) {
		size_t j = std::find(f.labels.begin(), f.labels.end(), x.labels[i]) - f.labels.begin();
		if (j == f.labels.size()) {
			f.labels.push_back(x.labels[i]);
		}
		id[i+1] = j + 1;
	}
	f.v.reserve(f.v.size() + x.v.size());
	for (size_t i=0; i<x.v.size(); i++) {
		f.v.push_back(x.v[i] < id.size() ? id[x.v[i]] : 0);
	}
}


// change the type of a column to 0 (double), 1 (long), or 2 (string)
void SpatDataFrame::set_type(size_t i, size_t type) {
	if ((i >= ncol()) || (itype[i] == type)) return;
	std::vector<double> d;
	std::vector<long> l;
	std::vector<std::string> s;
	if (type == 0) {
		d = as_double(i);
	} else if (type == 1) {
		l = as_long(i);
	} else if (type == 2) {
		if (itype[i] == 0) {
			const std::vector<double> &v = dv[iplace[i]];
			s.reserve(v.size());
			for (size_t j=0; j<v.size(); j++) {
				if (std::isnan(v[j])) {
					s.push_back(NAS);
				} else {
					char buffer[40];
					snprintf(buffer, sizeof(buffer), "%.15g", v[j]);
					s.push_back(buffer);
				}
			}
		} else {
			s = as_string(i);
		}
	} else {
		return;
	}
	if (hasError()) return;

	size_t oldtype = itype[i];
	size_t place = iplace[i];
	if (oldtype == 0) {
		dv.erase(dv.begin()+place);
	} else if (oldtype == 1) {
		iv.erase(iv.begin()+place);
	} else if (oldtype == 2) {
		sv.erase(sv.begin()+place);
	} else if (oldtype == 3) {
		bv.erase(bv.begin()+place);
	} else if (oldtype == 4) {
		tv.erase(tv.begin()+place);
	} else {
		fv.erase(fv.begin()+place);
	}
	// keep the order of the data the same as that of the columns (see remove_column)
	size_t newplace = 0;
	for (size_t j=0; j<ncol(); j++) {
		if (j == i) continue;
		if ((itype[j] == oldtype) && (iplace[j] > place)) {
			iplace[j]--;
		} else if (itype[j] == type) {
			if (j < i) {
				newplace++;
			} else {
				iplace[j]++;
			}
		}
	}
	itype[i] = type;
	iplace[i] = newplace;
	if (type == 0) {
		dv.insert(dv.begin()+newplace, d);
	} else if (type == 1) {
		iv.insert(iv.begin()+newplace, l);
	} else {
		sv.insert(sv.begin()+newplace, s);
	}
}


bool SpatDataFrame::rbind(SpatDataFrame &y) {

	size_t nr1 = nrow();
	size_t nr2 = y.nrow();

	// a and b are the columns in this and in x, and must have the same type
	auto append = [&](SpatDataFrame &x, size_t a, size_t b) {
		size_t i = iplace[a];
		size_t j = x.iplace[b];
		if (itype[a] == 0) {
			dv[i].insert(dv[i].end(), x.dv[j].begin(), x.dv[j].end());
		} else if (itype[a] == 1) {
			iv[i].insert(iv[i].end(), x.iv[j].begin(), x.iv[j].end());
		} else if (itype[a] == 2) {
			sv[i].insert(sv[i].end(), x.sv[j].begin(), x.sv[j].end());
		} else if (itype[a] == 3) {
			bv[i].insert(bv[i].end(), x.bv[j].begin(), x.bv[j].end());
		} else if (itype[a] == 4) {
			tv[i].x.insert(tv[i].x.end(), x.tv[j].x.begin(), x.tv[j].x.end());
		} else {
			append_factor(fv[i], x.fv[j]);
		}
	};

	// the simplest case; no issue with duplicate names 
	if ((names == y.names) && (itype == y.itype)) {
		for (size_t i=0; i<ncol(); i++) {
			append(y, i, i);
		}
		resize_rows(nr1 + nr2);
		return true;
	}

	// the column types and names of "y" may need to change
	SpatDataFrame x = y;
	std::vector<std::string> nms = names;
	std::vector<std::string> xnms = x.names;
	make_unique_names(nms);
	set_names(nms);
	make_unique_names(xnms);
	x.set_names(xnms);
	nms = names;
	xnms = x.names;

	// first make sure that all columns exist and have a matching type
	std::vector<size_t> cols(x.ncol());
	for (size_t i=0; i<x.ncol(); i++) {
		int j = where_in_vector(xnms[i], nms, false);
		if (j < 0) { // a new column
			add_column(x.itype[i], xnms[i]);
			cols[i] = ncol() - 1;
			if (x.itype[i] == 4) {
				tv.back().step = x.tv[x.iplace[i]].step;
				tv.back().zone = x.tv[x.iplace[i]].zone;
			}
			continue;
		}
		cols[i] = j;
		size_t t1 = itype[j];
		size_t t2 = x.itype[i];
		if (t1 == t2) continue;
		// find a type that can represent both variables
		size_t type;
		if ((t1 == 2) || (t2 == 2) || (t1 == 5) || (t2 == 5)) {
			type = 2;
		} else if ((t1 == 0) || (t2 == 0) || (t1 == 4) || (t2 == 4)) {
			type = 0;
		} else {
			type = 1;
		}
		set_type(j, type);
		x.set_type(i, type);
		if (hasError() || x.hasError()) return false;
	}

	for (size_t i=0; i<x.ncol(); i++) {
		append(x, cols[i], i);
	}

	resize_rows(nr1 + nr2);
	return true;
}


std::vector<std::string> SpatDataFrame::get_names() {
	return names;
}


void SpatDataFrame::set_names(std::vector<std::string> nms){
	if (ncol() == nms.size()) {
        make_valid_names(nms);
        make_unique_names(nms);
		names = nms;
	} else {
		setError("number of names is not correct");
	}
}


std::vector<std::string> SpatDataFrame::get_datatypes() {
	std::vector<std::string> types = {"double", "long", "string", "bool", "time", "factor"};
	std::vector<std::string> stype(itype.size());
	for (size_t i=0; i<itype.size(); i++) {
		stype[i] = types[itype[i]];
	}
	return stype;
}


std::string SpatDataFrame::get_datatype(std::string field) {
	int i = where_in_vector(field, get_names(), false);
	if (i < 0) return "";
	i = itype[i];
	std::vector<std::string> types = {"double", "long", "string", "bool", "time", "factor"};
	return types[i];
}

std::string SpatDataFrame::get_datatype(int field) {
	if ((field < 0) || (field > (int)(ncol()-1))) return "";
	std::vector<std::string> types = {"double", "long", "string", "bool", "time", "factor"};
	return types[itype[field]];
}

bool SpatDataFrame::field_exists(std::string field) {
	return is_in_vector(field, get_names());
}


int SpatDataFrame::get_fieldindex(std::string field) {
	return where_in_vector(field, get_names(), false);
}


SpatDataFrame SpatDataFrame::unique_col(int col) {
	SpatDataFrame out = subset_cols(col);

	if (out.hasError()) return out;
	if (out.itype[0] == 0) {
		size_t sz = nrow();
		out.dv[0].erase(std::remove_if(out.dv[0].begin(), out.dv[0].end(),
            [](const double& value) { return std::isnan(value); }), out.dv[0].end());
		bool hasNAN = sz > out.dv[0].size();
		std::sort(out.dv[0].begin(), out.dv[0].end());
		out.dv[0].erase(std::unique(out.dv[0].begin(), out.dv[0].end()), out.dv[0].end());
		if (hasNAN) out.dv[0].push_back(NAN);

	} else if (out.itype[0] == 1) {
		std::sort(out.iv[0].begin(), out.iv[0].end());
		out.iv[0].erase(std::unique(out.iv[0].begin(), out.iv[0].end()), out.iv[0].end());
	} else if (out.itype[0] == 2) {
		std::sort(out.sv[0].begin(), out.sv[0].end());
		out.sv[0].erase(std::unique(out.sv[0].begin(), out.sv[0].end()), out.sv[0].end());
	} else if (out.itype[0] == 3) {
		std::sort(out.bv[0].begin(), out.bv[0].end());
		out.bv[0].erase(std::unique(out.bv[0].begin(), out.bv[0].end()), out.bv[0].end());
	} else if (out.itype[0] == 4) {
		std::sort(out.tv[0].x.begin(), out.tv[0].x.end());
		out.tv[0].x.erase(std::unique(out.tv[0].x.begin(), out.tv[0].x.end()), out.tv[0].x.end());
	} else { //if (out.itype[0] == 4) {
		std::sort(out.fv[0].v.begin(), out.fv[0].v.end());
		out.fv[0].v.erase(std::unique(out.fv[0].v.begin(), out.fv[0].v.end()), out.fv[0].v.end());
	}
	return out;
}


// u has the sorted unique values of v
template <typename T>
static void sorted_index(const std::vector<T> &v, const std::vector<T> &u, std::vector<int> &idx) {
	for (size_t i=0; i<v.size(); i++) {
		auto it = std::lower_bound(u.begin(), u.end(), v[i]);
		if ((it != u.end()) && (*it == v[i])) {
			idx[i] = it - u.begin();
		}
	}
}

// for each row, the row in x (the sorted unique values of the column) 
std::vector<int> SpatDataFrame::getIndex(int col, SpatDataFrame &x) {
	size_t nd = nrow();
	x = unique_col(col);
	std::vector<int> idx(nd, -1);
	size_t ccol = iplace[col];
	if (x.itype[0] == 0) {
		// if there are NaNs, there is one at the end
		std::vector<double> u = x.dv[0];
		int nan_id = -1;
		if ((!u.empty()) && std::isnan(u.back())) {
			u.pop_back();
			nan_id = u.size();
		}
		for (size_t i=0; i<nd; i++) {
			double v = dv[ccol][i];
			if (std::isnan(v)) {
				idx[i] = nan_id;
			} else {
				idx[i] = std::lower_bound(u.begin(), u.end(), v) - u.begin();
			}
		}
	} else if (x.itype[0] == 1) {
		sorted_index(iv[ccol], x.iv[0], idx);
	} else if (x.itype[0] == 2) {
		sorted_index(sv[ccol], x.sv[0], idx);
	} else if (x.itype[0] == 3) {
		sorted_index(bv[ccol], x.bv[0], idx);
	} else if (x.itype[0] == 4) {
		sorted_index(tv[ccol].x, x.tv[0].x, idx);
	} else { //if (x.itype[0] == 5) {
		sorted_index(fv[ccol].v, x.fv[0].v, idx);
	}
	return idx;
}


std::vector<double> SpatDataFrame::as_double(size_t v) {
	std::vector<double> out;
	if (v >= ncol()) {
		setError("attempting to read a column that does not exist");
		return out;
	}
	if (itype[v] == 2) {
		setError("as_double not available for string");
		return out;
	}
	size_t j = iplace[v];
	size_t n = nrow();
	if (itype[v] == 0) return dv[j];

	out.reserve(n);
	if (itype[v]==1) {
		long longNA = NA<long>::value;
		for (size_t i=0; i<n; i++){
			if (iv[j][i] == longNA) {
				out.push_back(NAN);
			} else {
				out.push_back((double)iv[j][i]);
			}
		}
	} else if (itype[v]==3) {
		for (size_t i=0; i<n; i++){
			if (bv[j][i] > 1) {
				out.push_back(NAN);
			} else {
				out.push_back((double)bv[j][i]);
			}
		}
	} else if (itype[v]==4) {
		SpatTime_t timeNA = NA<SpatTime_t>::value;
		for (size_t i=0; i<n; i++){
			if (tv[j].x[i] == timeNA) {
				out.push_back(NAN);
			} else {
				out.push_back((double)tv[j].x[i]);
			}
		}
	} else if (itype[v]==5) {
		for (size_t i=0; i<n; i++){
			if (fv[j].v[i] == 0) {
				out.push_back(NAN);
			} else {
				out.push_back((double)fv[j].v[i]);
			}
		}
	}
	return out;
}


std::vector<long> SpatDataFrame::as_long(size_t v) {
	std::vector<long> out;
	if (v >= ncol()) {
		setError("attempting to read a column that does not exist");
		return out;
	}
	if (itype[v] == 2) {
		setError("as_long not available for string");
		return out;
	}
	size_t j = iplace[v];
	if (itype[v] == 1) return iv[j];
//	if (itype[v] == 0) {
	out.reserve(nrow());
	long longNA = NA<long>::value;
	if (itype[v] == 0) {
		for (size_t i=0; i<nrow(); i++){
			if (std::isnan(dv[j][i])) {
				out.push_back(longNA);
			} else {
				out.push_back( (long)dv[j][i] );
			}
		}
	} else if (itype[v]==3) {
		for (size_t i=0; i<nrow(); i++){
			if (bv[j][i] > 1) {
				out.push_back(longNA);
			} else {
				out.push_back((long) bv[j][i]);
			}
		}
	} else if (itype[v]==4) {
		SpatTime_t timeNA = NA<SpatTime_t>::value;
		for (size_t i=0; i<nrow(); i++){
			if (tv[j].x[i] == timeNA) {
				out.push_back(longNA);
			} else {
				out.push_back((long) tv[j].x[i]);
			}
		}
	} else if (itype[v] == 5) {
		for (size_t i=0; i<nrow(); i++){
			if (fv[j].v[i] == 0) {
				out.push_back(longNA);
			} else {
				out.push_back( (long)fv[j].v[i] );
			}
		}
	}
	return out;
}


std::vector<std::string> SpatDataFrame::as_string(size_t v) {
	std::vector<std::string> out;
	if (v >= ncol()) {
		setError("attempting to read a column that does not exist");
		return out;
	}
	std::string dt = get_datatype(v);
	size_t j = iplace[v];

	if (dt == "string") return sv[j];
	out.reserve(nrow());
	if (dt == "double") {
		for (size_t i=0; i<nrow(); i++) {
			out.push_back(std::isnan(dv[j][i]) ? NAS : double_to_string(dv[j][i]));
		}
	} else if (dt == "long") {
		long longNA = NA<long>::value;
		for (size_t i=0; i<nrow(); i++) {
			out.push_back(iv[j][i] == longNA ? NAS : std::to_string(iv[j][i]));
		}
	} else if (dt == "bool") {
		for (size_t i=0; i<nrow(); i++) {
			out.push_back(bv[j][i] == 1 ? "TRUE" : (bv[j][i] == 0 ? "FALSE" : NAS));
		}
	} else if (dt == "time") {
		SpatTime_t timeNA = NA<SpatTime_t>::value;
		bool days = tv[j].step == "days";
		for (size_t i=0; i<nrow(); i++) {
			if (tv[j].x[i] == timeNA) {
				out.push_back(NAS);
			} else {
				std::vector<int> d = get_date(tv[j].x[i]);
				char buffer[80];
				if (days) {
					snprintf(buffer, sizeof(buffer), "%04d-%02d-%02d", d[0], d[1], d[2]);
				} else {
					snprintf(buffer, sizeof(buffer), "%04d-%02d-%02d %02d:%02d:%02d", d[0], d[1], d[2], d[3], d[4], d[5]);
				}
				out.push_back(buffer);
			}
		}
	} else if (dt == "factor") {
		out = fv[j].getLabels();
		for (size_t i=0; i<out.size(); i++) {
			if (fv[j].v[i] == 0) out[i] = NAS;
		}
	}
	return out;
}


std::vector<std::string> SpatDataFrame::get_timesteps() {
	std::vector<std::string> s(ncol(), "");
	size_t cnt = 0;
	for (size_t i=0; i<ncol(); i++) {
		if (itype[i] == 4) {
			s[i] = tv[cnt].step;
			cnt++;
		}
	}
	return s;
}

std::vector<std::string> SpatDataFrame::get_timezones() {
	std::vector<std::string> s(ncol(), "");
	size_t cnt = 0;
	for (size_t i=0; i<ncol(); i++) {
		if (itype[i] == 4) {
			s[i] = tv[cnt].zone;
			cnt++;
		}
	}
	return s;
}



std::vector<std::vector<std::string>> SpatDataFrame::to_strings() {
	std::vector<std::vector<std::string>> out(ncol());
	if (nrow() == 0) return out;
	for (size_t i= 0; i<ncol(); i++) {
		out[i] = as_string(i);
	}
	return out;
}

std::vector<std::string> SpatDataFrame::one_string() {
	std::vector<std::string> out;
	size_t n = nrow();
	if (n == 0) return out;
	std::vector<std::vector<std::string>> ss = to_strings();
	size_t m = ncol();
	out.reserve(n);
	for (size_t i= 0; i<n; i++) {
		std::string s = ss[0][i];
		for (size_t j= 1; j<m; j++) {
			// with a separator, such that ("1", "11") is not the same as ("11", "1")
			s += '\x1f' + ss[j][i];
		}
		out.push_back(s);
	}
	return out;
}

SpatDataFrame SpatDataFrame::unique() {
	std::vector<std::string> s = one_string();
	std::vector<std::string> u = s;
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
	size_t nu = u.size();
	size_t ns = s.size();
	if (nu == ns) {
		return *this;
	}
	std::vector<size_t> keep;
	keep.reserve(nu);
	for (size_t i=0; i<nu; i++) {
		for (size_t j=0; j<ns; j++) {
			if (s[j] == u[i]) {
				keep.push_back(j);
				break;
			}
		}
	}
	return subset_rows(keep);
}


size_t SpatDataFrame::strwidth(size_t i) {
	size_t m = 0;
	if (i < iplace.size()) {
		if (itype[i] == 2) {
			size_t j = iplace[i];
			if (j < sv.size()) {
				std::vector<std::string> s = sv[j];
				for (i = 0; i<s.size(); i++) {
					m = std::max(m, s[i].size());
				}
			}
		}
	}
	return m;
}



SpatDataFrame SpatDataFrame::sortby(std::string field, bool descending) {
	SpatDataFrame out = *this;

	std::vector<std::string> nms = get_names();
	int i = where_in_vector(field, nms, false);
	if (i < 0) { // not in df
		out.setError("unknown variable: " + field);
		return out;
	}
	size_t j = iplace[i];
	std::vector<std::size_t> order;
	if (itype[i] == 0) {
		if (descending) {
			order = sort_order_nan_d(dv[j]);
		} else {
			order = sort_order_nan_a(dv[j]);			
		}
	} else if (itype[i] == 1) {
		if (descending) {
			order = sort_order_nal_d(iv[j]);
		} else {
			order = sort_order_nal_a(iv[j]);			
		}
	} else if (itype[i] == 2) {
		if (descending) {
			order = sort_order_nas_d(sv[j]);
		} else {
			order = sort_order_nas_a(sv[j]);			
		}
	} else if (itype[i] == 3) {
		if (descending) {
			order = sort_order_d(bv[j]);
		} else {
			order = sort_order_a(bv[j]);			
		}
	} else if (itype[i] == 4) {
		if (descending) {
			order = sort_order_d(tv[j].x);
		} else {
			order = sort_order_a(tv[j].x);			
		}
	} else {
		if (descending) {
			order = sort_order_d(fv[j].v);
		} else {
			order = sort_order_a(fv[j].v);			
		}
	}

	for (size_t i=0; i<dv.size(); i++) {
		permute(out.dv[i], order);
	}
	for (size_t i=0; i<iv.size(); i++) {
		permute(out.iv[i], order);
	}
	for (size_t i=0; i<sv.size(); i++) {
		permute(out.sv[i], order);
	}
	for (size_t i=0; i<bv.size(); i++) {
		permute(out.bv[i], order);
	}
	for (size_t i=0; i<tv.size(); i++) {
		permute(out.tv[i].x, order);
	}
	for (size_t i=0; i<fv.size(); i++) {
		permute(out.fv[i].v, order);
	}

	return out;
}

