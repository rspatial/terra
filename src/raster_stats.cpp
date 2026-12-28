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

#include "spatRaster.h"
#include <limits>
#include <functional>
#include <set>
//#include <cmath>
//#include <algorithm>
//#include <map>

#include "vecmath.h"
#include "spatLookup.h"
#include <cmath>

#include "vecmathse.h"

#include "math_utils.h"
#include "string_utils.h"
#include "table_utils.h"
#include "tbb_helper.h"

#include <algorithm>
#include <cstdint>
#include <map>
#include <numeric>
#include <unordered_map>


std::vector<std::vector<double>> SpatRaster::freq(bool bylayer, bool round, int digits, SpatOptions &opt) {
	std::vector<std::vector<double>> out;
	if (!hasValues()) return out;
	BlockSize bs = getBlockSize(opt);
	unsigned nc = ncol();
	unsigned nl = nlyr();
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		return(out);
	}

	if (bylayer) {
		out.resize(nl);
		std::vector<SpatFrequencyTable<double>> tabs(nl);
		for (size_t i = 0; i < bs.n; i++) {
			unsigned nrc = bs.nrows[i] * nc;
			std::vector<double> v;
			readValues(v, bs.row[i], bs.nrows[i], 0, nc);
			for (size_t lyr=0; lyr<nl; lyr++) {
				unsigned off = lyr*nrc;
				for (size_t j=0; j<nrc; j++) {
					double val = v[off+j];
					if (round && !std::isnan(val)) val = roundn(val, digits);
					if (!std::isnan(val)) tabs[lyr][val]++;
				}
			}
		}
		for (size_t lyr=0; lyr<nl; lyr++) {
			std::vector<double> keys;
			for (auto const& p : tabs[lyr]) keys.push_back(p.first);
			std::sort(keys.begin(), keys.end());
			out[lyr].reserve(keys.size() * 2);
			for (double k : keys) out[lyr].push_back(k);
			for (double k : keys) out[lyr].push_back((double)tabs[lyr][k]);
		}
	} else {
		out.resize(1);
		SpatFrequencyTable<double> tabs;
		for (size_t i = 0; i < bs.n; i++) {
			unsigned nrc = bs.nrows[i] * nc;
			std::vector<double> v;
			readValues(v, bs.row[i], bs.nrows[i], 0, nc);
			for (size_t lyr=0; lyr<nl; lyr++) {
				unsigned off = lyr*nrc;
				for (size_t j=0; j<nrc; j++) {
					double val = v[off+j];
					if (round && !std::isnan(val)) val = roundn(val, digits);
					if (!std::isnan(val)) tabs[val]++;
				}
			}
		}
		std::vector<double> keys;
		for (auto const& p : tabs) keys.push_back(p.first);
		std::sort(keys.begin(), keys.end());
		out[0].reserve(keys.size() * 2);
		for (double k : keys) out[0].push_back(k);
		for (double k : keys) out[0].push_back((double)tabs[k]);
	}
	rg.stop();
	return(out);
}


std::vector<size_t> SpatRaster::count(double value, bool bylayer, bool round, int digits, SpatOptions &opt) {
	std::vector<size_t> out;
	if (!hasValues()) return out;
	BlockSize bs = getBlockSize(opt);
	unsigned nc = ncol();
	unsigned nl = nlyr();
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		return(out);
	}

	if (bylayer) {
		out.resize(nl);
		for (size_t i = 0; i < bs.n; i++) {
			unsigned nrc = bs.nrows[i] * nc;
			std::vector<double> v;
			readValues(v, bs.row[i], bs.nrows[i], 0, nc);
			if (round) {
				for(double& d : v) d = roundn(d, digits);
			}
			if (std::isnan(value)) {
				for (size_t lyr=0; lyr<nl; lyr++) {
					unsigned off = lyr*nrc;
					out[lyr] += count_if(v.begin()+off, v.begin()+off+nrc,
							[](double d){return std::isnan(d);});
				}
			} else {
				for (size_t lyr=0; lyr<nl; lyr++) {
					unsigned off = lyr*nrc;
					out[lyr] += std::count(v.begin()+off, v.begin()+off+nrc, value);
				}
			}
		}
	} else {
		out.resize(1);
		for (size_t i = 0; i < bs.n; i++) {
			std::vector<double> v;
			readValues(v, bs.row[i], bs.nrows[i], 0, nc);
			if (round) {
				for (double& d : v) d = roundn(d, digits);
			}
			if (std::isnan(value)) {
				out[0] += count_if(v.begin(), v.end(),
								[](double d){return std::isnan(d);});
			} else {
				out[0] += std::count(v.begin(), v.end(), value);
			}
		}
	}
	rg.stop();
	return(out);
}



SpatRaster SpatRaster::quantile(std::vector<double> probs, bool narm, SpatOptions &opt) {

	SpatRaster out = geometry(1);
	size_t n = probs.size();

	if (n == 0) {
		out.setError("no probs");
		return out;
	} else if (nlyr() < 2) {
		out.setError("more than one layer needed to compute quantiles");
		return out;
	}

	double pmin = min_se(probs, 0, probs.size());
	double pmax = max_se(probs, 0, probs.size());
	if ((std::isnan(pmin)) || (std::isnan(pmax)) || (pmin < 0) || (pmax > 1)) {
		SpatRaster out = geometry(1);
		out.setError("intvalid probs");
		return out;
	}
	out = geometry(probs.size());
	out.source[0].names = double_to_string(probs, "q");
  	if (!hasValues()) { return out; }

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	unsigned nl = nlyr();
	std::vector<double> v(nl);

	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> a;
		readBlock(a, out.bs, i);
		unsigned nc = out.bs.nrows[i] * out.ncol();
		std::vector<double> b(nc * n);
		for (size_t j=0; j<nc; j++) {
			for (size_t k=0; k<nl; k++) {
				v[k] = a[j+k*nc];
			}
			std::vector<double> p = vquantile(v, probs, narm);
			for (size_t k=0; k<n; k++) {
				b[j+(k*nc)] = p[k];
			}
		}
		if (!out.writeBlock(b, i)) return out;
	}
	wg.stop();
	rg.stop();
	return(out);
}





void unique_values_alt(std::vector<double> &d) {
	d.erase(std::remove_if(d.begin(), d.end(),
            [](const double& value) { return std::isnan(value); }), d.end());
	std::sort(d.begin(), d.end());
	d.erase(std::unique(d.begin(), d.end()), d.end());
}


void unique_values(std::vector<double> &d, bool narm) {
	SpatHashSet<double> u;
	bool hasNAN = false;
	for (double val : d) {
		if (std::isnan(val)) {
			hasNAN = true;
			continue;
		}
		u.insert(val);
	}
	d.assign(u.begin(), u.end());
	std::sort(d.begin(), d.end());
	if (hasNAN && !narm) d.push_back(NAN);
}



std::vector<std::vector<double>> SpatRaster::unique(bool bylayer, double digits, bool narm, SpatOptions &opt) {
	std::vector<std::vector<double>> out;
	if (!hasValues()) return out;
	BlockSize bs = getBlockSize(opt);
	unsigned nc = ncol();
	unsigned nl = nlyr();

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		return(out);
	}

	out.resize(nl);

	if (nl == 1) bylayer = true;
	bool has_digits = !std::isnan(digits);
    int dig = has_digits ? (int)digits : 0;

	if (bylayer) {
		std::vector<SpatHashSet<double>> sets(nl);
		std::vector<bool> hasNAN(nl, false);

		for (size_t i = 0; i < bs.n; i++) {
			unsigned nrc = bs.nrows[i] * nc;
			std::vector<double> v;

			readValues(v, bs.row[i], bs.nrows[i], 0, nc);
			for (size_t lyr=0; lyr<nl; lyr++) {
				unsigned off = lyr*nrc;
				for (size_t j=0; j<nrc; j++) {
					double val = v[off+j];
					if (has_digits && !std::isnan(val)) val = roundn(val, dig);
					if (std::isnan(val)) {
						hasNAN[lyr] = true;
						continue;
					}
					sets[lyr].insert(val);
				}
			}
		}

		for (size_t lyr=0; lyr<nl; lyr++) {
			out[lyr].assign(sets[lyr].begin(), sets[lyr].end());
			std::sort(out[lyr].begin(), out[lyr].end());
			if (hasNAN[lyr] && !narm) out[lyr].push_back(NAN);
		}

	} else {
		SpatHashSet<std::vector<double>> set;
		for (size_t i = 0; i < bs.n; i++) {
			unsigned nrc = bs.nrows[i] * nc;
			std::vector<double> v;
			readValues(v, bs.row[i], bs.nrows[i], 0, nc);
			for (size_t j=0; j<nrc; j++) {
				std::vector<double> row(nl);
				bool has_nan = false;
				for (size_t lyr=0; lyr<nl; lyr++) {
					double val = v[lyr*nrc+j];
					if (has_digits && !std::isnan(val)) val = roundn(val, dig);
					if (std::isnan(val)) has_nan = true;
					row[lyr] = val;
				}
				if (narm && has_nan) continue;
				set.insert(row);
			}
		}
		size_t n = set.size();
		if (n > 0) {
			std::vector<std::vector<double>> temp(set.begin(), set.end());
			std::sort(temp.begin(), temp.end(), [](const std::vector<double>& a, const std::vector<double>& b) {
				for (size_t i = 0; i < a.size(); ++i) {
					if (std::isnan(a[i])) {
						if (!std::isnan(b[i])) return false; // NAN is "larger" than anything for sorting here
					} else if (std::isnan(b[i])) {
						return true;
					} else if (a[i] < b[i]) {
						return true;
					} else if (a[i] > b[i]) {
						return false;
					}
				}
				return false;
			});

			for (size_t lyr=0; lyr<nl; lyr++) {
				out[lyr].resize(n);
				for (size_t i=0; i<n; i++) {
					out[lyr][i] = temp[i][lyr];
				}
			}
		}
	}
	rg.stop();
	return(out);
}




void jointstats(const std::vector<double> &u, const std::vector<double> &v, const std::vector<double> &z, std::string fun, bool narm, std::vector<double>& out, std::vector<double> &cnt) {

	if (fun=="sum") {
		if (narm) {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i])) && (!std::isnan(v[i]))) {
					out[z[i]] += v[i];
				}
			}
		} else {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i]))) {
					out[z[i]] += v[i];
				}
			}
		}
	} else if (fun=="mean") {
		if (narm) {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i])) && (!std::isnan(v[i]))) {
					out[z[i]] += v[i];
					cnt[z[i]]++;
				}
			}
		} else {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i]))) {
					out[z[i]] += v[i];
					cnt[z[i]]++;
				}
			}
		}
	} else if (fun=="min") {
		if (narm) {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i])) && (!std::isnan(v[i]))) {
					out[z[i]] = std::min(out[z[i]], v[i]);
				}
			}
		} else {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i]))) {
					out[z[i]] = std::min(out[z[i]], v[i]);
				}
			}
		}
	} else if (fun=="max") {
		if (narm) {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i])) && (!std::isnan(v[i]))) {
					out[z[i]] = std::max(out[z[i]], v[i]);
				}
			}
		} else {
			for (size_t i=0; i<z.size(); i++) {
				if ((!std::isnan(z[i]))) {
					out[z[i]] = std::max(out[z[i]], v[i]);
				}
			}
		}
	}
}


/*
SpatDataFrame SpatRaster::zonal_old(SpatRaster z, std::string fun, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	std::vector<std::string> f {"sum", "mean", "min", "max"};
	if (std::find(f.begin(), f.end(), fun) == f.end()) {
		out.setError("not a valid function");
		return(out);
	}
	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}
	if (!z.hasValues()) {
		out.setError("zonal SpatRaster has no values");
		return(out);
	}
	if (!compare_geom(z, false, true, opt.get_tolerance())) {
		out.setError("dimensions and/or extent do not match");
		return(out);
	}

	if (z.nlyr() > 1) {
		SpatOptions xopt(opt);
		std::vector<unsigned> lyr = {0};
		z = z.subset(lyr, xopt);
		out.addWarning("only the first zonal layer is used");
	}

	size_t nl = nlyr();
	std::vector<std::vector<double>> uq = z.unique(true, true, opt);
	std::vector<double> u = uq[0];
	double initv = 0;
	double posinf = std::numeric_limits<double>::infinity();
	double neginf = -posinf;
	if (fun == "max") initv = neginf;
	if (fun == "min") initv = posinf;
	std::vector<std::vector<double>> stats(nl, std::vector<double>(u.size(), initv));
	std::vector<std::vector<double>> cnt(nl, std::vector<double>(u.size(), 0));
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard z_rg(z);
	if (!z_rg.start()) {
		out.setError(z.getError());
		return(out);
	}
	opt.ncopies = 6;
	BlockSize bs = getBlockSize(opt);
	for (size_t i=0; i<bs.n; i++) {
		std::vector<double> v, zv;
		readValues(v, bs.row[i], bs.nrows[i], 0, ncol());
		z.readValues(zv, bs.row[i], bs.nrows[i], 0, ncol());
		std::vector<double> zvr(zv.size());
		for (size_t j=0; j<zvr.size(); j++)	 {
			if (std::isnan(zv[j])) {
				zvr[j] = NAN;
			} else {
				for (size_t k=0; k<u.size(); k++) {
					if (zv[j] == u[k]) {
						zvr[j] = k;
						continue;
					}
				}
			}
		}
		zv.resize(0);
		unsigned off = bs.nrows[i] * ncol() ;
		if (nl > 1) {
			for (size_t lyr=0; lyr<nl; lyr++) {
				unsigned offset = lyr * off;
				std::vector<double> vx( v.begin()+offset,  v.begin()+offset+off);
				jointstats(u, vx, zvr, fun, narm, stats[lyr], cnt[lyr]);
			}
		} else {
			jointstats(u, v, zvr, fun, narm, stats[0], cnt[0]);
		}
	}
	rg.stop();
	z_rg.stop();


	if (fun=="mean") {
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			for (size_t j=0; j<u.size(); j++) {
				if (cnt[lyr][j] > 0) {
					stats[lyr][j] = stats[lyr][j] / cnt[lyr][j];
				} else {
					stats[lyr][j] = NAN;
				}
			}
		}
	}

	else if (fun == "min") {
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			for (size_t j=0; j<u.size(); j++) {
				if (stats[lyr][j] == posinf) {
					stats[lyr][j] = NAN;
				}
			}
		}
	} else if (fun == "max") {
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			for (size_t j=0; j<u.size(); j++) {
				if (stats[lyr][j] == neginf) {
					stats[lyr][j] = NAN;
				}
			}
		}
	}

	out.add_column(u, "zone");
	std::vector<std::string> nms = getNames();
	for (size_t i=0; i<nlyr(); i++) {
		out.add_column(stats[i], nms[i]);
	}
	return(out);
}


*/

void zonalsum(const std::vector<double> &v,
			const std::vector<double> &zv,
			std::vector<std::map<double, double>> &m,
			std::vector<std::map<double, size_t>> &cnt,
			size_t nl, unsigned &nrc, bool narm){

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z=zv[j];
			size_t k=j+off;
			if (std::isnan(z)) continue;
			if (narm && std::isnan(v[k])) {
				if (m[i].find(z) == m[i].end()) {
					m[i][z] = 0;
					cnt[i][z] = 0;
				}
			} else if (m[i].find(z) == m[i].end()) {
				m[i][z] = v[k];
				cnt[i][z] = 1;
			} else {
				m[i][z] += v[k];
				cnt[i][z] = 1; // may be necessary if the first case was NAN
			}
		}
	}
}


void zonalsumgroup(const std::vector<double> &v,
		const std::vector<double> &zv, const std::vector<double> &gv,
		std::vector<std::map<double, std::map<double, double>>> &m,
		std::vector<std::map<double, std::map<double, size_t>>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z) || std::isnan(gv[j])) continue;
			size_t g = gv[j];
			if (narm && std::isnan(v[k])) {
				if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
					m[i][g][z] = 0;
					cnt[i][g][z] = 0;
				}
			} else if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
				m[i][g][z] = v[k];
				cnt[i][g][z] = 1;
			} else {
				m[i][g][z] += v[k];
				cnt[i][g][z] = 1; // may be necessary if the first case was NAN
			}
		}
	}
}


void zonalmean(const std::vector<double> &v,
		const std::vector<double> &zv,
		std::vector<std::map<double, double>> &m,
		std::vector<std::map<double, size_t>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z)) continue;
			if (narm && std::isnan(v[k])) {
				if (m[i].find(z) == m[i].end()) {
					m[i][z] = 0;
					cnt[i][z] = 0;
				}
			} else if (m[i].find(z) == m[i].end()) {
				m[i][z] = v[k];
				cnt[i][z] = 1;
			} else {
				m[i][z] += v[k];
				cnt[i][z]++;
			}
		}
	}
}


void zonalmeangroup(const std::vector<double> &v,
		const std::vector<double> &zv, const std::vector<double> &gv,
		std::vector<std::map<double, std::map<double, double>>> &m,
		std::vector<std::map<double, std::map<double, size_t>>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z) || std::isnan(gv[j])) continue;
			size_t g = gv[j];

			if (narm && std::isnan(v[k])) {
				if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
					m[i][g][z] = 0;
					cnt[i][g][z] = 0;
				}
			} else if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
				m[i][g][z] = v[k];
				cnt[i][g][z] = 1;
			} else {
				m[i][g][z] += v[k];
				cnt[i][g][z]++;
			}
		}
	}
}


// NaN if any value is NaN. When narm=true, these are not used with NaN values
inline double zonalmin2(const double &a, const double &b) {
	return std::isnan(a) ? a : (std::isnan(b) ? b : std::min(a, b));
}

inline double zonalmax2(const double &a, const double &b) {
	return std::isnan(a) ? a : (std::isnan(b) ? b : std::max(a, b));
}

void zonalmin(const std::vector<double> &v,
		const std::vector<double> &zv,
		std::vector<std::map<double, double>> &m,
		std::vector<std::map<double, size_t>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	double posinf = std::numeric_limits<double>::infinity();

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z)) continue;
			if (narm && std::isnan(v[k])) {
				if (m[i].find(z) == m[i].end()) {
					m[i][z] = posinf;
					cnt[i][z] = 0;
				}
			} else if (m[i].find(z) == m[i].end()) {
				m[i][z] = v[k];
				cnt[i][z] = 1;
			} else {
				m[i][z] = zonalmin2(m[i][z], v[k]);
				cnt[i][z] = 1;
			}
		}
	}
}

void zonalmingroup(const std::vector<double> &v,
		const std::vector<double> &zv, const std::vector<double> &gv,
		std::vector<std::map<double, std::map<double, double>>> &m,
		std::vector<std::map<double, std::map<double, size_t>>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	double posinf = std::numeric_limits<double>::infinity();

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z) || std::isnan(gv[j])) continue;
			size_t g = gv[j];
			if (narm && std::isnan(v[k])) {
				if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
					m[i][g][z] = posinf;
					cnt[i][g][z] = 0;
				}
			} else if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
				m[i][g][z] = v[k];
				cnt[i][g][z] = 1;
			} else {
				m[i][g][z] = zonalmin2(m[i][g][z], v[k]);
				cnt[i][g][z] = 1;
			}
		}
	}
}


void zonalmax(const std::vector<double> &v,
		const std::vector<double> &zv,
		std::vector<std::map<double, double>> &m,
		std::vector<std::map<double, size_t>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	double neginf = -std::numeric_limits<double>::infinity();

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z)) continue;
			if (narm && std::isnan(v[k])) {
				if (m[i].find(z) == m[i].end()) {
					m[i][z] = neginf;
					cnt[i][z] = 0;
				}
			} else if (m[i].find(z) == m[i].end()) {
				m[i][z] = v[k];
				cnt[i][z] = 1;
			} else {
				m[i][z] = zonalmax2(m[i][z], v[k]);
				cnt[i][z] = 1;
			}
		}
	}
}


void zonalmaxgroup(const std::vector<double> &v,
		const std::vector<double> &zv, const std::vector<double> &gv,
		std::vector<std::map<double, std::map<double, double>>> &m,
		std::vector<std::map<double, std::map<double, size_t>>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	double neginf = -std::numeric_limits<double>::infinity();

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z) || std::isnan(gv[j])) continue;
			size_t g = gv[j];
			if (narm && std::isnan(v[k])) {
				if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
					m[i][g][z] = neginf;
					cnt[i][g][z] = 0;
				}
			} else if (m[i].find(g) == m[i].end() || m[i][g].find(z) == m[i][g].end()) {
				m[i][g][z] = v[k];
				cnt[i][g][z] = 1;
			} else {
				m[i][g][z] = zonalmax2(m[i][g][z], v[k]);
				cnt[i][g][z] = 1;
			}
		}
	}
}


void zonalisna(const std::vector<double> &v,
		const std::vector<double> &zv,
		std::vector<std::map<double, double>> &m,
		std::vector<std::map<double, size_t>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z)) continue;
			if (!std::isnan(v[k])) {
				if (cnt[i].find(z) == cnt[i].end()) {
					cnt[i][z] = 0;
				}
			} else {
				if (cnt[i].find(z) == cnt[i].end()) {
					cnt[i][z] = 1;
				} else {
					cnt[i][z]++;
				}
			}
		}
	}
}


void zonalisnagroup(const std::vector<double> &v,
		const std::vector<double> &zv, const std::vector<double> &gv,
		std::vector<std::map<double, std::map<double, double>>> &m,
		std::vector<std::map<double, std::map<double, size_t>>> &cnt,
		size_t nl, unsigned &nrc, bool narm){

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z) || std::isnan(gv[j])) continue;
			size_t g = gv[j];

			if (!std::isnan(v[k])) {
				if (cnt[i].find(g) == cnt[i].end() || cnt[i][g].find(z) == cnt[i][g].end()) {
					cnt[i][g][z] = 0;
				}
			} else {
				if (cnt[i].find(g) == cnt[i].end() || cnt[i][g].find(z) == cnt[i][g].end()) {
					cnt[i][g][z] = 1;
				} else {
					cnt[i][g][z]++;
				}
			}
		}
	}
}


void zonalnotna(const std::vector<double> &v,
		const std::vector<double> &zv,
		std::vector<std::map<double, double>> &m,
		std::vector<std::map<double, size_t>> &cnt,
		size_t nl, unsigned &nrc, bool narm){


	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z)) continue;
			if (std::isnan(v[k])) {
				if (cnt[i].find(z) == cnt[i].end()) {
					cnt[i][z] = 0;
				}
			} else {
				if (cnt[i].find(z) == cnt[i].end()) {
					cnt[i][z] = 1;
				} else {
					cnt[i][z]++;
				}
			}
		}
	}
}

void zonalnotnagroup(const std::vector<double> &v,
		const std::vector<double> &zv, const std::vector<double> &gv,
		std::vector<std::map<double, std::map<double, double>>> &m,
		std::vector<std::map<double, std::map<double, size_t>>> &cnt,
		size_t nl, unsigned &nrc, bool narm) {

	for (size_t i=0; i<nl; i++) {
		size_t off = i*nrc;
		for (size_t j=0; j<nrc; j++) {
			double z = zv[j];
			size_t k = j+off;
			if (std::isnan(z) || std::isnan(gv[j])) continue;
			size_t g = gv[j];
			if (std::isnan(v[k])) {
				if (cnt[i].find(g) == cnt[i].end() || cnt[i][g].find(z) == cnt[i][g].end()) {
					cnt[i][g][z] = 0;
				}
			} else {
				if (cnt[i].find(g) == cnt[i].end() || cnt[i][g].find(z) == cnt[i][g].end()) {
					cnt[i][g][z] = 1;
				} else {
					cnt[i][g][z]++;
				}
			}
		}
	}
}


SpatDataFrame SpatRaster::zonal(SpatRaster z, SpatRaster g, std::string fun, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	std::vector<std::string> f {"sum", "mean", "min", "max", "isNA", "notNA"};
	const bool simple = std::find(f.begin(), f.end(), fun) != f.end();
	if (!(simple || haveFun(fun))) {
		out.setError("not a valid function");
		return(out);
	}
	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}
	if (!z.hasValues()) {
		out.setError("zonal SpatRaster has no values");
		return(out);
	}
	bool groups = false;
	std::vector<size_t> groupid;
	if (g.hasValues()) {
		if (g.nlyr() > 1) {
			SpatOptions xopt(opt);
			g = g.subset({0}, xopt);
			out.addWarning("only the first grouping layer is used");
		}
		groups = true;
	}

	if (!compare_geom(z, false, true, opt.get_tolerance(), true)) {
		out.setError(getError());
		return(out);
	}
	if (hasWarning()) {
		std::vector<std::string> w = getWarnings();
		for (size_t i=0; i<w.size(); i++) {
			out.addWarning(w[i]);
		}
	}

	if (z.nlyr() > 1) {
		// this is not very efficient. Should deal with multiple z layers below.
		SpatOptions xopt(opt);
		SpatDataFrame spout;
		std::vector<std::string> nms = z.getNames();
		make_unique_names(nms);
		z.setNames(nms);

		for (size_t i=0; i<z.nlyr(); i++) {
			std::vector<size_t> lyr = {i};
			SpatRaster zz = z.subset(lyr, xopt);
			SpatDataFrame spd = zonal(zz, g, fun, narm, xopt);
			std::vector<long> id(spd.nrow(), i);
			spd.add_column(id, "zlyr");
			if (i == 0) {
				spout = spd;
			} else {
				spout.rbind(spd);
			}
		}
		return spout;
	}

	if (!simple) {
		SpatDataFrame fout = zonal_fun(z, g, fun, narm, opt);
		for (std::string &w : out.getWarnings()) fout.addWarning(w);
		return fout;
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard z_rg(z);
	if (!z_rg.start()) {
		out.setError(z.getError());
		return(out);
	}
	opt.ncopies = 6;
	std::vector<SpatCategories> cats;
	SpatReadGuard g_rg;
	if (groups) {
		if (!g_rg.start(g)) {
			out.setError(g.getError());
			return(out);
		}
		opt.ncopies = 8;
	}

	BlockSize bs = getBlockSize(opt);

	size_t nl = nlyr();
	size_t nc = ncol();
	std::vector<std::map<double, double>> m;
	std::vector<std::map<double, size_t>> cnt;
	std::vector<std::map<double, std::map<double, double>>> gm;
	std::vector<std::map<double, std::map<double, size_t>>> gcnt;
	if (groups) {
		gm.resize(nl);
		gcnt.resize(nl);
	} else {
		m.resize(nl);
		cnt.resize(nl);
	}


	for (size_t i=0; i<bs.n; i++) {
		unsigned nrc = bs.nrows[i] * nc;
		std::vector<double> vv, zv, gv;
		readValues(vv, bs.row[i], bs.nrows[i], 0, ncol());
		z.readValues(zv, bs.row[i], bs.nrows[i], 0, ncol());
		if (groups) {
			g.readValues(gv, bs.row[i], bs.nrows[i], 0, ncol());
			if (fun == "sum") {
				zonalsumgroup(vv, zv, gv, gm, gcnt, nl, nrc, narm);
			} else if (fun == "mean") {
				zonalmeangroup(vv, zv, gv, gm, gcnt, nl, nrc, narm);
			} else if (fun == "min") {
				zonalmingroup(vv, zv, gv, gm, gcnt, nl, nrc, narm);
			} else if (fun == "max") {
				zonalmaxgroup(vv, zv, gv, gm, gcnt, nl, nrc, narm);
			} else if (fun == "isNA") {
				zonalisnagroup(vv, zv, gv, gm, gcnt, nl, nrc, narm);
			} else if (fun == "notNA") {
				zonalnotnagroup(vv, zv, gv, gm, gcnt, nl, nrc, narm);
			}
		} else {
			if (fun == "sum") {
				zonalsum(vv, zv, m, cnt, nl, nrc, narm);
			} else if (fun == "mean") {
				zonalmean(vv, zv, m, cnt, nl, nrc, narm);
			} else if (fun == "min") {
				zonalmin(vv, zv, m, cnt, nl, nrc, narm);
			} else if (fun == "max") {
				zonalmax(vv, zv, m, cnt, nl, nrc, narm);
			} else if (fun == "isNA") {
				zonalisna(vv, zv, m, cnt, nl, nrc, narm);
			} else if (fun == "notNA") {
				zonalnotna(vv, zv, m, cnt, nl, nrc, narm);
			}
		}
	}
	rg.stop();
	z_rg.stop();
	g_rg.stop();

	std::vector<double> zone;
	std::vector<std::string> nms = getNames();

	if (groups) {
		size_t n1 = gm.size();
		size_t n2 = gm[0].size();
		size_t n = n1*n2;
		std::vector<double> layer;
		std::vector<double> group;
		std::vector<double> value;
		std::vector<size_t> cnter;
		layer.reserve(n);
		group.reserve(n);
		zone.reserve(n);
		value.reserve(n);
		cnter.reserve(n);
		if ((fun == "notNA") || (fun == "isNA")){
			for (size_t i=0; i<nl; i++) {
				for (auto& it1:gcnt[i]) {
					std::map<double, size_t> mcnt = it1.second;
					for (auto& it2:mcnt) {
						layer.push_back(i);
						group.push_back(it1.first);
						zone.push_back(it2.first);
						value.push_back(it2.second);
					}
				}
			}
		} else {
			for (size_t i=0; i<nl; i++) {
				for (auto& it1:gcnt[i]) {
					std::map<double, size_t> mcnt = it1.second;
					for (auto& it2:mcnt) {
						cnter.push_back(it2.second);
					}
				}
				for (auto& it1:gm[i]) {
					std::map<double, double> mg = it1.second;
					for (auto& it2:mg) {
						layer.push_back(i);
						group.push_back(it1.first);
						zone.push_back(it2.first);
						value.push_back(it2.second);
					}
				}
			}
			if (fun == "mean")  {
				for (size_t i=0; i<cnter	.size(); i++) {
					if (cnter[i] > 0) {
						value[i] /= cnter[i];
					} else {
						value[i] = NAN;
					}
				}
			} else {
				for (size_t i=0; i<cnter.size(); i++) {
					if (cnter[i] < 1) {
						value[i] = NAN;
					}
				}
			}
		}
		out.add_column(layer, "layer");
		out.add_column(zone, "zone");
		out.add_column(group, "group");
		out.add_column(value, "value");
	} else {
		if ((fun == "notNA") || (fun == "isNA")){
			size_t n = cnt[0].size();
			zone.reserve(n);
			for (size_t i=0; i<nl; i++) {
				std::vector<double> value;
				value.reserve(n);
				if (i==0) {
					for (auto& it : cnt[0]) {
						zone.push_back(it.first);
						value.push_back(it.second);
					}
					out.add_column(zone, "zone");
				} else {
					for (auto& it : cnt[i]) {
						value.push_back(it.second);
					}
				}
				out.add_column(value, nms[i]);
			}
		} else {
			size_t n = m[0].size();
			zone.reserve(n);
			for (size_t i=0; i<nl; i++) {
				std::vector<double> value;
				value.reserve(n);
				if (i==0) {
					for (auto& it : m[0]) {
						zone.push_back(it.first);
						value.push_back(it.second);
					}
					out.add_column(zone, "zone");
				} else {
					for (auto& it : m[i]) {
						value.push_back(it.second);
					}
				}
				size_t j = 0;
				if (fun == "mean") {
					for (auto& it : cnt[i]) {
						double d = (double)it.second;
						if (d > 0) {
							value[j] /= d;
						} else {
							value[j] = NAN;
						}
						j++;
					}
				} else {
					for (auto& it : cnt[i]) {
						if (it.second == 0) {
							value[j] = NAN;
						}
						j++;
					}
				}
				out.add_column(value, nms[i]);
			}
		}
	}
//	std::vector<std::string> nms = getNames();
//	for (size_t i=0; i<nlyr(); i++) {
//		out.add_column(stats[i], nms[i]);
//	}
	return(out);
}




SpatDataFrame SpatRaster::zonal_weighted(SpatRaster z, SpatRaster w, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}
	if (!z.hasValues()) {
		out.setError("zonal SpatRaster has no values");
		return(out);
	}
	if (!w.hasValues()) {
		out.setError("weights SpatRaster has no values");
		return(out);
	}
	if (!compare_geom(z, false, true, opt.get_tolerance(), true)) {
		out.setError(getError());
		return(out);
	}
	if (!compare_geom(w, false, true, opt.get_tolerance(), true)) {
		out.setError(getError());
		return(out);
	}
	if (hasWarning()) {
		std::vector<std::string> w = getWarnings();
		for (size_t i=0; i<w.size(); i++) {
			out.addWarning(w[i]);
		}
	}

	if (z.nlyr() > 1) {
		SpatOptions xopt(opt);
		std::vector<size_t> lyr = {0};
		z = z.subset(lyr, xopt);
		out.addWarning("only the first zonal layer is used");
	}
	if (w.nlyr() > 1) {
		SpatOptions xopt(opt);
		std::vector<size_t> lyr = {0};
		w = w.subset(lyr, xopt);
		out.addWarning("only the first weights layer is used");
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard z_rg(z);
	if (!z_rg.start()) {
		out.setError(z.getError());
		return(out);
	}
	SpatReadGuard w_rg(w);
	if (!w_rg.start()) {
		out.setError(w.getError());
		return(out);
	}
	opt.ncopies = 8;
	BlockSize bs = getBlockSize(opt);

	size_t nl = nlyr();
	size_t nc = ncol();
	std::vector<std::map<double, double>> m(nl);
	std::vector<std::map<double, double>> wsum(nl);

	for (size_t i=0; i<bs.n; i++) {
		unsigned nrc = bs.nrows[i] * nc;
		std::vector<double> vv, zv, wv;
		readValues(vv, bs.row[i], bs.nrows[i], 0, ncol());
		z.readValues(zv, bs.row[i], bs.nrows[i], 0, ncol());
		w.readValues(wv, bs.row[i], bs.nrows[i], 0, ncol());

		for (size_t j=0; j<nl; j++) {
			size_t off = j*nrc;
			std::vector<double> v(vv.begin()+off, vv.begin() + off + nrc);
			for (size_t k=0; k<nrc; k++) {
				if (std::isnan(zv[k]) || std::isnan(wv[k]) || (wv[k] < 0)) {
					continue;
				}
				if (narm && std::isnan(v[k])) {
					if (m[j].find(zv[k]) == m[j].end()) {
						m[j][zv[k]] = 0;
						wsum[j][zv[k]] = 0;
					}
				} else if (m[j].find(zv[k]) == m[j].end()) {
					m[j][zv[k]] = v[k] * wv[k];
					wsum[j][zv[k]] = wv[k];
				} else {
					m[j][zv[k]] += v[k] * wv[k];
					wsum[j][zv[k]] += wv[k];
				}
			}
		}
	}

	rg.stop();
	z_rg.stop();
	w_rg.stop();

	std::vector<double> zone;
	std::vector<std::string> nms = getNames();

	size_t n = m[0].size();
	zone.reserve(n);
	for (size_t i=0; i<nl; i++) {
		std::vector<double> value;
		value.reserve(n);
		if (i==0) {
			for (auto& it : m[0]) {
				zone.push_back(it.first);
				value.push_back(it.second);
			}
			out.add_column(zone, "zone");
		} else {
			for (auto& it : m[i]) {
				value.push_back(it.second);
			}
		}
		size_t j = 0;
		for (auto& it : wsum[i]) {
			double d = (double)it.second;
			if (d > 0) {
				value[j] /= d;
			} else {
				value[j] = NAN;
			}
			j++;
		}
		out.add_column(value, nms[i]);
	}
	return(out);
}


SpatDataFrame SpatRaster::zonal_poly(SpatVector x, std::string fun, bool weights, bool exact, bool touches,bool small, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	std::string gtype = x.type();
	if (gtype != "polygons") {
		out.setError("SpatVector must have polygon geometry");
		return out;
	}

	if (!hasValues()) {
		out.setError("raster has no values");
		return out;
	}

	if ((weights || exact)) {
		if ((fun != "mean") && (fun!="min") && (fun!="max")  && (fun!="sum")) {
			out.setError("fun should be 'min', 'max', 'sum' or 'mean' when using weights/exact");
			return out;
		}
	}

	if (!haveseFun(fun)) {
		out.setError("Unknown function: " + fun);
		return out;
	}
	std::function<double(std::vector<double>&, size_t, size_t)> zfun;
	if (!getseFun(zfun, fun, narm)) {
		out.setError("Unknown function");
		return out;
	}

    unsigned nl = nlyr();
    unsigned ng = x.size();

	std::vector<std::vector<double>> zv(nl, std::vector<double>(ng));

    SpatRaster r = geometry(1);
    for (size_t i=0; i<ng; i++) {
		SpatGeom g = x.getGeom(i);
		SpatVector p(g);
		p.srs = x.srs;
		std::vector<double> cell, wgt;
		if (weights) {
			rasterizeCellsWeights(cell, wgt, p, opt);
		} else if (exact) {
			rasterizeCellsExact(cell, wgt, p, opt);
		} else {
			cell = rasterizeCells(p, touches, small, opt);
        }

		std::vector<std::vector<double>> e = extractCell(cell, opt);
 		if ((weights || exact) && fun == "mean") {
			if (narm) {
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						if (!std::isnan(e[j][k])) {
							wsum += wgt[k];
							vsum += (e[j][k] * wgt[k]);
						}
					}
					zv[j][i] = vsum / wsum;
				}
			} else {
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						wsum += wgt[k];
						vsum += (e[j][k] * wgt[k]);
					}
					zv[j][i] = vsum / wsum;
				}
			}
 		} else if ((weights || exact) && fun == "sum") {
			if (narm) {
				for (size_t j=0; j<nl; j++) {
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						if (!std::isnan(e[j][k])) {
							vsum += (e[j][k] * wgt[k]);
						}
					}
					zv[j][i] = vsum;
				}
			} else {
				for (size_t j=0; j<nl; j++) {
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						vsum += (e[j][k] * wgt[k]);
					}
					zv[j][i] = vsum;
				}
			}

		} else {
			for (size_t j=0; j<nl; j++) {
				zv[j][i] = zfun(e[j], 0, e[j].size());
			}
		}
	}
	std::vector<std::string> nms = getNames();
	for (size_t j=0; j<nl; j++) {
		out.add_column(zv[j], nms[j]);
	}

	return out;
}


std::vector<double> tabfun(std::vector<double> x, std::vector<double> w) {
//	if (w.size() == 0) {
		std::map<double, size_t> tab = table(x);
		return table2vector(tab);
//	} else {

//	}
}


std::vector<std::vector<double>> SpatRaster::zonal_poly_table(SpatVector x, bool weights, bool exact, bool touches, bool small, bool narm, SpatOptions &opt) {

	std::vector<std::vector<double>> out;
	std::string gtype = x.type();
	if (gtype != "polygons") {
		setError("SpatVector must have polygon geometry");
		return out;
	}

	if (!hasValues()) {
		setError("raster has no values");
		return out;
	}

    unsigned nl = nlyr();
	if (nl > 1) {
		SpatOptions ops(opt);
		SpatRaster r = subset({0}, ops);
		out = r.zonal_poly_table(x, weights, exact, touches, small, narm, opt);
		addWarning("only the first layer of the raster is used");
		return out;
	}

    unsigned ng = x.size();
	std::vector<std::vector<double>> zv(nl, std::vector<double>(ng));
	out.resize(ng);
    SpatRaster r = geometry(1);
    for (size_t i=0; i<ng; i++) {
		SpatGeom g = x.getGeom(i);
		SpatVector p(g);
		p.srs = x.srs;
		std::vector<double> cell, wgt;
		if (weights) {
			rasterizeCellsWeights(cell, wgt, p, opt);
		} else if (exact) {
			rasterizeCellsExact(cell, wgt, p, opt);
		} else {
			cell = rasterizeCells(p, touches, small, opt);
        }
		std::vector<std::vector<double>> e = extractCell(cell, opt);
		out[i] = tabfun(e[0], wgt);
	}

	return out;
}


SpatDataFrame SpatRaster::zonal_poly_weighted(SpatVector x, SpatRaster w, bool weights, bool exact, bool touches, bool small, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	std::string gtype = x.type();
	if (gtype != "polygons") {
		out.setError("SpatVector must have polygon geometry");
		return out;
	}

	if (!compare_geom(w, false, true, opt.get_tolerance(), true)) {
		out.setError(getError());
		return(out);
	}
	if (!hasValues()) {
		out.setError("raster has no values");
		return out;
	}
	if (!w.hasValues()) {
		out.setError("raster has no values");
		return out;
	}

    unsigned nl = nlyr();
    unsigned ng = x.size();

	std::vector<std::vector<double>> zv(nl, std::vector<double>(ng));

    SpatRaster r = geometry(1);
    for (size_t i=0; i<ng; i++) {
		SpatGeom g = x.getGeom(i);
		SpatVector p(g);
		p.srs = x.srs;
		std::vector<double> cell, wgt;
		if (weights) {
			rasterizeCellsWeights(cell, wgt, p, opt);
		} else if (exact) {
			rasterizeCellsExact(cell, wgt, p, opt);
		} else {
			cell = rasterizeCells(p, touches, small, opt);
        }

		std::vector<std::vector<double>> e = extractCell(cell, opt);
		std::vector<std::vector<double>> we = w.extractCell(cell, opt);

 		if (weights || exact) {
			if (narm) {
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						if (!std::isnan(e[j][k])) {
							wsum += we[0][k] * wgt[k];
							vsum += (e[j][k] * we[0][k] * wgt[k]);
						}
					}
					zv[j][i] = vsum / wsum;
				}
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						if ((!std::isnan(e[j][k])) && (!std::isnan(we[0][k]))) {
							wsum += we[0][k] * wgt[k];
							vsum += (e[j][k] * we[0][k] * wgt[k]);
						}
					}
					zv[j][i] = vsum / wsum;
				}


			} else {
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						wsum += we[0][k];
						vsum += (e[j][k] * we[0][k]);
					}
					zv[j][i] = vsum / wsum;
				}
			}
		} else {
			if (narm) {
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						if ((!std::isnan(e[j][k])) && (!std::isnan(we[0][k]))) {
							wsum += we[0][k];
							vsum += (e[j][k] * we[0][k]);
						}
					}
					zv[j][i] = vsum / wsum;
				}
			} else {
				for (size_t j=0; j<nl; j++) {
					double wsum = 0;
					double vsum = 0;
					for (size_t k=0; k<e[j].size(); k++) {
						wsum += we[0][k];
						vsum += (e[j][k] * we[0][k]);
					}
					zv[j][i] = vsum / wsum;
				}
			}
		}
	}
	std::vector<std::string> nms = getNames();
	for (size_t j=0; j<nl; j++) {
		out.add_column(zv[j], nms[j]);
	}

	return out;
}


std::vector<double> SpatRaster::crosstab(int digits, bool narm, SpatOptions &opt) {
    std::vector<double> out;
    if (!hasValues()) return out;
    BlockSize bs = getBlockSize(opt);
    unsigned nc = ncol();
    unsigned nl = nlyr();
    SpatReadGuard rg(*this);
    if (!rg.start()) {
        return(out);
    }

    SpatFrequencyTable<std::vector<double>> tab;
    for (size_t i = 0; i < bs.n; i++) {
        unsigned nrc = bs.nrows[i] * nc;
        std::vector<double> v;
        readValues(v, bs.row[i], bs.nrows[i], 0, nc);
        for (size_t j=0; j<nrc; j++) {
            std::vector<double> row(nl);
            bool has_nan = false;
            for (size_t lyr=0; lyr<nl; lyr++) {
                double val = v[lyr*nrc+j];
                if (digits >= 0 && !std::isnan(val)) val = roundn(val, digits);
                if (std::isnan(val)) has_nan = true;
                row[lyr] = val;
            }
            if (narm && has_nan) continue;
            tab[row]++;
        }
    }
    rg.stop();

    std::vector<std::vector<double>> keys;
    for (auto const& p : tab) keys.push_back(p.first);

    std::sort(keys.begin(), keys.end(), [](const std::vector<double>& a, const std::vector<double>& b) {
        for (size_t i = 0; i < a.size(); ++i) {
            if (std::isnan(a[i])) {
                if (!std::isnan(b[i])) return false;
            } else if (std::isnan(b[i])) {
                return true;
            } else if (a[i] < b[i]) {
                return true;
            } else if (a[i] > b[i]) {
                return false;
            }
        }
        return false;
    });

    size_t n = keys.size();
    out.resize(n * (nl + 1));
    size_t k = 0;
    for (size_t i=0; i<n; i++) {
        for (size_t lyr=0; lyr<nl; lyr++) out[k++] = keys[i][lyr];
        out[k++] = (double)tab[keys[i]];
    }
    return(out);
}


// ---- zonal ------------------------------------------------------------------

typedef std::pair<double, double> ZoneKey; // group, zone

// find (or add) the id for a zone. Neighboring cells tend to have the same zone
struct ZoneIndex {
	std::map<ZoneKey, size_t> ids;
	ZoneKey last = {NAN, NAN};
	size_t last_id = 0;
	size_t get(double group, double zone) {
		if ((zone == last.second) && (group == last.first)) return last_id;
		last = {group, zone};
		last_id = ids.insert({last, ids.size()}).first->second;
		return last_id;
	}
};


// zonal for functions that need all values of a zone. See zonal() for the
// functions that can be computed with a simple sum. "this" and z have the same
// geometry, and z and g have a single layer. g has no values if there are no groups
SpatDataFrame SpatRaster::zonal_fun(SpatRaster z, SpatRaster g, std::string fun, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	if (!haveFun(fun)) {
		out.setError(fun + " is not a valid function");
		return out;
	}
	const bool groups = g.hasValues();
	if (groups && (!compare_geom(g, false, false, opt.get_tolerance()))) {
		out.setError(getError());
		return out;
	}
	const size_t nl = nlyr();
	const size_t nc = ncol();
	const bool is_sd = (fun == "sd") || (fun == "std");
	const bool is_modal = fun == "modal";
	const bool collect = !(is_sd || is_modal);
	const size_t maxlyrs = collect ? (size_t) std::max(1.0, std::floor(1.e8 / ncell())) : nl;
	std::function<double(std::vector<double>&, bool)> theFun = getFun(fun);

	ZoneIndex index;
	std::vector<std::vector<double>> result(nl); // by layer, zone id

	opt.ncopies = std::max(opt.ncopies, (size_t)8);

	for (size_t start=0; start<nl; start+=maxlyrs) {
		size_t n = std::min(maxlyrs, nl-start);
		SpatRaster x = *this;
		if (n < nl) {
			std::vector<size_t> lyrs(n);
			std::iota(lyrs.begin(), lyrs.end(), start);
			SpatOptions xopt(opt);
			x = subset(lyrs, xopt);
		}
		SpatReadGuardList rg;
		if (!rg.start(x)) {
			out.setError(x.getError());
			return out;
		}
		if (!rg.start(z)) {
			out.setError(z.getError());
			return out;
		}
		if (groups && (!rg.start(g))) {
			out.setError(g.getError());
			return out;
		}

		std::vector<std::vector<std::vector<double>>> values(collect ? n : 0);
		std::vector<std::vector<SpatFrequencyTable<double>>> counts(is_modal ? n : 0);
		// n, mean, sum of squares
		std::vector<std::vector<double>> m0(is_sd ? n : 0), m1(is_sd ? n : 0), m2(is_sd ? n : 0);

		const size_t nozone = std::numeric_limits<size_t>::max();
		std::vector<double> v, zv, gv;
		std::vector<size_t> id;
		BlockSize bs = x.getBlockSize(opt);
		for (size_t i=0; i<bs.n; i++) {
			size_t off = bs.nrows[i] * nc;
			x.readBlock(v, bs, i);
			z.readBlock(zv, bs, i);
			if (groups) g.readBlock(gv, bs, i);
			if (x.hasError() || z.hasError() || g.hasError()) {
				out.setError("cannot read values");
				return out;
			}
			id.assign(off, nozone);
			for (size_t j=0; j<off; j++) {
				if (std::isnan(zv[j]) || (groups && std::isnan(gv[j]))) continue;
				id[j] = index.get(groups ? gv[j] : 0, zv[j]);
			}
			const size_t nz = index.ids.size();
			for (size_t k=0; k<n; k++) {
				const double *vk = &v[k * off];
				if (is_modal) {
					counts[k].resize(nz);
					for (size_t j=0; j<off; j++) {
						if (id[j] == nozone) continue;
						if (narm && std::isnan(vk[j])) continue;
						counts[k][id[j]][vk[j]]++;
					}
				} else if (is_sd) {
					m0[k].resize(nz, 0);
					m1[k].resize(nz, 0);
					m2[k].resize(nz, 0);
					for (size_t j=0; j<off; j++) {
						if (id[j] == nozone) continue;
						if (narm && std::isnan(vk[j])) continue;
						size_t d = id[j];
						m0[k][d]++;
						double delta = vk[j] - m1[k][d];
						m1[k][d] += delta / m0[k][d];
						m2[k][d] += delta * (vk[j] - m1[k][d]);
					}
				} else {
					values[k].resize(nz);
					for (size_t j=0; j<off; j++) {
						if (id[j] == nozone) continue;
						if (narm && std::isnan(vk[j])) continue;
						values[k][id[j]].push_back(vk[j]);
					}
				}
			}
		}
		rg.stop();

		const size_t nz = index.ids.size();
		for (size_t k=0; k<n; k++) {
			std::vector<double> &r = result[start + k];
			r.assign(nz, NAN);
			for (size_t d=0; d<nz; d++) {
				if (is_modal) {
					// the lowest value if there are ties
					size_t most = 0;
					for (auto const &p : counts[k][d]) {
						if (std::isnan(p.first)) {
							r[d] = NAN;
							break;
						}
						if ((p.second > most) || ((p.second == most) && (p.first < r[d]))) {
							most = p.second;
							r[d] = p.first;
						}
					}
				} else if (is_sd) {
					double df = fun == "sd" ? m0[k][d] - 1 : m0[k][d];
					if (df > 0) r[d] = std::sqrt(m2[k][d] / df);
				} else {
					r[d] = theFun(values[k][d], false);
					std::vector<double>().swap(values[k][d]);
				}
			}
		}
	}

	if (groups) {
		std::vector<double> layer, zone, group, value;
		for (size_t i=0; i<nl; i++) {
			for (auto const &p : index.ids) {
				layer.push_back(i);
				group.push_back(p.first.first);
				zone.push_back(p.first.second);
				value.push_back(result[i][p.second]);
			}
		}
		out.add_column(layer, "layer");
		out.add_column(zone, "zone");
		out.add_column(group, "group");
		out.add_column(value, "value");
	} else {
		std::vector<std::string> nms = getNames();
		std::vector<double> zone;
		for (auto const &p : index.ids) zone.push_back(p.first.second);
		out.add_column(zone, "zone");
		for (size_t i=0; i<nl; i++) {
			std::vector<double> value;
			value.reserve(zone.size());
			for (auto const &p : index.ids) value.push_back(result[i][p.second]);
			out.add_column(value, nms[i]);
		}
	}
	return out;
}


// ---- frequency tables -------------------------------------------------------

// Counts for each layer and zone. The keys of "zones" are sorted
struct ZoneCounts {
	bool onevalue, round;
	double value;
	int digits;
	// zone, layer
	std::map<double, std::vector<SpatFrequencyTable<double>>> tabs;
	std::map<double, std::vector<double>> counts;
	size_t nl;

	ZoneCounts(size_t _nl, bool _round, int _digits, bool _onevalue, double _value) :
		onevalue(_onevalue), round(_round), value(_value), digits(_digits), nl(_nl) {
		if (round && !std::isnan(value)) value = roundn(value, digits);
	}
	void add_zone(double zone) {
		if (onevalue) {
			auto &x = counts[zone];
			if (x.empty()) x.resize(nl, 0);
		} else {
			auto &x = tabs[zone];
			if (x.empty()) x.resize(nl);
		}
	}
	// add to a zone that exists
	void add(double zone, size_t lyr, double v) {
		if (round && !std::isnan(v)) v = roundn(v, digits);
		if (onevalue) {
			if ((v == value) || (std::isnan(v) && std::isnan(value))) counts[zone][lyr]++;
		} else if (!std::isnan(v)) {
			tabs[zone][lyr][v]++;
		}
	}
	// layer, zone, value, count
	std::vector<std::vector<double>> get() {
		std::vector<std::vector<double>> out(4);
		for (size_t i=0; i<nl; i++) {
			if (onevalue) {
				for (auto const &p : counts) {
					out[0].push_back(i);
					out[1].push_back(p.first);
					out[2].push_back(value);
					out[3].push_back(p.second[i]);
				}
			} else {
				for (auto const &p : tabs) {
					std::vector<std::pair<double, size_t>> x(p.second[i].begin(), p.second[i].end());
					std::sort(x.begin(), x.end());
					for (auto const &q : x) {
						out[0].push_back(i);
						out[1].push_back(p.first);
						out[2].push_back(q.first);
						out[3].push_back(q.second);
					}
				}
			}
		}
		return out;
	}
};


// Frequency table by zone, for the zones in the first layer of z.
// onevalue: only count the cells that are equal to "value" (that can be NAN)
// Returns four columns: layer (zero-based; always zero if bylayer=false), zone, value, count
std::vector<std::vector<double>> SpatRaster::freq_zones(SpatRaster z, bool bylayer, bool round, int digits, bool onevalue, double value, SpatOptions &opt) {

	std::vector<std::vector<double>> out(4);
	if (!(hasValues() && z.hasValues())) {
		setError("the raster has no values");
		return out;
	}
	if (z.nlyr() > 1) {
		SpatOptions xopt(opt);
		z = z.subset({0}, xopt);
	}
	if (!compare_geom(z, false, false, opt.get_tolerance())) {
		return out;
	}
	SpatReadGuard rg(*this);
	if (!rg.start()) return out;
	SpatReadGuard z_rg(z);
	if (!z_rg.start()) {
		setError(z.getError());
		return out;
	}
	const size_t nl = nlyr();
	const size_t nc = ncol();
	ZoneCounts tab(bylayer ? nl : 1, round, digits, onevalue, value);
	BlockSize bs = getBlockSize(opt);
	std::vector<double> v, zv;
	for (size_t i=0; i<bs.n; i++) {
		readBlock(v, bs, i);
		z.readBlock(zv, bs, i);
		if (z.hasError()) setError(z.getError());
		if (hasError()) return out;
		size_t off = bs.nrows[i] * nc;
		double last = NAN;
		for (size_t j=0; j<off; j++) {
			if (std::isnan(zv[j])) continue;
			if (zv[j] != last) {
				last = zv[j];
				tab.add_zone(last);
			}
		}
		for (size_t k=0; k<nl; k++) {
			for (size_t j=0; j<off; j++) {
				if (!std::isnan(zv[j])) tab.add(zv[j], bylayer ? k : 0, v[k*off + j]);
			}
		}
	}
	return tab.get();
}


// Cells for many geometries. The cells are kept until there are many, such that
// the raster is read once (or a few times), and not for each geometry
struct GeomCells {
	std::vector<double> cell, weight;
	std::vector<uint32_t> id;
	const size_t maxsize = 10000000;

	void add(size_t i, const std::vector<double> &cells, const std::vector<double> &weights) {
		for (size_t j=0; j<cells.size(); j++) {
			if (std::isnan(cells[j])) continue;
			cell.push_back(cells[j]);
			id.push_back(i);
			if (!weights.empty()) weight.push_back(weights[j]);
		}
	}
	bool full() const { return cell.size() >= maxsize; }
	void clear() {
		cell.clear();
		weight.clear();
		id.clear();
	}

	// use f(k, values, j, n) for each cell. The value for layer i is values[j + i*n]
	template <typename F>
	bool visit(SpatRaster &x, SpatOptions &opt, F f) {
		if (cell.empty()) return true;
		std::vector<size_t> ord(cell.size());
		std::iota(ord.begin(), ord.end(), 0);
		std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) {
			return cell[a] < cell[b] || ((cell[a] == cell[b]) && (a < b));
		});
		SpatReadGuard rg(x);
		if (!rg.start()) return false;
		BlockSize bs = x.getBlockSize(opt);
		const size_t nc = x.ncol();
		size_t start = 0;
		std::vector<double> v;
		for (size_t i=0; (i<bs.n) && (start < ord.size()); i++) {
			size_t endrow = bs.row[i] + bs.nrows[i];
			size_t end = start;
			size_t mincol = nc;
			size_t maxcol = 0;
			while ((end < ord.size()) && (cell[ord[end]] < ((double)endrow * nc))) {
				size_t col = ((size_t)cell[ord[end]]) % nc;
				mincol = std::min(mincol, col);
				maxcol = std::max(maxcol, col);
				end++;
			}
			if (end == start) continue;
			size_t row1 = ((size_t)cell[ord[start]]) / nc;
			size_t row2 = ((size_t)cell[ord[end-1]]) / nc;
			size_t ncols = maxcol - mincol + 1;
			size_t n = (row2 - row1 + 1) * ncols;
			x.readValues(v, row1, row2 - row1 + 1, mincol, ncols);
			if (x.hasError()) return false;
			for (; start<end; start++) {
				size_t c = cell[ord[start]];
				f(ord[start], v, (c / nc - row1) * ncols + c % nc - mincol, n);
			}
		}
		return true;
	}
};


// Frequency table for polygons (or lines or points). These can overlap.
// See freq_zones. The zone is the zero-based index of the geometry
std::vector<std::vector<double>> SpatRaster::freq_geom(SpatVector z, bool bylayer, bool round, int digits, bool onevalue, double value, bool touches, SpatOptions &opt) {

	std::vector<std::vector<double>> out(4);
	if (!hasValues()) {
		setError("the raster has no values");
		return out;
	}
	const size_t nl = nlyr();
	ZoneCounts tab(bylayer ? nl : 1, round, digits, onevalue, value);
	GeomCells gc;
	auto add = [&](size_t k, const std::vector<double> &v, size_t j, size_t n) {
		for (size_t i=0; i<nl; i++) tab.add(gc.id[k], bylayer ? i : 0, v[j + i*n]);
	};

	const bool points = z.type() == "points";
	SpatExtent e = getExtent();
	const size_t ng = z.size();
	for (size_t i=0; i<ng; i++) {
		SpatVector p = z.subset_rows((int)i);
		SpatExtent pe = p.getExtent();
		if ((pe.xmin > e.xmax) || (pe.xmax < e.xmin) || (pe.ymin > e.ymax) || (pe.ymax < e.ymin)) continue;
		std::vector<double> cells;
		if (points) {
			std::vector<std::vector<double>> xy = p.coordinates();
			cells = cellFromXY(xy[0], xy[1]);
			// points that are not on the raster. NAN cannot be sorted
			cells.erase(std::remove_if(cells.begin(), cells.end(), [](double d) { return std::isnan(d); }), cells.end());
			std::sort(cells.begin(), cells.end());
			cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
		} else {
			SpatOptions xopt(opt);
			cells = rasterizeCells(p, touches, false, xopt);
		}
		tab.add_zone(i);
		gc.add(i, cells, {});
		if (gc.full()) {
			if (!gc.visit(*this, opt, add)) return out;
			gc.clear();
		}
	}
	if (!gc.visit(*this, opt, add)) return out;
	return tab.get();
}


// The number of cells, or the sum of the weights, for each combination of the
// values of the layers, for each polygon or line. Cells that are NAN in any of
// the layers are not used.
// Returns columns with the (zero-based) index of the geometry, the values of each
// layer, and the counts
std::vector<std::vector<double>> SpatRaster::extract_table(SpatVector v, bool touches, bool small, bool weights, bool exact, SpatOptions &opt) {

	const size_t nl = nlyr();
	std::vector<std::vector<double>> out(nl + 2);
	if (!hasValues()) {
		setError("raster has no values");
		return out;
	}
	std::string gtype = v.type();
	if (gtype == "points") {
		setError("not available for points");
		return out;
	}
	if (!source[0].srs.is_same(v.srs, true)) {
		v = v.project(getSRS("wkt"), false);
		addWarning("transforming vector data to the CRS of the raster");
	}
	const bool weighted = weights || exact;
	const size_t ng = v.size();
	std::vector<SpatHashMap<std::vector<double>, double>> tab(ng);
	GeomCells gc;
	std::vector<double> key(nl);
	auto add = [&](size_t k, const std::vector<double> &x, size_t j, size_t n) {
		for (size_t i=0; i<nl; i++) {
			key[i] = x[j + i*n];
			if (std::isnan(key[i])) return;
		}
		tab[gc.id[k]][key] += weighted ? gc.weight[k] : 1;
	};

	for (size_t i=0; i<ng; i++) {
		SpatVector p = v.subset_rows((int)i);
		std::vector<double> cells, wgt;
		SpatOptions xopt(opt);
		if (weighted) {
			if (gtype == "lines") {
				rasterizeLinesLength(cells, wgt, p, xopt);
			} else if (exact) {
				rasterizeCellsExact(cells, wgt, p, xopt);
			} else {
				rasterizeCellsWeights(cells, wgt, p, xopt);
			}
		} else {
			cells = rasterizeCells(p, touches, small, xopt);
		}
		if (hasError()) return out;
		gc.add(i, cells, wgt);
		if (gc.full()) {
			if (!gc.visit(*this, opt, add)) return out;
			gc.clear();
		}
	}
	if (!gc.visit(*this, opt, add)) return out;

	for (size_t i=0; i<ng; i++) {
		std::vector<std::pair<std::vector<double>, double>> x(tab[i].begin(), tab[i].end());
		// the first layer varies fastest
		std::sort(x.begin(), x.end(), [](const std::pair<std::vector<double>, double> &a, const std::pair<std::vector<double>, double> &b) {
			return std::lexicographical_compare(a.first.rbegin(), a.first.rend(), b.first.rbegin(), b.first.rend());
		});
		for (auto const &p : x) {
			out[0].push_back(i);
			for (size_t j=0; j<nl; j++) out[j+1].push_back(p.first[j]);
			out[nl+1].push_back(p.second);
		}
	}
	return out;
}


// ---- covariance and correlation between layers ---------------------------------

// Sums over cells for each pair of layers i and j
struct PairStats {
	size_t nl;
	bool pairwise;
	std::vector<double> n, mean, sumw; // for i, considering the cells used for i and j
	std::vector<double> sxy, sxx;
};

// Two passes over the data. The first to get the means, the second to get the
// sums of squares and products of the deviations.
// everything: cells with missing values are used, so that the result is NAN
// pairwise: use the cells that are not NAN in both layers
static bool pair_stats(SpatRaster &x, SpatRaster &w, bool narm, bool pairwise, PairStats &p, SpatOptions &opt, std::string &msg) {

	const size_t nl = x.nlyr();
	const size_t nc = x.ncol();
	const bool weighted = w.hasValues();
	p.nl = nl;
	p.pairwise = pairwise;
	size_t nn = nl * nl;
	p.n.assign(nn, 0);
	p.sumw.assign(nn, 0);
	p.mean.assign(nn, 0);
	p.sxy.assign(nn, 0);
	p.sxx.assign(nn, 0);

	SpatReadGuard rg(x);
	if (!rg.start()) {
		msg = x.getError();
		return false;
	}
	SpatReadGuard w_rg;
	if (weighted) {
		if (!w_rg.start(w)) {
			msg = w.getError();
			return false;
		}
	}
	BlockSize bs = x.getBlockSize(opt);

	std::vector<double> v, wv;
	for (size_t pass=0; pass<2; pass++) {
		if (pass == 1) {
			for (size_t i=0; i<nn; i++) {
				p.mean[i] = p.n[i] > 0 ? p.mean[i] / p.sumw[i] : NAN;
			}
		}
		for (size_t b=0; b<bs.n; b++) {
			if ((pass == 0) || (bs.n > 1)) {
				x.readBlock(v, bs, b);
				if (x.hasError()) {
					msg = x.getError();
					return false;
				}
				if (weighted) {
					w.readBlock(wv, bs, b);
					if (w.hasError()) {
						msg = w.getError();
						return false;
					}
				}
			}
			const size_t off = bs.nrows[b] * nc;
			for (size_t i=0; i<nl; i++) {
				const double *vi = &v[i * off];
				if (!pairwise) {
					// the statistics for a layer do not depend on the other layer
					size_t ii = i * nl + i;
					if (pass == 0) {
						double s=0, sw=0, n=0;
						for (size_t k=0; k<off; k++) {
							double wk = weighted ? wv[k] : 1;
							double y = weighted ? vi[k] * wk : vi[k];
							if (narm) {
								// the weights of all cells are used, also if the value is missing
								if (weighted && !std::isnan(wk)) sw += wk;
								if (std::isnan(y)) continue;
							} else {
								sw += wk;
							}
							s += y;
							n++;
						}
						p.mean[ii] += s;
						p.sumw[ii] += (weighted || !narm) ? sw : n;
						p.n[ii] += n;
						continue;
					}
					double mi = p.mean[ii];
					for (size_t j=i; j<nl; j++) {
						const double *vj = &v[j * off];
						double mj = p.mean[j * nl + j];
						double s = 0;
						for (size_t k=0; k<off; k++) {
							double y = (vi[k] - mi) * (vj[k] - mj);
							if (weighted) y *= wv[k];
							if (narm && std::isnan(y)) continue;
							s += y;
						}
						p.sxy[i * nl + j] += s;
					}
					continue;
				}
				for (size_t j=i; j<nl; j++) {
					const double *vj = &v[j * off];
					size_t ij = i * nl + j;
					size_t ji = j * nl + i;
					if (pass == 0) {
						double si=0, sj=0, sw=0, n=0;
						for (size_t k=0; k<off; k++) {
							if (std::isnan(vi[k]) || std::isnan(vj[k])) continue;
							double wk = weighted ? wv[k] : 1;
							if (std::isnan(wk)) continue;
							si += vi[k] * wk;
							sj += vj[k] * wk;
							sw += wk;
							n++;
						}
						p.mean[ij] += si;
						p.sumw[ij] += sw;
						p.n[ij] += n;
						if (i != j) {
							p.mean[ji] += sj;
							p.sumw[ji] += sw;
							p.n[ji] += n;
						}
					} else {
						double mi = p.mean[ij];
						double mj = p.mean[ji];
						double sxy=0, sxx=0, syy=0;
						for (size_t k=0; k<off; k++) {
							double a = vi[k] - mi;
							double c = vj[k] - mj;
							double wk = weighted ? wv[k] : 1;
							double y = a * c * wk;
							if (std::isnan(y)) continue;
							sxy += y;
							sxx += a * a * wk;
							syy += c * c * wk;
						}
						p.sxy[ij] += sxy;
						p.sxx[ij] += sxx;
						if (i != j) p.sxx[ji] += syy;
					}
				}
			}
		}
	}

	if (!pairwise) {
		for (size_t i=0; i<nl; i++) {
			size_t ii = i * nl + i;
			for (size_t j=0; j<nl; j++) {
				size_t ij = i * nl + j;
				p.n[ij] = p.n[ii];
				p.sumw[ij] = p.sumw[ii];
				p.mean[ij] = p.mean[ii];
				p.sxx[ij] = p.sxy[ii];
			}
		}
	}
	for (size_t i=0; i<nl; i++) {
		for (size_t j=0; j<i; j++) p.sxy[i * nl + j] = p.sxy[j * nl + i];
	}
	return true;
}


// Covariance between all pairs of layers. Returns three matrices: the
// covariance, the mean (of the row layer, given the cells that were used for
// the column layer), and the number of cells (or the sum of the weights).
// w: a single layer with weights, or a SpatRaster without values
std::vector<std::vector<double>> SpatRaster::layerCov(SpatRaster w, std::string use, bool asSample, SpatOptions &opt) {

	std::vector<std::vector<double>> out(3);
	if (!hasValues()) {
		setError("SpatRaster has no values");
		return out;
	}
	const size_t nl = nlyr();
	const bool weighted = w.hasValues();
	if (weighted) {
		if (w.nlyr() != 1) {
			setError("the weights must have a single layer");
			return out;
		}
		if (!compare_geom(w, false, false, opt.get_tolerance())) {
			return out;
		}
	}

	SpatOptions xopt(opt);
	SpatRaster x = *this;
	if (use == "complete.obs") {
		SpatRaster y = *this;
		if (weighted) y.source.insert(y.source.end(), w.source.begin(), w.source.end());
		SpatRaster m = y.anynan(false, xopt);
		x = mask(m, false, 1, NAN, xopt);
		if (x.hasError()) {
			setError(x.getError());
			return out;
		}
		if (weighted) {
			w = w.mask(m, false, 1, NAN, xopt);
			if (w.hasError()) {
				setError(w.getError());
				return out;
			}
		}
	}

	PairStats p;
	std::string msg;
	if (!pair_stats(x, w, use != "everything", use == "pairwise.complete.obs", p, opt, msg)) {
		setError(msg);
		return out;
	}
	if ((!weighted) && ((use == "complete.obs") || (use == "masked.complete"))) {
		// the number of cells in the first layer
		std::fill(p.n.begin(), p.n.end(), p.n[0]);
	}
	std::vector<double> &n = weighted ? p.sumw : p.n;
	out[0].resize(nl * nl);
	for (size_t i=0; i<out[0].size(); i++) {
		out[0][i] = p.n[i] > 0 ? p.sxy[i] / (n[i] - asSample) : NAN;
	}
	out[1] = p.mean;
	out[2] = n;
	return out;
}


std::vector<std::vector<double>> SpatRaster::layerCor(std::string fun, std::string use, bool asSample, SpatOptions &opt) {

	std::vector<std::vector<double>> out(3);
	if (!hasValues()) {
		setError("SpatRaster has no values");
		return(out);
	}
	size_t nl = nlyr();
	if (nl < 2) {
		setError("SpatRaster must have at least two layers");
		return(out);
	}

	// "use" is one of "everything", "complete.obs", "pairwise.complete.obs", "masked.complete"
	if (use == "complete.obs") {
		SpatOptions sopt(opt);
		SpatRaster m = anynan(false, sopt);
		SpatRaster x = mask(m, false, 1, NAN, sopt);
		if (x.hasError()) {
			setError(x.getError());
			return out;
		}
		out = x.layerCor(fun, "masked.complete", asSample, opt);
		if (x.hasError()) {
			setError(x.getError());
		}
		return out;
	}

	if (fun != "cor") return out;

	PairStats p;
	std::string msg;
	SpatRaster w;
	if (!pair_stats(*this, w, use != "everything", use == "pairwise.complete.obs", p, opt, msg)) {
		setError(msg);
		return out;
	}
	out[0].resize(nl*nl, 1);
	out[1].resize(nl*nl, NAN);
	out[2].resize(nl*nl, NAN);
	for (size_t i=0; i<nl; i++) {
		for (size_t j=0; j<nl; j++) {
			if (i == j) continue;
			size_t ij = i * nl + j;
			size_t ji = j * nl + i;
			double n = p.n[std::min(ij, ji)];
			double sdi = std::sqrt(p.sxx[ij] / (p.n[ij] - 1));
			double sdj = std::sqrt(p.sxx[ji] / (p.n[ji] - 1));
			// the standard deviations are for a sample, so asSample must not affect this 
			out[0][ij] = p.sxy[ij] / ((n - 1) * sdi * sdj);
			out[1][ij] = p.mean[ij];
			out[2][ij] = p.n[ij];
		}
	}
	return out;
}


// ---- regression ----------------------------------------------------------------

// Ordinary least squares by Householder QR decomposition with limited column
// pivoting (as in LINPACK dqrdc2, that is used by R lm). Variables that are a
// linear combination of the variables before them are not used. Their
// coefficients are "aliased" (zero, or NAN if you want these to be missing).
class SpatOLS {
	public:
		// x has n rows and p columns, stored by column. It is overwritten
		void decompose(std::vector<double> &x, size_t n, size_t p);
		// y has n values and is overwritten; b gets p values
		void solve(std::vector<double> &y, double *b, double aliased=0) const;
		// the p * n matrix (by row) such that b = H y
		std::vector<double> hat(double aliased=0) const;
		size_t rank() const { return k; }
	private:
		std::vector<double> qr, qraux, work1, work2;
		std::vector<size_t> pivot;
		size_t n=0, p=0, k=0;
};


void SpatOLS::decompose(std::vector<double> &x, size_t nrows, size_t ncols) {

	n = nrows;
	p = ncols;
	qr.swap(x);
	qraux.assign(p, 0);
	work1.assign(p, 0);
	work2.assign(p, 0);
	pivot.resize(p);
	std::iota(pivot.begin(), pivot.end(), 0);

	const double tol = 1e-07;
	double *q = qr.data();

	auto colnorm = [&](size_t j, size_t start) {
		double s = 0;
		const double *v = q + j * n;
		for (size_t i=start; i<n; i++) s += v[i] * v[i];
		return std::sqrt(s);
	};

	for (size_t j=0; j<p; j++) {
		qraux[j] = colnorm(j, 0);
		work1[j] = qraux[j];
		work2[j] = qraux[j] == 0 ? 1 : qraux[j];
	}

	k = p;
	size_t lup = std::min(n, p);
	for (size_t l=0; l<lup; l++) {
		// move columns with a negligible norm to the end
		while ((l < k) && (qraux[l] < (work2[l] * tol))) {
			std::rotate(qr.begin() + l*n, qr.begin() + (l+1)*n, qr.begin() + p*n);
			std::rotate(pivot.begin() + l, pivot.begin() + l + 1, pivot.end());
			std::rotate(qraux.begin() + l, qraux.begin() + l + 1, qraux.end());
			std::rotate(work1.begin() + l, work1.begin() + l + 1, work1.end());
			std::rotate(work2.begin() + l, work2.begin() + l + 1, work2.end());
			k--;
		}
		if (l == (n-1)) break;
		double *ql = q + l * n;
		double nrm = colnorm(l, l);
		if (nrm == 0) continue;
		if (ql[l] < 0) nrm = -nrm;
		for (size_t i=l; i<n; i++) ql[i] /= nrm;
		ql[l] += 1;
		for (size_t j=l+1; j<p; j++) {
			double *qj = q + j * n;
			double t = 0;
			for (size_t i=l; i<n; i++) t -= ql[i] * qj[i];
			t /= ql[l];
			for (size_t i=l; i<n; i++) qj[i] += t * ql[i];
			if (qraux[j] == 0) continue;
			double r = std::abs(qj[l]) / qraux[j];
			t = std::max(1 - r*r, 0.0);
			if (t < 1e-6) {
				qraux[j] = colnorm(j, l+1);
				work1[j] = qraux[j];
			} else {
				qraux[j] *= std::sqrt(t);
			}
		}
		qraux[l] = ql[l];
		ql[l] = -nrm;
	}
	k = std::min(k, n);
}


void SpatOLS::solve(std::vector<double> &y, double *b, double aliased) const {
	const double *q = qr.data();
	size_t ju = std::min(k, n-1);
	for (size_t j=0; j<ju; j++) {
		if (qraux[j] == 0) continue;
		const double *qj = q + j * n;
		double t = -qraux[j] * y[j];
		for (size_t i=j+1; i<n; i++) t -= qj[i] * y[i];
		t /= qraux[j];
		y[j] += t * qraux[j];
		for (size_t i=j+1; i<n; i++) y[i] += t * qj[i];
	}
	for (size_t j=0; j<p; j++) b[pivot[j]] = aliased;
	for (size_t jj=k; jj>0; jj--) {
		size_t j = jj - 1;
		const double *qj = q + j * n;
		y[j] /= qj[j];
		for (size_t i=0; i<j; i++) y[i] -= y[j] * qj[i];
		b[pivot[j]] = y[j];
	}
}


std::vector<double> SpatOLS::hat(double aliased) const {
	std::vector<double> out(p * n);
	std::vector<double> y(n), b(p);
	for (size_t i=0; i<n; i++) {
		std::fill(y.begin(), y.end(), 0);
		y[i] = 1;
		solve(y, b.data(), aliased);
		for (size_t j=0; j<p; j++) out[j*n + i] = b[j];
	}
	return out;
}



static void set_regress_names(SpatRaster &out, std::vector<std::string> &nms) {
	if (nms.size() == out.nlyr()) out.setNames(nms);
}


// Regression coefficients for each cell, with the layers as observations.
// mm: model matrix with nlyr() rows, and a column for each coefficient (stored
//     by column). The same for all cells.
// minobs: the minimum number of values that are not NA, if narm=true
SpatRaster SpatRaster::regress(std::vector<double> mm, bool narm, size_t minobs, std::vector<std::string> nms, SpatOptions &opt) {

	size_t n = nlyr();
	size_t p = mm.size() / n;
	SpatRaster out = geometry(std::max(p, (size_t)1), false, false);
	if ((p == 0) || (mm.size() != (n * p))) {
		out.setError("the number of rows of the model matrix does not match the number of layers");
		return out;
	}
	if (!hasValues()) {
		out.setError("the raster has no values");
		return out;
	}
	set_regress_names(out, nms);
	minobs = std::max(minobs, (size_t)1);

	// observations for which the model matrix is not complete
	std::vector<char> bad(n, 0);
	size_t nbad = 0;
	for (size_t i=0; i<n; i++) {
		for (size_t j=0; j<p; j++) {
			if (!std::isfinite(mm[j*n + i])) bad[i] = 1;
		}
		nbad += bad[i];
	}

	std::vector<double> H;
	if (nbad == 0) {
		SpatOLS m;
		std::vector<double> x = mm;
		m.decompose(x, n, p);
		H = m.hat();
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}
	opt.ncopies = std::max(opt.ncopies, (size_t)(4 * (1 + n / p)));
	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	// matrices for the patterns of missing values that were found before
	std::unordered_map<std::string, std::vector<double>> cache;

	size_t nc = ncol();
	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		size_t off = out.bs.nrows[i] * nc;
		std::vector<double> b(off * p, 0);
		std::vector<char> isna(off, nbad > 0);
		for (size_t k=0; k<n; k++) {
			const double *y = &v[k*off];
			for (size_t j=0; j<off; j++) {
				if (std::isnan(y[j])) isna[j] = 1;
			}
		}

		for (size_t q=0; q<p; q++) {
			double *bq = &b[q*off];
			if (nbad == 0) {
				for (size_t k=0; k<n; k++) {
					const double h = H[q*n + k];
					const double *y = &v[k*off];
					for (size_t j=0; j<off; j++) bq[j] += h * y[j];
				}
			}
			for (size_t j=0; j<off; j++) {
				if (isna[j]) bq[j] = NAN;
			}
		}

		if (narm) {
			std::string key(n, '0');
			for (size_t j=0; j<off; j++) {
				if (!isna[j]) continue;
				size_t m = 0;
				for (size_t k=0; k<n; k++) {
					bool ok = !(bad[k] || std::isnan(v[k*off + j]));
					key[k] = ok ? '1' : '0';
					m += ok;
				}
				if (m < minobs) continue;
				auto it = cache.find(key);
				if (it == cache.end()) {
					if (cache.size() >= 1000) cache.clear();
					std::vector<double> x;
					x.reserve(m * p);
					for (size_t q=0; q<p; q++) {
						for (size_t k=0; k<n; k++) {
							if (key[k] == '1') x.push_back(mm[q*n + k]);
						}
					}
					SpatOLS f;
					f.decompose(x, m, p);
					it = cache.emplace(key, f.hat()).first;
				}
				const std::vector<double> &HH = it->second;
				for (size_t q=0; q<p; q++) {
					double s = 0;
					size_t kk = q * m;
					for (size_t k=0; k<n; k++) {
						if (key[k] == '1') {
							s += HH[kk] * v[k*off + j];
							kk++;
						}
					}
					b[q*off + j] = s;
				}
			}
		}
		if (!out.writeBlock(b, i)) return out;
	}
	rg.stop();
	wg.stop();
	return out;
}


// Regression coefficients for each cell, with the layers as observations. The
// independent variable is another SpatRaster.
// powers: the terms of the model. 0 is the intercept, 1 is x, 2 is x^2, ...
SpatRaster SpatRaster::regress_raster(SpatRaster x, std::vector<int> powers, bool narm, std::vector<std::string> nms, SpatOptions &opt) {

	size_t n = nlyr();
	size_t p = powers.size();
	SpatRaster out = geometry(std::max(p, (size_t)1), false, false);
	if (p == 0) {
		out.setError("the model has no terms");
		return out;
	}
	if (x.nlyr() != n) {
		out.setError("x and y must have the same number of layers");
		return out;
	}
	if (!(hasValues() && x.hasValues())) {
		out.setError("both rasters must have values");
		return out;
	}
	if (!out.compare_geom(x, false, true, opt.get_tolerance())) {
		return out;
	}
	set_regress_names(out, nms);

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return out;
	}
	opt.ncopies = std::max(opt.ncopies, (size_t)(4 * (1 + 2 * n / p)));
	std::vector<std::string> fnames = filenames();
	std::vector<std::string> xf = x.filenames();
	fnames.insert(fnames.end(), xf.begin(), xf.end());
	SpatWriteGuard wg(out);
	if (!wg.start(opt, fnames)) {
		return out;
	}

	size_t nc = ncol();
	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> vy, vx;
		readBlock(vy, out.bs, i);
		x.readBlock(vx, out.bs, i);
		size_t off = out.bs.nrows[i] * nc;
		std::vector<double> b(off * p, NAN);

		auto kernel = [&](size_t begin, size_t end) {
			SpatOLS m;
			std::vector<double> mx, xx, yy;
			std::vector<double> cf(p);
			for (size_t j=begin; j<end; j++) {
				xx.resize(0);
				yy.resize(0);
				bool missing = false;
				for (size_t k=0; k<n; k++) {
					size_t c = k * off + j;
					if (std::isnan(vx[c]) || std::isnan(vy[c])) {
						missing = true;
						if (!narm) break;
					} else {
						xx.push_back(vx[c]);
						yy.push_back(vy[c]);
					}
				}
				if (xx.empty() || (missing && !narm)) continue;
				mx.resize(0);
				for (size_t q=0; q<p; q++) {
					for (size_t k=0; k<xx.size(); k++) {
						mx.push_back(powers[q] == 0 ? 1 : (powers[q] == 1 ? xx[k] : std::pow(xx[k], powers[q])));
					}
				}
				m.decompose(mx, yy.size(), p);
				m.solve(yy, cf.data());
				for (size_t q=0; q<p; q++) b[q*off + j] = cf[q];
			}
		};

#if defined(USE_TBB)
		if (opt.parallel && (off * n > 10000)) {
			terra_parallel_for(opt, tbb::blocked_range<size_t>(0, off),
				[&](const tbb::blocked_range<size_t> &r) { kernel(r.begin(), r.end()); });
		} else {
			kernel(0, off);
		}
#else
		kernel(0, off);
#endif
		if (!out.writeBlock(b, i)) return out;
	}
	rg.stop();
	x_rg.stop();
	wg.stop();
	return out;
}


// Local regression coefficients, using the cells in a moving window as
// observations. The first layer is the dependent variable, the other layers
// are the independent variables.
// w: weights, stored by row. Cells with a weight of zero (or NAN) are not used
// The coefficients of aliased variables are zero, or NAN if there are weights.
SpatRaster SpatRaster::focalReg(std::vector<double> w, size_t wrow, size_t wcol, bool intercept, bool narm, double fillvalue, std::vector<std::string> nms, SpatOptions &opt) {

	size_t nl = nlyr();
	size_t p = nl - 1 + intercept;
	SpatRaster out = geometry(std::max(p, (size_t)1), false, false);
	if (nl < 2) {
		out.setError("x must have at least 2 layers");
		return out;
	}
	if (!hasValues()) {
		out.setError("the raster has no values");
		return out;
	}
	std::vector<size_t> id;
	std::vector<double> wgt;
	std::string msg = check_window(w, wrow, wcol, true, id, wgt);
	if (!msg.empty()) {
		out.setError(msg);
		return out;
	}
	set_regress_names(out, nms);
	bool weighted = false;
	for (double d : wgt) weighted = weighted || (d != 1);
	for (double &d : wgt) d = std::sqrt(d);
	const double aliased = weighted ? NAN : 0;

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}
	opt.ncopies = std::max(opt.ncopies, (size_t)8);
	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	const size_t nc = ncol();
	const size_t nw = id.size();
	const size_t hr = wrow / 2;
	const size_t hc = wcol / 2;
	const size_t pnc = nc + 2 * hc;

	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> v;
		readPadded(v, out.bs.row[i], out.bs.nrows[i], hr, hc, fillvalue);
		const size_t nr = out.bs.nrows[i];
		const size_t off = nr * nc;
		const size_t poff = (nr + 2 * hr) * pnc;
		std::vector<double> b(off * p, NAN);

		auto kernel = [&](size_t begin, size_t end) {
			SpatOLS m;
			std::vector<double> mx, y, cf(p);
			std::vector<size_t> use;
			for (size_t r=begin; r<end; r++) {
				for (size_t c=0; c<nc; c++) {
					use.resize(0);
					bool missing = false;
					for (size_t k=0; k<nw; k++) {
						size_t cell = (r + id[k] / wcol) * pnc + c + id[k] % wcol;
						bool ok = true;
						for (size_t q=0; q<nl; q++) {
							if (std::isnan(v[q*poff + cell])) {
								ok = false;
								break;
							}
						}
						if (ok) {
							use.push_back(k);
						} else {
							missing = true;
							if (!narm) break;
						}
					}
					if ((missing && !narm) || (use.size() < p)) continue;
					size_t n = use.size();
					y.resize(n);
					mx.resize(n * p);
					for (size_t k=0; k<n; k++) {
						double sw = wgt[use[k]];
						size_t cell = (r + id[use[k]] / wcol) * pnc + c + id[use[k]] % wcol;
						y[k] = v[cell] * sw;
						if (intercept) mx[k] = sw;
						for (size_t q=1; q<nl; q++) {
							mx[(q-1+intercept)*n + k] = v[q*poff + cell] * sw;
						}
					}
					m.decompose(mx, n, p);
					m.solve(y, cf.data(), aliased);
					for (size_t q=0; q<p; q++) b[q*off + r*nc + c] = cf[q];
				}
			}
		};

#if defined(USE_TBB)
		if (opt.parallel && (nr > 1) && (off * nw * p > 100000)) {
			terra_parallel_for(opt, tbb::blocked_range<size_t>(0, nr, 1),
				[&](const tbb::blocked_range<size_t> &r) { kernel(r.begin(), r.end()); });
		} else {
			kernel(0, nr);
		}
#else
		kernel(0, nr);
#endif
		if (!out.writeBlock(b, i)) return out;
	}
	rg.stop();
	wg.stop();
	return out;
}
