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
#include "recycle.h"
#include "vecmath.h"
#include "vecmathse.h"
#include <cmath>
#include <algorithm>
#include <functional>
#include <map>

#include "math_utils.h"
#include "file_utils.h"
#include "string_utils.h"
#include "sort.h"
#include "spatLookup.h"

#include "tbb_helper.h"
#include <unordered_set>
#include <cstdint>

SpatRaster SpatRaster::lookup_apply(std::vector<double> from_vals, std::vector<double> to_vals, bool others, 
	double othersValue, SpatOptions &opt) {

	SpatRaster out = geometry();

	if (!opt.datatype_set) {
		if ((others && needs_float(othersValue)) || needs_float(to_vals)) {
			opt.datatype = "FLT4S";
			opt.datatype_set = true;
		}
	}

	bool use_direct_lut = false;
	size_t min_v = 0;
	size_t max_v = 0;
	if ((from_vals.size() > 0) && (!std::isnan(from_vals[0]))) {
		min_v = (size_t)from_vals[0];
		max_v = (size_t)from_vals[0];
		bool all_int = true;
		for(double d : from_vals) {
			if (std::isnan(d) || std::floor(d) != d) {
				all_int = false; break;
			}
			if (d < 0) { all_int = false; break; }
			if (d < min_v) min_v = (size_t)d;
			if (d > max_v) max_v = (size_t)d;
		}
		if (all_int) {
			size_t range = max_v - min_v + 1;
			double mem_req_bytes = (double)range * 8.0 + (double)range / 8.0;
			double mem_budget_bytes = opt.get_memmin() * 8.0;

			if (mem_req_bytes < mem_budget_bytes) {
				use_direct_lut = true;
			}
		}
	}

	std::vector<double> lut;
	std::vector<bool> lut_set;
	SpatHashMap<double, double> lookup_map;

	if (use_direct_lut) {
		size_t range = max_v - min_v + 1;
		lut.resize(range);
		lut_set.assign(range, false);
		if (to_vals.size() > 0) {
			recycle(to_vals, from_vals);
			for (size_t j = 0; j < from_vals.size(); j++) {
				size_t idx = (size_t)from_vals[j] - min_v;
				lut[idx] = to_vals[j];
				lut_set[idx] = true;
			}
		}
	} else {
		if (to_vals.size() > 0) {
			recycle(to_vals, from_vals);
			for (size_t j = 0; j < from_vals.size(); j++) {
				lookup_map[from_vals[j]] = to_vals[j];
			}
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}
	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	std::vector<double> v;
	// Per-cell kernels. The bodies are pure functions of v[j] (and read-only
	// state captured from the surrounding scope), so they parallelise cleanly:
	// std::unordered_map::find is thread-safe for concurrent reads, and lut /
	// lut_set are not mutated after the setup above.
	auto kernel_lut = [&](size_t b, size_t e) {
		for (size_t j = b; j < e; j++) {
			double val = v[j];
			if (!std::isnan(val) && val >= min_v && val <= max_v && val == std::floor(val)) {
				size_t idx = (size_t)val - min_v;
				if (lut_set[idx]) {
					v[j] = lut[idx];
				} else if (others) {
					v[j] = othersValue;
				}
			} else if (others) {
				v[j] = othersValue;
			}
		}
	};
	auto kernel_map = [&](size_t b, size_t e) {
		for (size_t j = b; j < e; j++) {
			auto it = lookup_map.find(v[j]);
			if (it != lookup_map.end()) {
				v[j] = it->second;
			} else if (others) {
				v[j] = othersValue;
			}
		}
	};

	for (size_t i = 0; i < out.bs.n; i++) {
		v.clear();
		readBlock(v, out.bs, i);
		size_t n = v.size();

#if defined(USE_TBB)
		if (opt.parallel && n >= 16384) {
			if (use_direct_lut) {
				terra_parallel_for(opt, tbb::blocked_range<size_t>(0, n),
					[&](const tbb::blocked_range<size_t>& r){ kernel_lut(r.begin(), r.end()); });
			} else {
				terra_parallel_for(opt, tbb::blocked_range<size_t>(0, n),
					[&](const tbb::blocked_range<size_t>& r){ kernel_map(r.begin(), r.end()); });
			}
		} else if (use_direct_lut) {
			kernel_lut(0, n);
		} else {
			kernel_map(0, n);
		}
#else
		if (use_direct_lut) {
			kernel_lut(0, n);
		} else {
			kernel_map(0, n);
		}
#endif

		if (!out.writeBlock(v, i)) {
			return out;
		}
	}

	rg.stop();
	wg.stop();
	return out;
}


SpatRaster SpatRaster::lookup_classify(std::vector<double> from_vals, std::vector<double> to_vals, bool others, double othersValue, SpatOptions &opt) {
	return lookup_apply(from_vals, to_vals, others, othersValue, opt);
}


SpatRaster SpatRaster::lookup_subst(std::vector<double> from_vals, std::vector<double> to_vals, bool others, double othersValue, SpatOptions &opt) {
	return lookup_apply(from_vals, to_vals, others, othersValue, opt);
}


SpatRaster SpatRaster::lookup_catalyze(std::vector<double> from_vals, std::vector<std::vector<double>> to_vals_list, SpatOptions &opt) {
	size_t num_columns = to_vals_list.size();
	SpatRaster out = geometry(num_columns, false);

	if (!opt.datatype_set) {
		for (const auto& to_vals : to_vals_list) {
			if (needs_float(to_vals)) {
				opt.datatype = "FLT4S";
				opt.datatype_set = true;
				break;
			}
		}
	}

	std::vector<SpatHashMap<double, double>> maps(num_columns);
	for (size_t col = 0; col < num_columns; col++) {
		for (size_t j = 0; j < from_vals.size(); j++) {
			maps[col][from_vals[j]] = to_vals_list[col][j];
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}
	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	std::vector<double> v_in;
	std::vector<double> v_out;
	for (size_t i = 0; i < out.bs.n; i++) {
		v_in.clear();
		readBlock(v_in, out.bs, i);

		v_out.assign(v_in.size() * num_columns, NAN);
		for (size_t col = 0; col < num_columns; col++) {
			size_t offset = col * v_in.size();
			for (size_t j = 0; j < v_in.size(); j++) {
				auto it = maps[col].find(v_in[j]);
				if (it != maps[col].end()) {
					v_out[offset + j] = it->second;
				} else if (!std::isnan(v_in[j])) {
					v_out[offset + j] = v_in[j];
				}
			}
		}

		if (!out.writeBlock(v_out, i)) {
			return out;
		}
	}

	rg.stop();
	wg.stop();
	return out;
}


SpatRaster SpatRaster::selectHighest(size_t n, bool low, bool all, SpatOptions &opt) {

	if (nlyr() > 1) {
		SpatOptions ops(opt);
		ops.set_filenames({""});
		SpatRaster x = subset(std::vector<size_t>{0}, ops);
		if (x.hasError()) {
			return x;
		}
		SpatRaster out = x.selectHighest(n, low, all, opt);
		out.addWarning("only the first layer is used");
		return out;
	}

	SpatRaster out = geometry(1);
	if (!hasValues()) {
		out.setError("SpatRaster has no cell values");
		return out;
	}
	if (n < 1) {
		out.setError("n must be larger than 0");
		return out;
	}
	if (n >= ncell()) {
		return isnotnan(true, opt);
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}

	BlockSize bs = getBlockSize(opt);

	if (all) {
		std::vector<double> best;
		best.reserve(n);
		for (size_t i=0; i<bs.n; i++) {
			std::vector<double> v;
			readBlock(v, bs, i);
			std::vector<double> sel = vselect(v, n, low);
			best.insert(best.end(), sel.begin(), sel.end());
			if (best.size() > n) {
				best = vselect(best, n, low);
			}
		}
		rg.stop();

		if (best.empty()) {
			return isnotnan(true, opt);
		}

		std::sort(best.begin(), best.end());
		best.erase(std::unique(best.begin(), best.end()), best.end());
		size_t nr = best.size();
		std::vector<double> rcl(2 * nr);
		std::copy(best.begin(), best.end(), rcl.begin());
		std::fill(rcl.begin()+nr, rcl.end(), 1.0);
		return reclassify(rcl, 2, 0, false, true, NAN, false, false, false, opt);
	}

	std::vector<double> bestv;
	std::vector<size_t> besti;
	bestv.reserve(n);
	besti.reserve(n);
	size_t cell0 = 0;
	for (size_t i=0; i<bs.n; i++) {
		std::vector<double> v;
		readBlock(v, bs, i);
		std::vector<size_t> idx = vselect_index(v, n, low);
		for (size_t k=0; k<idx.size(); k++) {
			bestv.push_back(v[idx[k]]);
			besti.push_back(cell0 + idx[k]);
		}
		if (bestv.size() > n) {
			vselect_keep(bestv, besti, n, low);
		}
		cell0 += v.size();
	}
	rg.stop();

	if (besti.empty()) {
		return isnotnan(true, opt);
	}

	std::unordered_set<size_t> sel(besti.begin(), besti.end());
	out.setValueType(3);
	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}
	cell0 = 0;
	for (size_t i=0; i<out.bs.n; i++) {
		size_t nc = (size_t)out.bs.nrows[i] * ncol();
		std::vector<double> v(nc, NAN);
		for (size_t j=0; j<nc; j++) {
			if (sel.find(cell0 + j) != sel.end()) {
				v[j] = 1;
			}
		}
		cell0 += nc;
		if (!out.writeBlock(v, i)) {
			return out;
		}
	}
	wg.stop();
	return out;
}


namespace {

struct DivideRect {
	size_t r0, r1, c0, c1;
};

size_t divide_argmin_abs(const std::vector<double> &cum, double target) {
	size_t m = 0;
	double best = std::fabs(cum[0] - target);
	for (size_t i=1; i<cum.size(); i++) {
		double a = std::fabs(cum[i] - target);
		if (a < best) {
			best = a;
			m = i;
		}
	}
	return m;
}

double divide_rect_sum(const std::vector<double> &P, size_t nc1, size_t r0, size_t r1, size_t c0, size_t c1) {
	return P[(r1 + 1) * nc1 + (c1 + 1)] - P[r0 * nc1 + (c1 + 1)]
	     - P[(r1 + 1) * nc1 + c0] + P[r0 * nc1 + c0];
}

void divide_cum_rows(const std::vector<double> &P, size_t nc1, const DivideRect &d, std::vector<double> &cum) {
	size_t n = d.r1 - d.r0 + 1;
	cum.resize(n);
	double s = 0;
	for (size_t i=0; i<n; i++) {
		s += divide_rect_sum(P, nc1, d.r0 + i, d.r0 + i, d.c0, d.c1);
		cum[i] = s;
	}
}

void divide_cum_cols(const std::vector<double> &P, size_t nc1, const DivideRect &d, std::vector<double> &cum) {
	size_t n = d.c1 - d.c0 + 1;
	cum.resize(n);
	double s = 0;
	for (size_t i=0; i<n; i++) {
		s += divide_rect_sum(P, nc1, d.r0, d.r1, d.c0 + i, d.c0 + i);
		cum[i] = s;
	}
}

void divide_cut(const std::vector<double> &cum, size_t nparts, std::vector<size_t> &cuts) {
	cuts.clear();
	size_t n = cum.size();
	if (n == 0) {
		return;
	}
	if ((nparts < 2) || (n < 2)) {
		cuts.push_back(n - 1);
		return;
	}
	if (nparts > n) {
		nparts = n;
	}
	double tot = cum.back();
	std::vector<size_t> raw(nparts - 1);
	for (size_t k=1; k<nparts; k++) {
		raw[k - 1] = divide_argmin_abs(cum, tot * ((double)k / (double)nparts));
	}
	std::sort(raw.begin(), raw.end());
	size_t prev = 0;
	bool started = false;
	for (size_t i=0; i<raw.size(); i++) {
		size_t m = raw[i];
		if (m > n - 2) {
			m = n - 2;
		}
		if (started && (m < prev + 1)) {
			m = prev + 1;
		}
		if (m > n - 2) {
			break;
		}
		cuts.push_back(m);
		prev = m;
		started = true;
	}
	cuts.push_back(n - 1);
}

void divide_split(const std::vector<double> &P, size_t nc1, const DivideRect &d, bool ns, size_t nparts, std::vector<DivideRect> &out) {
	size_t n = ns ? (d.r1 - d.r0 + 1) : (d.c1 - d.c0 + 1);
	if ((nparts < 2) || (n < 2)) {
		out.push_back(d);
		return;
	}
	std::vector<double> cum;
	if (ns) {
		divide_cum_rows(P, nc1, d, cum);
	} else {
		divide_cum_cols(P, nc1, d, cum);
	}
	std::vector<size_t> cuts;
	divide_cut(cum, nparts, cuts);
	size_t a = 0;
	for (size_t i=0; i<cuts.size(); i++) {
		DivideRect p = d;
		if (ns) {
			p.r0 = d.r0 + a;
			p.r1 = d.r0 + cuts[i];
		} else {
			p.c0 = d.c0 + a;
			p.c1 = d.c0 + cuts[i];
		}
		out.push_back(p);
		a = cuts[i] + 1;
	}
}

void divide_add_cell(std::vector<double> &P, std::vector<uint8_t> &hasval, size_t nc, size_t nc1,
		size_t r, size_t c, double val, bool notNA, bool keep_hasval, bool fillP,
		size_t &rmin, size_t &rmax, size_t &cmin, size_t &cmax, bool &any) {
	if (std::isnan(val)) {
		val = 0;
	} else {
		any = true;
		if (r < rmin) rmin = r;
		if (r > rmax) rmax = r;
		if (c < cmin) cmin = c;
		if (c > cmax) cmax = c;
		if (keep_hasval) {
			hasval[r * nc + c] = 1;
		}
		if (notNA) {
			val = 1;
		}
	}
	if (fillP) {
		size_t off = (r + 1) * nc1;
		size_t prev = r * nc1;
		P[off + c + 1] = val + P[prev + c + 1] + P[off + c] - P[prev + c];
	}
}

bool divide_rects(SpatRaster &x, const std::vector<int> &n, bool startNS, int split, bool keep_hasval,
		std::vector<DivideRect> &rects, std::vector<uint8_t> &hasval) {

	size_t nr = x.nrow();
	size_t nc = x.ncol();
	if ((nr == 0) || (nc == 0)) {
		x.setError("SpatRaster has no rows or columns");
		return false;
	}

	size_t nc1 = nc + 1;
	std::vector<double> P((nr + 1) * nc1, 0.0);
	size_t rmin = nr, rmax = 0, cmin = nc, cmax = 0;
	bool any = false;
	bool bycell = (split == 2);
	bool notNA = (split == 1);
	if (keep_hasval) {
		hasval.assign(nr * nc, 0);
	}

	if (bycell) {
		for (size_t r=0; r<nr; r++) {
			size_t off = (r + 1) * nc1;
			for (size_t c=0; c<nc; c++) {
				P[off + c + 1] = (double)((r + 1) * (c + 1));
			}
		}
		rmin = 0;
		rmax = nr - 1;
		cmin = 0;
		cmax = nc - 1;
		any = true;
	}

	if (!bycell || keep_hasval) {
		SpatOptions ropt;
		std::vector<double> vals = x.getValues(0, ropt);
		bool fillP = !bycell;
		if (vals.size() == (nr * nc)) {
			for (size_t r=0; r<nr; r++) {
				size_t roff = r * nc;
				for (size_t c=0; c<nc; c++) {
					divide_add_cell(P, hasval, nc, nc1, r, c, vals[roff + c], notNA, keep_hasval, fillP,
						rmin, rmax, cmin, cmax, any);
				}
			}
		} else {
			SpatReadGuard x_rg(x);
			if (!x_rg.start()) {
				return false;
			}
			for (size_t r=0; r<nr; r++) {
				std::vector<double> row;
				x.readValues(row, r, 1, 0, nc);
				for (size_t c=0; c<nc; c++) {
					divide_add_cell(P, hasval, nc, nc1, r, c, row[c], notNA, keep_hasval, fillP,
						rmin, rmax, cmin, cmax, any);
				}
			}
			x_rg.stop();
		}
		if (bycell) {
			rmin = 0;
			rmax = nr - 1;
			cmin = 0;
			cmax = nc - 1;
			any = true;
		}
	}

	if (!any) {
		x.setError("no cells with values");
		return false;
	}

	rects.resize(1);
	rects[0].r0 = rmin;
	rects[0].r1 = rmax;
	rects[0].c0 = cmin;
	rects[0].c1 = cmax;

	if (n.size() == 1) {
		bool ns = startNS;
		int nsplit = n[0];
		for (int i=0; i<nsplit; i++) {
			std::vector<DivideRect> nxt;
			nxt.reserve(rects.size() * 2);
			for (size_t j=0; j<rects.size(); j++) {
				divide_split(P, nc1, rects[j], ns, 2, nxt);
			}
			rects.swap(nxt);
			ns = !ns;
		}
	} else {
		for (size_t i=0; i<n.size(); i++) {
			if (n[i] == 0) {
				x.setError("n values cannot be 0");
				return false;
			}
			bool ns = n[i] > 0;
			int ncut = n[i] < 0 ? -n[i] : n[i];
			size_t nparts = (size_t)ncut + 1;
			std::vector<DivideRect> nxt;
			nxt.reserve(rects.size() * nparts);
			for (size_t j=0; j<rects.size(); j++) {
				divide_split(P, nc1, rects[j], ns, nparts, nxt);
			}
			rects.swap(nxt);
		}
	}
	return true;
}

SpatGeom divide_rect_geom(SpatRaster &x, const DivideRect &d) {
	SpatExtent e = x.ext_from_rc((int64_t)d.r0, (int64_t)d.r1, (int64_t)d.c0, (int64_t)d.c1);
	std::vector<double> px = { e.xmin, e.xmin, e.xmax, e.xmax, e.xmin };
	std::vector<double> py = { e.ymin, e.ymax, e.ymax, e.ymin, e.ymin };
	SpatPart p(px, py);
	return SpatGeom(p, polygons);
}

}

SpatRaster SpatRaster::divide(std::vector<int> n, bool startNS, int split, bool narm, SpatOptions &opt) {

	if (nlyr() > 1) {
		SpatOptions ops(opt);
		ops.set_filenames({""});
		SpatRaster x = subset(std::vector<size_t>{0}, ops);
		if (x.hasError()) {
			return x;
		}
		SpatRaster out = x.divide(n, startNS, split, narm, opt);
		out.addWarning("only the first layer is used");
		return out;
	}

	SpatRaster out = geometry(1);
	if (!hasValues()) {
		out.setError("SpatRaster has no cell values");
		return out;
	}

	std::vector<DivideRect> rects;
	std::vector<uint8_t> hasval;
	if (!divide_rects(*this, n, startNS, split, narm, rects, hasval)) {
		out.setError(getError());
		return out;
	}

	if (!opt.datatype_set) {
		opt.datatype = "INT4S";
		opt.datatype_set = true;
	}
	out.setNames({"zones"});
	out.setValueType(1);
	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nc = ncol();
	size_t ncell = (size_t)nrow() * nc;
	std::vector<double> zv(ncell, NAN);
	bool maskNA = narm && (hasval.size() == ncell);
	for (size_t i=0; i<rects.size(); i++) {
		double id = (double)(i + 1);
		for (size_t r=rects[i].r0; r<=rects[i].r1; r++) {
			size_t off = r * nc;
			for (size_t c=rects[i].c0; c<=rects[i].c1; c++) {
				if (maskNA && (hasval[off + c] == 0)) {
					continue;
				}
				zv[off + c] = id;
			}
		}
	}

	size_t cell0 = 0;
	for (size_t i=0; i<out.bs.n; i++) {
		size_t nblk = (size_t)out.bs.nrows[i] * nc;
		std::vector<double> v(zv.begin() + cell0, zv.begin() + cell0 + nblk);
		if (!out.writeBlock(v, i)) {
			return out;
		}
		cell0 += nblk;
	}
	wg.stop();
	return out;
}


SpatVector SpatRaster::divide_vector(std::vector<int> n, bool startNS, int split, bool narm, SpatOptions &opt) {

	SpatVector out;
	out.srs = source[0].srs;
	if (!hasValues()) {
		out.setError("SpatRaster has no cell values");
		return out;
	}

	if (nlyr() > 1) {
		SpatOptions ops(opt);
		ops.set_filenames({""});
		SpatRaster x = subset(std::vector<size_t>{0}, ops);
		if (x.hasError()) {
			out.setError(x.getError());
			return out;
		}
		out = x.divide_vector(n, startNS, split, narm, opt);
		out.addWarning("only the first layer is used");
		return out;
	}

	std::vector<DivideRect> rects;
	std::vector<uint8_t> hasval;
	if (!divide_rects(*this, n, startNS, split, narm, rects, hasval)) {
		out.setError(getError());
		return out;
	}

	size_t nc = ncol();
	size_t ncell = (size_t)nrow() * nc;
	std::vector<SpatGeom> geoms(rects.size());
	std::vector<char> keep(rects.size(), 0);
	std::vector<uint8_t> kind(rects.size(), 0);
	size_t nmixed = 0;
	bool canmask = narm && (hasval.size() == ncell);

	if (canmask) {
		for (size_t i=0; i<rects.size(); i++) {
			size_t nfin = 0;
			size_t ncells = (rects[i].r1 - rects[i].r0 + 1) * (rects[i].c1 - rects[i].c0 + 1);
			for (size_t r=rects[i].r0; r<=rects[i].r1; r++) {
				size_t off = r * nc;
				for (size_t c=rects[i].c0; c<=rects[i].c1; c++) {
					nfin += hasval[off + c];
				}
			}
			if (nfin == 0) {
				kind[i] = 0;
			} else if (nfin == ncells) {
				kind[i] = 1;
				geoms[i] = divide_rect_geom(*this, rects[i]);
				keep[i] = 1;
			} else {
				kind[i] = 2;
				nmixed++;
			}
		}
	} else {
		for (size_t i=0; i<rects.size(); i++) {
			geoms[i] = divide_rect_geom(*this, rects[i]);
			keep[i] = 1;
		}
	}

	if (nmixed > 0) {
		std::vector<double> zv(ncell, NAN);
		for (size_t i=0; i<rects.size(); i++) {
			if (kind[i] != 2) {
				continue;
			}
			double id = (double)(i + 1);
			for (size_t r=rects[i].r0; r<=rects[i].r1; r++) {
				size_t off = r * nc;
				for (size_t c=rects[i].c0; c<=rects[i].c1; c++) {
					if (hasval[off + c]) {
						zv[off + c] = id;
					}
				}
			}
		}
		SpatRaster tmp = geometry(1);
		tmp.setNames({"zones"});
		SpatOptions popt(opt);
		popt.set_filenames({""});
		if (!tmp.setValues(zv, popt)) {
			out.setError(tmp.getError());
			return out;
		}
		SpatVector mixed = tmp.as_polygons(true, true, true, true, false, 0, popt);
		if (mixed.hasError()) {
			out.setError(mixed.getError());
			return out;
		}
		if (mixed.nrow() > 0) {
			std::vector<double> mz = mixed.df.as_double(0);
			for (size_t j=0; j<mz.size(); j++) {
				if (std::isnan(mz[j]) || (mz[j] < 1) || (mz[j] > (double)rects.size())) {
					continue;
				}
				size_t idx = (size_t)(mz[j] + 0.5) - 1;
				geoms[idx] = mixed.getGeom(j);
				keep[idx] = 1;
			}
		}
	}

	std::vector<double> zid;
	zid.reserve(rects.size());
	out.reserve(rects.size());
	for (size_t i=0; i<rects.size(); i++) {
		if (!keep[i]) {
			continue;
		}
		out.addGeom(geoms[i]);
		zid.push_back((double)(i + 1));
	}
	out.df.add_column(zid, "zones");
	out.computeExtent();
	return out;
}



SpatExtent SpatRaster::ext_from_rc(int64_t r1, int64_t r2, int64_t c1, int64_t c2) {
	SpatExtent e = getExtent();
	double xrs = xres();
	double yrs = yres();
	int64_t nr = nrow();
	int64_t nc = ncol();
	c1 = std::min(std::max(c1, (int64_t)0), nc);
	c2 = std::min(std::max(c2,  (int64_t)0), nc);
	if (c1 > c2) {
		std::swap(c1, c2);
	}
	r1 = std::min(std::max(r1, (int64_t)0), nr);
	r2 = std::min(std::max(r2, (int64_t)0), nr);
	if (r1 > r2) {
		std::swap(r1, r2);
	}

	double xn = xFromCol(c1) - 0.5 * xrs;
	double xx = xFromCol(c2) + 0.5 * xrs;
	double yx = yFromRow(r1) + 0.5 * yrs;
	double yn = yFromRow(r2) - 0.5 * yrs;

	return SpatExtent(xn, xx, yn, yx);
}


SpatExtent SpatRaster::ext_from_cell(	double cell) {
	std::vector<double> cells = {cell};
	std::vector<std::vector<int64_t>> rc = rowColFromCell(cells);
	return ext_from_rc(rc[0][0], rc[0][0], rc[1][0], rc[1][0]);
}


std::vector<double> SpatRaster::get_tiles_extent(SpatRaster x, bool expand, std::vector<int> buffer) {


	x = x.geometry(1, false, false, false);
	SpatExtent e = getExtent();

	recycle(buffer, 2);
	std::vector<double> ebuf = {buffer[0] * xres(), buffer[1] * yres()};

	SpatOptions opt;
	if (expand) {
		x = x.extend(e, "out", NAN, opt);
	}
	x = x.crop(e, "out", false, opt);

	std::vector<size_t> d(x.ncell());
	std::iota(d.begin(), d.end(), 1);

	std::vector<std::vector<double>> ee(4);
	for (size_t i=0; i<4; i++) {
		ee[i].reserve(d.size());
	}

	SpatRaster y = geometry(1, false, false, false);

	for (size_t i=0; i<d.size(); i++) {
		SpatExtent exi = x.ext_from_cell(i);
		SpatRaster out = y.crop(exi, "near", false, opt);
		SpatExtent ye = out.getExtent();
		ee[0].push_back(ye.xmin);
		ee[1].push_back(ye.xmax);
		ee[2].push_back(ye.ymin);
		ee[3].push_back(ye.ymax);
	}

	size_t nc = x.ncol();
	size_t nr = x.nrow();

	//avoid under- and overshoots introduced by rounding, #1564
	for (size_t i=0; i<nr; i++) {
		for (size_t j=0; j<nc; j++) {
			size_t k = (i*nc) + j;
			if (j > 0) {
				ee[0][k] = ee[1][k-1];
			}
			if (i > 0) {
				ee[3][k] = ee[2][k-nc];
			}
		}
	}

	for (size_t i=0; i<ee[0].size(); i++) {
		ee[0][i] = ee[0][i] - ebuf[0];
		ee[1][i] = ee[1][i] + ebuf[0];
		ee[2][i] = ee[2][i] - ebuf[1];
		ee[3][i] = ee[3][i] + ebuf[1];
	}

	std::vector<double> out;
	out.reserve(ee[0].size() * 4);

	for (size_t i=0; i<4; i++) {
		out.insert(out.end(), ee[i].begin(), ee[i].end());
	}

	return out;
}


std::vector<std::string> SpatRaster::make_tiles(SpatRaster x, bool expand, std::vector<int> buffer, bool narm, std::string filename, SpatOptions &opt) {

	std::vector<std::string> ff;
	if (!hasValues()) {
		setError("input raster has no values");
		return ff;
	}


	x = x.geometry(1, false, false, false);
	SpatExtent e = getExtent();

	recycle(buffer, 2);
	std::vector<double> ebuf = {buffer[0] * xres(), buffer[1] * yres()};

	SpatOptions ops(opt);
	if (expand) {
		x = x.extend(e, "out", NAN, ops);
	}
	x = x.crop(e, "out", false, ops);

	std::vector<size_t> d(x.ncell());
	std::iota(d.begin(), d.end(), 1);

	std::string fext = getFileExt(filename);
	std::string f = noext(filename);
	ff.reserve(d.size());
	size_t nl = nlyr();
	bool overwrite = opt.get_overwrite();
	for (size_t i=0; i<d.size(); i++) {
		std::string fout = f + std::to_string(d[i]) + fext;
		if (file_exists(fout) && (!overwrite)) {
			ff.push_back(fout);
			continue;
		}
		SpatExtent exi = x.ext_from_cell(i);
		exi.xmin = exi.xmin - ebuf[0];
		exi.xmax = exi.xmax + ebuf[0];
		exi.ymin = exi.ymin - ebuf[1];
		exi.ymax = exi.ymax + ebuf[1];

		opt.set_filenames({fout});
		SpatRaster out = crop(exi, "near", false, opt);
		if (out.hasError()) {
			setError(out.getError());
			return ff;
		}
		if ( out.hasValues() ) {
			if (narm) {
				std::vector<double> rmin = out.range_min();
				size_t cnt = 0;
				for (double &v : rmin) {
					if (std::isnan(v)) cnt++;
				}
				if (cnt == nl) {
					remove(fout.c_str());
					continue;
				}
			}
			ff.push_back(fout);
		}
	}
	return ff;
}




std::vector<double> SpatRaster::get_tiles_extent_vect(SpatVector x, bool expand, std::vector<int> buffer) {

	std::vector<double> ee;

	if (x.type() != "polygons") {
		setError("The SpatVector must have a polygons geometry");
		return ee;
	}
	SpatExtent e = getExtent();
	std::vector<size_t> d(x.size());
	std::iota(d.begin(), d.end(), 1);

	ee.reserve(d.size() * 4);
	SpatOptions opt;
	SpatRaster y = geometry(1, false, false, false);

	recycle(buffer, 2);
	std::vector<double> ebuf = {buffer[0] * xres(), buffer[1] * yres()};

	for (size_t i=0; i<d.size(); i++) {
		SpatRaster out;
		SpatExtent exi = x.geoms[i].extent;
		exi.xmin = exi.xmin - ebuf[0];
		exi.xmax = exi.xmax + ebuf[0];
		exi.ymin = exi.ymin - ebuf[1];
		exi.ymax = exi.ymax + ebuf[1];

		if (!e.intersects(exi)) continue;
		if (expand) {
			out = y.crop(exi, "near", false, opt);
			out = out.extend(exi, "out", NAN, opt);
		} else {
			out = y.crop(exi, "near", false, opt);
		}
		if (out.hasError()) {
			setError(out.getError());
			return ee;
		}
		SpatExtent xe = out.getExtent();

		ee.push_back(xe.xmin);
		ee.push_back(xe.xmax);
		ee.push_back(xe.ymin);
		ee.push_back(xe.ymax);
	}

	return ee;
}

std::vector<std::string> SpatRaster::make_tiles_vect(SpatVector x, bool expand, std::vector<int> buffer, bool narm, std::string filename, SpatOptions &opt) {

	std::vector<std::string> ff;
	if (!hasValues()) {
		setError("input raster has no values");
		return ff;
	}
	if (x.type() != "polygons") {
		setError("The SpatVector must have a polygons geometry");
		return ff;
	}
	SpatExtent e = getExtent();
	SpatOptions ops(opt);
	std::vector<size_t> d(x.size());
	std::iota(d.begin(), d.end(), 1);

	std::string fext = getFileExt(filename);
	std::string f = noext(filename);
	ff.reserve(d.size());
	size_t nl = nlyr();
	bool overwrite = opt.get_overwrite();

	recycle(buffer, 2);
	std::vector<double> ebuf = {buffer[0] * xres(), buffer[1] * yres()};

	for (size_t i=0; i<d.size(); i++) {
		std::string fout = f + std::to_string(d[i]) + fext;
		if (file_exists(fout) && (!overwrite)) {
			ff.push_back(fout);
			continue;
		}
		opt.set_filenames( {fout} );
		SpatRaster out;
		SpatExtent exi = x.geoms[i].extent;
		exi.xmin = exi.xmin - ebuf[0];
		exi.xmax = exi.xmax + ebuf[0];
		exi.ymin = exi.ymin - ebuf[1];
		exi.ymax = exi.ymax + ebuf[1];


		if (!e.intersects(exi)) continue;
		if (expand) {
			out = crop(exi, "near", false, ops);
			out = out.extend(exi, "out", NAN, opt);
		} else {
			out = crop(exi, "near", false, opt);
		}
		if (out.hasError()) {
			setError(out.getError());
			return ff;
		}
		if ( out.hasValues() ) {
			if (narm) {
				std::vector<double> rmin = out.range_min();
				size_t cnt = 0;
				for (double &v : rmin) {
					if (std::isnan(v)) cnt++;
				}
				if (cnt == nl) {
					remove(fout.c_str());
					continue;
				}
			}
			ff.push_back(fout);
		}
	}
	return ff;
}


bool SpatRaster::get_aggregate_dims(std::vector<size_t> &fact, std::string &message ) {

	size_t fs = fact.size();
	if ((fs > 3) | (fs == 0)) {
		message = "argument 'fact' should have length 1, 2, or 3";
		return false;
	}
	auto min_value = *std::min_element(fact.begin(),fact.end());
	if (min_value < 1) {
		message = "values in argument 'fact' should be > 0";
		return false;
	}
	auto max_value = *std::max_element(fact.begin(),fact.end());
	if (max_value == 1) {
		message = "all values in argument 'fact' are 1, nothing to do";
		return false;
	}

	fact.resize(6);
	if (fs == 1) {
		fact[1] = fact[0];
		fact[2] = 1;
	} else if (fs == 2) {
		fact[2] = 1;
	}
	// int dy = dim[0], dx = dim[1], dz = dim[2];
	fact[0] = fact[0] < 1 ? 1 : fact[0];
	fact[0] = fact[0] > nrow() ? nrow() : fact[0];
	fact[1] = fact[1] < 1 ? 1 : fact[1];
	fact[1] = fact[1] > ncol() ? ncol() : fact[1];
	fact[2] = std::max(size_t(1), std::min(fact[2], nlyr()));
	// new dimensions: rows, cols, lays
	fact[3] = std::ceil(double(nrow()) / fact[0]);
	fact[4] = std::ceil(double(ncol()) / fact[1]);
	fact[5] = std::ceil(double(nlyr()) / fact[2]);
	return true;
}


std::vector<size_t> SpatRaster::get_aggregate_dims2(std::vector<size_t> fact) {
	// for use with R
	std::string message = "";
	get_aggregate_dims(fact, message);
	return(fact);
}


std::vector<std::vector<double>> SpatRaster::get_aggregates(std::vector<double> &in, size_t nr, std::vector<size_t> dim) {

// dim 0, 1, 2, are the aggregations factors dy, dx, dz
// and 3, 4, 5 are the new nrow, ncol, nlyr

// adjust for chunk
	//dim[3] = std::ceil(double(nr) / dim[0]);
	//size_t bpC = dim[3];
	size_t bpC = std::ceil(double(nr) / dim[0]);

	size_t dy = dim[0], dx = dim[1], dz = dim[2];
	size_t bpR = dim[4];
	size_t bpL = bpR * bpC;

	// new number of layers
	size_t newNL = dim[5];

	// new number of rows, adjusted for additional (expansion) rows
	size_t adjnr = bpC * dy;

	// number of aggregates
	size_t nblocks = (bpR * bpC * newNL);
	// cells per aggregate
	size_t blockcells = dx * dy * dz;

	// output: each row is a block
	std::vector< std::vector<double> > a(nblocks, std::vector<double>(blockcells, std::numeric_limits<double>::quiet_NaN()));

    size_t nc = ncol();
    // size_t ncells = ncell();
    size_t ncells = nr * nc;
    size_t nl = nlyr();
    size_t lstart, rstart, cstart, lmax, rmax, cmax, f, lj, cell;

	for (size_t b = 0; b < nblocks; b++) {
		lstart = dz * (b / bpL);
		rstart = (dy * (b / bpR)) % adjnr;
		cstart = dx * (b % bpR);

		lmax = std::min(nl, (lstart + dz));
		rmax = std::min(nr, (rstart + dy));  // nrow -> nr
		cmax = std::min(nc, (cstart + dx));

		f = 0;
		for (size_t j = lstart; j < lmax; j++) {
			lj = j * ncells;
			for (size_t r = rstart; r < rmax; r++) {
				cell = lj + r * nc;
				for (size_t c = cstart; c < cmax; c++) {
					a[b][f] = in[cell + c];
					f++;
				}
			}
		}
	}
	return(a);
}


void compute_aggregates(const std::vector<double> &in, std::vector<double> &out, size_t nr, size_t nc, size_t nl, std::vector<size_t> dim, std::function<double(std::vector<double>&, bool)> fun, bool narm) {

// dim 0, 1, 2, are the aggregations factors dy, dx, dz
// and 3, 4, 5 are the new nrow, ncol, nlyr

	size_t dy = dim[0], dx = dim[1], dz = dim[2];
//	size_t bpC = dim[3];
// adjust for chunk
//	size_t bpC = std::ceil(double(nr) / dim[0]);
	size_t bpC = std::ceil((double)nr / (double)dim[0]);

	size_t bpR = dim[4];
	size_t bpL = bpR * bpC;

	// new number of layers
	size_t newNL = dim[5];

	// new number of rows, adjusted for additional (expansion) rows
	size_t adjnr = bpC * dy;

	// number of aggregates
	size_t nblocks = (bpR * bpC * newNL);
	// cells per aggregate
	size_t blockcells = dx * dy * dz;

	// output: each row is a block
	out = std::vector<double>(nblocks, NAN);

//    size_t nl = nlyr();
//    size_t nc = ncol();
    size_t ncells = nr * nc;
    size_t lstart, rstart, cstart, lmax, rmax, cmax, f, lj, cell;

	for (size_t b = 0; b < nblocks; b++) {
		lstart = dz * (b / bpL);
		rstart = (dy * (b / bpR)) % adjnr;
		cstart = dx * (b % bpR);

		lmax = std::min(nl, (lstart + dz));
		rmax = std::min(nr, (rstart + dy));  // nrow -> nr
		cmax = std::min(nc, (cstart + dx));

		f = 0;
		std::vector<double> a(blockcells, NAN);
		for (size_t j = lstart; j < lmax; j++) {
			lj = j * ncells;
			for (size_t r = rstart; r < rmax; r++) {
				cell = lj + r * nc;
				for (size_t c = cstart; c < cmax; c++) {
					a[f] = in[cell + c];
					f++;
				}
			}
		}
		out[b] = fun(a, narm);
	}
}




void tabulate_aggregates(const std::vector<double> &in, std::vector<double> &out, size_t nr, size_t nc, std::vector<size_t> dim,
	const std::map<long, size_t> &counts, bool narm) {

// dim 0, 1, are the aggregations factors dy, dx
// and 3, 4, 5 are the new nrow, ncol, nlyr

	size_t dy = dim[0], dx = dim[1];
	size_t bpC = std::ceil((double)nr / (double)dim[0]);
	size_t bpR = dim[4];

	// new number of layers
	size_t newNL = dim[5];

	// new number of rows, adjusted for additional (expansion) rows
	size_t adjnr = bpC * dy;

	// number of aggregates
	size_t nblocks = (bpR * bpC);
	// cells per aggregate
	//size_t blockcells = dx * dy;

	// output: each element is a block
	out = std::vector<double>(nblocks * newNL, NAN);
//    size_t ncells = nr * nc;

	for (size_t b = 0; b < nblocks; b++) {
		size_t rstart = (dy * (b / bpR)) % adjnr;
		size_t cstart = dx * (b % bpR);
		size_t rmax = std::min(nr, rstart + dy);  // nrow -> nr
		size_t cmax = std::min(nc, cstart + dx);
		if (!narm) {
			if ((nr < (rstart + dy)) || (nc < (cstart + dx))) {
				continue;
			}
		}
		std::map<long, size_t> block_counts = counts;
		if (narm) {
			for (size_t r = rstart; r < rmax; r++) {
				size_t cell = r * nc;
				bool anyval = false;
				for (size_t c = cstart; c < cmax; c++) {
					size_t j = cell + c;
					if (!std::isnan(in[j])) {
						long k = in[j];
						auto it = block_counts.find(k);
						// ignore values that are not in the category table
						if (it != block_counts.end()) it->second++;
						anyval = true;
					}
				}
				long i = 0;
				if (anyval) {
					for (auto it = block_counts.begin(); it != block_counts.end(); ++it) {
						size_t off = b + (i*nblocks);
						out[off] = it->second;
						i++;
					}
				}
			}
		} else {
			bool nafound = false;
			for (size_t r = rstart; r < rmax; r++) {
				if (nafound) break;
				size_t cell = r * nc;
				for (size_t c = cstart; c < cmax; c++) {
					size_t j = cell + c;
					if (std::isnan(in[j])) {
						nafound = true;
						break;
					}
					long k = in[j];
					auto it = block_counts.find(k);
					if (it != block_counts.end()) it->second++;
				}
			}
			if (!nafound) {
				long i = 0;
				for (auto it = block_counts.begin(); it != block_counts.end(); ++it) {
					size_t off = b + (i*nblocks);
					out[off] = it->second;
					i++;
				}
			}
		}
	}
}




SpatRaster SpatRaster::aggregate(std::vector<size_t> fact, std::string fun, bool narm, SpatOptions &opt) {

	SpatRaster out;

	if ((fun == "table") && (nlyr() > 1)) {
		SpatOptions ops(opt);
		SpatRaster out = subset({0}, ops);
		out = out.aggregate(fact, fun, narm, opt);
		out.addWarning("only the first layer is used with 'fun=table'");
		return out;
	}

	std::string message = "";
// fact 0, 1, 2, are the aggregation factors dy, dx, dz
// and  3, 4, 5 are the new nrow, ncol, nlyr
	if (!get_aggregate_dims(fact, message)) {
		if (message.substr(0,3) == "all") {
			std::string filename = opt.get_filename();
			if (filename.empty()) {
				out = deepCopy();
				out.addWarning(message);
			} else {
				out = writeRaster(opt);
			}
		} else {
			out.setError(message);
		}
		return out;
	}

	SpatExtent extent = getExtent();
	double xmax = extent.xmin + fact[4] * fact[1] * xres();
	double ymin = extent.ymax - fact[3] * fact[0] * yres();
	SpatExtent e = SpatExtent(extent.xmin, xmax, ymin, extent.ymax);
	SpatCategories cats;

	std::map<long, size_t> counts;
	if (fun == "table") {
		std::vector<bool> has_cats = hasCategories();
		if (has_cats[0]) {
			cats = getLayerCategories(0);
			//fact[5] = cats.d.nrow();
			std::vector<long> uvals = cats.d.getI(0);
			int n = uvals.size();
			for (int i=0; i<n; i++) {
				counts.insert(std::pair<long, size_t>(uvals[i], 0));
			}
			fact[5] = counts.size();

			out = SpatRaster(fact[3], fact[4], fact[5], e, "");
			if (cats.d.nrow() == counts.size()) {
				out.setNames(getLabels(0));
			} else {
				std::vector<std::string> nms;
				nms.reserve(fact[5]);
				for (auto it = counts.begin(); it != counts.end(); ++it) {
					nms.push_back(std::to_string(it->first));
				}
				out.setNames(nms);
			}


		} else {
			SpatOptions tops(opt);
			std::vector<std::vector<double>> ud = unique(false, 0, true, tops);

			int n = ud[0].size();
			for (int i=0; i<n; i++) {
				long v = ud[0][i];
				counts.insert(std::pair<long, size_t>(v, 0));
			}
			fact[5] = counts.size();
			out = SpatRaster(fact[3], fact[4], fact[5], e, "");
			std::vector<std::string> nms;
			nms.reserve(fact[5]);
			for (auto it = counts.begin(); it != counts.end(); ++it) {
				nms.push_back(std::to_string(it->first));
			}
			out.setNames(nms);
		}


	} else {
		out = SpatRaster(fact[3], fact[4], fact[5], e, "");
		out.source[0].time = getTime();
		if (fact[5] == nlyr()) {
			out.setNames(getNames());
		}
	}
	out.source[0].srs = source[0].srs;

	if (hasTime()) {
		out.setTime(getTime(), getTimeStep(), getTimeZone(), getCalendar());
	}

	if (!source[0].hasValues) {
		return out;
	}


	std::function<double(std::vector<double>&, bool)> agFun;
	if ((fun != "table") && (!haveFun(fun))) {
		out.setError("unknown function argument");
		return out;
	} else {
		agFun = getFun(fun);
	}

	//BlockSize bs = getBlockSize(4, opt.get_memfrac());
	opt.progress *= 300;
	BlockSize bs = getBlockSize(opt);
	//bs.n = floor(nrow() / fact[0]); # ambiguous on solaris
	bs.n = std::floor(static_cast <double> (nrow() / fact[0]));

	bs.nrows = std::vector<size_t>(bs.n, fact[0]);
	bs.row.resize(bs.n);
	for (size_t i =0; i<bs.n; i++) {
		bs.row[i] = i * fact[0];
	}
	size_t lastrow = bs.row[bs.n - 1] + bs.nrows[bs.n - 1]; // + 1;
	if (lastrow < nrow()) {

		bs.row.push_back(lastrow);
		bs.nrows.push_back(std::min(bs.nrows[bs.n-1], nrow()-lastrow));
		bs.n += 1;
	}
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	opt.steps = bs.n;
	opt.minrows = fact[0];

	if (fun == "modal") {
		if (nlyr() == out.nlyr()) {
			out.source[0].hasColors = hasColors();
			out.source[0].setCols(getColors());
			out.source[0].hasCategories = hasCategories();
			out.source[0].setCats(getCategories());
		}
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nc = ncol();
	//size_t outnc = out.ncol();

	if (fun == "table") {
		for (size_t i = 0; i < bs.n; i++) {
			std::vector<double> vin, vout;
			readValues(vin, bs.row[i], bs.nrows[i], 0, nc);
			tabulate_aggregates(vin, vout, bs.nrows[i], nc, fact, counts, narm);
			if (!out.writeValues(vout, i, 1)) return out;
		}
	} else {
		for (size_t i = 0; i < bs.n; i++) {
			std::vector<double> vin, v;
			readValues(vin, bs.row[i], bs.nrows[i], 0, nc);
			compute_aggregates(vin, v, bs.nrows[i], nc, nlyr(), fact, agFun, narm);
			if (!out.writeValues(v, i, 1)) return out;
		}
	}
	wg.stop();
	rg.stop();
	return(out);
}


std::vector<double> SpatRaster::centroid(bool weights, SpatOptions &opt) {
	if (!hasValues()) {
		SpatExtent e = getExtent();
		std::vector<double> out = {e.xmin + (e.xmax - e.xmin)/2, e.ymin + (e.ymax - e.ymin)/2};
		return out;
	}

	std::vector<double> out;
	double x=0, y=0, s=0, n=0;

	BlockSize bs = getBlockSize(opt);
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		return(out);
	}
	size_t nc = ncol();

	for (size_t i = 0; i < bs.n; i++) {
		std::vector<double> v;
		readValues(v, bs.row[i], bs.nrows[i], 0, nc);
		size_t base = (bs.row[i] * nc);
		size_t szv = v.size();
		for (size_t j=0; j<szv; j++) {
			if (!std::isnan(v[j])) {
				std::vector<std::vector<double>> xy = xyFromCell(base+j);
				if (weights) {
					double cv = v[j] / 1000.;
					x += cv * xy[0][0];
					y += cv * xy[1][0];
					s += cv;
				} else {
					x += xy[0][0]/1000;
					y += xy[1][0]/1000;
					n++;
				}
			}
		}
	}
	rg.stop();
	if (weights) {
		out = {x/s, y/s};
	} else {
		out = {1000*x/n, 1000*y/n};
	}
	return out;
}



SpatRaster SpatRaster::weighted_mean(SpatRaster w, bool narm, SpatOptions &opt) {
	SpatRaster out;
	if (nlyr() != w.nlyr()) {
		out.setError("nlyr of data and weights are different");
		return out;
	}

	SpatOptions topt(opt);
	out = arith(w, "*", false, topt);
	out = out.summary("sum", narm, topt);
	if (narm) {
		w = w.mask(*this, false, NAN, NAN, topt);
	}
	SpatRaster wsum = w.summary("sum", narm, topt);
	if (opt.names.empty()) {
		opt.names = {"weighted.mean"};
	}
	return out.arith(wsum, "/", false, opt);
}


SpatRaster SpatRaster::weighted_mean(std::vector<double> w, bool narm, SpatOptions &opt) {

	SpatRaster out;
	for (size_t i=0; i<w.size(); i++) {
		if (std::isnan(w[i]) || w[i] <= 0) {
			out.setError("all weights must be positive values");
			return out;
		}
	}

	size_t nl = nlyr();
	//if (nl == 1) return *this; this is not consistent if weight is zero
	recycle(w, nl);

	if (narm) {
		if (!hasValues()) {
			out.setError("raster has no values");
			return out;
		}
		out = geometry(1);
		SpatReadGuard rg(*this);
		if (!rg.start()) {
			out.setError(getError());
			return(out);
		}
		SpatWriteGuard wg(out);
		if (!wg.start(opt, filenames())) {
			return out;
		}
		size_t nc = ncol();

		for (size_t i=0; i<out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			size_t off = out.bs.nrows[i] * nc;
			std::vector<double> wm(off, 0);
			std::vector<double> wv(off, 0);
			for (size_t j=0; j<nl; j++) {
				size_t start = j * off;
				size_t end = start + off;
				for (size_t k=start; k<end; k++) {
					if (!std::isnan(v[k])) {
						size_t kj = k - start;
						wm[kj] += v[k] * w[j];
						wv[kj] += w[j];
					}
				}
			}
			for (size_t k=0; k<wm.size(); k++) {
				if (wv[k] == 0) {
					wm[k] = NAN;
				} else {
					wm[k] /= wv[k];
				}
			}
			if (!out.writeBlock(wm, i)) return out;
		}
		wg.stop();
		rg.stop();
		return(out);

	} else {
		SpatOptions topt(opt);
		out = arith(w, "*", false, false, topt);
		out = out.summary("sum", narm, topt);
		double wsum = vsum(w, narm);
		return out.arith(wsum, "/", false, false, opt);
	}
}


SpatRaster SpatRaster::separate(std::vector<double> classes, double keepvalue, double othervalue, bool round, int digits, SpatOptions &opt) {

	SpatRaster out;
	if (!hasValues()) {
		out.setError("input has no values");
		return out;
	}

	if (nlyr() > 1) {
		out.setError("input may only have one layer");
		return out;
	}
	if (classes.empty()) {
		SpatOptions topt(opt);
		std::vector<std::vector<double>> rc = unique(false, NAN, true, topt);
		classes = rc[0];
	}

	if (round) {
		for (size_t i=0; i<classes.size(); i++) {
			classes[i] = roundn(classes[i], digits);
		}
	}
	std::sort(classes.begin(), classes.end());
	classes.erase(std::unique(classes.begin(), classes.end()), classes.end());

	size_t n = classes.size();
	if (n == 0) {
		out.setError("no valid classes");
		return out;
	}
	out = geometry(n);
	std::vector<std::string> snms(n);
	for (size_t i=0; i<n; i++) {
		snms[i] = double_to_string(classes[i]);
	}
	out.setNames(snms);

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		if (round) {
			for(double& d : v) d = roundn(d, digits);
		}
		size_t nn = v.size();
		std::vector<double> vv(nn * n, NAN);
		for (size_t j=0; j<nn; j++) {
			if (!std::isnan(v[j])) {
				for (size_t k=0; k<classes.size(); k++) {
					if (v[j] == classes[k]) {
						if (keepvalue) {
							vv[j + k*nn] = classes[k];
						} else {
							vv[j + k*nn] = 1;	 // true
						}
					} else {
						vv[j + k*nn] = othervalue;
					}
				}

			}
		}
		if (!out.writeBlock(vv, i)) {
			return out;
		}
	}
	rg.stop();
	wg.stop();
	return(out);
}


SpatRaster SpatRaster::is_in(std::vector<double> m, SpatOptions &opt) {

	SpatRaster out = geometry();
	if (m.empty()) {
		out.setError("no matches supplied");
		return(out);
	}
	if (!hasValues()) {
		out.setError("input has no values");
		return(out);
	}

	int hasNAN = 0;
	for (size_t i=0; i<m.size(); i++) {
		if (std::isnan(m[i])) {
			hasNAN = 1;
			m.erase(m.begin()+i);
			break;
		}
	}
	if (m.empty()) { // only NA
		return isnan(false, opt);
	}


	// if m is very long, perhaps first check if the value is in range?

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	out.setValueType(3);
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		std::vector<double> vv(v.size(), 0);
		for (size_t j=0; j<v.size(); j++) {
			if (std::isnan(v[j])) {
				vv[j] = hasNAN;
			} else {
				for (size_t k=0; k<m.size(); k++) {
					if (v[j] == m[k]) {
						vv[j] = 1;
						break;
					}
				}
			}
		}

		if (!out.writeBlock(vv, i)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);
}



std::vector<std::vector<double>> SpatRaster::is_in_cells(std::vector<double> m, bool keepvalue, SpatOptions &opt) {

	std::vector<std::vector<double>> out(nlyr());
	std::vector<std::vector<double>> outval(nlyr());

	if (m.empty()) {
		return(out);
	}
	if (!hasValues()) {
		return(out);
	}
	bool hasNAN = false;
	for (size_t i=0; i<m.size(); i++) {
		if (std::isnan(m[i])) {
			hasNAN = true;
			m.erase(m.begin()+i);
			break;
		}
	}
//	if (m.size() == 0) { // only NA
		//nanOnly=true;
//	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		return(out);
	}

	BlockSize bs = getBlockSize(opt);
	size_t nc = ncol();
	for (size_t i = 0; i < bs.n; i++) {
		std::vector<double> v;
		readBlock(v, bs, i);
		size_t cellperlayer = bs.nrows[i] * nc;
		for (size_t j=0; j<v.size(); j++) {
			if (std::isnan(v[j])) {
				if (hasNAN)	{
					size_t cell = j % cellperlayer + bs.row[i] * nc;
					size_t lyr = j / cellperlayer;
					out[lyr].push_back(cell);
					if (keepvalue) outval[lyr].push_back(NAN);
				}
			} else {
				for (size_t k=0; k<m.size(); k++) {
					if (v[j] == m[k]) {
						size_t cell = j % cellperlayer + bs.row[i] * nc;
						size_t lyr = j / cellperlayer;
						out[lyr].push_back(cell);
						if (keepvalue) outval[lyr].push_back(v[j]);
						break;
					}
				}
			}
		}
	}
	rg.stop();
	if (keepvalue) {
		for (size_t i=0; i<nlyr(); i++) {
			out[i].insert( out[i].end(), outval[i].begin(), outval[i].end() );
		}
	}
	return(out);
}




SpatRaster SpatRaster::stretch(std::vector<double> minv, std::vector<double> maxv, std::vector<double> minq, std::vector<double> maxq, std::vector<double> smin, std::vector<double> smax, bool bylayer, double maxcell, SpatOptions &opt) {

    SpatRaster out = geometry(nlyr(), true, true, true, true);

	if (!hasValues()) return(out);

	size_t nl = nlyr();
	if (!bylayer) { nl = 1;}
	recycle(minv, nl);
	recycle(maxv, nl);
	recycle(minq, nl);
	recycle(maxq, nl);
	recycle(smin, nl);
	recycle(smax, nl);

	std::vector<std::vector<double>> q(nl);
	std::vector<bool> useS(nl, false);
	std::vector<double> mult(nl);

	for (size_t i=0; i<nl; i++) {
		if (minv[i] >= maxv[i]) {
			out.setError("maxv must be larger than minv");
			return out;
		}
		if ((!std::isnan(smin[i])) && (!std::isnan(smax[i]))) {
			if (smin[i] >= smax[i]) {
				out.setError("smax must be larger than smin");
				return out;
			}
			useS[i] = true;
			q[i] = {smin[i], smax[i]};
		} else {
			if (minq[i] >= maxq[i]) {
				out.setError("maxq must be larger than minq");
				return out;
			}
			if ((minq[i] < 0) || (maxq[i] > 1)) {
				out.setError("minq and maxq must be between 0 and 1");
				return out;
			}
		}
	}

	std::vector<bool> hR = hasRange();
	for (size_t i=0; i<nl; i++) {
		if (!useS[i]) {
			if ((minq[i]==0) && (maxq[i]==1) && hR[i]) {
				std::vector<double> rmn = range_min();
				std::vector<double> rmx = range_max();
				if (bylayer) {
					q[i] = {rmn[i], rmx[i]};
				} else {
					q[i] = {vmin(rmn, true), vmax(rmx, true)};
				}
			} else {
				std::vector<double> probs = {minq[i], maxq[i]};
				SpatOptions xopt(opt);
				std::vector<double> v;
				if (bylayer) {
					SpatRaster xx = subset({i}, xopt);
					std::vector<std::vector<double>> vv = xx.sampleRegularValues(maxcell, xopt);
					v = vv[0];
				} else {
					std::vector<std::vector<double>> vv = sampleRegularValues(maxcell, xopt);
					v.reserve(vv.size() * vv[0].size());
					for (const auto& r : vv) {
						v.insert(v.end(), r.begin(), r.end());
					}
				}
				q[i] = vquantile(v, probs, true);
			}
		}
		mult[i] = maxv[i] / (q[i][1]-q[i][0]);
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	if (bylayer) {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			size_t nc = out.bs.nrows[i] * ncol();
			for (size_t j=0; j<v.size(); j++) {
				size_t lyr = j / nc;
				v[j] = mult[lyr] * (v[j] - q[lyr][0]);
				if (v[j] < minv[lyr]) v[j] = minv[lyr];
				if (v[j] > maxv[lyr]) v[j] = maxv[lyr];
			}
			if (!out.writeBlock(v, i)) return out;
		}
	} else {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			size_t lyr = 0;
			for (size_t j=0; j<v.size(); j++) {
				v[j] = mult[lyr] * (v[j] - q[lyr][0]);
				if (v[j] < minv[lyr]) v[j] = minv[lyr];
				if (v[j] > maxv[lyr]) v[j] = maxv[lyr];
			}
			if (!out.writeBlock(v, i)) return out;
		}
	}
	rg.stop();
	wg.stop();

	return(out);
}



SpatRaster SpatRaster::apply(std::vector<size_t> ind, std::string fun, bool narm, std::vector<std::string> nms, std::vector<int64_t> time, std::string timestep, std::string timezone, std::string calendar, SpatOptions &opt) {

	recycle(ind, nlyr());
	std::vector<size_t> ui = vunique(ind);
	size_t nl = ui.size();
	SpatRaster out = geometry(nl);
	recycle(nms, nl);
	out.setNames(nms);
	if (!time.empty()) {
		recycle(time, nl);
		if (!out.setTime(time, timestep, timezone, calendar)) {
			out.addWarning("could not set time");
		}
	}

	if (!haveFun(fun)) {
		out.setError("unknown function argument");
		return out;
	}

	if (!hasValues()) return(out);

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}
	out.bs = getBlockSize(opt);
//	#ifdef useRcpp
//	out.pbar = new Progress(out.bs.n+2, opt.show_progress(bs.n));
//	out.pbar->increment();
//	#endif

	std::vector<std::vector<double>> v(nl);
	std::vector<size_t> ird(ind.size());
	std::vector<size_t> jrd(ind.size());
	for (size_t i=0; i<nl; i++) {
		for (size_t j=0; j<ind.size(); j++) {
			if (ui[i] == ind[j]) {
				v[i].push_back(0);
				ird[j] = i;
				jrd[j] = v[i].size()-1;
			}
		}
	}

	std::function<double(std::vector<double>&, bool)> theFun = getFun(fun);

	for (size_t i=0; i<out.bs.n; i++) {
        std::vector<double> a;
		readBlock(a, out.bs, i);
		size_t nc = out.bs.nrows[i] * ncol();
		std::vector<double> b(nc * nl);
		for (size_t j=0; j<nc; j++) {
			for (size_t k=0; k<ird.size(); k++) {
				v[ird[k]][jrd[k]] = a[j+k*nc];
			}
			for (size_t k=0; k<ui.size(); k++) {
				size_t off = k * nc + j;
				b[off] = theFun(v[k], narm);
			}
		}
		if (!out.writeBlock(b, i)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);
}



SpatRaster SpatRaster::mask(SpatRaster &x, bool inverse, double maskvalue, double updatevalue, SpatOptions &opt) {

	size_t nl = std::max(nlyr(), x.nlyr());
	SpatRaster out = geometry(nl, true, true, true, true);

	if (!hasValues()) {
		out.setError("raster has no values");
		return out;
	}
	if (!x.hasValues()) {
		out.setError("mask raster has no values");
		return out;
	}

	if (!out.compare_geom(x, false, true, opt.get_tolerance(), true, true, true, false)) {
		return(out);
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return(out);
	}
	std::vector<int> vt = getValueType(true);
	if (vt.size() == 1) {
		out.setValueType(vt[0]);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	std::vector<double> v, m;
	for (size_t i = 0; i < out.bs.n; i++) {
		readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		x.readValues(m, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		recycle(v, m);
		if (inverse) {
			if (std::isnan(maskvalue)) {
				for (size_t j=0; j < v.size(); j++) {
					if (!std::isnan(m[j])) {
						v[j] = updatevalue;
					}
				}
			} else {
				for (size_t j=0; j < v.size(); j++) {
					if (m[j] != maskvalue) {
						v[j] = updatevalue;
					}
				}
			}
		} else {
			if (std::isnan(maskvalue)) {
				for (size_t j=0; j < v.size(); j++) {
					if (std::isnan(m[j])) {
						v[j] = updatevalue;
					}
				}
			} else {
				for (size_t j=0; j < v.size(); j++) {
					if (m[j] == maskvalue) {
						v[j] = updatevalue;
					}
				}
			}
		}
		if (!out.writeBlock(v, i)) return out;

	}
	wg.stop();
	rg.stop();
	x_rg.stop();
	return(out);
}



SpatRaster SpatRaster::mask(SpatRaster &x, bool inverse, std::vector<double> maskvalues, double updatevalue, SpatOptions &opt) {


	maskvalues = vunique(maskvalues);
	if (maskvalues.size() == 1) {
		return mask(x, inverse, maskvalues[0], updatevalue, opt);
	}

	size_t nl = std::max(nlyr(), x.nlyr());
	SpatRaster out = geometry(nl, true);

	if (maskvalues.empty()) {
		out.setError("no mask value supplied");
		return(out);
	}

	if (!hasValues()) {
		out.setError("raster has no values");
		return out;
	}
	if (!x.hasValues()) {
		out.setError("mask raster has no values");
		return out;
	}

	if (!out.compare_geom(x, false, true, opt.get_tolerance(), true, true, true, false)) {
		return(out);
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return(out);
	}

	bool maskNA = false;
	for (int i = maskvalues.size()-1; i>=0; i--) {
		if (std::isnan(maskvalues[i])) {
			maskNA = true;
			maskvalues.erase(maskvalues.begin()+i);
		}
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	std::vector<double> v, m;
	for (size_t i = 0; i < out.bs.n; i++) {
		readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		x.readValues(m, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		recycle(v, m);
		if (inverse) {
			for (size_t i=0; i < v.size(); i++) {
				if (maskNA && std::isnan(m[i])) {
					v[i] = updatevalue;
				} else {
					bool found = false;
					for (size_t j=0; j < maskvalues.size(); j++) {
						if (m[i] == maskvalues[j]) {
							found = true;
							break;
						}
					}
					if (!found) v[i] = updatevalue;
				}
			}
		} else {
			for (size_t i=0; i < v.size(); i++) {
				if (maskNA && std::isnan(m[i])) {
					v[i] = updatevalue;
				} else {
					for (size_t j=0; j < maskvalues.size(); j++) {
						if (m[i] == maskvalues[j]) {
							v[i] = updatevalue;
							break;
						}
					}
				}
			}
		}
		if (!out.writeBlock(v, i)) return out;

	}
	wg.stop();
	rg.stop();
	x_rg.stop();
	return(out);
}

SpatRaster SpatRaster::mask(SpatOptions &opt) {
	SpatRaster out = geometry();

    if (!hasValues()) return out;
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nl = nlyr();
	size_t nc = ncol();
	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> v;
		std::vector<bool> w;
		readBlock(v, out.bs, i);
		size_t off = out.bs.nrows[i] * nc;
		w.resize(off, false);
		for (size_t j=0; j<off; j++) {
			for (size_t k=0; k<nl; k++) {
				size_t cell = j + k * off;
				if (std::isnan(v[cell])) {
					w[j] = true;
					continue;
				}
			}
		}
		std::vector<size_t> koff;
		koff.reserve(nl);
		for (size_t k=0; k<nl; k++) {
			koff.push_back(( size_t)k * off );
		}
		for (size_t j=0; j<w.size(); j++) {
			if (w[j]) {
				for (size_t k=0; k<nl; k++) {
					v[j+koff[k]] = NAN;
				}
			}
		}
		if (!out.writeBlock(v, i)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);

}

SpatRaster SpatRaster::mask(SpatVector &x, bool inverse, double updatevalue, bool touches, SpatOptions &opt) {

	SpatRaster out;
	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return out;
	}

	if (inverse) {
		if (opt.names.empty()) {
			opt.names = getNames();
		}
		out = rasterize(x, "", {updatevalue}, NAN, touches, "", false, true, true, opt);
	} else {
		SpatOptions topt(opt);
		out = rasterize(x, "", {1.0}, 0, touches, "", false, false, false, topt);
		if (out.hasError()) {
			return out;
		}
		if (std::isnan(updatevalue)) {
			out = mask(out, false, 0, updatevalue, opt);
		} else {
			out = mask(out, false, 0, updatevalue, topt);
			out = out.mask(*this, false, NAN, NAN, opt);
		}
	}

	if (!source[0].srs.is_equal(x.srs)) {
		out.addWarning("CRS do not match");
	}

	return(out);
}




SpatRaster SpatRaster::transpose(SpatOptions &opt) {

	SpatRaster out = geometry(nlyr(), true);
	SpatExtent eold = getExtent();
	SpatExtent enew = getExtent();
	enew.xmin = eold.ymin;
	enew.xmax = eold.ymax;
	enew.ymin = eold.xmin;
	enew.ymax = eold.xmax;
	out.setExtent(enew, false, true, "");
	out.source[0].ncol = nrow();
	out.source[0].nrow = ncol();
	if (!hasValues()) return out;
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}
	for (size_t i=0; i < out.bs.n; i++) {
		size_t nr = nrow();
		size_t nc = out.bs.nrows[i];
		std::vector<double> v;
		readValues(v, 0, nr, out.bs.row[i], nc);
		std::vector<double> vv(v.size());
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			// the offset for this block; not for all cells
			size_t off = lyr * nr * nc;
			for (size_t r = 0; r < nr; r++) {
				size_t rnc = off + r * nc;
				for (size_t c = 0; c < nc; c++) {
					vv[c*nr+r+off] = v[rnc+c];
				}
			}
		}
		if (!out.writeBlock(vv, i)) return out;
	}
	wg.stop();
	rg.stop();
	return(out);
}





SpatRaster SpatRaster::trim1(double value, size_t padding, SpatOptions &opt) {

	long nrl = nrow() * nlyr();
	long ncl = ncol() * nlyr();

	size_t r;
	size_t nr = nrow();
	bool rowfound = false;
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		SpatRaster out;
		out.setError(getError());
		return(out);
	}

	std::vector<double> v;
	size_t firstrow, lastrow, firstcol, lastcol;
	if (std::isnan(value)) {
		for (r=0; r<nr; r++) {
			readValues(v, r, 1, 0, ncol());
			if (std::count_if( v.begin(), v.end(), [](double d) { return std::isnan(d); } ) < ncl) {
				rowfound = true;
				break;
			}
		}

		if (!rowfound) {
			SpatRaster out;
			out.setError("only cells with NA found");
			return out;
		}

		firstrow = (r >= padding) ? r - padding : size_t(0);

		for (r=nrow()-1; r>firstrow; r--) {
			readValues(v, r, 1, 0, ncol());
			if (std::count_if(v.begin(), v.end(), [](double d) { return std::isnan(d); } ) < ncl) {
				break;
			}
		}

		lastrow = (nrow() > 0) ? std::min(r + padding, nrow() - 1) : size_t(0);

		if (lastrow < firstrow) {
			std::swap(firstrow, lastrow);
		}
		size_t c;
		for (c=0; c<ncol(); c++) {
			readValues(v, 0, nrow(), c, 1);
			if (std::count_if( v.begin(), v.end(), [](double d) { return std::isnan(d); } ) < nrl) {
				break;
			}
		}
		firstcol = (c >= padding) ? c - padding : size_t(0);

		for (c=ncol()-1; c>firstcol; c--) {
			readValues(v, 0, nrow(), c, 1);
			if (std::count_if( v.begin(), v.end(), [](double d) { return std::isnan(d); } ) < nrl) {
				break;
			}
		}
		lastcol = (ncol() > 0) ? std::min(c + padding, ncol() - 1) : size_t(0);
	} else {
		for (r=0; r<nr; r++) {
			readValues(v, r, 1, 0, ncol());
			if (std::count( v.begin(), v.end(), value) < ncl) {
				rowfound = true;
				break;
			}
		}

		if (!rowfound) {
			SpatRaster out;
			out.setError("only cells with value: " + std::to_string(value) + " found");
			return out;
		}

		firstrow = (r >= padding) ? r - padding : size_t(0);

		for (r=nrow()-1; r>firstrow; r--) {
			readValues(v, r, 1, 0, ncol());
			if (std::count( v.begin(), v.end(), value) < ncl) {
				break;
			}
		}

		lastrow = (nrow() > 0) ? std::min(r + padding, nrow() - 1) : size_t(0);

		if (lastrow < firstrow) {
			std::swap(firstrow, lastrow);
		}
		size_t c;
		for (c=0; c<ncol(); c++) {
			readValues(v, 0, nrow(), c, 1);
			if (std::count( v.begin(), v.end(), value) < nrl) {
				break;
			}
		}
		firstcol = (c >= padding) ? c - padding : size_t(0);


		for (c=ncol()-1; c>firstcol; c--) {
			readValues(v, 0, nrow(), c, 1);
			if (std::count( v.begin(), v.end(), value) < nrl) {
				break;
			}
		}
		lastcol = (ncol() > 0) ? std::min(c + padding, ncol() - 1) : size_t(0);

	}
	rg.stop();
	if (lastcol < firstcol) {
		std::swap(firstcol, lastcol);
	}

	std::vector<double> res = resolution();
	double xr = res[0];
	double yr = res[1];
	SpatExtent e = SpatExtent(xFromCol(firstcol)-0.5*xr, xFromCol(lastcol)+0.5*xr, yFromRow(lastrow)-0.5*yr, yFromRow(firstrow)+0.5*yr);

	return( crop(e, "near", false, opt) ) ;
}


void block_cols(const std::vector<double> &v, std::function<bool(double,double)> fun, const double &value, size_t &firstcol, size_t &lastcol, bool &firstcoldone, bool &lastcoldone, const size_t &firstrow, const size_t &lastrow, const size_t &nr, const size_t &nc, const size_t &nl, const size_t &padding) {

	size_t maxcol = nc - padding - 1;

	std::vector<size_t> loff(nl);
	for (size_t i=0; i<nl; i++) {
		loff[i] = i * nr * nc;
	}

	if (!firstcoldone) {
		for (size_t r=firstrow; r<lastrow; r++) {
			size_t roff = r * nc;
			for (size_t lyr=0; lyr<nl; lyr++) {
				for (size_t c=0; c<firstcol; c++) {
					if (fun(v[loff[lyr] + roff + c], value)) {
						firstcol = c;
						if (firstcol <= padding) firstcoldone = true;
						break;
					}
				}
				if (firstcoldone) break;
			}
			if (firstcoldone) break;
		}
	}
	if (!lastcoldone) {
		for (size_t r=firstrow; r<lastrow; r++) {
			size_t roff = r * nc;
			for (size_t lyr=0; lyr<nl; lyr++) {
				for (long c=(nc-1); c>=(long)lastcol; c--) {
					if (fun(v[loff[lyr] + roff + c], value)) {
						lastcol = c;
						if (lastcol >= maxcol) lastcoldone = true;
						break;
					}
				}
				if (lastcoldone) break;
			}
			if (lastcoldone) break;
		}
	}
}


inline bool trim_value(const double &x, const double &y) {
	return x != y;
}

inline bool trim_nan(const double &x, const double &y) {
	return !std::isnan(x);
}

SpatRaster SpatRaster::trim2(double value, size_t padding, SpatOptions &opt) {

// check if opt.filename exists and overwrite=false?

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		SpatRaster out;
		out.setError(getError());
		return(out);
	}

	std::vector<double> v;
	BlockSize bs = getBlockSize(opt);
	size_t nl = nlyr();
	size_t nc = ncol();
	size_t nr = nrow();
	bool firstrowfound = false;
	bool lastrowfound = false;
	bool firstcolfound = false;
	bool lastcolfound = false;


	size_t bstart = 0;
	size_t bend = bs.n - 1;

	size_t firstrow = nr-1;
	size_t lastrow = 0;
	size_t firstcol = nc-1;
	size_t lastcol = 0;

	if (padding >= nc) {
		firstcolfound = true;
		lastcolfound = true;
		firstcol = 0;
		lastcol = nc-1;
	}
	if (padding >= nr) {
		firstrowfound = true;
		lastrowfound = true;
		firstrow = 0;
		lastrow = nr-1;
	}

	std::function<bool(double,double)> fun;

	if (std::isnan(value)) {
		fun = trim_nan;
	} else {
		fun = trim_value;
	}

	bool rowfound = false;
	for (size_t i=0; i<bs.n; i++) {
		if (firstrowfound) {
			rowfound = true;
			break;
		}
		bstart = i+1;
		readBlock(v, bs, i);
		std::vector<size_t> loff(nl);
		for (size_t j=0; j<nl; j++) {
			loff[j] = j * bs.nrows[i] * nc;
		}
		for (size_t r=0; r<bs.nrows[i]; r++) {
			size_t roff = r * nc;
			for (size_t lyr=0; lyr<nl; lyr++) {
				for (size_t j=0; j<nc; j++) {
					if (fun(v[loff[lyr] + roff + j], value)) {
						rowfound = true;
						firstrow = r;
						break;
					}
				}
				if (rowfound) break;
			}
			if (rowfound) break;
		}
		if (rowfound) {
			block_cols(v, fun, value, firstcol, lastcol, firstcolfound, lastcolfound, firstrow, bs.nrows[i], bs.nrows[i], nc, nl, padding);
			break;
		}
	}

	if (bstart > 0) {
		firstrow += bs.row[bstart-1];
	}

	if (!rowfound) {
		SpatRaster out;
		out.setError("only cells with NA found");
		return out;
	}

	lastrow = firstrow;
	rowfound = false;
	if (!lastrowfound) {
		if (bstart == bs.n) { // no need to read v again
			bend = bstart;
			size_t i = bs.n - 1;
			std::vector<size_t> loff(nl);
			for (size_t j=0; j<nl; j++) {
				loff[j] = j * bs.nrows[i] * nc;
			}
			for (long r=(bs.nrows[i]-1); r>=0; r--) {
				size_t roff = r * nc;
				for (size_t lyr=0; lyr<nl; lyr++) {
					for (size_t j=0; j<nc; j++) {
						if (fun(v[loff[lyr] + roff + j], value)) {
							rowfound = true;
							lastrow = r;
							break;
						}
					}
					if (rowfound) break;
				}
				if (rowfound) break;
			}
			block_cols(v, fun, value, firstcol, lastcol, firstcolfound, lastcolfound, 0, lastrow, bs.nrows[i], nc, nl, padding);
			lastrow += bs.row[i];

		} else { // read blocks from bottom

			for (long i=(bs.n-1); i>=0; i--) {
				bend = i;
				readBlock(v, bs, i);
				std::vector<size_t> loff(nl);
				for (size_t j=0; j<nl; j++) {
					loff[j] = j * bs.nrows[i] * nc;
				}
				for (long r=(bs.nrows[i]-1); r>=0; r--) {
					size_t roff = r * nc;
					for (size_t lyr=0; lyr<nl; lyr++) {
						for (size_t j=0; j<nc; j++) {
							if (fun(v[loff[lyr] + roff + j], value)) {
								rowfound = true;
								lastrow = r;
								break;
							}
						}
						if (rowfound) break;
					}
					if (rowfound) break;
				}

				if (rowfound) {
					block_cols(v, fun, value, firstcol, lastcol, firstcolfound, lastcolfound, 0, lastrow, bs.nrows[i], nc, nl, padding);
					break;
				}
			}
			lastrow += bs.row[bend];
		}
	}
	for (size_t i=bstart; i<bend; i++) {
		if (firstcolfound && lastcolfound) break;
		readBlock(v, bs, i);
		block_cols(v, fun, value, firstcol, lastcol, firstcolfound, lastcolfound, 0, bs.nrows[i], bs.nrows[i], nc, nl, padding);
	}

	firstrow = (firstrow >= padding) ? firstrow - padding : size_t(0);
	lastrow  = (nr > 0) ? std::min(lastrow + padding, nr - 1) : size_t(0);
	firstcol = (firstcol >= padding) ? firstcol - padding : size_t(0);
	lastcol  = (nc > 0) ? std::min(lastcol + padding, nc - 1) : size_t(0);

	rg.stop();
	std::vector<double> res = resolution();
	double xr = res[0];
	double yr = res[1];
	SpatExtent e = SpatExtent(xFromCol(firstcol)-0.5*xr, xFromCol(lastcol)+0.5*xr, yFromRow(lastrow)-0.5*yr, yFromRow(firstrow)+0.5*yr);

	return( crop(e, "near", false, opt) ) ;
}



void clamp_vector(std::vector<double> &v, double low, double high, bool usevalue) {
	size_t n = v.size();
	if (usevalue) {
		for (size_t i=0; i<n; i++) {
			if ( v[i] < low ) {
				v[i] = low;
			} else if ( v[i] > high ) {
				v[i] = high;
			}
		}
	} else {
		for (size_t i=0; i<n; i++) {
			if ( (v[i] < low ) || (v[i] > high)) {
				v[i] = NAN;
			}
		}
	}
}



SpatRaster SpatRaster::clamp(std::vector<double> low, std::vector<double> high, bool usevalue, SpatOptions &opt) {

	SpatRaster out = geometry(nlyr(), true);
	if (!hasValues()) {
		out.setError("cannot clamp a raster with no values");
		return out;
	}
	if (low.empty() || high.empty()) {
		out.setError("you must provide low and high clamp values");
		return out;
	}
	size_t nl = nlyr();
	if ((low.size() > nl) || (high.size() > nl)) {
		out.setError("there are more low and/or high values than layers");
		return out;
	}
	bool do_one = true;
	if ((low.size() > 1) || (high.size() > 1)) {
		do_one = false;
		recycle(low, nl);
		recycle(high, nl);
	}
	for (size_t i=0; i<low.size(); i++) {
		if (low[i] > high[i]) {
			out.setError("lower clamp value cannot be larger than the higher clamp value");
			return out;
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	if (do_one) {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			clamp_vector(v, low[0], high[0], usevalue);
			if (!out.writeBlock(v, i)) return out;
		}
	} else {
		size_t nc = ncol();
		for (size_t i = 0; i < out.bs.n; i++) {
			size_t off = out.bs.nrows[i] * nc;
			std::vector<double> v;
			readBlock(v, out.bs, i);
			if (usevalue) {
				for (size_t j=0; j<nl; j++) {
					size_t start = j * off;
					size_t end = start + off;
					for (size_t k=start; k<end; k++) {
						if (v[k] < low[j] ) {
							v[k] = low[j];
						} else if ( v[k] > high[j] ) {
							v[k] = high[j];
						}
					}
				}
			} else {
				for (size_t j=0; j<nl; j++) {
					size_t start = j * off;
					size_t end = start + off;
					for (size_t k=start; k<end; k++) {
						if ((v[k] < low[j] ) || (v[k] > high[j])) {
							v[k] = NAN;
						}
					}
				}
			}
			if (!out.writeBlock(v, i)) return out;
		}
	}
	rg.stop();
	wg.stop();
	return(out);
}

SpatRaster SpatRaster::clamp_raster(SpatRaster &x, SpatRaster &y, std::vector<double> low, std::vector<double> high, bool usevalue, SpatOptions &opt) {

	SpatRaster out = geometry(nlyr(), true);
	if (!hasValues()) {
		out.setError("cannot clamp a raster with no values");
		return out;
	}
	size_t nl = nlyr();
	bool do_one = true;
	bool rA = false;
	bool rB = false;
	bool onex = true;
	bool oney = true;
	if (std::isnan(low[0])) {
		rA = true;
		if (!x.hasValues()) {
			out.setError("cannot clamp with raster that has no values");
			return out;
		}
		if (x.nlyr() > 1) {
			if (x.nlyr() != nl) {
				out.setError("clamp raster must have one layer or the same number of layers as x");
				return out;
			} else {
				onex = false;
			}
		}
	} else {
		if (low.size() > nl) {
			out.setError("there are more low values than layers");
			return out;
		}
	}

	if (std::isnan(high[0])) {
		rB = true;
		if (!y.hasValues()) {
			out.setError("cannot clamp with raster that has no values");
			return out;
		}
		if (y.nlyr() > 1) {
			if (y.nlyr() != nl) {
				out.setError("clamp raster must have one layer or the same number of layers as x");
				return out;
			} else {
				oney = false;
			}
		}
	} else {
		if (high.size() > nl) {
			out.setError("there are more high values than layers");
			return out;
		}
	}

	if ((low.size() > 1) || (high.size() > 1) || rA || rB) {
		do_one = false;
		recycle(low, nl);
		recycle(high, nl);
	}
	if (!(rA | rB)) {
		for (size_t i=0; i<low.size(); i++) {
			if (low[i] > high[i]) {
				out.setError("lower clamp value cannot be larger than the higher clamp value");
				return out;
			}
		}
	}

	SpatReadGuard x_rg;
	if (rA) {
		if (!x_rg.start(x)) {
			out.setError(x.getError());
			return(out);
		}
	}
	SpatReadGuard y_rg;
	if (rB) {
		if (!y_rg.start(y)) {
			out.setError(y.getError());
			return(out);
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	opt.ncopies = (1 + oney + onex) * opt.ncopies;
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	if (!(rA | rB)) {
		if (do_one) {
			for (size_t i = 0; i < out.bs.n; i++) {
				std::vector<double> v;
				readBlock(v, out.bs, i);
				clamp_vector(v, low[0], high[0], usevalue);
				if (!out.writeBlock(v, i)) return out;
			}
		} else {
			size_t nc = ncol();
			for (size_t i = 0; i < out.bs.n; i++) {
				size_t off = out.bs.nrows[i] * nc;
				std::vector<double> v;
				readBlock(v, out.bs, i);
				if (usevalue) {
					for (size_t j=0; j<nl; j++) {
						size_t start = j * off;
						size_t end = start + off;
						for (size_t k=start; k<end; k++) {
							if (v[k] < low[j] ) {
								v[k] = low[j];
							} else if ( v[k] > high[j] ) {
								v[k] = high[j];
							}
						}
					}
				} else {
					for (size_t j=0; j<nl; j++) {
						size_t start = j * off;
						size_t end = start + off;
						for (size_t k=start; k<end; k++) {
							if ((v[k] < low[j] ) || (v[k] > high[j])) {
								v[k] = NAN;
							}
						}
					}
				}
				if (!out.writeBlock(v, i)) return out;
			}
		}
	} else if (rA & rB) {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v, vx, vy;
			readBlock(v, out.bs, i);
			x.readBlock(vx, out.bs, i);
			y.readBlock(vy, out.bs, i);
			size_t ncl = vx.size();
			if (usevalue) {
				for (size_t j=0; j<v.size(); j++) {
					size_t kx = onex ? j % ncl : j;
					size_t ky = oney ? j % ncl : j;
					if (v[j] < vx[kx] ) {
						v[j] = vx[kx];
					} else if ( v[j] > vy[ky] ) {
						v[j] = vy[ky];
					}
				}
			} else {
				for (size_t j=0; j<v.size(); j++) {
					size_t kx = onex ? j % ncl : j;
					size_t ky = oney ? j % ncl : j;
					if (v[j] < vx[kx] ) {
						v[j] = NAN;
					} else if ( v[j] > vy[ky] ) {
						v[j] = NAN;
					}
				}
			}
			if (!out.writeBlock(v, i)) return out;
		}
	} else if (rA) {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v, vx;
			readBlock(v, out.bs, i);
			x.readBlock(vx, out.bs, i);
			size_t ncl = vx.size();
			if (usevalue) {
				for (size_t j=0; j<v.size(); j++) {
					size_t k = onex ? j % ncl : j;
					size_t lyr = j / ncl;
					if (v[j] < vx[k] ) {
						v[j] = vx[k];
					} else if ( v[j] > high[lyr] ) {
						v[j] = high[lyr];
					}
				}
			} else {
				for (size_t j=0; j<v.size(); j++) {
					size_t k = onex ? j % ncl : j;
					size_t lyr = j / ncl;
					if (v[j] < vx[k] ) {
						v[j] = NAN;
					} else if ( v[j] > high[lyr] ) {
						v[j] = NAN;
					}
				}
			}
			if (!out.writeBlock(v, i)) return out;
		}
	} else if (rB) {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v, vy;
			readBlock(v, out.bs, i);
			y.readBlock(vy, out.bs, i);
			size_t ncl = vy.size();
			if (usevalue) {
				for (size_t j=0; j<v.size(); j++) {
					size_t k = oney ? j % ncl : j;
					size_t lyr = j / ncl;
					if (v[j] < low[lyr]) {
						v[j] = low[lyr];
					} else if (v[j] > vy[k]) {
						v[j] = vy[k];
					}
				}
			} else {
				for (size_t j=0; j<v.size(); j++) {
					size_t k = oney ? j % ncl : j;
					size_t lyr = j / ncl;
					if (v[j] < low[lyr]) {
						v[j] = NAN;
					} else if (v[j] > vy[k]) {
						v[j] = NAN;
					}
				}
			}
			if (!out.writeBlock(v, i)) return out;
		}
	}

	rg.stop();
	x_rg.stop();
	y_rg.stop();

	wg.stop();
	return(out);
}



std::vector<double> bip2bil(const std::vector<double> &v, size_t nl) {

	size_t n = v.size();
	size_t ncell = n / nl;

	std::vector<double> out(n);
	std::vector<size_t> offlyr(nl);
	for (size_t j=0; j<nl; j++) {
		offlyr[j] = j * ncell;
	}

	for (size_t i=0; i<ncell; i++) {
		size_t off = i * nl;
		for (size_t j=0; j<nl; j++) {
			out[offlyr[j] + i] = v[off + j];
		}
	}
	return out;
}



SpatRaster SpatRaster::clamp_ts(bool min, bool max, SpatOptions &opt) {

	SpatRaster out = geometry(nlyr(), true);
	if (!hasValues()) {
		out.setError("cannot clamp a raster with no values");
		return out;
	}
	if (!(min || max)) {
		out.setError("min or max must be TRUE");
		return(out);
	}
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nl = nlyr();
	size_t nc = ncol();
	for (size_t i=0; i<out.bs.n; i++) {
		size_t ncells = out.bs.nrows[i] * nc;
		std::vector<double> v;
		readBlockIP(v, out.bs, i);

		for (size_t j=0; j<ncells; j++) {
			size_t start = j * nl;
			size_t end = start + nl;
			if (min) {
				double minv = min_se_rm(v, start, end);
				double wmin = whichmin_se_rm(v, start, end);
				for (size_t k=start; k<(start+wmin); k++) {
					v[k] = minv;
				}
			}
			if (max) {
				double maxv = max_se_rm(v, start, end);
				double wmax = whichmax_se_rm(v, start, end);
				for (size_t k=(start+wmax); k<end; k++) {
					v[k] = maxv;
				}
			}
		}
		v = bip2bil(v, nl);
		if (!out.writeBlock(v, i)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);
}



SpatRaster SpatRaster::selRange(SpatRaster x, int z, int recycleby, SpatOptions &opt) {

	int nl = nlyr();
	z = std::max(1, std::min(z, nl));
	size_t nrecs = 1;
	if (recycleby > 1 && recycleby < nl) {
		nrecs = nl / recycleby;
	} else {
		recycleby = 0;
	}
	SpatRaster out = geometry( z * nrecs );
	if (!out.compare_geom(x, false, false, opt.get_tolerance())) {
		return(out);
	}
	if (!hasValues()) return(out);

	if (x.nlyr() > 1) {
		out.setError("index raster must have only one layer");
		return out;
	}
	if (!x.hasValues()) {
		out.setError("index raster has no values");
		return out;
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return(out);
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}
	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> v, idx;
		readBlock(v, out.bs, i);
		x.readBlock(idx, out.bs, i);
		size_t is = idx.size();
		std::vector<double> vv(is*z*nrecs, NAN);
		size_t ncell = out.bs.nrows[i] * ncol(); // same as is?

		for (size_t j=0; j<is; j++) {  //index.size (each cell)
			for (size_t k=0; k<nrecs; k++) {
				int start = idx[j] - 1 + k * recycleby;  // first layer for this cell
				int offbase = (k*z) * ncell;
				if ((start >= 0) && (start < nl)) {
					int zz = std::min(nl-start, z); // do not surpass the last layer
					for (int i=0; i<zz; i++){
						size_t offin = (start + i) * ncell + j;
						size_t offout = offbase + i * ncell + j;
						vv[offout] = v[offin];
					}
				}
			}
		}
		//for (size_t j=0; j<is; j++) {
		//	int index = idx[j] - 1;
		//	if ((index >= 0) && (index < nl)) {
		//		vv[j] = v[j + index * ncell];
		//	}
		//}
		if (!out.writeBlock(vv, i)) return out;
	}
	rg.stop();
	x_rg.stop();
	wg.stop();
	return(out);
}


SpatRaster SpatRaster::roll(size_t n, std::string fun, std::string type, bool circular, bool narm, SpatOptions &opt) {

	SpatRaster out = geometry();
	if (!hasValues()) {
		out.setError("no values in input");
		return(out);
	}
	if (!haveFun(fun)) {
		out.setError("unknown function argument");
		return out;
	}
	if (n >= nlyr()) {
		out.setError("it makes no sense to use a rolling function with n >= nlyr(x)");
		return out;
	}
	if (n <= 1) {
		out.setError("n should be > 1");
		return out;
	}
	std::vector<std::string> types = {"around", "to", "from"};
	if (!is_in_vector(type, types)) {
		out.setError("unknown roll type, should be 'around', 'to', or 'from'");
		return out;
	}

	// to do: use functions that iterate over vector instead of copying

	std::function<double(std::vector<double>&, bool)> theFun = getFun(fun);

	size_t nl = nlyr();
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}

	if (circular) {
		for (size_t i=0; i<out.bs.n; i++) {
			std::vector<double> v;
			readBlockIP(v, out.bs, i);
			size_t ncell = out.bs.nrows[i] * ncol();
			std::vector<double> vv(v.size(), NAN);
			if (type=="from") {
				for (size_t j=0; j<ncell; j++) {
					size_t offset = j*nl;
					for (size_t k=0; k<nl; k++) {
						std::vector<double> se;
						size_t start = offset + k;
						size_t end = k + n;
						if (end > nl) {
							size_t cend = end - nl;
							se = {v.begin()+offset, v.begin()+offset+cend};
							end = nl;
						}
						end += offset;
						se.insert(se.end(), v.begin()+start, v.begin()+end);
						vv[ncell * k + j] = theFun(se, narm);
					}
				}
			} else if (type=="around") {
				size_t halfn = n / 2;
				for (size_t j=0; j<ncell; j++) {
					size_t offset = j*nl;
					for (size_t k=0; k<nl; k++) {
						std::vector<double> se;
						size_t start, end;
						if (k < halfn) {
							start = 0;
							end = n + k - halfn;
							size_t cbegin = nl - (halfn - k);
							se = {v.begin()+offset+cbegin, v.begin()+offset+nl};
						} else {
							start = k - halfn;
							end = start + n;
						}
						if (end > nl) {
							end = nl;
							size_t cend = end - nl + 1;
							se = {v.begin()+offset, v.begin()+offset+cend};
						}
						start += offset;
						end += offset;
						se.insert(se.end(), v.begin()+start, v.begin()+end);
						vv[ncell * k + j] = theFun(se, narm);
					}
				}
			} else if (type=="to") {
				for (size_t j=0; j<ncell; j++) {
					size_t offset = j*nl;
					for (size_t k=0; k<nl; k++) {
						std::vector<double> se;
						size_t start;
						size_t end = offset + k + 1;
						if (k < (n-1)) {
							start = offset;
							size_t cbegin = nl - (n - k - 1);
							se = {v.begin()+offset+cbegin, v.begin()+offset+nl};
						} else {
							start = end - n;
						}
						se.insert(se.end(), v.begin()+start, v.begin()+end);
						vv[ncell * k + j] = theFun(se, narm);
					}
				}
			}
			if (!out.writeBlock(vv, i)) return out;
		}
	} else { // not circular
		std::vector<double> se;
		for (size_t i=0; i<out.bs.n; i++) {
			std::vector<double> v;
			readBlockIP(v, out.bs, i);
			size_t ncell = out.bs.nrows[i] * ncol();
			std::vector<double> vv(v.size(), NAN);
			if (type=="from") {
				for (size_t j=0; j<ncell; j++) {
					size_t offset = j*nl;
					for (size_t k=0; k<nl; k++) {
						size_t start = offset + k;
						size_t end = k + n;
						if (end > nl) {
							if (narm) {
								end = nl;
							} else {
								continue;
							}
						}
						end += offset;
						se = {v.begin()+start, v.begin()+end};
						vv[ncell * k + j] = theFun(se, narm);
					}
				}
			} else if (type=="around") {
				size_t halfn = n / 2;
				for (size_t j=0; j<ncell; j++) {
					size_t offset = j*nl;
					for (size_t k=0; k<nl; k++) {
						size_t start, end;
						if (k < halfn) {
							if (narm) {
								start = 0;
								end = n + k - halfn;
							} else {
								continue;
							}
						} else {
							start = k - halfn;
							end = start + n;
						}
						if (end > nl) {
							if (narm) {
								end = nl;
							} else {
								continue;
							}
						}
						start += offset;
						end += offset;
						se = {v.begin()+start, v.begin()+end};
						vv[ncell * k + j] = theFun(se, narm);
					}
				}
			} else if (type=="to") {
				for (size_t j=0; j<ncell; j++) {
					size_t offset = j*nl;
					for (size_t k=0; k<nl; k++) {
						size_t start;
						size_t end = offset + k + 1;
						if (k < (n-1)) {
							if (narm) {
								start = offset;
							} else {
								continue;
							}
						} else {
							start = end - n;
						}
						se = {v.begin()+start, v.begin()+end};
						vv[ncell * k + j] = theFun(se, narm);
					}
				}
			}
			if (!out.writeBlock(vv, i)) return out;
		}
	}
	rg.stop();
	wg.stop();
	return out;
}


SpatRaster SpatRaster::rapply(SpatRaster x, double first, double last, std::string fun, bool clamp, bool narm, bool circular, SpatOptions &opt) {

	SpatRaster out = geometry(1);
	if (!haveFun(fun)) {
		out.setError("unknown function argument");
		return out;
	}

	bool sval = !std::isnan(first);
	bool eval = !std::isnan(last);
	if (sval && eval) {
		out.setError("arguments `first` or `last` must be NA. See `app` for other cases");
		return out;
	}
	int start = sval ? first-1 : -99;
	int end = eval ? last-1 : -999;

	if (!out.compare_geom(x, false, false, opt.get_tolerance())) {
		return(out);
	}
	if (!x.hasValues()) {
		out.setError("index raster has no values");
		return out;
	}
	size_t expnl = 2 - (sval + eval);
	if (x.nlyr() != expnl) {
		out.setError("index raster must have " + std::to_string(expnl) + "layer(s)");
		return out;
	}
	if (!hasValues()) {
		out.setError("no values in input");
		return(out);
	}

	std::function<double(std::vector<double>&, bool)> theFun = getFun(fun);

	int nl = nlyr();
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return(out);
	}
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}

	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> v, idx;
		readBlock(v, out.bs, i);
		x.readBlock(idx, out.bs, i);
		size_t ncell = out.bs.nrows[i] * ncol();
		std::vector<double> vv(ncell, NAN);
		for (size_t j=0; j<ncell; j++) {
			if (std::isnan(idx[j])) continue;
			if (sval) {
				end = idx[j] - 1;
			} else if (eval) {
				start = idx[j] - 1;
			} else {
				start = idx[j] - 1;
				double dend = idx[j+ncell]-1;
				if (std::isnan(dend)) continue;
				end   = dend;
			}

			if (clamp) {
				start = start < 0 ? 0 : start;
				end = end >= nl ? (nl-1) : end;
				if (circular) {
					end = end < 0 ? 0 : end;
					start = start >= nl ? (nl-1) : start;
				}
			}

			bool inrange = (start < nl) && (end < nl) && (start >= 0) && (end >= 0);
			bool circ = false;
			if (start > end) {
				if (circular) {
					circ = true;
				} else {
					inrange = false;
				}
			}

			if (inrange) {
				std::vector<double> se;
				if (circ) {
					se.reserve(end + nl - start + 1);
					for (int k = start; k<nl; k++){
						size_t off = k * ncell + j;
						se.push_back(v[off]);
					}
					for (int k = 0; k<=end; k++){
						size_t off = k * ncell + j;
						se.push_back(v[off]);
					}
					vv[j] = theFun(se, narm);
				} else {
					se.reserve(end-start+1);
					for (int k = start; k<=end; k++){
						size_t off = k * ncell + j;
						se.push_back(v[off]);
					}
					vv[j] = theFun(se, narm);
				}
			}
		}
		if (!out.writeBlock(vv, i)) return out;
	}
	rg.stop();
	x_rg.stop();
	wg.stop();
	return(out);
}


std::vector<std::vector<double>> SpatRaster::rappvals(SpatRaster x, double first, double last, bool clamp, bool all, double fill, size_t startrow, size_t nrows, bool circular) {

	std::vector<std::vector<double>> r;

	bool sval = !std::isnan(first);
	bool eval = !std::isnan(last);
	if (sval && eval) {
		setError("first or last must be NA. See `app` for other cases");
		return r;
	}
	int start = sval ? first-1 : 0;
	int end = eval ? last-1 : 0;

	if (!compare_geom(x, false, false, 0.1)) {
		return(r);
	}
	if (!hasValues()) {
		return r;
	}
	if (!x.hasValues()) {
		setError("index raster has no values");
		return r;
	}
	size_t expnl = 2 - (sval + eval);
	if (x.nlyr() != expnl) {
		setError("index raster must have " + std::to_string(expnl) + "layer(s)");
		return r;
	}

	int nl = nlyr();
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		return(r);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		setError(x.getError());
		return(r);
	}

	std::vector<double> v, idx;
	readValues(v, startrow, nrows, 0, ncol());
	x.readValues(idx, startrow, nrows, 0, ncol());
	size_t ncell = nrows * ncol();
	r.resize(ncell);

	for (size_t j=0; j<ncell; j++) {
		if (std::isnan(idx[j])) {
			if (all) {
				r[j].resize(nl, NAN);
			} else {
				r[j].push_back(NAN);
			}
			continue;
		}
		if (sval) {
			end = idx[j] - 1;
			//end = idx[j];
		} else if (eval) {
			start = idx[j] - 1;
		} else {
			start = idx[j] - 1;
			//double dend = idx[j+ncell];
			double dend = idx[j+ncell]-1;
			end = std::isnan(dend) ? -999 : (int) dend;
		}
		if (clamp) {
			start = start < 0 ? 0 : start;
			end = end >= nl ? (nl-1) : end;
			if (circular) {
				end = end < 0 ? 0 : end;
				start = start >= nl ? (nl-1) : start;
			}
		}

		bool inrange = (start < nl) && (end < nl) && (start >= 0) && (end >= 0);
		bool circ = false;
		if (start > end) {
			if (circular) {
				circ = true;
			} else {
				inrange = false;
			}
		}

		if (all) {
			if (inrange) {
				r[j].resize(nl, fill);
				if (circ) {
					for (int k=start; k<nl; k++){
						size_t off = k * ncell + j;
						r[j][k] = v[off];
					}
					for (int k=0; k<=end; k++){
						size_t off = k * ncell + j;
						r[j][k] = v[off];
					}
				} else {
					for (int k = start; k<=end; k++){
						size_t off = k * ncell + j;
						r[j][k] = v[off];
					}
				}
			} else {
				r[j].resize(nl, NAN);
			}
		} else if (inrange) {
			if (circ) {
				r[j].reserve(end + (nl-start) + 1);
				for (int k=start; k<nl; k++){
					size_t off = k * ncell + j;
					r[j].push_back(v[off]);
				}
				for (int k=0; k<=end; k++){
					size_t off = k * ncell + j;
					r[j].push_back(v[off]);
				}
			} else {
				r[j].reserve(end-start+1);
				for (int k=start; k<=end; k++){
					size_t off = k * ncell + j;
					r[j].push_back(v[off]);
				}
			}
		} else {
			r[j].push_back(NAN);
		}

	}
	rg.stop();
	x_rg.stop();
	return(r);
}


bool disaggregate_dims(std::vector<size_t> &fact, std::string &message ) {

	size_t fs = fact.size();
	if ((fs > 3) | (fs == 0)) {
		message = "argument 'fact' should have length 1, 2, or 3";
		return false;
	}
	auto min_value = *std::min_element(fact.begin(),fact.end());
	if (min_value < 1) {
		message = "values in argument 'fact' should be > 0";
		return false;
	}
	auto max_value = *std::max_element(fact.begin(),fact.end());
	if (max_value == 1) {
		message = "all values in argument 'fact' are 1, nothing to do";
		return false;
	}

	fact.resize(3);
	if (fs == 1) {
		fact[1] = fact[0];
	}
	fact[2] = 1;
	return true;
}



SpatRaster SpatRaster::disaggregate(std::vector<size_t> fact, SpatOptions &opt) {

    SpatRaster out = geometry(nlyr(), true);
	std::string message = "";
	if (!disaggregate_dims(fact, message)) {
		if (message.substr(0,3) == "all") {
			out = *this;
			out.addWarning(message);
		} else {
			out.setError(message);
		}
		return out;
	}

    out.source[0].nrow = out.source[0].nrow * fact[0];
    out.source[0].ncol = out.source[0].ncol * fact[1];
    out.source[0].nlyr = out.source[0].nlyr * fact[2];

    if (!hasValues()) {
        return out;
    }

	opt.ncopies = 4 + fact[0]*fact[1]*fact[2];
	BlockSize bs = getBlockSize(opt);
	opt.steps = bs.n;
	//opt.set_blocksizemp();
	size_t nc = ncol();
	size_t nl = nlyr();
	std::vector<double> newrow(nc*fact[1]);
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	for (size_t i = 0; i < bs.n; i++) {
		std::vector<double> v, vout;
		readValues(v, bs.row[i], bs.nrows[i], 0, nc);
		vout.reserve(v.size() * fact[0] * fact[1] * fact[2]);

		for (size_t lyr=0; lyr<nl; lyr++) {
			for (size_t row=0; row<bs.nrows[i]; row++) {
				size_t rowoff = row*nc + lyr*nc*bs.nrows[i];
				// for each new column
				size_t jfact = 0;
				for (size_t j=0; j<nc; j++) {
					size_t coloff = rowoff + j;
					for (size_t k=0; k<fact[1]; k++) {
						newrow[jfact+k] = v[coloff];
					}
					jfact += fact[1];
				}
				// for each new row
				for (size_t j=0; j<fact[0]; j++) {
					vout.insert(vout.end(), newrow.begin(), newrow.end());
				}
			}
		}
		if (!out.writeValues(vout, bs.row[i]*fact[0], bs.nrows[i]*fact[0])) return out;
	}
	wg.stop();
	rg.stop();
	return(out);
}



static bool init_write_masked(SpatRaster &src, SpatRaster &out, std::vector<double> &v, size_t i, bool mask, size_t nc) {
	if (mask) {
		std::vector<double> m;
		src.readValues(m, out.bs.row[i], out.bs.nrows[i], 0, nc);
		recycle(m, v.size());
		for (size_t j=0; j<v.size(); j++) {
			if (std::isnan(m[j])) {
				v[j] = NAN;
			}
		}
	}
	return out.writeBlock(v, i);
}


SpatRaster SpatRaster::init(std::string value, bool plusone, SpatOptions &opt) {
	return init(value, false, plusone, opt);
}


SpatRaster SpatRaster::init(std::string value, bool mask, bool plusone, SpatOptions &opt) {

	SpatRaster out = geometry(1);

	std::vector<std::string> f {"row", "col", "cell", "x", "y", "xy", "chess"};
	bool test = std::find(f.begin(), f.end(), value) == f.end();
	if (test) {
		out.setError("not a valid init option");
		return out;
	}

	if (mask && !hasValues()) {
		out.setError("cannot mask: raster has no values");
		return out;
	}

	if (value == "xy") {
		SpatOptions ops(opt);
		SpatRaster x = init("x", mask, false, ops);
		if (x.hasError()) return x;
		SpatRaster y = init("y", mask, false, ops);
		if (y.hasError()) return y;
		x.source.push_back(y.source[0]);
		if (opt.get_filename() != "") {
			x = x.writeRaster(opt);
		}
		return x;
	}

	out.source[0].setName(0, value);

	SpatReadGuard rg;
	if (mask) {
		if (!rg.start(*this)) {
			out.setError(getError());
			return out;
		}
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nc = ncol();
	std::vector<double> v;
	if (value == "row") {
		for (size_t i = 0; i < out.bs.n; i++) {
			v.resize(nc * out.bs.nrows[i]);
			for (size_t j = 0; j < out.bs.nrows[i]; j++) {
				size_t r = out.bs.row[i] + j + plusone;
				for (size_t k = 0; k < nc; k++) {
					v[j*nc+k] = r;
				}
			}
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
	} else if (value == "col") {
		std::vector<double> cnn(nc);
		double start = plusone ? 1 : 0;
		std::iota(cnn.begin(), cnn.end(), start);
		size_t oldnr = 0;
		for (size_t i = 0; i < out.bs.n; i++) {
			if (oldnr != out.bs.nrows[i]) {
				v = cnn;
				recycle(v, out.bs.nrows[i] * nc);
			}
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
	} else if (value == "cell") {
		for (size_t i = 0; i < out.bs.n; i++) {
			v.resize(nc * out.bs.nrows[i]);
			size_t firstcell = cellFromRowCol(out.bs.row[i], 0);
			firstcell = plusone ? firstcell + 1 : firstcell;
			std::iota(v.begin(), v.end(), firstcell);
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
	} else if (value == "x") {
		std::vector<int64_t> col(nc);
		std::iota(col.begin(), col.end(), 0);
		std::vector<double> xcoords = xFromCol(col);
		size_t oldnr = 0;
		for (size_t i = 0; i < out.bs.n; i++) {
			if (oldnr != out.bs.nrows[i]) {
				v = xcoords;
				recycle(v, out.bs.nrows[i] * nc);
			}
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
	} else if (value == "y") {

		for (size_t i = 0; i < out.bs.n; i++) {
			v.resize(out.bs.nrows[i] * nc );
			for (size_t j = 0; j < out.bs.nrows[i]; j++) {
				double y = yFromRow(out.bs.row[i] + j);
				for (size_t k = 0; k < nc; k++) {
					v[j*nc+k] = y;
				}
			}
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
	} else if (value == "chess") {
		std::vector<double> a(nc);
		std::vector<double> b(nc);
		for (size_t i=0; i<nc; i++) {
			bool even = i%2 == 0;
			a[i] = even;
			b[i] = !even;
		}
		std::vector<double> vv;
		for (size_t i = 0; i < out.bs.n; i++) {
			if ((out.bs.row[i]%2) == 0) {
				vv = a;
				vv.insert(vv.end(), b.begin(), b.end());
			} else {
				vv = b;
				vv.insert(vv.end(), a.begin(), a.end());
			}
			recycle(vv, out.bs.nrows[i] * nc);
			if (!init_write_masked(*this, out, vv, i, mask, nc)) {
				return out;
			}
		}
		//source[0].range_min.resize(1, 0);
		//source[0].range_max.resize(1, 1);
		//source[0].hasRange.resize(1, true);
	}

	rg.stop();
	wg.stop();
	return(out);
}


SpatRaster SpatRaster::init(std::vector<double> values, SpatOptions &opt) {
	return init(values, false, opt);
}


SpatRaster SpatRaster::init(std::vector<double> values, bool mask, SpatOptions &opt) {


	SpatRaster out = geometry();
 	if (values.empty()) {
		out.setError("no value supplied");
		return(out);
	}

	if (mask && !hasValues()) {
		out.setError("cannot mask: raster has no values");
		return(out);
	}

	SpatReadGuard rg;
	if (mask) {
		if (!rg.start(*this)) {
			out.setError(getError());
			return out;
		}
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nc = ncol();
	size_t nl = nlyr();
	if (values.size() == 1) {
		double val = values[0];
		std::vector<double> v;
		for (size_t i = 0; i < out.bs.n; i++) {
			// assign, not resize: equal-sized blocks must not keep NAs from the previous mask
			v.assign(out.bs.nrows[i]*nc*nl, val);
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
		//source[0].range_min.resize(1, val);
		//source[0].range_max.resize(1, val);
		//source[0].hasRange.resize(1, true);

	} else {
		int over = 0;
		for (size_t i = 0; i < out.bs.n; i++) {
			if (over > 0) {
				std::vector<double> newv(values.begin()+over, values.end());
				newv.insert(newv.end(), values.begin(), values.begin()+over);
				values = newv;
			}
			std::vector<double> v = values;
			recycle(v, out.bs.nrows[i]*nc);
			recycle(v, out.bs.nrows[i]*nc*nl);
			over = v.size() % values.size();
			if (!init_write_masked(*this, out, v, i, mask, nc)) {
				return out;
			}
		}
	}
	rg.stop();
	wg.stop();
	return(out);
}



SpatRaster SpatRaster::rotate(bool left, SpatOptions &opt) {

	SpatRaster out = geometry(nlyr(), true, true, true);
	SpatExtent e = getExtent();

	if (source[0].srs.is_not_lonlat()) {
		out.setError("raster does not have a lon/lat crs");
		return out;
	}

	if ((e.xmin < -190) || (e.xmax > 370)) {
		out.setError("longitude outside of expected range");
		return out;
	}

	double hxr = xres()/2;

	if ((abs(e.xmin) <= hxr) && (abs(e.xmax - 360) <= hxr)) {
		// 0_360 -> -180_180
		size_t nc = ncol();
		size_t nl = nlyr();
		size_t hnc = (nc / 2);
		double addx = hnc * xres();
		if (left) {
			addx = -addx;
		}
		SpatRaster out = geometry(nlyr(), true, true, true);
		e.xmin = e.xmin + addx;
		e.xmax = e.xmax + addx;
		out.setExtent(e, true, true, "");

		if (!hasValues()) return out;

		SpatReadGuard rg(*this);
		if (!rg.start()) {
			out.setError(getError());
			return(out);
		}
		SpatWriteGuard wg(out);
		if (!wg.start(opt, filenames())) {
			return out;
		}

		for (size_t i=0; i < out.bs.n; i++) {
			std::vector<double> a;
			readBlock(a, out.bs, i);
			std::vector<double> b;
			b.reserve(a.size());
			for (size_t j=0; j < nl; j++) {
				for (size_t r=0; r < out.bs.nrows[i]; r++) {
					size_t s1 = j * out.bs.nrows[i] * nc + r * nc;
					size_t e1 = s1 + hnc;
					b.insert(b.end(), a.begin()+e1, a.begin()+s1+nc);
					b.insert(b.end(), a.begin()+s1, a.begin()+e1);
				}
			}
			if (!out.writeBlock(b, i)) return out;
		}
		wg.stop();
		rg.stop();
		return(out);
	} else if ((e.xmin < -hxr) && (e.xmax > hxr)) {
		// -180_180 -> 0_360

		SpatOptions ops(opt);
		SpatExtent eright = e;
		eright.xmin = 0;
		SpatRaster right = crop(eright, "near", false, ops);

		SpatExtent eleft = e;
		eleft.xmax = 0;
		SpatRaster left = crop(eleft, "near", false, ops);
		left = left.shift(360., 0., ops);
		SpatRasterCollection sr;
		sr.push_back(left, "left");
		sr.push_back(right, "right");
		return sr.merge(true, false, 1, false, "", opt);

	} else if ((e.xmin < 0) && (e.xmax > 180)) {

		SpatOptions ops(opt);
		SpatRasterCollection sr;
		SpatExtent ec = e;
		ec.xmax = 180;
		sr.push_back(crop(ec, "near", false, ops), "first");
		ec = e;
		ec.xmin = 180;
		ec.xmax = 360;
		SpatRaster r = crop(ec, "near", false, ops);
		r = r.shift(-360., 0., opt);
		sr.push_back(r, "second");
		return sr.merge(true, false, 1, false, "", opt);

	} else if (e.xmin >= 0) {
		if (e.xmax <= 180) {
		// do nothing
			std::string filename = opt.get_filename();
			if (filename.empty()) {
				return deepCopy();
			} else {
				return writeRaster(opt);
			}
		} else if (e.xmin >= 180) {
			// 0_360 -> -180_180
			return shift(-360., 0., opt);
		} else {
			// 0_360 -> -180_180
			SpatOptions ops(opt);
			SpatExtent eright = e;
			eright.xmax = 180;
			eright.xmin = 0;
			SpatRaster right = crop(eright, "near", false, ops);
			SpatExtent eleft = e;
			eleft.xmin = 180;
			SpatRaster left = crop(eleft, "near", false, ops);
			left = left.shift(-360., 0., ops);
			SpatRasterCollection sr;
			sr.push_back(left, "left");
			sr.push_back(right, "right");
			return sr.merge(true, false, 1, false, "", opt);
		}
	} else if (e.xmax <= 0) {
		// -180_180 -> 0_360
		return shift(360, 0, opt);
	} else if ((e.xmin >= -180) && (e.xmax <= 180)) {
		// -180_180 -> 0_360
		SpatOptions ops(opt);
		SpatExtent eright = e;
		eright.xmax = 180;
		eright.xmin = 0;
		SpatRaster right = crop(eright, "near", false, ops);

		SpatExtent eleft = e;
		eleft.xmax = 0;
		SpatRaster left = crop(eleft, "near", false, ops);
		left = left.shift(360., 0., ops);
		SpatRasterCollection sr;
		sr.push_back(left, "left");
		sr.push_back(right, "right");
		return sr.merge(true, false, 1, false, "", opt);
	}
	out.setError("case not expected, please report");
	return out;
}



bool SpatRaster::shared_basegeom(SpatRaster &x, double tol, bool test_overlap) {
	if (!compare_origin(x.origin(), tol)) return false;
	if (!about_equal(xres(), x.xres(), xres() * tol)) return false;
	if (!about_equal(yres(), x.yres(), yres() * tol)) return false;
	if (test_overlap) {
		SpatExtent e = x.getExtent();
		e = e.intersect(getExtent());
		if (!e.valid()) return false;
	}
	return true;
}





SpatRaster SpatRaster::cover(SpatRaster x, std::vector<double> values, SpatOptions &opt) {

	size_t nl = std::max(nlyr(), x.nlyr());
	SpatRaster out = geometry(nl, true, true, true);

	bool rmatch = false;
	if (out.compare_geom(x, false, false, opt.get_tolerance(), true)) {
		rmatch = true;
	} else {
	//	if (!shared_basegeom(x, 0.1, true)) {
		out.setError("raster dimensions do not match");
		return(out);
	//	} else {
	//		out.msg.has_error = false;
	//		out.msg.error = "";
	//		SpatExtent e = getExtent();
	//		SpatExtent xe = x.getExtent();
	//		double prec = std::min(xres(), yres())/1000;
	//		if (!xe.compare(e, "<=", prec)) {
	//			SpatOptions xopt(opt);
	//			x = x.crop(e, "near", xopt);
	//		}
	//	}
	}


	if (!x.hasValues()) {
		return *this;
	}
	if (!hasValues()) {
		if (rmatch) {
			return x.deepCopy();
		} else {
			SpatExtent e = getExtent();
			return x.extend(e, "near", NAN, opt);
		}
	}

	std::vector<bool> cats = hasCategories();
	std::vector<bool> xcats = x.hasCategories();
	recycle(cats, xcats);
	for (size_t i =0; i<nl; i++) {
		if (cats[i]) {
			if (xcats[i]) {
				SpatCategories sc = getLayerCategories(i);
				SpatCategories xsc = x.getLayerCategories(i);
				if (sc.combine(xsc)) {
					out.source[0].setCat(i, sc);
				} else {
					std::string warn = "cannot merge categories of layer " + std::to_string(i+1);
					out.addWarning(warn);
					out.removeCategories(i);
				}
			}
		} else if (xcats[i]) {
			out.removeCategories(i);
		}
	}


	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	if (values.size() == 1) {
		double value=values[0];
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v, m;
			readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
			x.readValues(m, out.bs.row[i], out.bs.nrows[i], 0, ncol());
			recycle(v, m);
			if (std::isnan(value)) {
				for (size_t j=0; j < v.size(); j++) {
					if (std::isnan(v[j])) {
						v[j] = m[j];
					}
				}
			} else {
				for (size_t j=0; j < v.size(); j++) {
					if (v[j] == value) {
						v[j] = m[j];
					}
				}
			}
			if (!out.writeBlock(v, i)) return out;
		}
	} else {

		values = vunique(values);
		bool hasNA = false;
		for (int i = values.size()-1; i>=0; i--) {
			if (std::isnan(values[i])) {
				hasNA = true;
				values.erase(values.begin()+i);
			}
		}

		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v, m;
			readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
			x.readValues(m, out.bs.row[i], out.bs.nrows[i], 0, ncol());
			recycle(v, m);
			for (size_t j=0; j < v.size(); j++) {
				if (hasNA) {
					if (std::isnan(v[j])) {
						v[j] = m[j];
						continue;
					}
				}
				for (size_t k=0; k<values.size(); k++) {
					if (v[j] == values[k]) {
						v[j] = m[j];
						continue;
					}
				}
			}
			if (!out.writeBlock(v, i)) return out;
		}
	}

	wg.stop();
	rg.stop();
	x_rg.stop();
	return(out);
}


SpatRaster SpatRaster::cover(std::vector<double> values, SpatOptions &opt) {

	SpatRaster out = geometry(1, true, true, true);
	if (!hasValues()) return out;
	size_t nl = nlyr();
	if (nl == 1) {
		return deepCopy();
	}
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return out;
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	if (values.size() == 1) {
		double value=values[0];
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<size_t> off(nl);
			for (size_t k=1; k < nl; k++) {
				off[k] = k * out.bs.nrows[i] * ncol();
			}
			std::vector<double> v;
			readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
			if (std::isnan(value)) {
				for (size_t j=0; j < off[1]; j++) {
					for (size_t k=1; k < nl; k++) {
						if (std::isnan(v[j])) {
							v[j] = v[j + off[k]];
						} else {
							continue;
						}
					}
				}
			} else {
				for (size_t j=0; j < off[1]; j++) {
					for (size_t k=1; k < nl; k++) {
						if (v[j] == value) {
							v[j] = v[j + off[k]];
						} else {
							continue;
						}
					}
				}
			}
			std::vector<double> w = {v.begin(), v.begin()+off[1]};
			if (!out.writeBlock(w, i)) return out;
		}

	} else {

		values = vunique(values);
		bool hasNA = false;
		for (int i = values.size()-1; i>=0; i--) {
			if (std::isnan(values[i])) {
				hasNA = true;
				values.erase(values.begin()+i);
			}
		}

		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<size_t> off(nl);
			for (size_t k=1; k < nl; k++) {
				off[k] = k * out.bs.nrows[i] * ncol();
			}
			std::vector<double> v;
			readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
			for (size_t j=0; j < off[1]; j++) {
				for (size_t k=1; k < nl; k++) {
					bool replace = std::isnan(v[j]) ? hasNA : 
						(std::find(values.begin(), values.end(), v[j]) != values.end());
					if (!replace) break;
					v[j] = v[j+off[k]];
				}
			}
			std::vector<double> w = {v.begin(), v.begin()+off[1]};
			if (!out.writeBlock(w, i)) return out;
		}
	}

	wg.stop();
	rg.stop();
	return(out);
}



SpatRaster SpatRaster::extend(SpatExtent e, std::string snap, double fill, SpatOptions &opt) {

	SpatRaster out = geometry_opt(nlyr(), true, true, true, true, true, opt);
	e = out.align(e, snap);
	SpatExtent extent = getExtent();
	e.unite(extent);

	out.setExtent(e, true, true, "");
	if (!hasValues() ) {
		if (!opt.get_filename().empty()) {
			out.addWarning("ignoring filename argument because there are no cell values");
		}
		return(out);
	}

	double tol = std::min(xres(), yres()) / 1000;
	if (extent.compare(e, "==", tol)) {
		// same extent
		if (opt.get_filename().empty()) {
			out = deepCopy();
		} else {
			out = writeRaster(opt);
		}
		return out;
	}


	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}
	out.fill(fill);
	BlockSize bs = getBlockSize(opt);
	for (size_t i=0; i<bs.n; i++) {
        std::vector<double> v;
		readValues(v, bs.row[i], bs.nrows[i], 0, ncol());
        size_t row1 = out.rowFromY(yFromRow(bs.row[i]));
        size_t row2 = out.rowFromY(yFromRow(bs.row[i]+bs.nrows[i]-1));
        size_t col1 = out.colFromX(xFromCol(0));
        size_t col2 = out.colFromX(xFromCol(ncol()-1));
        if (!out.writeValuesRect(v, row1, row2-row1+1, col1, col2-col1+1)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);
}



SpatRaster SpatRaster::crop(SpatExtent e, std::string snap, bool expand, SpatOptions &opt) {

	SpatRaster out = geometry_opt(nlyr(), true, true, true, true, true, opt);

	if ( !e.valid() ) {
		out.setError("invalid extent");
		return out;
	}
	if ((e.xmin == e.xmax) && (e.ymin == e.ymax)) {
		out.setError("cannot crop a SpatRaster with an empty extent");
		return out;
	}
	SpatExtent ein = getExtent();
	SpatExtent fext = e;
	e = e.intersect(ein);
	if ( !e.valid_notempty() ) {
		out.setError("extents do not overlap");
		return out;
	}

	SpatOptions ops;
	if (expand) {

		if ((fext.xmax <= ein.xmax)  && (fext.xmin >= ein.xmin) && (fext.ymax <= ein.ymax)  && (fext.ymin >= ein.ymin)) {
			expand = false;
		} else if ((fext.xmax >= ein.xmax)  && (fext.xmin <= ein.xmin) && (fext.ymax >= ein.ymax)  && (fext.ymin <= ein.ymin)) {
			return extend(fext, snap, NAN, opt);
		} else {
			ops = opt;
			opt = SpatOptions(opt);
		}
	}

	out.setExtent(e, true, false, snap);

	if (!hasValues() ) {
		if (expand) {
			if (!ops.get_filename().empty()) {
				out.addWarning("ignoring filename argument because there are no cell values");
			}
			out = out.extend(fext, snap, NAN, opt);
		} else {
			if (!opt.get_filename().empty()) {
				out.addWarning("ignoring filename argument because there are no cell values");
			}
		}
		return(out);
	}

	double hxr = xres() / 2;
	double hyr = yres() / 2;
	SpatExtent outext = out.getExtent();
	size_t col1 = colFromX(outext.xmin + hxr);
	size_t col2 = colFromX(outext.xmax - hxr);
	size_t row1 = rowFromY(outext.ymax - hyr);
	size_t row2 = rowFromY(outext.ymin + hyr);

	std::vector<bool> hw = hasWindow();
	bool haswin = hw[0];
	for (size_t i=1; i<nsrc(); i++) {
		haswin = (haswin | hw[i]);
	}

	if ((!expand) && (row1==0) && (row2==nrow()-1) && (col1==0) && (col2==ncol()-1) && (!haswin)) {
		// same extent
		if (opt.get_filename().empty()) {
			out = deepCopy();
		} else {
			out = writeRaster(opt);
		}
		return out;
	}

	std::vector<int> vt = getValueType(true);
	if (vt.size() == 1) {
		out.setValueType(vt[0]);
	}

	size_t ncols = out.ncol();
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

//	opt.ncopies = 2;
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}
	std::vector<double> v;
	for (size_t i = 0; i < out.bs.n; i++) {
		readValues(v, row1+out.bs.row[i], out.bs.nrows[i], col1, ncols);
		if (!out.writeBlock(v, i)) return out;
	}
	wg.stop();
	rg.stop();

	if (expand) {
		out = out.extend(fext, snap, NAN, ops);
	}
	return(out);
}


SpatRaster SpatRaster::cropmask(SpatVector &v, std::string snap, bool touches, bool extend, SpatOptions &opt) {
	SpatRaster out;
	if (v.nrow() == 0) {
		out.setError("cannot crop a SpatRaster with an empty SpatVector");
		return out;
	}
	std::vector<bool> w = hasWindow();
	bool haswin = false;
	for (size_t i=0; i<w.size(); i++) {
		if (w[i]) {
			haswin = true;
			break;
		}
	}
	if (extend || haswin) {
		SpatOptions copt(opt);
		out = crop(v.extent, snap, extend, copt);
		if (out.hasError()) return out;

//		out = out.mask(v, false, NAN, touches, opt);

		SpatRaster msk = out.geometry(1, false, false, false, false);
		msk = out.rasterize(v, "", {1}, 0, touches, "", false, false, false, copt);
		if (msk.hasError()) return msk;
		out = out.mask(msk, false, 0, NAN, opt);
	} else {
		SpatExtent e = align(v.extent, snap);
		e = e.intersect(getExtent());
		if (!e.valid_notempty() ) {
			out.setError("extents do not overlap");
			return out;
		}
		if (!setWindow(e)) {
			out.setError(getError());
			return out;
		}
		out = mask(v, false, NAN, touches, opt);
		removeWindow();
	}
	return out;
}



SpatRaster SpatRaster::flip(bool vertical, SpatOptions &opt) {

	SpatRaster out = geometry_opt(nlyr(), true, true, true, true, true, opt);
	if (!hasValues()) return out;
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nc = ncol();
	size_t nl = nlyr();

	if (vertical) {
		for (size_t i=0; i < out.bs.n; i++) {
			std::vector<double> a, b;
			size_t startrow = nrow() - out.bs.row[i] - out.bs.nrows[i];
			readValues(a, startrow, out.bs.nrows[i], 0, ncol());
			b.reserve(a.size());
			for (size_t j=0; j < nl; j++) {
				size_t offset = j * out.bs.nrows[i] * nc;
				for (size_t k=0; k < out.bs.nrows[i]; k++) {
					size_t start = offset + (out.bs.nrows[i] - 1 - k) * nc;
					b.insert(b.end(), a.begin()+start, a.begin()+start+nc);
				}
			}
			if (!out.writeBlock(b, i)) return out;
		}
	} else {
		for (size_t i=0; i < out.bs.n; i++) {
			std::vector<double> a, b;
			readBlock(a, out.bs, i);
			b.reserve(a.size());
			size_t lyrrows = nl * out.bs.nrows[i];
			for (size_t j=0; j < lyrrows; j++) {
				size_t start = j * nc;
				size_t end = start + nc;
				std::vector<double> v(a.begin()+start, a.begin()+end);
				std::reverse(v.begin(), v.end());
				b.insert(b.end(), v.begin(), v.end());
			}
			if (!out.writeBlock(b, i)) return out;
		}
	}
	wg.stop();
	rg.stop();
	return(out);
}


SpatRaster SpatRaster::reverse(SpatOptions &opt) {

	SpatRaster out = geometry_opt(nlyr(), true, true, true, true, true, opt);
	if (!hasValues()) return out;
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nc = ncol();
	size_t nl = nlyr();

	for (size_t i=0; i < out.bs.n; i++) {
		// the blocks may not all have the same number of rows
		size_t startrow = nrow() - out.bs.row[i] - out.bs.nrows[i];
		std::vector<double> a, b;
		readValues(a, startrow, out.bs.nrows[i], 0, nc);
		b.reserve(a.size());
		size_t lyrrows = nl * out.bs.nrows[i];
		for (size_t j=0; j < lyrrows; j++) {
			size_t start = (lyrrows - 1 - j) * nc;
			size_t end = start + nc;
			std::vector<double> v(a.begin()+start, a.begin()+end);
			std::reverse(v.begin(), v.end());
			b.insert(b.end(), v.begin(), v.end());
		}
		if (!out.writeBlock(b, i)) return out;
	}

	wg.stop();
	rg.stop();
	return(out);
}


SpatRaster SpatRaster::shift(double x, double y, SpatOptions &opt) {
	SpatRaster out = deepCopy();
	SpatExtent outext = out.getExtent();
	outext.xmin = outext.xmin + x;
	outext.xmax = outext.xmax + x;
	outext.ymin = outext.ymin + y;
	outext.ymax = outext.ymax + y;
	out.setExtent(outext, true, true, "");
	for (size_t i=0; i<out.nsrc(); i++) {
		out.source[i].parameters_changed = true;
	}
	return out;
}


bool SpatRaster::compare_origin(std::vector<double> x, double tol) {
	std::vector<double> y = origin();
	if (!about_equal(x[0], y[0], xres() * tol)) return false;
	if (!about_equal(x[1], y[1], yres() * tol)) return false;
	return true;
}

/*
void print_ext(SpatRaster &r){
	SpatExtent e = r.getExtent();
	Rcpp::Rcout << e.xmin << " " << e.xmax << " " << e.ymin << " " << e.ymax << " - " << r.xres() << " " << r.yres() <<  std::endl;
}
*/




void notisnan(const std::vector<double> &x, double &n) {
	for (size_t i=0; i<x.size(); i++) {
		n += !std::isnan(x[i]);
	}
}



void do_stat(std::vector<double> &v, std::string fun, bool narm, double &stat, double &stat2,double &n, size_t step) {
	if (v.empty()) return;
	if (fun == "sum") {
		double s = vsum(v, narm);
		if (step > 0) {
			std::vector<double> ss = {stat, s};
			stat = vsum(ss, narm);
		} else {
			stat = s;
		}
	} else if (fun == "mean") {
		double s = vsum(v, narm);
		if (step > 0) {
			std::vector<double> ss = {stat, s};
			stat = vsum(ss, narm);
		} else {
			stat = s;
		}
		if (narm) {
			notisnan(v, n);
		} else {
			n += v.size();
		}
	} else if (fun == "prod") {
		double p = vprod(v, narm);
		if (step > 0) {
			std::vector<double> pp = {stat, p};
			stat = vprod(pp, narm);
		} else {
			stat = p;
		}
	} else if (fun == "rms") {
		if (narm) {
			notisnan(v, n);
		} else {
			n += v.size();
		}
		double s = vsum2(v, narm);
		if (step > 0) {
			std::vector<double> ss = {stat, s};
			stat = vsum(ss, narm);
		} else {
			stat = s;
		}
	} else if (fun == "min") {
		double s = vmin(v, narm);
		if (step > 0) {
			std::vector<double> ss = {stat, s};
			stat = vmin(ss, narm);
		} else {
			stat = s;
		}
	} else if (fun == "max") {
		double s = vmax(v, narm);
		if (step > 0) {
			std::vector<double> ss = {stat, s};
			stat = vmax(ss, narm);
		} else {
			stat = s;
		}
	} else if (fun == "range") {
		double sn = vmin(v, narm);
		double sx = vmax(v, narm);
		if (step > 0) {
			std::vector<double> ss1 = {stat, sn};
			stat = vmin(ss1, narm);
			std::vector<double> ss2 = {stat2, sx};
			stat2 = vmax(ss2, narm);
		} else {
			stat = sn;
			stat2 = sx;
		}
	} else if (fun == "sd") {
		if (narm) {
			notisnan(v, n);
		} else {
			n += v.size();
		}
		double s1 = vsum(v, narm);
		double s2 = vsum2(v, narm);
		if (step > 0) {
			std::vector<double> ss1 = {stat, s1};
			stat = vsum(ss1, narm);
			std::vector<double> ss2 = {stat2, s2};
			stat2 = vsum(ss2, narm);
		} else {
			stat = s1;
			stat2 = s2;
		}
	} else if (fun == "notNA" || fun == "isNA") {
		notisnan(v, n);
	}
}



void do_mstats(std::vector<double> &v, size_t start, size_t end, std::vector<std::string> funs, bool narm, std::vector<double> &stat, std::vector<double> &stat2, double &n, bool first, bool last) {

	size_t nstat = funs.size();

	if (first) {
		stat.resize(0);
		stat.resize(nstat);
		stat2.resize(0);
		stat2.resize(nstat);
		n = 0;
	}

	if (v.empty()) return;

	double sum = 0;

	if (is_in_vector("sum", funs) || is_in_vector("mean", funs) ||
				is_in_vector("sd", funs) || is_in_vector("std", funs)) {
		if (narm) {
			sum = sum_se_rm(v, start, end);
		} else {
			sum = sum_se(v, start, end);
		}
	}
	size_t notna = 0;
	if (is_in_vector("mean", funs) || is_in_vector("rms", funs) || is_in_vector("sd", funs) ||
			is_in_vector("std", funs) || is_in_vector("notNA", funs) || is_in_vector("isNA", funs)) {
		if (narm) {
			notna = isnotna_se(v, start, end);
			n += notna;
		} else {
			n += (end - start);
		}
	}

	for (size_t i=0; i<nstat; i++) {
		std::string fun = funs[i];
		if (fun == "sum") {
			if (first) {
				stat[i] = sum;
			} else {
				std::vector<double> ss = {stat[i], sum};
				stat[i] = vsum(ss, narm);
			}
		} else if (fun == "mean") {
			if (first) {
				stat[i] = sum;
			} else {
				std::vector<double> ss = {stat[i], sum};
				stat[i] = vsum(ss, narm);
			}
			if (last) {
				if (n > 0) {
					stat[i] = stat[i] / n;
				} else {
					stat[i] = NAN;
				}
			}

		} else if (fun == "prod") {
			double p;
			if (narm) {
				 p = prod_se_rm(v, start, end);
			} else {
				p = prod_se(v, start, end);
			}
			if (first) {
				stat[i] = p;
			} else {
				std::vector<double> pp = {stat[i], p};
				stat[i] = vprod(pp, narm);
			}
		} else if (fun == "rms") {
			double s;
			if (narm) {
				s = sum2_se_rm(v, start, end);
			} else {
				s = sum2_se(v, start, end);
			}
			if (first) {
				stat[i] = s;
			} else {
				std::vector<double> ss = {stat[i], s};
				stat[i] = vsum(ss, narm);
			}

			if (last) {
				// rms = sqrt(sum(x^2)/(n-1))
				if (n > 0) {
					stat[i] = sqrt(stat[i] / (n-1));
				} else {
					stat[i] = NAN;
				}
			}
		} else if (fun == "min") {
			double s;
			if (narm) {
				s = min_se_rm(v, start, end);
			} else {
				s = min_se(v, start, end);
			}
			if (first) {
				stat[i] = s;
			} else {
				std::vector<double> ss = {stat[i], s};
				stat[i] = vmin(ss, narm);
			}
		} else if (fun == "max") {
			double s;
			if (narm) {
				s = max_se_rm(v, start, end);
			} else {
				s = max_se(v, start, end);
			}
			if (first) {
				stat[i] = s;
			} else {
				std::vector<double> ss = {stat[i], s};
				stat[i] = vmax(ss, narm);
			}
		} else if ((fun == "sd") || (fun == "std")) {
			double s2;
			if (narm) {
				s2 = sum2_se_rm(v, start, end);
			} else {
				s2 = sum2_se(v, start, end);
			}
			if (first) {
				stat[i] = sum;
				stat2[i] = s2;
			} else {
				std::vector<double> ss1 = {stat[i], sum};
				stat[i] = vsum(ss1, narm);
				std::vector<double> ss2 = {stat2[i], s2};
				stat2[i] = vsum(ss2, narm);
			}

			if (last) {
				if (n > 0) {
					double mn = stat[i] / n;
					double mnsq = mn * mn;
					double mnsumsq = stat2[i] / n;
					if (fun == "std") {
						stat[i] = sqrt(mnsumsq - mnsq);
					} else {
						stat[i] = sqrt((mnsumsq - mnsq) * n/(n-1));
					}
				} else {
					stat[i] = NAN;
				}
			}
		} else if (fun == "notNA") {
			if (narm) {
				// if (last) {
				stat[i] = n;
			} else {
				stat[i] += isnotna_se(v, start, end);
			}
		} else if (fun == "isNA") {
			if (narm) {
				stat[i] += end - start - notna;
			} else {
				stat[i] += end - start - isnotna_se(v, start, end);
			}
		}
	}
}



SpatDataFrame SpatRaster::mglobal(std::vector<std::string> funs, bool narm, SpatOptions &opt) {

	SpatDataFrame out;
	std::vector<std::string> f {"sum", "mean", "min", "max", "prod", "rms", "sd", "std", "isNA", "notNA"};

	size_t nf = funs.size();
	for (size_t i=0; i<nf; i++) {
		if (std::find(f.begin(), f.end(), funs[i]) == f.end()) {
			out.setError(funs[i] + " is not a valid function");
			return(out);
		}
	}

	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}

	size_t nl = nlyr();

	std::vector<std::vector<double>> stats(nl, std::vector<double>(nf));
	std::vector<std::vector<double>> stats2(nl, std::vector<double>(nf));

	std::vector<double> n(nl);
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

	BlockSize bs = getBlockSize(opt);

	for (size_t i=0; i<bs.n; i++) {
		std::vector<double> v;
		readBlock(v, bs, i);
		size_t off = bs.nrows[i] * ncol() ;
		for (size_t lyr=0; lyr<nl; lyr++) {
			size_t offset = lyr * off;
			//std::vector<double> vv = { v.begin()+offset, v.begin()+offset+off };
			do_mstats(v, offset, (offset+off), funs, narm, stats[lyr], stats2[lyr], n[lyr], i==0, i==(bs.n-1));
		}
	}
	rg.stop();

	// transpose
	std::vector<std::vector<double>> tstat(nf, std::vector<double>(nl));
	std::vector<std::vector<double>> tstat2(nf, std::vector<double>(nl));
	for (size_t i=0; i<nl; i++) {
		for (size_t j=0; j<nf; j++) {
			tstat[j][i] = stats[i][j];
			tstat2[j][i] = stats2[i][j];
		}
	}

	for (size_t i=0; i<nf; i++) {
		if (funs[i]=="range") {
			out.add_column(tstat[i], "min");
			out.add_column(tstat2[i], "max");
		} else {
			out.add_column(tstat[i], funs[i]);
		}
	}

	return(out);
}


SpatDataFrame SpatRaster::globalTF(std::string fun, SpatOptions &opt) {

	SpatDataFrame out;
	std::vector<std::string> f {"anyNA", "anynotNA"};
	if (std::find(f.begin(), f.end(), fun) == f.end()) {
		out.setError("not a valid function");
		return(out);
	}

	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}

	size_t nl = nlyr();
	std::vector<bool> stats(nl, false);
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	BlockSize bs = getBlockSize(opt);
	for (size_t i=0; i<bs.n; i++) {
		std::vector<double> v;
		readBlock(v, bs, i);
		size_t off = bs.nrows[i] * ncol() ;
		if (fun == "anyNA") {
			for (size_t lyr=0; lyr<nl; lyr++) {
				if (stats[lyr]) continue;
				size_t offset = lyr * off;
				for (size_t j=offset; j<(offset+off); j++) {
					if (std::isnan(v[j])) {
						stats[lyr] = true;
						break;
					}
				}
			}
		} else {
			for (size_t lyr=0; lyr<nl; lyr++) {
				if (stats[lyr]) continue;
				size_t offset = lyr * off;
				for (size_t j=offset; j<(offset+off); j++) {
					if (!std::isnan(v[j])) {
						stats[lyr] = true;
						break;
					}
				}
			}
		}
	}
	rg.stop();

	out.add_column_bool(stats, fun);
	return(out);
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

	bool narm = use != "everything";

	if (fun == "cor") { // pearson
		std::vector<double> means(nl*nl, NAN);
		std::vector<double> cor(nl*nl, 1);
		std::vector<double> nn(nl*nl, NAN);
		SpatOptions topt(opt);

		BlockSize bs = getBlockSize(topt);

		std::vector<std::string> gfuns = {"mean", "sd"};
		for (size_t i=0; i<(nl-1); i++) {
			for (size_t j=(i+1); j<nl; j++) {
				SpatRaster xi = subset({i}, topt);
				SpatRaster xj = subset({j}, topt);
				SpatReadGuard xi_rg(xi);
				if (!xi_rg.start()) {
					setError(xi.getError());
					return(out);
				}
				SpatReadGuard xj_rg(xj);
				if (!xj_rg.start()) {
					setError(xj.getError());
					return(out);
				}
				std::vector<std::vector<double>> stats(2);
				std::vector<std::vector<double>> stats2(2);
				std::vector<double> n(2);
				std::vector<double> vi, vj;
				for (size_t k=0; k<bs.n; k++) {
					xi.readBlock(vi, bs, k);
					xj.readBlock(vj, bs, k);
					if (use == "pairwise.complete.obs") {
						for (size_t m=0; m<vi.size(); m++) {
							if (std::isnan(vi[m]) || std::isnan(vj[m])) {
								vi[m] = NAN;
								vj[m] = NAN;
							}
						}
					}
					do_mstats(vi, 0, vi.size(), gfuns, narm, stats[0], stats2[0], n[0], k==0, k==(bs.n-1));
					do_mstats(vj, 0, vj.size(), gfuns, narm, stats[1], stats2[1], n[1], k==0, k==(bs.n-1));
				}
				double value = 0;
				for (long kk=bs.n; kk>0; kk--) {
					size_t k = kk-1;
					if (k < (bs.n-1)) {
						xi.readBlock(vi, bs, k);
						xj.readBlock(vj, bs, k);
					}
					if (narm) {
						for (size_t m=0; m<vi.size(); m++) {
							if ((!std::isnan(vi[m])) && (!std::isnan(vj[m]))) {
								value += (vi[m] - stats[0][0]) * (vj[m]  - stats[1][0]);
							}
						}
					} else {
						for (size_t m=0; m<vi.size(); m++) {
							value += (vi[m] - stats[0][0]) * (vj[m]  - stats[1][0]);
						}
					}
				}
				value /= (n[0] - asSample) * (stats[0][1] * stats[1][1]);
				means[i*nl+j] = stats[0][0];
				means[j*nl+i] = stats[1][0];
				cor[i*nl+j] = value;
				cor[j*nl+i] = value;
				nn[i*nl+j] = n[0];
				nn[j*nl+i] = n[1];
				xi_rg.stop();
				xj_rg.stop();
			}
		}
		out[0] = cor;
		out[1] = means;
		out[2] = nn;
	}
	return(out);
}




SpatDataFrame SpatRaster::global(std::string fun, bool narm, SpatOptions &opt) {

	if ((fun == "anyNA") || (fun == "anynotNA")) {
		return globalTF(fun, opt);
	}

	SpatDataFrame out;
	std::vector<std::string> f {"sum", "mean", "min", "max", "range", "prod", "rms", "sd", "std", "stdpop", "isNA", "notNA"};
	if (std::find(f.begin(), f.end(), fun) == f.end()) {
		out.setError("not a valid function");
		return(out);
	}

	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}

	std::string sdfun = fun;
	if ((fun == "std") || (fun == "sdpop")) {
		sdfun = "std";
		fun = "sd";
	}
	size_t nl = nlyr();
	std::vector<double> stats(nl);
	std::vector<double> stats2(nl);

	std::vector<double> n(nl);
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	BlockSize bs = getBlockSize(opt);
	for (size_t i=0; i<bs.n; i++) {
		std::vector<double> v;
		readBlock(v, bs, i);
		size_t off = bs.nrows[i] * ncol() ;
		for (size_t lyr=0; lyr<nl; lyr++) {
			size_t offset = lyr * off;
			std::vector<double> vv = { v.begin()+offset, v.begin()+offset+off };
			do_stat(vv, fun, narm, stats[lyr], stats2[lyr], n[lyr], i);
		}
	}
	rg.stop();


	if (fun=="mean") {
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			if (n[lyr] > 0) {
				stats[lyr] = stats[lyr] / n[lyr];
			} else {
				stats[lyr] = NAN;
			}
		}
	} else if (fun=="rms") {
		// rms = sqrt(sum(x^2)/(n-1))
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			if (n[lyr] > 0) {
				stats[lyr] = sqrt(stats[lyr] / (n[lyr]-1));
			} else {
				stats[lyr] = NAN;
			}
		}
	} else if (fun == "sd") {
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			if (n[lyr] > 0) {
				double mn = stats[lyr] / n[lyr];
				double mnsq = mn * mn;
				double mnsumsq = stats2[lyr] / n[lyr];
				if (sdfun == "std") {
					stats[lyr] = sqrt(mnsumsq - mnsq);
				} else {
					stats[lyr] = sqrt((mnsumsq - mnsq) * n[lyr]/(n[lyr]-1));
				}
			} else {
				stats[lyr] = NAN;
			}
		}
	} else if ((fun == "notNA") || (fun == "isNA")) {
		for (size_t lyr=0; lyr<nl; lyr++) {
			stats[lyr] = n[lyr];
		}
	} else if (fun == "isNA") {
		double nc = ncell();
		for (size_t lyr=0; lyr<nl; lyr++) {
			stats[lyr] = nc - n[lyr];
		}
	}
	out.add_column(stats, fun);
	if (fun=="range") {
		out.add_column(stats2, "max");
	}
	return(out);
}



SpatDataFrame SpatRaster::global_weighted_mean(SpatRaster &weights, std::string fun, bool narm, SpatOptions &opt) {

	SpatDataFrame out;

	std::vector<std::string> f {"sum", "mean"};
	if (std::find(f.begin(), f.end(), fun) == f.end()) {
		out.setError("not a valid function");
		return(out);
	}

	if (!hasValues()) {
		out.setError("SpatRaster has no values");
		return(out);
	}

	if (weights.nlyr() != 1) {
		out.setError("The weights raster must have 1 layer");
		return(out);
	}
	if (!compare_geom(weights, false, false, opt.get_tolerance(), true)) {
		out.setError( msg.getError() );
		return(out);
	}

	std::vector<double> stats(nlyr());
	double stats2 = 0;
	std::vector<double> n(nlyr());
	std::vector<double> w(nlyr());
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard weights_rg(weights);
	if (!weights_rg.start()) {
		out.setError(weights.getError());
		return(out);
	}

	BlockSize bs = getBlockSize(opt);
	for (size_t i=0; i<bs.n; i++) {
		std::vector<double> v, wv;
		readValues(v, bs.row[i], bs.nrows[i], 0, ncol());
		weights.readValues(wv, bs.row[i], bs.nrows[i], 0, ncol());

		size_t off = bs.nrows[i] * ncol() ;
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			double wsum = 0;
			size_t offset = lyr * off;
			std::vector<double> vv(v.begin()+offset,  v.begin()+offset+off);
			for (size_t j=0; j<vv.size(); j++) {
				if (!std::isnan(vv[j]) && !std::isnan(wv[j])) {
					vv[j] *= wv[j];
					wsum += wv[j];
				} else {
					vv[j] = NAN;
				}
			}
			do_stat(vv, fun, narm, stats[lyr], stats2, n[lyr], i);
			w[lyr] += wsum;
		}
	}
	rg.stop();
	weights_rg.stop();

	if (fun=="mean") {
		for (size_t lyr=0; lyr<nlyr(); lyr++) {
			if (n[lyr] > 0 && w[lyr] != 0) {
				stats[lyr] /= w[lyr];
			} else {
				stats[lyr] = NAN;
			}
		}
		out.add_column(stats, "weighted_mean");
	} else {
		out.add_column(stats, "weighted_sum");
	}

	return(out);
}


SpatRaster SpatRaster::scale(std::vector<double> center, bool docenter, std::vector<double> scale, bool doscale, SpatOptions &opt) {
	SpatRaster out;
	if (!(docenter || doscale)) {
		if (!opt.get_filename().empty()) {
			out = writeRaster(opt);
		} else {
			out = deepCopy();
		}
		return(out);
	}
	SpatOptions opts(opt);
	SpatDataFrame df;
	if (docenter) {
		if (center.empty()) {
			df = global("mean", true, opts);
			center = df.getD(0);
		}
		if (doscale) {
			out = arith(center, "-", false, false, opts);
		} else {
			out = arith(center, "-", false, false, opt);
		}
	}
	if (doscale) {
		if (scale.empty()) {
			// divide by sd if centered, and the root mean square otherwise.
			// rms = sqrt(sum(x^2)/(n-1)); if centered rms == sd
			if (docenter) {
				df = out.global("rms", true, opts);
			} else {
				df = global("rms", true, opts);
			}
			scale = df.getD(0);
		}
		if (docenter) {
			out = out.arith(scale, "/", false, false, opt);
		} else {
			out = arith(scale, "/", false, false, opt);
		}
	}
	if (docenter) {
		out.misc.insert(out.misc.end(), center.begin(), center.end());
	}
	if (doscale) {
		out.misc.insert(out.misc.end(), scale.begin(), scale.end());
	}
	return out;
}


SpatRaster SpatRaster::scale_linear(double smin, double smax, SpatOptions &opt) {
	SpatRaster out = geometry();
	if (!hasValues()) return out;
	if (smin >= smax) {
		out.setError("min scaling value must be smaller than the max scaling value");
		return out;
	}

	SpatOptions opts(opt);
	setRange(opts, false);
	std::vector<double> rmin = SpatRaster::range_min();
	std::vector<double> rmax = SpatRaster::range_max();
	std::vector<double> rdif;
	rdif.reserve(rmin.size());
	double dmnmx = smax - smin;

	for (size_t i=0; i<rmin.size(); i++) {
		rdif.push_back((rmax[i] - rmin[i]) / dmnmx);
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nl = nlyr();

	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		size_t lyroff = 0;
		size_t cellperlyr = out.bs.nrows[i] * ncol();
		for (size_t lyr = 0; lyr < nl; lyr++) {
			for (size_t j=lyroff; j<(lyroff+cellperlyr); j++) {
				v[j] = ((v[j] - rmin[lyr]) / rdif[lyr]) + smin;
			}
			lyroff = lyroff + cellperlyr;
		}
		if (!out.writeBlock(v, i)) return out;
	}
	rg.stop();
	wg.stop();
	return out;
}



/*
bool can_use_replace(const std::vector<double> &from, const std::vector<double> &to) {
	// test if any "to" later occurs in "from"
	size_t n = from.size();
	for (size_t i = 0; i < (n-1); i++) {
		for (size_t j = (i+1); j < n; j++) {
			if (to[i] == from[j]) {
				return false;
			}
		}
	}
	return true;
}
*/

SpatRaster SpatRaster::replaceValues(std::vector<double> from, std::vector<double> to, long nl, bool setothers, double others, bool keepcats, SpatOptions &opt) {

	SpatRaster out;
	if (from.empty()) {
		out.setError("argument 'from' cannot be empty");
		return out;
	}
	if (to.empty()) {
		out.setError("argument 'to' cannot be empty");
		return out;
	}

	bool mout = false;
	bool min = false;
	if (nl > 1) {
		if (nlyr() > 1) {
			out.setError("cannot create layer-varying replacement with multi-layer input");
			return out;
		}
		mout = true;
	} else if (nl < -1) {
		nl = abs(nl);
		if (nlyr() != (size_t) nl) {
			out.setError("nlyr() does not match ncol(from)");
			return out;
		}
		min = true;
	}

	if (min) {
		out = geometry(1);
		if (keepcats) {
			if (source[0].hasCat(0)) out.source[0].setCat(0, source[0].getCat(0));
			if (source[0].hasCol(0)) out.source[0].setCol(0, source[0].getCol(0));
		}
	} else {
		if (nl == 0) {
			out = geometry(nlyr());
			out.source[0].hasCategories = hasCategories();
			out.source[0].setCats(getCategories());
			out.source[0].hasColors = hasColors();
			out.source[0].setCols(getColors());

		} else {
			out = geometry(nl);
			if (keepcats) {
				for (long i=0; i<nl; i++) {
					if (source[0].hasCat(0)) out.source[0].setCat(i, source[0].getCat(0));
					if (source[0].hasCol(0)) out.source[0].setCol(i, source[0].getCol(0));
				}
			}
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	// All three paths below run a per-cell hash lookup over the read block.
	// The lookup tables are immutable after construction and we only write to
	// disjoint cells of `vv`, so the per-cell loop is safe to TBB-parallelise.
	if (mout) {
		size_t tosz = to.size() / nl;
		size_t nlyr = out.nlyr();
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			size_t vs = v.size();
			v.reserve(vs * nlyr);
			for (size_t lyr = 1; lyr < nlyr; lyr++) {
				v.insert(v.end(), v.begin(), v.begin()+vs);
			}
			std::vector<double> vv;
			if (setothers) {
				vv.resize(v.size(), others);
			} else {
				vv = v;
			}
			for (size_t lyr = 0; lyr < nlyr; lyr++) {
				std::vector<double> tolyr(to.begin()+lyr*tosz, to.begin()+(lyr+1)*tosz);
				recycle(tolyr, from);
				SpatHashMap<double, double> lookup;
				for (size_t j=0; j<from.size(); j++) {
					lookup[from[j]] = tolyr[j];
				}
				size_t offset = lyr*vs;
				size_t off_end = offset + vs;
				auto kernel = [&](size_t b, size_t e) {
					for (size_t k = b; k < e; k++) {
						auto it = lookup.find(v[k]);
						if (it != lookup.end()) {
							vv[k] = it->second;
						}
					}
				};
#if defined(USE_TBB)
				if (opt.parallel && vs >= 16384) {
					terra_parallel_for(opt, tbb::blocked_range<size_t>(offset, off_end),
						[&](const tbb::blocked_range<size_t>& r){ kernel(r.begin(), r.end()); });
				} else {
					kernel(offset, off_end);
				}
#else
				kernel(offset, off_end);
#endif
			}
			if (!out.writeBlock(vv, i)) return out;
		}
	} else if (min) {
		size_t n = from.size()/nl;
		size_t nlr = nl;
		recycle(to, n);
		SpatHashMap<std::vector<double>, double> lookup;
		for (size_t i=0; i<n; i++) {
			std::vector<double> row;
			row.reserve(nlr);
			for (size_t j=0; j<nlr; j++) {
				row.push_back(from[i*nlr+j]);
			}
			lookup[row] = to[i];
		}

		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			size_t nc = v.size() / nlr;
			std::vector<double> vv(nc, others);
			// Per-pixel vector lookup: for each output cell j we gather the
			// nlr-long pixel vector from the layered block. Each task owns its
			// own scratch buffer to avoid sharing.
			auto kernel = [&](size_t b, size_t e) {
				std::vector<double> pixel_values(nlr);
				for (size_t j = b; j < e; j++) {
					for (size_t k=0; k<nlr; k++) {
						pixel_values[k] = v[nc*k+j];
					}
					auto it = lookup.find(pixel_values);
					if (it != lookup.end()) {
						vv[j] = it->second;
					}
				}
			};
#if defined(USE_TBB)
			if (opt.parallel && nc >= 16384) {
				terra_parallel_for(opt, tbb::blocked_range<size_t>(0, nc),
					[&](const tbb::blocked_range<size_t>& r){ kernel(r.begin(), r.end()); });
			} else {
				kernel(0, nc);
			}
#else
			kernel(0, nc);
#endif
			if (!out.writeBlock(vv, i)) return out;
		}
	} else {
		recycle(to, from);
		SpatHashMap<double, double> lookup;
		for (size_t j=0; j<from.size(); j++) {
			lookup[from[j]] = to[j];
		}

		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			std::vector<double> vv;
			if (setothers) {
				vv.assign(v.size(), others);
			} else {
				vv = v;
			}
			size_t n = v.size();
			auto kernel = [&](size_t b, size_t e) {
				for (size_t k = b; k < e; k++) {
					auto it = lookup.find(v[k]);
					if (it != lookup.end()) {
						vv[k] = it->second;
					}
				}
			};
#if defined(USE_TBB)
			if (opt.parallel && n >= 16384) {
				terra_parallel_for(opt, tbb::blocked_range<size_t>(0, n),
					[&](const tbb::blocked_range<size_t>& r){ kernel(r.begin(), r.end()); });
			} else {
				kernel(0, n);
			}
#else
			kernel(0, n);
#endif
			if (!out.writeBlock(vv, i)) return out;
		}
	}
	rg.stop();
	wg.stop();
	return(out);
}


// In-place reclass of v[beg..end). The classification rules `rcl` are not
// modified (the only sort is on a local copy), so this function is safe to
// call concurrently from multiple TBB tasks on disjoint [beg, end) ranges of
// the same `v`.
void reclass_vector_range(std::vector<double> &v, size_t beg, size_t end,
		const std::vector<std::vector<double>> &rcl,
		bool right_closed, bool left_right_closed, bool lowest,
		bool others, double othersValue) {


	size_t nc = rcl.size(); // should be 2 or 3

	double NAval = NAN;

	size_t n = end;
	size_t nr = rcl[0].size();

	if (nc == 1) {
		std::vector<double> rc = rcl[0];
		std::sort(rc.begin(), rc.end());
		if (right_closed) {
			if (lowest)	{
				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						v[i] = NAval;
					} else if ((v[i] < rc[0]) || (v[i] > rc[nr-1])) {
						v[i] = NAval;
					} else {
						for (size_t j=1; j<nr; j++) {
							if (v[i] <= rc[j]) {
								v[i] = j-1;
								break;
							}
						}
					}
				}
			} else { // !lowest
				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						v[i] = NAval;
					} else if ((v[i] <= rc[0]) || (v[i] > rc[nr-1])) {
						v[i] = NAval;
					} else {
						for (size_t j=1; j<nr; j++) {
							if (v[i] <= rc[j]) {
								v[i] = j-1;
								break;
							}
						}
					}
				}
			}
		} else { // left_closed
			if (lowest)	{ // which means highest in this context
				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						v[i] = NAval;
					} else if ((v[i] < rc[0]) || (v[i] > rc[nr-1])) {
						v[i] = NAval;
					} else if (v[i] == rc[nr-1]) {
						v[i] = nr-2; // safe because there must be at least 2 classes
					} else {
						for (size_t j=1; j<nr; j++) {
							if (v[i] < rc[j]) {
								v[i] = j-1;
								break;
							}
						}
					}
				}
			} else { // not highest
				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						v[i] = NAval;
					} else if ((v[i] < rc[0]) || (v[i] >= rc[nr-1])) {
						v[i] = NAval;
					} else {
						for (size_t j=1; j<nr; j++) {
							if (v[i] < rc[j]) {
								v[i] = j-1;
								break;
							}
						}
					}
				}
			}
		}

	// "is - becomes"
	} else if (nc == 2) {

		bool hasNAN = false;
		double replaceNAN = NAval;
		for (size_t j=0; j<nr; j++) {
			if (std::isnan(rcl[0][j])) {
				hasNAN = true;
				replaceNAN = rcl[1][j];
			}
		}
		for (size_t i=beg; i<n; i++) {

			if (std::isnan(v[i])) {
				if (hasNAN) {
					v[i] = replaceNAN;
				} else {
					v[i] = NAval;
				}
			} else {
				bool found = false;
				for (size_t j=0; j<nr; j++) {
					if (v[i] == rcl[0][j]) {
						v[i] = rcl[1][j];
						found = true;
						break;
					}
				}
				if ((!found) && others) {
					v[i] = othersValue;
				}
			}
		}

	// "from - to - becomes"
	} else {

		bool hasNAN = false;
		double replaceNAN = NAval;
		for (size_t j=0; j<nr; j++) {
			if (std::isnan(rcl[0][j]) || std::isnan(rcl[1][j])) {
				hasNAN = true;
				replaceNAN = rcl[2][j];
			}
		}


		if (left_right_closed) {   // interval closed at left and right

			for (size_t i=beg; i<n; i++) {
				if (std::isnan(v[i])) {
					if (hasNAN) {
						v[i] = replaceNAN;
					} else {
						v[i] = NAval;
					}
				} else {
					bool found = false;
					for (size_t j=0; j<nr; j++) {
						if ((v[i] >= rcl[0][j]) && (v[i] <= rcl[1][j])) {
							v[i] = rcl[2][j];
							found = true;
							break;
						}
					}
					if ((!found) && others) {
						v[i] = othersValue;
					}
				}
			}
		} else if (right_closed) {
			if (lowest) {  // include lowest value (left) of interval

				double lowval = rcl[0][0];
				double lowres = rcl[2][0];
				for (size_t i=1; i<nr; i++) {
					if (rcl[0][i] < lowval) {
						lowval = rcl[0][i];
						lowres = rcl[2][i];
					}
				}

				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						if (hasNAN) {
							v[i] = replaceNAN;
						} else {
							v[i] = NAval;
						}
					} else if (v[i] == lowval) {
						v[i] = lowres;
					} else {
						bool found = false;
						for (size_t j=0; j<nr; j++) {
							if ((v[i] > rcl[0][j]) && (v[i] <= rcl[1][j])) {
								v[i] = rcl[2][j];
								found = true;
								break;
							}
						}
						if ((!found) && others) {
							v[i] = othersValue;
						}
					}
				}

			} else { // !lowest
					for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						if (hasNAN) {
							v[i] = replaceNAN;
						} else {
							v[i] = NAval;
						}
					} else {
						bool found = false;
						for (size_t j=0; j<nr; j++) {
							if ((v[i] > rcl[0][j]) && (v[i] <= rcl[1][j])) {
								v[i] = rcl[2][j];
								found = true;
								break;
							}
						}
						if ((!found) && others) {
							v[i] = othersValue;
						}
					}
				}
			}

		} else { // left closed

			if (lowest) { // which here means highest because right=FALSE

				double lowval = rcl[1][0];
				double lowres = rcl[2][0];
				for (size_t i=0; i<nr; i++) {
					if (rcl[1][i] > lowval) {
						lowval = rcl[1][i];
						lowres = rcl[2][i];
					}
				}

				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						if (hasNAN) {
							v[i] = replaceNAN;
						} else {
							v[i] = NAval;
						}
					} else if (v[i] == lowval) {
						v[i] = lowres;
					} else {
						bool found = false;
						for (size_t j=0; j<nr; j++) {
							if ((v[i] >= rcl[0][j]) && (v[i] < rcl[1][j])) {
								v[i] = rcl[2][j];
								found = true;
								break;
							}
						}
						if ((!found) && others) {
							v[i] = othersValue;
						}
					}
				}

			} else { //!dolowest

				for (size_t i=beg; i<n; i++) {
					if (std::isnan(v[i])) {
						if (hasNAN) {
							v[i] = replaceNAN;
						} else {
							v[i] = NAval;
						}
					} else {
						bool found = false;
						for (size_t j=0; j<nr; j++) {
							if ((v[i] >= rcl[0][j]) && (v[i] < rcl[1][j])) {
								v[i] = rcl[2][j];
								found = true;
								break;
							}
						}
						if ((!found) && others) {
							v[i] = othersValue;
						}
					}
				}
			}
		}
	}
}


// Backward-compatible wrapper: reclass the whole vector. Keeps the old
// signature for existing callers (and external code) that pass `rcl` by value.
void reclass_vector(std::vector<double> &v, std::vector<std::vector<double>> rcl,
		bool right_closed, bool left_right_closed, bool lowest,
		bool others, double othersValue) {
	reclass_vector_range(v, 0, v.size(), rcl,
		right_closed, left_right_closed, lowest, others, othersValue);
}


SpatRaster SpatRaster::reclassify(std::vector<std::vector<double>> rcl, unsigned openclosed, bool lowest, bool others, double othersValue, bool bylayer, bool brackets, bool keepcats, SpatOptions &opt) {

	SpatRaster out = geometry(nlyr(), false);
	if (keepcats) {
		out.source[0].hasCategories = hasCategories();
		out.source[0].setCats(getCategories());
	}
	size_t nc = rcl.size();
	size_t nr = rcl[0].size();
	size_t nl = nlyr();
	if (nl == 1) bylayer = false;
	size_t maxnc = 3 + nl * bylayer;
	size_t rcldim = nc;

	if (bylayer) {
		if (((nc != maxnc) && (nc != (maxnc-1))) || nr < 1) {
			out.setError("reclass matrix is not correct. Should be nlyr(x) plus 1 or 2");
			return out;
		}
		rcldim = nc - (nl-1);
	} else {
		if (nc < 1 || nc > 3 || nr < 1) {
			out.setError("matrix must have 1, 2 or 3 columns, and at least one row");
			return out;
		}
	}


	//bool left = openclosed == 0;
	bool right = openclosed != 0 ;
	bool leftright = openclosed == 2;


	if (nc == 1) {
		if (nr == 1) {
			int breaks = rcl[0][0];
			if (breaks < 2) {
				out.setError("cannot classify with a single number that is smaller than 2");
				return out;
			}
			std::vector<bool> hr = hasRange();
			bool hasR = true;
			for (size_t i=0; i<hr.size(); i++) {
				if (!hr[i]) hasR = false;
			}

			if (!hasR) {
				SpatOptions xopt(opt);
				setRange(xopt, false);
			}
			std::vector<double> mn = range_min();
			std::vector<double> mx = range_max();
			double mnv = vmin(mn, true);
			double mxv = vmax(mx, true);
			rcl[0] = seq_steps(mnv, mxv, breaks);
			lowest = true;

		}

		size_t rn = rcl[0].size();
		if ((rn > 1) && (rn < 256)) {
			std::vector<std::string> s;
			if (brackets) {
				std::string bleft = ((!right) || lowest) ? "[" : "(";
				std::string bright = right ? "]" : ")";
				s.push_back(bleft+ double_to_string(rcl[0][0]) + " - " + double_to_string(rcl[0][1]) + bright);
				bleft = right ? "(" : "[";
				for (size_t i=2; i<(rn-1); i++) {
					s.push_back(bleft + double_to_string(rcl[0][i-1]) + " - " + double_to_string(rcl[0][i]) + bright);
				}
				bright = (right || lowest) ? "]" : ")";
				s.push_back(bleft + double_to_string(rcl[0][rn-2]) + " - " + double_to_string(rcl[0][rn-1]) + bright);
			} else {
				for (size_t i=1; i<rn; i++) {
					s.push_back(double_to_string(rcl[0][i-1]) + " - " + double_to_string(rcl[0][i]));
				}
			}
			std::vector<long> u(s.size());
			std::iota(u.begin(), u.end(), 0);
			std::vector<std::string> nms = getNames();
			for (size_t i=0; i<out.nlyr(); i++) {
				out.setLabels(i, u, s, nms[i]);
			}
		}
		nr = rcl[0].size();
	}
	for (size_t i=0; i<nc; i++) {
		if (rcl[i].size() != nr) {
			out.setError("matrix is not rectangular");
			return out;
		}
	}
	if (rcldim == 3) {
		for (size_t i=0; i<nr; i++) {
			if (rcl[0][i] > rcl[1][i]) {
				out.setError("'from' larger than 'to': (" + std::to_string(rcl[0][i]) + " - " + std::to_string(rcl[1][i]) +")");
				return out;
			}
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	// Reclass a contiguous slice of `vec`, dispatching to TBB when the work
	// is large enough to amortise task overhead. The per-cell work in
	// reclass_vector_range only mutates vec[i] based on vec[i] (and read-only
	// state captured from `rcl`), so disjoint [b,e) ranges are safe in parallel.
	auto reclass_slice = [&](std::vector<double> &vec, size_t beg, size_t end,
			const std::vector<std::vector<double>> &rules) {
#if defined(USE_TBB)
		if (opt.parallel && (end - beg) >= 16384) {
			terra_parallel_for(opt, tbb::blocked_range<size_t>(beg, end),
				[&](const tbb::blocked_range<size_t>& r){
					reclass_vector_range(vec, r.begin(), r.end(), rules,
						right, leftright, lowest, others, othersValue);
				});
			return;
		}
#endif
		reclass_vector_range(vec, beg, end, rules,
			right, leftright, lowest, others, othersValue);
	};

	if (bylayer) {
		std::vector<std::vector<double>> lyrrcl(rcldim+1);
		for (size_t i=0; i<rcldim; i++) {
			lyrrcl[i] = rcl[i];
		}
		for (size_t i = 0; i < out.bs.n; i++) {
			size_t off = bs.nrows[i] * ncol() ;
			std::vector<double> v;
			readBlock(v, out.bs, i);
			for (size_t lyr = 0; lyr < nl; lyr++) {
				size_t offset = lyr * off;
				lyrrcl[rcldim] = rcl[rcldim+lyr];
				reclass_slice(v, offset, offset + off, lyrrcl);
			}
			if (!out.writeBlock(v, i)) return out;
		}
	} else {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> v;
			readBlock(v, out.bs, i);
			reclass_slice(v, 0, v.size(), rcl);
			if (!out.writeBlock(v, i)) return out;
		}
	}

	rg.stop();
	wg.stop();
	return(out);

}


SpatRaster SpatRaster::reclassify(std::vector<double> rcl, size_t nc, unsigned openclosed, bool lowest, bool others, double othersValue, bool bylayer, bool brackets, bool keepcats, SpatOptions &opt) {

	SpatRaster out;
	if ((rcl.size() % nc) != 0) {
		out.setError("incorrect length of reclassify matrix");
		return(out);
	}
	size_t maxnc = 3 + bylayer * (nlyr() - 1);
	size_t nr = rcl.size() / nc;
	if (nc > maxnc) {
		out.setError("incorrect number of columns in reclassify matrix");
		return(out);
	}
	std::vector< std::vector<double>> rc(nc);

	for (size_t i=0; i<nc; i++) {
		rc[i] = std::vector<double>(rcl.begin()+(i*nr), rcl.begin()+(i+1)*nr);
	}

	out = reclassify(rc, openclosed, lowest, others, othersValue, bylayer, brackets, keepcats, opt);
	return out;
}



// Union-find for patch labels (1-based). Fixes cross-block merge chains (#2261)
// and avoids O(cells x merges) rewrites in clump_replace.
static size_t clump_find(std::vector<size_t> &parent, size_t x) {
	size_t r = x;
	while (parent[r] != r) {
		r = parent[r];
	}
	while (parent[x] != x) {
		size_t next = parent[x];
		parent[x] = r;
		x = next;
	}
	return r;
}

static void clump_unite(std::vector<size_t> &parent, size_t a, size_t b) {
	a = clump_find(parent, a);
	b = clump_find(parent, b);
	if (a == b) return;
	if (a < b) {
		parent[b] = a;
	} else {
		parent[a] = b;
	}
}

static size_t clump_new_label(std::vector<size_t> &parent, size_t &ncps) {
	parent.push_back(ncps);
	size_t lab = ncps;
	ncps++;
	return lab;
}

static double clump_resolve(std::vector<size_t> &parent, double x) {
	if (std::isnan(x)) return NAN;
	return (double) clump_find(parent, (size_t) x);
}


void clump_replace(std::vector<double> &v, size_t n, std::vector<double>& d, std::vector<size_t> &parent, size_t &ncps) {

	std::vector<size_t> labs;
	labs.reserve(d.size());
	for (size_t i=0; i<d.size(); i++) {
		if (!std::isnan(d[i])) {
			labs.push_back(clump_find(parent, (size_t) d[i]));
		}
	}
	std::sort(labs.begin(), labs.end());
	labs.erase(std::unique(labs.begin(), labs.end()), labs.end());

	if (labs.empty()) {
		v[n] = (double) clump_new_label(parent, ncps);
		return;
	}
	size_t root = labs[0];
	for (size_t i=1; i<labs.size(); i++) {
		clump_unite(parent, root, labs[i]);
	}
	v[n] = (double) clump_find(parent, root);
}




void broom_clumps(std::vector<double> &v, std::vector<double>& above, const size_t &dirs, size_t &ncps, const size_t &nr, const size_t &nc, std::vector<size_t> &parent, bool is_global) {

	bool d4 = dirs == 4;
	size_t stopnc = nc-1;
	std::vector<double> d;

	//first row, no row above it, use "above"
	//first cell
	if ( !std::isnan(v[0]) ) {
		if (d4) {
			if (std::isnan(above[0])) {
				v[0] = (double) clump_new_label(parent, ncps);
			} else {
				v[0] = clump_resolve(parent, above[0]);
			}
		} else if (is_global) { //d8 global
			d = {above[0], above[1], above[stopnc]} ;
			clump_replace(v, 0, d, parent, ncps);
		} else { //d8
			d = {above[0], above[1]} ;
			clump_replace(v, 0, d, parent, ncps);
		}
	}
	// other cells
	for (size_t i=1; i<stopnc; i++) {

		if (!std::isnan(v[i])) {
			if (d4) {
				d = {above[i], v[i-1]} ;
			} else {
				d = {above[i], above[i-1], above[i+1], v[i-1]} ;
			}
			clump_replace(v, i, d, parent, ncps);
		}
	}
	// last cell
	size_t i = stopnc;
	if (!std::isnan(v[i])) {
		if (is_global) {
			if (d4) {
				d = {above[i], v[i-1], v[0]} ;
			} else {
				d = {above[i], above[i-1], v[i-1], v[0], above[0]} ;
			}
		} else {
			if (d4) {
				d = {above[i], v[i-1]} ;
			} else {
				d = {above[i], above[i-1], v[i-1]} ;
			}
		}
		clump_replace(v, i, d, parent, ncps);
	}

	////////
	//other rows
	for (size_t r=1; r<nr; r++) {
		size_t start = r*nc;
		size_t i=start;
		// first cell
		if (!std::isnan(v[i])) {
			if (is_global) {
				if (d4) {
					if (std::isnan(v[i-nc])) {
						v[i] = (double) clump_new_label(parent, ncps);
					} else {
						v[i] = clump_resolve(parent, v[i-nc]);
					}
				} else {
					d = {v[i-1], v[i-nc], v[i-nc+1]}; //above and left-above
					clump_replace(v, i, d, parent, ncps);
				}
			} else {
				if (d4) {
					if (std::isnan(v[i-nc])) {
						v[i] = (double) clump_new_label(parent, ncps);
					} else {
						v[i] = clump_resolve(parent, v[i-nc]);
					}
				} else {
					d = {v[i-nc], v[i-nc+1]}; //above and left-above
					clump_replace(v, i, d, parent, ncps);
				}
			}
		}

		size_t stop = start + stopnc;

		// other cells
		for (size_t i=(start+1); i<stop; i++) {
			if (!std::isnan(v[i])) {
				if (d4) {
					d = {v[i-nc], v[i-1]} ;
				} else {
					d = {v[i-nc], v[i-nc-1], v[i-nc+1], v[i-1]} ;
				}
				clump_replace(v, i, d, parent, ncps);
			}
		}

		// last cell
		i = stop;
		if (!std::isnan(v[i])) {
			if (is_global) {
				if (d4) {
					d = {v[i-nc], v[i-1], v[start]} ;
				} else {
					d = {v[i-nc], v[i-nc-1], v[i-1], v[start], v[start-nc]} ;
				}
			} else if (!std::isnan(v[i])) {
				if (d4) {
					d = {v[i-nc], v[i-1]} ;
				} else {
					d = {v[i-nc], v[i-nc-1], v[i-1]} ;
				}
			}
			clump_replace(v, i, d, parent, ncps);
		}
	}
	size_t off = (nr-1) * nc;
	above = std::vector<double>(v.begin()+off, v.end());
}



SpatRaster SpatRaster::clumps(int directions, bool zeroAsNA, SpatOptions &opt) {

	SpatRaster out = geometry(1);

	if (nlyr() > 1) {
		SpatOptions ops(opt);
		std::vector<std::string> nms = getNames();
		if (ops.names.size() == nms.size()) {
			nms = opt.names;
		}
		for (size_t i=0; i<nlyr(); i++) {
			std::vector<size_t> lyr = {i};
			ops.names = {nms[i]};
			SpatRaster x = subset(lyr, ops);
			x = x.clumps(directions, zeroAsNA, ops);
			out.addSource(x, false, ops);
		}
		if (!opt.get_filename().empty()) {
			out = out.writeRaster(opt);
		}
		return out;
	}

	if (!(directions == 4 || directions == 8)) {
		out.setError("directions must be 4 or 8");
		return out;
	}
	if (!hasValues()) {
		out.setError("cannot compute clumps for a raster with no values");
		return out;
	}

    std::vector<double> v;
	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	std::string filename = opt.get_filename();
	if (!filename.empty()) {
		bool overwrite = opt.get_overwrite();
		std::string errmsg;
		if (!can_write({filename}, filenames(), overwrite, errmsg)) {
			out.setError(errmsg + " (" + filename +")");
			return(out);
		}
	}
	if (opt.names.empty()) {
		opt.names = {"patches"};
	}

	opt.set_filenames({""});
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nc = ncol();
	size_t ncps = 1;
	std::vector<size_t> parent(1, 0); // 1-based labels
	std::vector<double> above(nc, NAN);

	bool is_global = is_global_lonlat();
	for (size_t i = 0; i < out.bs.n; i++) {
		readBlock(v, out.bs, i);
		if (zeroAsNA) {
			std::replace(v.begin(), v.end(), 0.0, (double)NAN);
		}
		broom_clumps(v, above, directions, ncps, out.bs.nrows[i], nc, parent, is_global);
		if (!out.writeBlock(v, i)) return out;
	}
	wg.stop();
	rg.stop();

	opt.set_filenames({filename});
	if (ncps <= 1) {
		if (!filename.empty()) {
			out = out.writeRaster(opt);
		}
		return out;
	}

	// Collapse union-find to consecutive IDs 1..n (O(labels)), then remap
	// cells with a direct LUT via lookup_apply (O(cells)).
	std::vector<size_t> root_id(ncps, 0);
	size_t next_id = 1;
	for (size_t i=1; i<ncps; i++) {
		size_t r = clump_find(parent, i);
		if (root_id[r] == 0) {
			root_id[r] = next_id++;
		}
	}
	std::vector<double> from_vals;
	std::vector<double> to_vals;
	from_vals.reserve(ncps - 1);
	to_vals.reserve(ncps - 1);
	for (size_t i=1; i<ncps; i++) {
		from_vals.push_back((double) i);
		to_vals.push_back((double) root_id[clump_find(parent, i)]);
	}
	out = out.lookup_apply(from_vals, to_vals, false, NAN, opt);
	return out;
}



bool SpatRaster::replaceCellValues(std::vector<double> &cells, std::vector<double> &v, bool bylyr, SpatOptions &opt) {

	size_t cs = cells.size();
	double nce = ncell() - 1;
	for (size_t i=0; i<cs; i++) {
	if ((cells[i] < 0) || (cells[i] > nce)) {
			setError("cell number(s) out of range");
			return false;
		}
	}
	size_t vs = v.size();
	size_t nl = nlyr();
	if (vs == 1) {
		bylyr = false;
		recycle(v, cs);
	} else if (bylyr) {
		if (vs == nl) {
			rep_each(v, cs);
		} else if (vs != (cs*nl)) {
			setError("length of cells and values do not match");
			return false;
		}
	} else if (cs != vs) {
		if ((vs / nl) == cs) {
			bylyr = true;
		} else {
			setError("lengths of cells and values do not match");
			return false;
		}
	}
	size_t nc = ncell();
	size_t ns = nsrc();

	if (!hasValues()) {
		*this = init({NAN}, opt);
	}

	for (size_t i=0; i<ns; i++) {
		if (!source[i].memory) {
			if (!canProcessInMemory(opt)) {
				try {
					readAll();
				} catch(...) {
					setError("cannot process this raster in memory");
					return false;
				}
			} else {
				readAll();
			}
			break;
		}
	}
	if (bylyr) {
		size_t addlyr = 0;
		for (size_t i=0; i<ns; i++) {
			size_t nl = source[i].nlyr;
			for (size_t j=0; j<nl; j++) {
				size_t off = nc * j;
				size_t koff = cs * (j+addlyr);
				for (size_t k=0; k<cs; k++) {
					if (!std::isnan(cells[k])) {
						source[i].values[off + cells[k]] = v[koff + k];
					}
				}
			}
			source[i].setRange();
			addlyr += nl;
		}
	} else {
		//double minv = vmin(v, true);
		//double maxv = vmax(v, true);
		for (size_t i=0; i<ns; i++) {
			size_t nl = source[i].nlyr;
			for (size_t j=0; j<nl; j++) {
				size_t off = nc * j;
				for (size_t k=0; k<cs; k++) {
					if (!std::isnan(cells[k])) {
						source[i].values[off + cells[k]] = v[k];
					}
				}
			}
			source[i].setRange();
		}
	}
	return true;
}


bool SpatRaster::replaceCellValuesLayer(std::vector<size_t> layers, std::vector<double> &cells, std::vector<double> &v, bool bylyr, SpatOptions &opt) {


	size_t cs = cells.size();
	double nce = ncell() - 1;
	for (size_t i=0; i<cs; i++) {
		if ((cells[i] < 0) || (cells[i] > nce)) {
			setError("cell number(s) out of range");
			return false;
		}
	}

	size_t nl = layers.size();

	size_t maxnl = nlyr()-1;
	for (size_t i=0; i<nl; i++) {
		if (layers[i] > maxnl) {
			setError("invalid layer number");
			return(false);
		}
	}

	size_t vs = v.size();
	if (vs == 1) {
		bylyr = false;
		recycle(v, cs);
	} else if (bylyr) {
		if (vs != (cs*nl)) {
			setError("length of cells and values do not match");
			return false;
		}
	} else if (cs != vs) {
		if ((vs / nl) == cs) {
			bylyr = true;
		} else {
			setError("lengths of cells and values do not match");
			return false;
		}
	}
	size_t nc = ncell();


	if (!hasValues()) {
		*this = init({NAN}, opt);
	}

	std::vector<size_t> srcs;
	srcs.reserve(nl);
	for (size_t i=0; i<nl; i++) {
	    std::vector<size_t> sl = findLyr(layers[i]);
		size_t src = sl[0];
		size_t lyr = sl[1];

		srcs.push_back(src);

		if (!source[src].memory) {
			// if sources is a temp file update the file?
			// or create a tmp file?
			try {
				readAll();
			} catch(...) {
				setError("cannot process this raster in memory");
				return false;
			}
		}

		size_t off = nc * lyr;
		if (bylyr) {
			size_t koff = cs * i;
			for (size_t k=0; k<cs; k++) {
				if (!std::isnan(cells[k])) {
					source[src].values[off + cells[k]] = v[koff + k];
				}
			}
		} else {
			for (size_t k=0; k<cs; k++) {
				if (!std::isnan(cells[k])) {
					source[src].values[off + cells[k]] = v[k];
				}
			}
		}
	}
	std::sort(srcs.begin(), srcs.end());
	srcs.erase(std::unique(srcs.begin(), srcs.end()), srcs.end());
	for (size_t i=0; i<srcs.size(); i++) {
		source[i].setRange();
	}
	return true;
}



SpatRaster SpatRaster::rgb2hsx(std::string type, SpatOptions &opt) {

	SpatRaster out = geometry();
	if (!hasValues()) {
		out.setError("no cell values");
		return out;
	}
	if ((!rgb)  || (rgblyrs.size() < 3)) {
		out.setError("no RGB channels");
		return out;
	}

	bool hsv=false;
	bool hsi=false;
	//, hsl;
	std::vector<std::string> nms;
	if (type == "hsv") {
		nms = {"hue", "saturation", "value"};
		hsv = true;
	} else if (type == "hsi") {
		nms = {"hue", "saturation", "intensity"};
		hsi = true;
	} else if (type == "hsl") {
		nms = {"hue", "saturation", "lightness"};
		//hsl = true;
	} else {
		out.setError("unknown type. Should be one of 'hsv', 'hsi' or 'hsl'");
		return out;
	}

	out.setNames(nms);
	out.rgbtype = type;

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nc=ncol();
	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		size_t n = out.bs.nrows[i] * nc;
		size_t n2 = n * 2;
		size_t iR = rgblyrs[0] * n;
		size_t iG = rgblyrs[1] * n;
		size_t iB = rgblyrs[2] * n;
		for (size_t j = 0; j < n; j++) {
			double R = v[j + iR] / 255.;
			double G = v[j + iG] / 255.;
			double B = v[j + iB] / 255.;
			double m = std::min(std::min(R, G), B);
			double M = std::max(std::max(R, G), B);
			double C = (M - m);

			if ((M == 0) || (C == 0)) {
				v[j] = 0; // H (hue)
				v[j+n] = 0;  // S (saturation)
				if (hsv) {
					v[j+n2] = M; // V
				} else if (hsi) {
					v[j+n2] = (R + G + B) / 3; // I
				} else {
					v[j+n2] = (M + m) / 2; // L
				}
			} else {
				// S
				if (hsv) {
					v[j+n] = C / M;
					v[j+n2] = M; // value
				} else if (hsi) {
					v[j+n2] = (R + G + B) / 3; // I
					v[j+n] = 1 - m / v[j+n2];
				} else {
					double L = (M + m) / 2;
					v[j+n] = C / (1 - std::fabs(2 * L - 1));
					v[j+n2] = L;
				}
				// H
				if (hsi) {
					double H = ((R-G)+(R-B))/2.0;
					H = H/sqrt((R-G)*(R-G) + (R-B)*(G-B));
					H = H > 1.0 ? 1.0 : (H < -1.0 ? -1.0 : H);
					H = acos(H);
					if (B > G) {
						H = 2 * M_PI - H;
					}
					v[j] = H/(2 * M_PI);
					//v[j] = acos( sqrt((((R-G) + (R-B)) / 2) /  pow((R - G),2) + (R-B)*(G-B)) );
				} else {
					if (M == R) {
						v[j] = 60 * (G - B) / C;
					} else if (M == G) {
						v[j] = 60 * ((B - R) / C) + 120;
					} else {
						v[j] = 60 * ((R - G) / C) + 240;
					}
					v[j] = v[j] < 0 ? (v[j] + 360) / 360 : v[j] / 360;
				}
			}
		}
		if (!out.writeBlock(v, i)) return out;
	}
	wg.stop();
	rg.stop();
	return out;
}



SpatRaster SpatRaster::hsx2rgb(SpatOptions &opt) {
	SpatRaster out = geometry();
	if (nlyr() != 3) {
		out.setError("x must have three layers");
		return out;
	}
	if (!hasValues()) {
		out.setError("no cell values");
		return out;
	}
	bool hsv=false;
	bool hsl=false;

	if (rgbtype == "hsv") {
		hsv = true;
	} else if (rgbtype == "hsl") {
		hsl = true;
	} else if (rgbtype != "hsi") {
		out.setError("input color scheme should be one of 'hsv', 'hsi' or 'hsl'");
		return out;
	}

	std::vector<std::string> nms={"red", "green", "blue"};
	out.setNames(nms);
	out.rgb = true;
	out.rgblyrs = {0,1,2};
	out.rgbtype = "rgb";

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
 	SpatWriteGuard wg(out);
 	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nc=ncol();

	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		size_t n = out.bs.nrows[i] * nc;
		size_t n2 = n * 2;
		for (size_t j = 0; j < n; j++) {
			if (std::isnan(v[j])) continue;

			double H = v[j] * 360;
			double S = v[j+n];
			double X, C, m;
			if (hsv) {
				double V = v[j + n2];
				C = V * S;
				m = V - C;
				X = C * (1 - std::fabs(std::fmod((H / 60.), 2) - 1));
			} else if (hsl) {
				double L = v[j + n2];
				C = (1 - std::fabs(2*L-1)) * S;
				m = L - C/2;
				X = C * (1 - std::fabs(std::fmod((H / 60.), 2) - 1));
			} else { // hsi
				double I = v[j + n2];
				double Z = 1 - std::fabs((std::fmod(H/60., 2.)) -1);
				C = (3 * I * S) / (1 + Z);
				X = C * Z;
				m = I * (1-S);
			}
			if (H < 60) { v[j]=C; v[j+n]=X; v[j+n2]=0; }
			else if (H < 120) { v[j]=X; v[j+n]=C; v[j+n2]=0; }
			else if (H < 180) { v[j]=0; v[j+n]=C; v[j+n2]=X; }
			else if (H < 240) { v[j]=0; v[j+n]=X; v[j+n2]=C; }
			else if (H < 300) { v[j]=X; v[j+n]=0; v[j+n2]=C; }
			else { v[j]=C; v[j+n]=0; v[j+n2]=X; }

			v[j] = (v[j] + m) * 255;
			v[j+n] = (v[j+n] + m) * 255;
			v[j+n2] = (v[j+n2] + m) * 255;

		}
		if (!out.writeBlock(v, i)) return out;
	}
	wg.stop();
	rg.stop();
	return out;
}


SpatRaster SpatRaster::sort(bool decreasing, bool order, SpatOptions &opt) {

	SpatRaster out = geometry();
	if (!hasValues()) {
		return out;
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}
	size_t nl = out.nlyr();
	std::vector<double> v(nl);
	size_t nc;
	if (order) {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> a;
			readBlock(a, out.bs, i);
			nc = out.bs.nrows[i] * out.ncol();
			std::vector<size_t> knc;
			knc.reserve(nl);
			for (size_t k=0; k<nl; k++) {
				knc.push_back(k*nc);
			}
			std::vector<size_t> ord;
			for (size_t j=0; j<nc; j++) {
				for (size_t k=0; k<nl; k++) {
					v[k] = a[j+knc[k]];
				}
				if (decreasing) {
					ord = sort_order_nan_d(v);
				} else {
					ord = sort_order_nan_a(v);
				}
				for (size_t k=0; k<v.size(); k++) {
					a[j+knc[k]] = ord[k] + 1;
				}
			}
			if (!out.writeBlock(a, i)) return out;
		}
	} else {
		for (size_t i = 0; i < out.bs.n; i++) {
			std::vector<double> a;
			readBlock(a, out.bs, i);
			nc = out.bs.nrows[i] * out.ncol();
			for (size_t j=0; j<nc; j++) {
				for (size_t k=0; k<nl; k++) {
					v[k] = a[j+k*nc];
				}
				// NAs go last. They cannot be compared
				auto vend = std::partition(v.begin(), v.end(), [](double d){ return !std::isnan(d); });
				if (decreasing) {
					std::sort(v.begin(), vend, std::greater<double>());
				} else {
					std::sort(v.begin(), vend);
				}
				for (size_t k=0; k<v.size(); k++) {
					a[j+k*nc] = v[k];
				}
			}
			if (!out.writeBlock(a, i)) return out;

		}
	}
	wg.stop();
	rg.stop();
	return(out);
}



SpatRaster SpatRaster::combineCats(SpatRaster x, SpatOptions &opt) {

	SpatRaster out = geometry(1);
	size_t nl = std::max(nlyr(), x.nlyr());
	if (nl > 1) {
		out.setError("can only do this for a single layer SpatRasters");
	}

	if (!out.compare_geom(x, false, false, opt.get_tolerance(), true)) {
		out.setError("raster dimensions do not match");
		return(out);
	}
	if (!x.hasValues() || !hasValues()) {
		out.setError("both SpatRasters must have cell values");
	}
	std::vector<bool> cats = hasCategories();
	std::vector<bool> xcats = x.hasCategories();
	if ((cats[0]) && (xcats[0])) {
		SpatCategories sc = getLayerCategories(0);
		SpatCategories xsc = x.getLayerCategories(0);
		if (sc.concatenate(xsc)) {
			SpatOptions topt(opt);
			x.addSource(*this, false, topt);
			std::vector<double> from, to;
			to = sc.d.as_double(0);
			for (size_t i=0; i<to.size(); i++) {
				from.push_back(sc.d.iv[2][i]);
				from.push_back(sc.d.iv[1][i]);
			}
			opt.names = {sc.d.names[sc.index]};
			std::vector<size_t> cr = {0,1};
			sc.d = sc.d.subset_cols(cr);
			x.source[0].setCat(0, sc);

			x = x.replaceValues(from, to, -2, false, NAN, true, opt);
			return x;
		} else {
			out.setError("cannot concatenate categories");
			return out;
		}
	} else {
		out.setError("both SpatRasters must be categorical");
		return out;
	}
	//return(out);
}

SpatRaster SpatRaster::intersect(SpatRaster &x, SpatOptions &opt) {

	size_t nl = std::max(nlyr(), x.nlyr());
	SpatRaster out = geometry(nl);
	out.setValueType(3);

	if (!hasValues()) return out;
	if (!x.hasValues()) return out;

	if (!out.compare_geom(x, false, false, opt.get_tolerance(), true)) {
		if (!shared_basegeom(x, 0.1, true)) {
			out.setError("rasters are not aligned");
			return(out);
		} else {
			out.msg.has_error = false;
			out.msg.error = "";
			SpatExtent e = getExtent();
			e = e.intersect(x.getExtent());
			if (e.empty()) {
				out.setError("rasters do not intersect");
				return(out);
			}
			SpatOptions xopt(opt);
			SpatRaster xc = x.crop(e, "near", false, xopt);
			SpatRaster y = crop(e, "near", false, xopt);
			return y.intersect(xc, opt);
		}
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}
	SpatReadGuard x_rg(x);
	if (!x_rg.start()) {
		out.setError(x.getError());
		return(out);
	}
  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	for (size_t i=0; i<out.bs.n; i++) {
		std::vector<double> a, b;
		readValues(a, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		x.readValues(b, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		recycle(a, b);
		std::vector<double> d(a.size());
		for (size_t j=0; j<a.size(); j++) {
			if (std::isnan(a[j]) && std::isnan(b[j])) {
				d[j] = NAN;
			} else if (std::isnan(a[j]) || std::isnan(b[j])) {
				d[j] = 0;
			} else {
				d[j] = 1;
			}
		}
		if (!out.writeBlock(d, i)) return out;
	}

	wg.stop();
	rg.stop();
	x_rg.stop();
	return(out);

}


SpatRaster SpatRaster::fill_range(long limit, bool circular, SpatOptions &opt) {

	size_t nl = limit;
	SpatRaster out = geometry(nl, false, false, false);

	if (limit < 3) {
		out.setError("limit must be larger than 3");
		return out;
	}
	if (nlyr() != 2) {
		out.setError("the input raster must have two layers");
		return out;
	}
	if (!hasValues()) {
		out.setError("the input raster must have values");
		return out;
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	for (size_t i=0; i<out.bs.n; i++) {
		size_t nc = out.bs.nrows[i] * ncol();
		std::vector<double> v;
		readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		std::vector<double> d((v.size() / 2) * nl);
		if (circular) {
			for (size_t j=0; j<nc; j++) {
				size_t jnc = j+nc;
				size_t start = v[j]-1;
				size_t end = v[jnc];
				if (std::isnan(v[j]) || std::isnan(v[jnc])) {
					for (size_t k=0; k<nl; k++) {
						d[k*nc+j] = NAN;
					}
				} else {
					bool circ = false;
					if (start > end) {
						//std::swap(start, end);
						circ = true;
					}
					if ((start > nl) | (end > nl)) {
						for (size_t k=0; k<nl; k++) {
							d[k*nc+j] = NAN;
						}
					} else if (circ) {
						for (size_t k=start; k<nl; k++) {
							d[k*nc+j] = 1;
						}
						for (size_t k=0; k<end; k++) {
							d[k*nc+j] = 1;
						}
					} else {
						for (size_t k=start; k<end; k++) {
							d[k*nc+j] = 1;
						}
					}
				}
			}
		} else {
			for (size_t j=0; j<nc; j++) {
				size_t jnc = j+nc;
				if (std::isnan(v[j]) || std::isnan(v[jnc]) || (v[j] < 1) || (v[jnc] > nl) || (v[jnc] < v[j])) {
					for (size_t k=0; k<nl; k++) {
						d[k*nc+j] = NAN;
					}
				} else {
					for (size_t k=(v[j]-1); k<v[jnc]; k++) {
						d[k*nc+j] = 1;
					}
				}
			}
		}
		if (!out.writeBlock(d, i)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);

}



SpatRaster SpatRaster::similarity(std::vector<double> x, SpatOptions &opt) {

	SpatRaster out = geometry(1);
	if (!hasValues()) {
		out.setError("the input raster must have values");
		return out;
	}

	size_t nl = nlyr();
	size_t ncls = x.size() / nl;

	if ((nl*ncls) != x.size()) {
		out.setError("the number of layers does not match the values provided");
		return out;
	}

	SpatReadGuard rg(*this);
	if (!rg.start()) {
		out.setError(getError());
		return(out);
	}

  	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		return out;
	}

	for (size_t i=0; i<out.bs.n; i++) {
		size_t nc = out.bs.nrows[i] * ncol();
		std::vector<double> v;
		readValues(v, out.bs.row[i], out.bs.nrows[i], 0, ncol());
		std::vector<double> d;
		d.reserve(nc);
		std::vector<double> dist(nl);
		std::vector<size_t> offsets(nl);
		for (size_t k=0; k<nl; k++) {
			offsets[k] = k * nc;
		}

		for (size_t j=0; j<nc; j++) {
			if (std::isnan(v[j])) {
				d[j] = NAN;
			} else {
				for (size_t k=0; k<nl; k++) {
					// not correct
					// also need to loop over clusters
					dist[k] = pow((x[k] - v[j + offsets[k]]), 2);
				}
				d[j] = vwhichmin(dist, false);
			}
		}
		if (!out.writeBlock(d, i)) return out;
	}
	rg.stop();
	wg.stop();
	return(out);
}


