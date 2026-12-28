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

#include <vector>
#include "spatRaster.h"
#include "distance.h"
#include "recycle.h"
#include <map>
#include <random>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <numeric>
#include <algorithm>
#include <cmath>
#include "string_utils.h"
#include "geodesic.h"
#include "table_utils.h"
#include "sort.h"

namespace {

// A random sample of a stream of items with weights, using a single pass. Without replacement, 
// this is the same as sequential draws with probabilities proportional to the weights of the 
// remaining items. With replacement, all draws are independent. 
// Instead of a random number for each item, the amount of weight that can be skipped is drawn. 
// Efraimidis & Spirakis (2006), algorithm A-ExpJ
class CellSampler {
	private:
		bool replace;
		// without replacement: (key, cell); with replacement: (weight at which to change, draw)
		// the first item has the lowest key or weight
		std::vector<std::pair<double, double>> heap;
		std::vector<double> draws;
		double sumw = 0;
		double skip = 0;
		size_t n = 0;

		static double unif(std::mt19937_64 &gen) { // (0, 1]
			return 1.0 - std::uniform_real_distribution<double>(0.0, 1.0)(gen);
		}
		void push(std::pair<double, double> x) {
			heap.push_back(x);
			std::push_heap(heap.begin(), heap.end(), std::greater<std::pair<double, double>>());
		}
		void pop() {
			std::pop_heap(heap.begin(), heap.end(), std::greater<std::pair<double, double>>());
			heap.pop_back();
		}

	public:
		CellSampler(bool rep) : replace(rep) {}

		// "size" is the number of cells to keep; it can get smaller, but not larger 
		void add(double cell, double w, size_t size, std::mt19937_64 &gen) {
			n++;
			if (replace) {
				sumw += w;
				if (n == 1) {
					draws.assign(size, cell);
					for (size_t i=0; i<size; i++) {
						push( {sumw / unif(gen), i} );
					}
					return;
				}
				while (heap[0].first <= sumw) {
					size_t i = heap[0].second;
					pop();
					if (i < size) {
						draws[i] = cell;
						push( {sumw / unif(gen), i} );
					}
				}
				return;
			}
			if (heap.size() < size) {
				push( {std::log(unif(gen)) / w, cell} );
				if (heap.size() == size) {
					skip = std::log(unif(gen)) / heap[0].first;
				}
				return;
			}
			if (heap.size() > size) {
				while (heap.size() > size) pop();
				skip = std::log(unif(gen)) / heap[0].first;
			}
			skip -= w;
			if (skip <= 0) {
				// the key must be larger than the lowest key
				double v = unif(gen) * -std::expm1(heap[0].first * w);
				pop();
				push( {std::log1p(-v) / w, cell} );
				skip = std::log(unif(gen)) / heap[0].first;
			}
		}

		// The cells in the order in which they were drawn; or by cell number if all cells are used
		std::vector<double> get(size_t size) {
			if (replace) {
				if (draws.size() > size) draws.resize(size);
				return draws;
			}
			std::vector<double> out;
			std::sort(heap.begin(), heap.end(), std::greater<std::pair<double, double>>());
			if (heap.size() > size) heap.resize(size);
			out.reserve(heap.size());
			for (size_t i=0; i<heap.size(); i++) {
				out.push_back(heap[i].second);
			}
			if (out.size() == n) {
				std::sort(out.begin(), out.end());
			}
			return out;
		}
};


// the rows and columns to sample from
struct SampleArea {
	size_t row = 0, col = 0, nrow, ncol, rnc;
	std::vector<double> w; // for each row
	double ncell() const { return (double)nrow * ncol; }
	double cell(size_t r, size_t c) const { return (double)(r + row) * rnc + c + col; }
};

bool sample_area(SpatRaster &x, const std::vector<double> &ext, bool lonlat, SampleArea &a, std::string &msg) {
	a.rnc = x.ncol();
	a.nrow = x.nrow();
	a.ncol = x.ncol();
	if (ext.size() == 4) {
		SpatOptions opt;
		SpatRaster g = x.geometry(1);
		SpatRaster e = g.crop(SpatExtent(ext[0], ext[1], ext[2], ext[3]), "near", false, opt);
		if (e.hasError()) {
			msg = e.getError();
			return false;
		}
		a.nrow = e.nrow();
		a.ncol = e.ncol();
		a.row = g.rowFromY(e.yFromRow((int64_t)0));
		a.col = g.colFromX(e.xFromCol((int64_t)0));
	}
	a.w.assign(a.nrow, 1.0);
	if (lonlat) {
		for (size_t i=0; i<a.nrow; i++) {
			a.w[i] = std::abs(std::cos(M_PI * x.yFromRow((int64_t)(i + a.row)) / 180.0));
		}
	}
	return true;
}


// Call fun(cell, value, weight) for all cells that can be sampled, reading by block.
// The value is that of the first layer
template <class F>
bool sample_scan(SpatRaster &x, SpatRaster &w, bool narm, const SampleArea &a, SpatOptions &opt, F fun) {
	const bool weights = w.hasValues();
	SpatReadGuardList rg;
	if (!rg.start(x)) {
		return false;
	}
	if (weights && (!rg.start(w))) {
		x.setError(w.getError());
		return false;
	}
	opt.ncopies = std::max(opt.ncopies, (size_t)4) + weights;
	BlockSize bs = x.getBlockSize(opt);
	const size_t nl = x.nlyr();
	std::vector<double> v, wv;
	for (size_t i=0; i<bs.n; i++) {
		size_t start = std::max(bs.row[i], a.row);
		size_t end = std::min(bs.row[i] + bs.nrows[i], a.row + a.nrow);
		if (start >= end) continue;
		x.readValues(v, start, end-start, a.col, a.ncol);
		if (x.hasError()) return false;
		if (weights) {
			w.readValues(wv, start, end-start, a.col, a.ncol);
			if (w.hasError()) {
				x.setError(w.getError());
				return false;
			}
		}
		const size_t n = (end-start) * a.ncol;
		size_t j = 0;
		for (size_t r=(start - a.row); r<(end - a.row); r++) {
			for (size_t c=0; c<a.ncol; c++, j++) {
				if (narm) {
					bool isna = false;
					for (size_t k=0; k<nl; k++) {
						if (std::isnan(v[j + k*n])) {
							isna = true;
							break;
						}
					}
					if (isna) continue;
				}
				double wt = weights ? wv[j] : a.w[r];
				if ((wt > 0) && std::isfinite(wt)) {
					fun(a.cell(r, c), v[j], wt);
				}
			}
		}
	}
	return true;
}

bool sample_check_weights(SpatRaster &x, SpatRaster &w, SpatOptions &opt) {
	if (!w.hasValues()) return true;
	if (!x.compare_geom(w, false, false, opt.get_tolerance())) {
		x.setError("the geometry of weights does not match the geometry of x");
		return false;
	}
	if (w.nlyr() > 1) {
		SpatOptions xopt(opt);
		w = w.subset({0}, xopt);
	}
	return true;
}

}


// Cell numbers of a random sample. If "narm" is true, cells that are NA in any of the layers are not 
// used. The probability of a cell is proportional to its value in "w"; or, if "w" has no values and
// "lonlat" is true, to the cosine of its latitude. "ext" can have four numbers, to only use these cells.
std::vector<double> SpatRaster::sampleCells(double size, bool replace, bool narm, bool lonlat, SpatRaster w, std::vector<double> ext, unsigned seed, SpatOptions &opt) {

	std::vector<double> out;
	if (!(size >= 1)) return out;
	if (!sample_check_weights(*this, w, opt)) return out;
	const bool weights = w.hasValues();
	narm = narm && hasValues();

	SampleArea a;
	std::string msg;
	if (!sample_area(*this, ext, lonlat, a, msg)) {
		setError(msg);
		return out;
	}
	const double nc = a.ncell();
	const size_t n = replace ? size : std::min(size, nc);
	std::mt19937_64 gen(seed);

	if ((!(narm || weights)) && (!replace) && (n >= nc)) {
		out.reserve(n);
		for (size_t r=0; r<a.nrow; r++) {
			for (size_t c=0; c<a.ncol; c++) out.push_back(a.cell(r, c));
		}
		return out;
	}

	std::unordered_set<double> used;
	if (!weights) {
		// Draw cells and reject the ones that cannot be used. That is fast, unless the sample is 
		// large, or many cells are NA
		double maxdraw = nc / (narm ? 20 : 4);
		if ((replace && (!narm)) || (n <= maxdraw)) {
			std::discrete_distribution<size_t> drow(a.w.begin(), a.w.end());
			std::uniform_int_distribution<size_t> urow(0, a.nrow-1), ucol(0, a.ncol-1);
			double drawn = 0;
			out.reserve(n);
			while (out.size() < n) {
				double need = n - out.size();
				if (narm) {
					// expected number of draws given the fraction of cells that were not rejected 
					double m = 1.1 * need * (drawn + 2) / (out.size() + 1) + 10;
					if (drawn == 0) m = 1.5 * need + 10;
					if ((drawn > 0) && ((drawn + m) > maxdraw)) break;
					need = std::min(m, 1000000.0);
				}
				std::vector<double> cells;
				cells.reserve(need);
				for (size_t i=0; i<need; i++) {
					size_t r = lonlat ? drow(gen) : urow(gen);
					cells.push_back(a.cell(r, ucol(gen)));
				}
				drawn += cells.size();
				std::vector<bool> ok(cells.size(), true);
				if (narm) {
					std::vector<size_t> ord(cells.size());
					std::iota(ord.begin(), ord.end(), 0);
					std::sort(ord.begin(), ord.end(), [&](size_t i, size_t j) { return cells[i] < cells[j]; });
					std::vector<double> sorted;
					sorted.reserve(cells.size());
					for (size_t i : ord) sorted.push_back(cells[i]);
					std::vector<std::vector<double>> v = extractCell(sorted, opt);
					if (hasError()) return std::vector<double>();
					for (size_t i=0; i<v.size(); i++) {
						for (size_t j=0; j<v[i].size(); j++) {
							if (std::isnan(v[i][j])) ok[ord[j]] = false;
						}
					}
				}
				for (size_t i=0; (i<cells.size()) && (out.size() < n); i++) {
					if (ok[i] && (replace || used.insert(cells[i]).second)) {
						out.push_back(cells[i]);
					}
				}
			}
			if (out.size() == n) return out;
		}
	}

	// use all cells, to draw the remainder
	CellSampler s(replace);
	const size_t need = n - out.size();
	auto add = [&](double cell, double, double wt) {
		if (replace || used.empty() || (used.count(cell) == 0)) {
			s.add(cell, wt, need, gen);
		}
	};
	if (narm || weights) {
		SpatRaster x = narm ? *this : w;
		if (!sample_scan(x, w, narm, a, opt, add)) {
			setError(x.getError());
			return std::vector<double>();
		}
	} else {
		for (size_t r=0; r<a.nrow; r++) {
			for (size_t c=0; c<a.ncol; c++) add(a.cell(r, c), 1, a.w[r]);
		}
	}
	std::vector<double> cells = s.get(need);
	out.insert(out.end(), cells.begin(), cells.end());
	if ((!replace) && (cells.size() < need)) {
		// all cells
		std::sort(out.begin(), out.end());
	}
	return out;
}


// Random cells for each value (stratum) of the first layer; see sampleCells for the arguments.
// If "each" is false, "size" is the total sample size.
// Returns the cell numbers, the strata, and the strata for which there are not enough cells
std::vector<std::vector<double>> SpatRaster::sampleStratified(double size, bool each, bool replace, bool lonlat, SpatRaster w, std::vector<double> ext, unsigned seed, SpatOptions &opt) {

	std::vector<std::vector<double>> out;
	if (!hasValues()) {
		setError("raster has no values");
		return out;
	}
	if (nlyr() > 1) {
		SpatOptions xopt(opt);
		SpatRaster r = subset({0}, xopt);
		out = r.sampleStratified(size, each, replace, lonlat, w, ext, seed, opt);
		if (r.hasError()) setError(r.getError());
		addWarning("only the first layer of the raster is used");
		return out;
	}
	if (!sample_check_weights(*this, w, opt)) return out;
	SampleArea a;
	std::string msg;
	if (!sample_area(*this, ext, lonlat, a, msg)) {
		setError(msg);
		return out;
	}

	out.resize(3);
	if (!(size >= 1)) return out;
	const size_t n = replace ? size : std::min(size, a.ncell());
	std::mt19937_64 gen(seed);
	std::vector<CellSampler> samplers;
	std::vector<double> strata;
	std::unordered_map<double, size_t> index;
	double last = NAN;
	size_t k = 0;
	// the number of cells to keep for each stratum
	size_t keep = n;
	auto add = [&](double cell, double v, double wt) {
		if (v != last) {
			auto it = index.emplace(v, strata.size());
			k = it.first->second;
			if (it.second) {
				strata.push_back(v);
				samplers.push_back(CellSampler(replace));
				if (!each) keep = n / strata.size() + 1;
			}
			last = v;
		}
		samplers[k].add(cell, wt, keep, gen);
	};
	SpatRaster x = *this;
	if (!sample_scan(x, w, true, a, opt, add)) {
		setError(x.getError());
		return std::vector<std::vector<double>>();
	}

	const size_t ns = strata.size();
	if (ns == 0) return out;
	std::vector<size_t> sizes(ns, n);
	if (!each) {
		// the remainder goes to randomly selected strata
		std::fill(sizes.begin(), sizes.end(), n / ns);
		std::vector<size_t> id(ns);
		std::iota(id.begin(), id.end(), 0);
		std::shuffle(id.begin(), id.end(), gen);
		for (size_t i=0; i<(n % ns); i++) sizes[id[i]]++;
	}
	std::vector<size_t> ord(ns);
	std::iota(ord.begin(), ord.end(), 0);
	std::sort(ord.begin(), ord.end(), [&](size_t i, size_t j) { return strata[i] < strata[j]; });
	for (size_t i : ord) {
		if (sizes[i] == 0) continue;
		std::vector<double> cells = samplers[i].get(sizes[i]);
		out[0].insert(out[0].end(), cells.begin(), cells.end());
		out[1].insert(out[1].end(), cells.size(), strata[i]);
		if (cells.size() < sizes[i]) out[2].push_back(strata[i]);
	}
	return out;
}


std::vector<std::vector<double>> SpatRaster::sampleStratifiedCells(double size, bool each, bool replace, unsigned seed, SpatOptions &opt) {
	std::vector<std::vector<double>> out = sampleStratified(size, each, replace, could_be_lonlat(), SpatRaster(), {}, seed, opt);
	if (out.size() > 2) out.resize(2);
	return out;
}


// Up to "n" randomly selected points for each cell that has points. If "chess" is "white" or "black",
// only alternate cells are used. Returns the index of the points, ordered by cell of first occurrence
std::vector<double> SpatRaster::samplePointsByCell(std::vector<double> x, std::vector<double> y, double n, std::string chess, unsigned seed) {

	std::vector<double> out;
	if (x.size() != y.size()) {
		setError("x and y must have the same length");
		return out;
	}
	if (!(chess.empty() || (chess == "white") || (chess == "black"))) {
		setError("chess should be '', 'white', or 'black'");
		return out;
	}
	std::vector<double> cell = cellFromXY(x, y, NAN);
	std::unordered_map<double, size_t> index;
	std::vector<CellSampler> samplers;
	std::mt19937_64 gen(seed);
	for (size_t i=0; i<cell.size(); i++) {
		if (std::isnan(cell[i])) continue;
		if (!chess.empty()) {
			size_t c = cell[i];
			bool white = ((c / ncol() + c % ncol()) % 2) == 0;
			if (white != (chess == "white")) continue;
		}
		auto it = index.emplace(cell[i], samplers.size());
		if (it.second) samplers.push_back(CellSampler(false));
		samplers[it.first->second].add(i, 1, n, gen);
	}
	for (CellSampler &s : samplers) {
		std::vector<double> p = s.get(n);
		out.insert(out.end(), p.begin(), p.end());
	}
	return out;
}


// A regular sample with exactly "size" points. The number of points in each row differs by at most one. 
// With at most "maxrow" rows, and "maxcol" points in each row 
std::vector<std::vector<double>> SpatExtent::sampleRegularExact(double size, double maxrow, double maxcol) {
	std::vector<std::vector<double>> out(2);
	size = std::floor(std::min(size, maxrow * maxcol));
	double h = ymax - ymin;
	double w = xmax - xmin;
	if (!((size >= 1) && (h >= 0) && (w >= 0))) return out;
	double nr = w > 0 ? std::round(std::sqrt(size * h / w)) : size;
	nr = std::min(std::max(nr, std::max(1.0, std::ceil(size / maxcol))), std::min(size, maxrow));
	out[0].reserve(size);
	out[1].reserve(size);
	double done = 0;
	for (size_t i=0; i<nr; i++) {
		double end = std::round((i+1) * size / nr);
		size_t n = end - done;
		double y = ymax - (i + 0.5) * h / nr;
		for (size_t j=0; j<n; j++) {
			out[0].push_back(xmin + (j + 0.5) * w / n);
			out[1].push_back(y);
		}
		done = end;
	}
	return out;
}


void get_nx_ny(double size, size_t &nx, size_t &ny) {
	double nxy = nx * ny;
	if (std::isfinite(size) && (!std::isnan(size)) && (size < nxy)) {
		double f = sqrt(size / nxy );
		double fnx = nx * f;
		double fny = ny * f;
		double s = fnx * fny;
		f = size / s;
		nx = std::max((size_t)1, (size_t) std::ceil(fnx * f));
		ny = std::max((size_t)1, (size_t) std::ceil(fny * f));
	}
}


void getSampleRowCol(std::vector<size_t> &oldrow, std::vector<size_t> &oldcol, size_t nrows, size_t ncols, size_t snrow, size_t sncol) {

	double rf = nrows / (double)(snrow);
	double cf = ncols / (double)(sncol);
	//double rstart = std::floor(0.5 * rf);
	//double cstart = std::floor(0.5 * cf);
	double rstart = 0.5 * rf;
	double cstart = 0.5 * cf;
	oldcol.reserve(sncol);
	for (size_t i =0; i<sncol; i++) {
        oldcol.push_back(i * cf + cstart);
	}
	oldrow.reserve(snrow);
	for (size_t i =0; i<snrow; i++) {
        oldrow.push_back(i * rf + rstart);
	}
}


std::vector<double> SpatRaster::readSample(size_t src, size_t srows, size_t scols) {

	size_t nl = source[src].nlyr;
	std::vector<size_t> oldcol, oldrow;
	std::vector<double>	out;
	getSampleRowCol(oldrow, oldcol, nrow(), ncol(), srows, scols);

	out.reserve(srows*scols);
	if (source[src].hasWindow) {
		size_t offrow = source[src].window.off_row;
		size_t offcol = source[src].window.off_col;
		size_t fncol = source[src].window.full_ncol;
		size_t oldnc = fncol * source[src].window.full_nrow;
		for (size_t lyr=0; lyr<nl; lyr++) {
			size_t off1 = lyr * oldnc;
			for (size_t r=0; r<srows; r++) {
				size_t off2 = off1 + (oldrow[r]+offrow) * fncol;
				for (size_t c=0; c<scols; c++) {
					size_t oldcell = off2 + oldcol[c] + offcol;
					out.push_back(source[src].values[oldcell]);
				}
			}
		}
	} else {
		size_t oldnc = ncell();
		for (size_t lyr=0; lyr<nl; lyr++) {
			size_t off = lyr * oldnc;
			for (size_t r=0; r<srows; r++) {
				size_t oldc = off + oldrow[r] * ncol();
				for (size_t c=0; c<scols; c++) {
					size_t oldcell = oldc + oldcol[c];
					out.push_back(source[src].values[oldcell]);
				}
			}
		}
	}
	return out;
}


SpatRaster SpatRaster::sampleRegularRaster(double size, bool overview) {

	if (size >= ncell()) {
		return( *this );
	}
	if (size < 0.5) {
		SpatRaster out;
		out.setError("sample size must be > 0");
		return out;
	}

	double f = std::min(1.0, sqrt(size / ncell()));
	size_t nr = std::min((size_t)ceil(nrow() * f), nrow());
	size_t nc = std::min((size_t)ceil(ncol() * f), ncol());
	if ((nc == ncol()) && (nr == nrow())) {
		return( *this );
	}
	SpatRaster out = geometry(nlyr(), true);
	out.source[0].nrow = nr;
	out.source[0].ncol = nc;

	std::vector<int> vt = getValueType(true);
	if (vt.size() == 1) {
		out.setValueType(vt[0]);
	}

	if (!source[0].hasValues) return (out);

	std::vector<double> v;
	for (size_t src=0; src<nsrc(); src++) {
		if (source[src].memory) {
			v = readSample(src, nr, nc);
		//} else if (source[src].driver == "raster") {
		//	v = readSampleBinary(src, nr, nc);
		} else {
		    #ifdef useGDAL
			v = readGDALsample(src, nr, nc, overview);
			#endif
		}
		if (hasError()) return out;
		out.source[0].values.insert(out.source[0].values.end(), v.begin(), v.end());
	}
	out.source[0].memory = true;
	out.source[0].hasValues = true;
	out.source[0].setRange();

	return out;
}


SpatRaster SpatRaster::sampleRowColRaster(size_t nr, size_t nc, bool warn) {

	SpatRaster out = geometry(nlyr(), true);
	if ((nr == 0) || (nc ==0)) {
		out.setError("number of rows and columns must be > 0");
	}

	if (nr > nrow()) {
		if (warn) out.addWarning("number of rows cannot be larger than nrow(x)");
		nr = nrow();
	}
	if (nc > ncol()) {
		if (warn) out.addWarning("number of rows cannot be larger than nrow(x)");
		nc = ncol();
	}

	if ((nc == ncol()) && (nr == nrow())) {
		return( *this );
	}

	out.source[0].nrow = nr;
	out.source[0].ncol = nc;

	std::vector<int> vt = getValueType(true);
	if (vt.size() == 1) {
		out.setValueType(vt[0]);
	}

	if (!source[0].hasValues) return (out);

	std::vector<double> v;
	for (size_t src=0; src<nsrc(); src++) {
		if (source[src].memory) {
			v = readSample(src, nr, nc);
		//} else if (source[src].driver == "raster") {
		//	v = readSampleBinary(src, nr, nc);
		} else {
		    #ifdef useGDAL
			v = readGDALsample(src, nr, nc, false);
			#endif
		}
		if (hasError()) return out;
		out.source[0].values.insert(out.source[0].values.end(), v.begin(), v.end());
	}
	out.source[0].memory = true;
	out.source[0].hasValues = true;
	out.source[0].setRange();

	return out;
}



std::vector<std::vector<double>> SpatRaster::sampleRegularValues(double size, SpatOptions &opt) {

	std::vector<std::vector<double>> out;
	if (!source[0].hasValues) return (out);


	size_t nr = nrow();
	size_t nc = ncol();
	get_nx_ny(size, nc, nr);
/*	
	if (size < ncell()) {
		double f = sqrt(size / ncell());
		double nr1 = nrow() * f;
		double nc1 = ncol() * f;
		double s = nr1 * nc1;
		f = size / s;
		nr = std::max((size_t)1, (size_t) std::ceil(nr1 * f));
		nc = std::max((size_t)1, (size_t) std::ceil(nc1 * f));
	}
*/	

	size_t nsize = nc * nr;
	std::vector<double> v;
	if ((size >= ncell()) || ((nc == ncol()) && (nr == nrow()))) {
		v = getValues(-1, opt) ;
		if (hasError()) return out;
		for (size_t i=0; i<nlyr(); i++) {
			size_t offset = i * nsize;
			std::vector<double> vv(v.begin()+offset, v.begin()+offset+nsize);
			out.push_back(vv);
		}
		return out;
	}

	for (size_t src=0; src<nsrc(); src++) {
		if (source[src].memory) {
			v = readSample(src, nr, nc);
		//} else if (source[src].driver == "raster") {
		//	v = readSampleBinary(src, nr, nc);
		} else {
		    #ifdef useGDAL
			v = readGDALsample(src, nr, nc, false);
			#endif
		}
		if (hasError()) return out;
		for (size_t i=0; i<source[src].nlyr; i++) {
			size_t offset = i * nsize;
			std::vector<double> vv(v.begin()+offset, v.begin()+offset+nsize);
			out.push_back(vv);
		}
	}
	return out;
}



std::vector<double> SpatRaster::sampleRowCol(size_t nr, size_t nc) {

	std::vector<double> out;
	if ((nr == 0) || (nc ==0)) {
		return(out);
	}
	nr = std::min(nr, nrow());
	nc = std::min(nc, ncol());

	if ((nr == nrow()) && (nc == ncol())) {
		out.resize(ncell());
		std::iota(out.begin(), out.end(), 0);
		return out;
	}

	std::vector<int64_t> rows, cols;

	double d = (double)nrow() / (double)nr;
	for (size_t i=0; i<nr; i++) {
		rows.push_back((i + .5) * d);
	}
	d = (double)ncol() / (double)nc;
	for (size_t i=0; i<nc; i++) {
		cols.push_back((i + .5) * d);
	}
	return cellFromRowColCombine(rows, cols);
}


std::vector<std::vector<double>> SpatRaster::sampleRowColValues(size_t nr, size_t nc, SpatOptions &opt) {
	std::vector<std::vector<double>> out;

	if ((nr >= nrow()) && (nc >= ncol())) {
		std::vector<double> v = getValues(-1, opt);
		size_t nsize = ncell();
		if (hasError()) return out;
		for (size_t i=0; i<nlyr(); i++) {
			size_t offset = i * nsize;
			std::vector<double> vv(v.begin()+offset, v.begin()+offset+nsize);
			out.push_back(vv);
		}
		return out;
	}

	std::vector<double> cells = sampleRowCol(nr, nc);
	if (cells.empty()) return out;
	return extractCell(cells, opt);
}


std::vector<size_t> sample_replace(size_t size, size_t N, unsigned seed){
	std::default_random_engine gen(seed);
	std::uniform_int_distribution<size_t> U(0, N-1);
	std::vector<size_t> sample;
	sample.reserve(size);
	for (size_t i=0; i<size; i++) {
		sample.push_back( U(gen) );
	}
	return sample;
}

std::vector<size_t> sample_replace_weights(size_t size, size_t N, std::vector<double> prob, unsigned seed){
	std::discrete_distribution<int> dist(std::begin(prob), std::end(prob));
	std::mt19937 gen;
	gen.seed(seed);
	std::vector<size_t> sample(size);
	for(auto & i: sample) i = dist(gen);
	return sample;
}


std::vector<size_t> sample_no_replace(size_t size, size_t N, unsigned seed){
	size_t one = 1;
	size = std::max(one, std::min(size, N));
	std::vector<size_t> sample;
	if (size == N) {
		sample.resize(size);
		std::iota(sample.begin(), sample.end(), 0);
		return sample;
	}
	std::default_random_engine gen(seed);

	if (size >= .66 * N) {
		sample.resize(N);
		std::iota(std::begin(sample), std::end(sample), 0);
		std::shuffle(sample.begin(), sample.end(), gen);
		if (size < N) {
			sample.erase(sample.begin()+size, sample.end());
		}
		return sample;
	}

	std::uniform_real_distribution<> U( 0, std::nextafter(1.0, std::numeric_limits<double>::max() ) );

	sample.reserve(size);
	for (size_t i=0; i<N; i++) {
		if ( ((N-i) * U(gen)) <  (size - sample.size()) ) {
			sample.push_back(i);
    		if (sample.size() == size ) {
				break;
			}
		}
	}
	return sample;
}


std::vector<size_t> sample_no_replace_weights(size_t size, size_t N, std::vector<double> prob, unsigned seed){
	// Efraimidis & Spirakis (2006). The items with the largest "log(U)/w" are the sample. 
	// This is equivalent to sequential draws with probabilities proportional to the weights 
	// of the remaining items. Items with zero (or invalid) weights cannot be drawn.
	std::mt19937 gen(seed);
	std::uniform_real_distribution<> U(std::numeric_limits<double>::min(), 1.0);
	std::vector<std::pair<double, size_t>> keys;
	keys.reserve(N);
	for (size_t i=0; i<N; i++) {
		if (prob[i] > 0) {
			keys.push_back( {std::log(U(gen)) / prob[i], i} );
		}
	}
	size = std::min(std::max((size_t)1, size), keys.size());
	std::partial_sort(keys.begin(), keys.begin()+size, keys.end(), std::greater<std::pair<double, size_t>>());
	std::vector<size_t> sample;
	sample.reserve(size);
	for (size_t i=0; i<size; i++) {
		sample.push_back(keys[i].second);
	}
	return sample;
}


std::vector<size_t> sample(size_t size, size_t N, bool replace, std::vector<double> prob, unsigned seed){
	if ((size == 0) || (N == 0)) {
		std::vector<size_t> s;
		return s;
	}
	bool w = prob.size() == N;
	if (replace) {
		if (N == 1) {
			std::vector<size_t> s(size,0);
			return s;
		}
		if (w) {
			return sample_replace_weights(size, N, prob, seed);
		} else {
			return sample_replace(size, N, seed);
		}
	} else {
		if (N == 1) {
			std::vector<size_t> s(1,0);
			return s;
		}
		if (w) {
			return sample_no_replace_weights(size, N, prob, seed);
		} else {
			return sample_no_replace(size, N, seed);
		}
	}
}



std::vector<std::vector<double>> SpatRaster::sampleRandomValues(double size, bool replace, unsigned seed) {

	double nc = ncell();
	std::vector<size_t> cells;
	std::vector<double> w;
	cells = sample((size_t)size, nc, replace, w, seed);
	if (!replace) {
		// the sampled cells may be ordered
		std::mt19937 gen(seed);
		std::shuffle(cells.begin(), cells.end(), gen);
	}

	std::vector<double> dcells(cells.begin(), cells.end());
	SpatOptions opt;
	std::vector<std::vector<double>> d = extractCell(dcells, opt);
	return d;
}


SpatRaster SpatRaster::sampleRandomRaster(double size, bool replace, unsigned seed) {

	unsigned nsize;
	unsigned nr = nrow();
	unsigned nc = ncol();
	if (size < ncell()) {
		double f = sqrt(size / ncell());
		nr = std::ceil(nrow() * f);
		nc = std::ceil(ncol() * f);
	}
	SpatRaster out = geometry(nlyr(), true);
	out.source[0].nrow = nr;
	out.source[0].ncol = nc;
	if (!source[0].hasValues) return (out);

	nsize = nr * nc;
	std::vector<std::vector<double>> vv = sampleRandomValues(nsize, replace, seed);

	for (size_t i=0; i<vv.size(); i++) {
		out.source[0].values.insert(out.source[0].values.end(), vv[i].begin(), vv[i].end());
	}
	out.source[0].memory = true;
	out.source[0].hasValues = true;
	out.source[0].setRange();

	return out;
}

std::vector<size_t> SpatExtent::test_sample(size_t size, size_t N, bool replace, std::vector<double> w, unsigned seed) {
	return sample(size, N, replace, w, seed);
}


std::vector<std::vector<double>> SpatExtent::sampleRandom(size_t size, bool lonlat, unsigned seed){
	std::vector<std::vector<double>> out(2);
	if (size == 0) return out;
	std::default_random_engine gen(seed);


	if (lonlat) {
		double d = (ymax - ymin) / 1000.0;
		std::vector<double> r = seq(ymin, ymax, d);
		std::vector<double> w;
		w.reserve(r.size());
		for (size_t i=0; i<r.size(); i++) {
			double ww = std::abs(cos(M_PI * r[i]/180.0));
			w.push_back(ww );
		}

		std::vector	<size_t> x = sample(size, r.size(), true, w, seed);
		std::vector <double> lat, lon;
		lat.reserve(size);
		lon.reserve(size);
		std::uniform_real_distribution<> U1(-0.5, 0.5);

		double dx = 0.5 * d;
		for (size_t i=0; i<x.size(); i++) {
			double v = r[x[i]] + dx * U1(gen);
			lat.push_back(v);
		}
		std::uniform_real_distribution<> U2(xmin, xmax);
		for (size_t i=0; i<size; i++) {
			lon.push_back(U2(gen));
		}
		out[0] = lon;
		out[1] = lat;

	} else {
		std::vector <double> x, y;
		x.reserve(size);
		y.reserve(size);
		std::uniform_real_distribution<> runifx(xmin, xmax);
		std::uniform_real_distribution<> runify(ymin, ymax);
		for (size_t i=0; i<size; i++) {
			x.push_back(runifx(gen));
			y.push_back(runify(gen));
		}
		out[0] = x;
		out[1] = y;
	}
	return out;
}




std::vector<std::vector<double>> SpatExtent::sampleRegular(size_t size, bool lonlat) {
	std::vector<std::vector<double>> out(2);
	double xmax = this->xmax; // may be adjusted below, without changing the extent
	if (size == 0) return out;

	double r1 = xmax - xmin;
	double r2 = ymax - ymin;

	if (lonlat) {
		double halfy = ymin + r2/2;
		// beware that -180 is the same as 180; and that latitude can only go from -90:90 therefore:
		double dx = distance_lonlat(xmin, halfy, xmin + 1, halfy) * std::min(180.0, r1);
		double dy = distance_lonlat(0, ymin, 0, ymax);

		double ratio = dy/dx;
		double n = sqrt(size);
		double ny = n * ratio;
		double nx = n / ratio;
		double s = nx * ny;
		ratio = size / s;
		ny = std::max((size_t)1, (size_t) std::ceil(ny * ratio));
		nx = std::max((size_t)1, (size_t) std::ceil(nx * ratio));

		double x_i = r1 / nx;
		double y_i = r2 / ny;

		std::vector<double> lat, lon, w, xi;
		lat.reserve(ny);
		lat.push_back(ymin+0.5*y_i);
		for (size_t i=1; i<ny; i++) {
			lat.push_back(lat[i-1] + y_i);
		}

		w.reserve(lat.size());
		for (size_t i=0; i<lat.size(); i++) {
			w.push_back(cos(M_PI * lat[i] / 180.0));
		}

		double nwsumw = w.size() / accumulate(w.begin(), w.end(), 0.0);
		xi.reserve(w.size());
		for (size_t i=0; i<w.size(); i++) {
			xi.push_back(x_i / (w[i] * nwsumw));
		}
		bool global = (xmax - xmin) > 355; // needs refinement
		if (global) {
			xmax -= 0.000001;
			for (size_t i=0; i<lat.size(); i++) {
				size_t n = std::max(1, (int)(360.0/xi[i]));
				double step = 360.0 / n;
				std::vector<double> x = seq(xmin+0.5*step, xmax, step);
				std::vector<double> y(x.size(), lat[i]);
				out[0].insert(out[0].end(), x.begin(), x.end());
				out[1].insert(out[1].end(), y.begin(), y.end());
			}

		} else {
			double halfx = xmin + (xmax - xmin)/2;
			for (size_t i=0; i<lat.size(); i++) {
				std::vector<double> x = seq(halfx, xmax, xi[i]);
				double start = halfx-xi[i];
				if (start > xmin) {
					std::vector <double> x2 = seq(start, xmin, -xi[i]);
					x.insert(x.end(), x2.begin(), x2.end());
				}
				std::vector<double> y(x.size(), lat[i]);
				out[0].insert(out[0].end(), x.begin(), x.end());
				out[1].insert(out[1].end(), y.begin(), y.end());
			}
		}
	} else {
		double ratio = r1/r2;
		double ny = sqrt(size / ratio);
		double nx = size / ny;
		double s = nx * ny;
		ratio = size / s;
		ny = std::max((size_t)1, (size_t) std::ceil(ny * ratio));
		nx = std::max((size_t)1, (size_t) std::ceil(nx * ratio));

		double x_i = r1 / nx;
		double y_i = r2 / ny;

		std::vector<double> x, y;
		x.reserve(nx);
		y.reserve(ny);
		x.push_back(xmin+0.5*x_i);
		for (size_t i=1; i<nx; i++) {
			x.push_back(x[i-1] + x_i);
		}
		y.reserve(ny);
		y.push_back(ymin+0.5*y_i);
		for (size_t i=1; i<ny; i++) {
			y.push_back(y[i-1] + y_i);
		}
		rep(x, ny);
		rep_each(y, nx);
		out[0] = x;
		out[1] = y;
	}

	return out;
}

namespace {

void sample_poly_allocate(std::vector<size_t> &k, const std::vector<double> &w, size_t n, bool random, unsigned seed) {
	k.assign(w.size(), 0);
	if (w.empty() || n == 0) {
		return;
	}
	double tot = std::accumulate(w.begin(), w.end(), 0.0);
	if (!(tot > 0)) {
		return;
	}
	if (random) {
		std::discrete_distribution<int> dd(w.begin(), w.end());
		std::default_random_engine gen(seed);
		for (size_t i=0; i<n; i++) {
			k[(size_t)dd(gen)]++;
		}
		return;
	}
	std::vector<double> rem(w.size());
	size_t assigned = 0;
	for (size_t i=0; i<w.size(); i++) {
		double e = (double)n * (w[i] / tot);
		k[i] = (size_t)std::floor(e);
		rem[i] = e - (double)k[i];
		assigned += k[i];
	}
	size_t left = n - assigned;
	if (left == 0) {
		return;
	}
	std::vector<size_t> idx(w.size());
	std::iota(idx.begin(), idx.end(), 0);
	std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
		if (rem[a] == rem[b]) return a < b;
		return rem[a] > rem[b];
	});
	for (size_t i=0; i<left; i++) {
		k[idx[i % idx.size()]]++;
	}
}

SpatVector sample_poly_reject(SpatVector &pol, size_t n, bool lonlat, bool random, unsigned seed) {
	SpatVector out;
	out.srs = pol.srs;
	if (n == 0) {
		return out;
	}
	if (std::isnan(pol.extent.xmin)) {
		return out;
	}

	std::vector<double> aa = pol.area("m", true, {});
	if (pol.hasError()) {
		out.setError(pol.getError());
		return out;
	}
	double suma = std::accumulate(aa.begin(), aa.end(), 0.0);
	if (!(suma > 0)) {
		return out;
	}

	SpatVector ve(pol.extent, "");
	ve.srs = pol.srs;
	double vea = ve.area("m", true, {})[0];
	if (!(vea > 0)) {
		vea = suma;
	}
	double p = suma / vea;
	if (p > 1) p = 1;
	if (p < 1e-12) p = 1e-12;

	SpatVector got;
	got.srs = pol.srs;
	size_t need = n;
	const size_t max_round = random ? 25 : 1;
	unsigned sd = seed;

	for (size_t round=0; (need > 0) && (round < max_round); round++) {
		double m = 1.5 / p;
		if (m < 2) m = 2;
		double ds = std::ceil((double)need * m);
		if (ds > 1000000.0) ds = 1000000.0;
		size_t ssize = (size_t)ds;
		if (ssize < need) ssize = need;

		std::vector<std::vector<double>> pxy;
		if (random) {
			pxy = pol.extent.sampleRandom(ssize, lonlat, sd);
		} else {
			pxy = pol.extent.sampleRegular(ssize, lonlat);
		}
		SpatVector pts(pxy[0], pxy[1], points, "");
		pts.srs = pol.srs;
		SpatVector hits = pol.intersect(pts, true);
		if (hits.hasError()) {
			out.setError(hits.getError());
			return out;
		}
		size_t nh = hits.size();
		if (nh > 0) {
			p = (double)nh / (double)ssize;
			if (p < 1e-12) p = 1e-12;
			got = got.append(hits, true);
		} else {
			p *= 0.5;
			if (p < 1e-12) p = 1e-12;
		}
		size_t ng = got.size();
		need = (ng >= n) ? 0 : n - ng;
		sd += 1 + (unsigned)round;
	}

	if (random && (got.size() > n)) {
		std::vector<long> rows(got.size());
		std::iota(rows.begin(), rows.end(), 0);
		std::default_random_engine gen(seed);
		std::shuffle(rows.begin(), rows.end(), gen);
		rows.resize(n);
		got = got.subset_rows(rows);
	}
	return got;
}

void sample_apply_lon_offset(SpatVector &p, double offset) {
	if (offset == 0) {
		return;
	}
	for (size_t i=0; i<p.geoms.size(); i++) {
		for (size_t j=0; j<p.geoms[i].parts.size(); j++) {
			for (size_t k=0; k<p.geoms[i].parts[j].x.size(); k++) {
				double &x = p.geoms[i].parts[j].x[k];
				if (x >= 180.0) {
					x -= offset;
				}
			}
		}
		p.geoms[i].computeExtent();
	}
	p.computeExtent();
}

SpatVector sample_poly_by_parts(SpatVector &v, size_t n, bool lonlat, bool random, unsigned seed) {
	SpatVector parts = v.disaggregate(false);
	if (parts.hasError()) {
		return parts;
	}
	std::vector<double> a = parts.area("m", true, {});
	if (parts.hasError()) {
		SpatVector err;
		err.setError(parts.getError());
		return err;
	}

	std::vector<size_t> id;
	std::vector<double> w;
	id.reserve(a.size());
	w.reserve(a.size());
	for (size_t i=0; i<a.size(); i++) {
		if (a[i] > 0) {
			id.push_back(i);
			w.push_back(a[i]);
		}
	}
	if (w.empty()) {
		SpatVector out;
		out.srs = v.srs;
		return out;
	}
	if (w.size() == 1) {
		SpatVector one = parts.subset_rows((long)id[0]);
		return sample_poly_reject(one, n, lonlat, random, seed);
	}

	std::vector<size_t> k;
	sample_poly_allocate(k, w, n, random, seed);

	SpatVector out;
	out.srs = v.srs;
	for (size_t i=0; i<k.size(); i++) {
		if (k[i] == 0) {
			continue;
		}
		SpatVector one = parts.subset_rows((long)id[i]);
		SpatVector p = sample_poly_reject(one, k[i], lonlat, random, seed + (unsigned)i + 1);
		if (p.hasError()) {
			return p;
		}
		out = out.append(p, true);
	}
	return out;
}

}

SpatVector SpatVector::sample(size_t n, std::string method, unsigned seed) {

	std::string gt = type();
	SpatVector out;
	if (gt == "points") {
		out.setError("only implemented for lines and polygons");
		return out;
	}
	if (n == 0) {
		out.srs = srs;
		return out;
	}
	bool lonlat = is_lonlat();
	bool random = (method == "random");

	if (std::isnan(extent.xmin)) {
		return(out);
	}

	if (gt == "lines") {

		std::vector<double> x, y;
		std::vector<double> steps;
		steps.reserve(n);		
		std::vector<double> pp = length();
		double p = std::accumulate(pp.begin(), pp.end(), 0.0); 

		if (random) {
			std::default_random_engine gen(seed);
			std::uniform_real_distribution<> U2(0, p);
			for (size_t i=0; i<n; i++) {
				steps.push_back(U2(gen));
			}
			std::sort(steps.begin(), steps.end());
		} else {
			double d = p/n;
			for (size_t i=0; i<n; i++) {
				steps.push_back((i + .5) * d);
			}
		}
		size_t k = 0;
		double length = 0;
		double oldlength = 0;
		if (lonlat) {
			x.resize(n);
			y.resize(n);
			struct geod_geodesic gd;
			double a = 6378137;
			double f = 1 / 298.257223563;
			geod_init(&gd, a, f);
			double azi1, azi2, dist;
			for (size_t g=0; g<geoms.size(); g++) {
				for (size_t i=0; i<geoms[g].parts.size(); i++) {
					for (size_t j=1; j<geoms[g].parts[i].x.size(); j++) {
						geod_inverse(&gd, geoms[g].parts[i].y[j-1], geoms[g].parts[i].x[j-1], 
											 geoms[g].parts[i].y[j], geoms[g].parts[i].x[j], &dist, &azi1, &azi2);
						length += dist;
						while (length > steps[k]) {
							geod_direct(&gd, geoms[g].parts[i].y[j-1], geoms[g].parts[i].x[j-1], azi1, 
										steps[k]-oldlength, &y[k], &x[k], &azi2);
							k++;
							if (k == n) { goto endloop; }
						}
						oldlength = length;
					}
				}
			}
		} else {
			x.reserve(n);
			y.reserve(n);

			for (size_t g=0; g < geoms.size(); g++) {
				for (size_t i=0; i < geoms[g].parts.size(); i++) {
					for (size_t j=1; j<geoms[g].parts[i].x.size(); j++) {
						length += sqrt(pow(geoms[g].parts[i].x[j-1] - geoms[g].parts[i].x[j], 2) +
									   pow(geoms[g].parts[i].y[j-1] - geoms[g].parts[i].y[j], 2));
						while (length > steps[k]) {
							double bearing = direction_plane(geoms[g].parts[i].x[j-1], geoms[g].parts[i].y[j-1], 
															geoms[g].parts[i].x[j], geoms[g].parts[i].y[j], false);
							double distance = steps[k]-oldlength;
							x.push_back(geoms[g].parts[i].x[j-1] + distance * sin(bearing));
							y.push_back(geoms[g].parts[i].y[j-1] + distance * cos(bearing));
							k++;
							if (k == n) { goto endloop; }
						}
						oldlength = length;
					}
				}
			}
		}
		endloop:
		out = SpatVector(x, y, points, "");
		out.srs = srs;
		return out;
	}


	if (lonlat && ((extent.xmax - extent.xmin) > 180.0)) {
		const double lon_cut = 0;
		const double lon_offset = 360;
		SpatVector rot = rotate_longitude(lon_cut, false);
		double w0 = extent.xmax - extent.xmin;
		double w1 = rot.extent.xmax - rot.extent.xmin;
		if (w1 < (w0 - 1.0)) {
			out = rot.sample(n, method, seed);
			if (!out.hasError()) {
				sample_apply_lon_offset(out, lon_offset);
			}
			return out;
		}
	}

	std::vector<double> a = area("m", true, {});
	if (hasError()) {
		out.setError(getError());
		return out;
	}

	double suma = std::accumulate(a.begin(), a.end(), 0.0);
	if (!(suma > 0)) {
		out.srs = srs;
		return out;
	}

	SpatVector ve(extent, "");
	ve.srs = srs;
	double vea = ve.area("m", true, {})[0];
	if (!(vea > 0)) {
		vea = suma;
	}
	double ratio = vea / suma;
	bool wide = lonlat && ((extent.xmax - extent.xmin) > 180.0);
	size_t np = nparts(false);
	if ((np > 1) && (wide || (ratio > 25.0))) {
		out = sample_poly_by_parts(*this, n, lonlat, random, seed);
	} else {
		out = sample_poly_reject(*this, n, lonlat, random, seed);
	}
	if (out.hasError()) {
		return out;
	}
	out.srs = srs;
	if (out.size() < n) {
		out.addWarning("fewer points returned than requested");
	}
	return out;
}


SpatVector SpatVector::sample_geom(std::vector<size_t> n, std::string method, unsigned seed) {

	SpatVector out;
	if (n.size() != size()) {
		out.setError("length of samples does not match number of geoms");
		return out;
	}
	if (n.empty()) {
		out.srs = srs;
		return out;
	}

	for (size_t i=0; i<size(); i++) {
		if (n[i] == 0) {
			continue;
		}
		int j = i;
		SpatVector v = subset_rows(j);
		SpatVector p = v.sample(n[i], method, seed+i);
		out = out.append(p, true);
	}
	out.srs = srs;
	return out;
}

/*
std::vector<double> sample(size_t size, size_t N, bool replace, std::vector<double> prob, unsigned seed){
    // Sample "size" elements from [1, N]
	std::vector<double> result;
	std::default_random_engine gen(seed);

	bool weights = false;
	if (prob.size() == N) {
		weights = true;
		// should check for neg numbers
		double minw = *min_element(prob.begin(),prob.end());
		double maxw = *max_element(prob.begin(),prob.end()) - minw;
		for (double& d : prob)  d = (d - minw) / maxw;
	}

	if (replace) {
		//std::vector<double> samples;
		result.reserve(size);
		std::uniform_int_distribution<> distribution(0, N-1);
		if (weights) {
			std::uniform_real_distribution<> wdist(0, 1);
			size_t cnt = 0;
			while (cnt < size) {
				double w = wdist(gen);
				double v = distribution(gen);
				if (prob[v] >= w) {
					result.push_back(v);
					cnt++;
				}
			}
		} else {
			for (size_t i=0; i<size; i++) {
				result.push_back( distribution(gen) );
			}
		}
	} else {//without replacement

		size = std::max(size_t(1), std::min(size, N)); // k <= N

		std::uniform_int_distribution<> distribution(1, N);
		std::unordered_set<unsigned> samples;

		if (weights) {
			std::uniform_int_distribution<> wdist(0, N-1);
			size_t cnt = 0;
			size_t r = 0;
			while (cnt < size) {
				double w = wdist(gen)/N;
				double v = distribution(gen);
				if (prob[v] >= w) {
					if (!samples.insert(v).second) {
						samples.insert(r);
						cnt++;
					}
				}
				r++;
				r = r%(N-1);
			}
		} else {
			for (size_t r = N - size; r < N; ++r) {
				unsigned v = distribution(gen) - 1;
				if (!samples.insert(v).second) samples.insert(r);
			}
		}
		result = std::vector<double>(samples.begin(), samples.end());
		std::shuffle(result.begin(), result.end(), gen);
	}
    return result;
}
*/

