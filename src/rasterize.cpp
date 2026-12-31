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

#include "ogr_spatialref.h"

#include "spatRaster.h"
#include "file_utils.h"

#include "gdal_alg.h"
#include "ogrsf_frmts.h"

//#include "spatFactor.h"
#include "recycle.h"
#include "sort.h"
#include "gdalio.h"
#include "vecmath.h"
#include "geos_spat.h"
#include <limits>


SpatRaster SpatRaster::rasterizePoints(std::vector<double>&x, std::vector<double> &y, std::string fun, std::vector<double> &values, bool narm, double background, SpatOptions &opt) {

	SpatRaster out = geometry(1, false, false, false);

	if (y.size() != x.size()) {
		out.setError("number of x and y coordinates do not match");
		return out;
	}
	if (fun == "count") {
		if ((!values.empty()) && (values.size() != x.size())) {
			out.setError("number of values does not match the number of points");
			return out;
		}
	} else if (values.size() != x.size()) {
		out.setError("number of values does not match the number of points");
		return out;
	}

	SpatWriteGuard wg(out);
	if (!wg.start(opt, filenames())) {
		return out;
	}

	size_t nc = ncol();
	size_t missing = std::numeric_limits<size_t>::max();
	std::vector<size_t> cells;
	cellFromXY(x, y, cells);
	// order for multiple chunks, but also to remove NAs (-9)
	std::vector<std::size_t> so = sort_order_a(cells);
	permute(cells, so);
	permute(values, so);

	// cells is sorted; cellcnt walks over it, always pointing at the first
	// cell that has not been assigned to a (previous) block. It must advance
	// past all cells of the current block, also when the loop below does not
	// run to cells.size(); otherwise "cells[cellcnt] - cmin" for a later
	// block would underflow, corrupting memory (#2142)
	size_t cellcnt = 0;
	size_t cellend = cells.size();
	for (size_t i = cells.size(); i--;) {
		if (cells[i] == missing) {
			cellend--;
		} else {
			break;
		}
	}
	cells.resize(cellend);

	if (fun == "count") {
		bool dotest = (!values.empty()) && narm;
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), 0);

			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(dotest && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					v[k]++;
				}
				cellcnt++;
			}
			if (background != 0) {
				for (size_t j=0; j<v.size(); j++) {
					if (v[j] == 0) {
						v[j] = background;
					}
				}
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "mean") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), 0);
			std::vector<double> cnt = v;
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					v[k] += values[cellcnt];
					cnt[k]++;
				}
				cellcnt++;
			}
			if (background != 0) {
				for (size_t j=0; j<v.size(); j++) {
					if (cnt[j] == 0) {
						v[j] = background;
					} else {
						v[j] /= cnt[j];						
					}
				}
			} else {
				for (size_t j=0; j<cnt.size(); j++) {
					if (cnt[j] > 0) {
						v[j] /= cnt[j];
					}
				}				
			}			

			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "sum") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			std::vector<bool> newcell(out.bs.nrows[i] * out.ncol(), true);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					if (newcell[k]) {
						v[k] = values[cellcnt];
						newcell[k] = false;
					} else {
						v[k] += values[cellcnt];
					}
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "min") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			std::vector<bool> newcell(out.bs.nrows[i] * out.ncol(), true);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					if (newcell[k]) {
						v[k] = values[cellcnt];
						newcell[k] = false;
					} else {
						v[k] = std::min(v[k], values[cellcnt]);
					}
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "max") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			std::vector<bool> newcell(out.bs.nrows[i] * out.ncol(), true);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					if (newcell[k]) {
						v[k] = values[cellcnt];
						newcell[k] = false;
					} else {
						v[k] = std::max(v[k], values[cellcnt]);
					}
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "prod") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			std::vector<bool> newcell(out.bs.nrows[i] * out.ncol(), true);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					if (newcell[k]) {
						v[k] = values[cellcnt];
						newcell[k] = false;
					} else {
						v[k] *= values[cellcnt];
					}
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "pa") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					v[k] = 1;
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "first") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			std::vector<bool> newcell(out.bs.nrows[i] * out.ncol(), true);;
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					if (newcell[k]) {
						v[k] = values[cellcnt];
						newcell[k] = false;
					}
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else if (fun == "modal") {
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				size_t cell = cells[cellcnt];
				std::vector<double> vv;
				while ((cellcnt < cells.size()) && (cells[cellcnt] == cell)) {
					if (!(narm && std::isnan(values[cellcnt]))) {
						vv.push_back(values[cellcnt]);
					}
					cellcnt++;
				}
				if (!vv.empty()) {
					size_t k = cell - cmin;
					v[k] = vmodal(vv, narm);
				}
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	} else { // "last"
		for (size_t i=0; i < out.bs.n; i++) {
			size_t cmin = out.bs.row[i] * nc;
			size_t cmax = (out.bs.row[i]+out.bs.nrows[i]) * nc - 1;
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), background);
			while ((cellcnt < cells.size()) && (cells[cellcnt] <= cmax)) {
				if (!(narm && std::isnan(values[cellcnt]))) {
					size_t k = cells[cellcnt] - cmin;
					v[k] = values[cellcnt];
				}
				cellcnt++;
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
	}
	wg.stop();
	return out;
}


SpatRaster SpatRaster::rasterizePoints(SpatVector &x, std::string fun, std::vector<double> &values, bool narm, double background, SpatOptions &opt) {
	if (values.empty()) {
		values = std::vector<double>(x.nrow(), 1);
	}
	std::vector<std::vector<double>> pxy = x.coordinates();
	return rasterizePoints(pxy[0], pxy[1], fun, values, narm, background, opt);
}


SpatRaster SpatRaster::rasterizeGeom(SpatVector x, std::string unit, std::string fun, SpatOptions &opt) {

	if (x.type() == "points") {
		std::vector<double> v;
		return rasterizePoints(x, "count", v, false, 0.0, opt);

	} else {	

		SpatRaster out = geometry(1, false, false, false);
		SpatOptions ops(opt);

		std::vector<std::string> ss {"m", "km"};
		if (std::find(ss.begin(), ss.end(), unit) == ss.end()) {
			out.setError("invalid unit (not 'm' or 'km')");
			return out;
		}
		if ((x.type() == "lines")) {
			ss = {"count", "length", "crosses"};
			if (std::find(ss.begin(), ss.end(), fun) == ss.end()) {
				out.setError("invalid value for 'fun' (not 'count', 'crosses', or 'length')");
				return out;
			}
		} else {
			ss = {"area", "count"};
			if (std::find(ss.begin(), ss.end(), fun) == ss.end()) {
				out.setError("invalid value for 'fun' (not 'area' or 'count')");
				return out;
			}
		}

		SpatRaster empty = out.geometry();
		SpatExtent e = out.getExtent();
		double rsy = out.yres() / 2;

		double m = unit == "m" ? 1 : 1000;
		if (!x.is_lonlat()) {
			double tom = x.srs.to_meter();
			tom = std::isnan(tom) ? 1 : tom;
			m *= tom;
		}
		out.setNames({fun});
		opt.ncopies = std::max(opt.ncopies, (size_t)4) * 8;
		SpatWriteGuard wg(out);
		if (!wg.start(opt, filenames())) {
			return out;
		}
		for (size_t i=0; i < out.bs.n; i++) {
			e.ymax = yFromRow(out.bs.row[i]) + rsy;
			e.ymin = yFromRow(out.bs.row[i] + out.bs.nrows[i] - 1) - rsy;
			SpatRaster tmp = empty.crop(e, "near", false, ops);

			SpatVector p = tmp.as_polygons(true, false, false, false, false, 0, ops);
			std::vector<double> v(out.bs.nrows[i] * out.ncol(), 0);

			if (fun == "crosses") {
				std::vector<int> r = p.relate(x, "crosses", true, true);
				size_t nx = x.size();
				for (size_t j=0; j< r.size(); j++) {
					size_t k= j / nx;
					v[k] += r[j];
				}
			} else {
				std::vector<long> cell(p.size());
				std::iota(cell.begin(), cell.end(), 0);
				p.df.add_column(cell, "cell");
				p = p.intersect(x, true);
				std::vector<double> stat;
				if (x.type() == "lines") {
					stat = p.length();
				} else {
					stat = p.area("m", false, {});
				}
				if (fun == "count") {
					for (size_t j=0; j<stat.size(); j++) {
						size_t k = p.df.iv[0][j];
						v[k]++;
					}
				} else {
					for (size_t j=0; j<stat.size(); j++) {
						size_t k = p.df.iv[0][j];
						v[k] += (stat[j] / m);
					}
				}
			}
			if (!out.writeValues(v, out.bs.row[i], out.bs.nrows[i]))  return out;
		}
		wg.stop();
		return(out);

	}
}


SpatRaster SpatRaster::hardCopy(SpatOptions &opt) {
	SpatRaster out = geometry(nlyr(), true, true);
	if (!hasValues()) {
		out.addWarning("raster has no values");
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
	for (size_t i = 0; i < out.bs.n; i++) {
		std::vector<double> v;
		readBlock(v, out.bs, i);
		if (!out.writeBlock(v, i)) return out;
	}
	wg.stop();
	rg.stop();
	return(out);
}

/* gdalcopy
			GDALDatasetH hSrcDS = GDALOpenEx(out.source[0].filename.c_str(), GDAL_OF_RASTER | GDAL_OF_UPDATE, NULL, NULL, NULL);
			if(hSrcDS == NULL) {
				out.setError("cannot open dataset";)
				return false;
			}
			GDALDriverH hDriver = GDALGetDatasetDriver(hSrcDS);
			GDALDatasetH hDstDS = GDALCreateCopy( hDriver, filename.c_str(), hSrcDS, FALSE, NULL, NULL, NULL );
			GDALClose(hSrcDS);
			if(hDstDS == NULL) {
				out.setError("cannot create dataset";
				return false;
			}
			GDALClose(hDstDS);
*/

bool SpatRaster::getDSh(GDALDatasetH &rstDS, SpatRaster &out, std::string &filename, std::string &driver, double &naval, bool update, double background, SpatOptions &opt) {

	filename = opt.get_filename();
	SpatOptions ops(opt);
	ops.ncopies += 4;
	if (filename.empty()) {
		if (canProcessInMemory(ops)) {
			driver = "MEM";
		} else {
			filename = tempFile(opt.get_tempdir(), opt.tmpfile, ".tif");
			opt.set_filenames({filename});
			driver = "GTiff";
		}
	} else {
		driver = opt.get_filetype();
		getGDALdriver(filename, driver);
		if (driver.empty()) {
			out.setError("cannot guess file type from filename");
			return false;
		}
		std::string msg;
		if (!can_write({filename}, filenames(), opt.get_overwrite(), msg)) {
			out.setError(msg);
			return false;
		}
	}

	if (opt.names.size() == nlyr()) {
		out.setNames(opt.names);
	}


	if (update) {
		out = hardCopy(opt);
		//size_t ns = source.size();
		if (!out.open_gdal(rstDS, 0, true, opt)) {
			return false;
		}
	} else if (!out.create_gdalDS(rstDS, filename, driver, true, background, source[0].has_scale_offset, source[0].scale, source[0].offset, opt)) {
		out.setError("cannot create dataset");
		return false;
	}

	GDALRasterBandH hBand = GDALGetRasterBand(rstDS, 1);
	GDALDataType gdt = GDALGetRasterDataType(hBand);
	getNAvalue(gdt, naval);
	int hasNA;
	double naflag = GDALGetRasterNoDataValue(hBand, &hasNA);
	naval = hasNA ? naflag : naval;
	return true;
}


bool SpatRaster::getDShMEM(GDALDatasetH &rstDS, SpatRaster &out, double &naval, double background, SpatOptions &opt) {

	SpatOptions ops(opt);
	// integer output datatype is applied at writeBlock; MEM must be able to hold NA
	ops.set_datatype("FLT4S");
	if (opt.names.size() == nlyr()) {
		out.setNames(opt.names);
	}
	if (!out.create_gdalDS(rstDS, "", "MEM", true, background, source[0].has_scale_offset, source[0].scale, source[0].offset, ops)) {
		out.setError("cannot create dataset");
		return false;
	}
	GDALRasterBandH hBand = GDALGetRasterBand(rstDS, 1);
	GDALDataType gdt = GDALGetRasterDataType(hBand);
	getNAvalue(gdt, naval);
	int hasNA;
	double naflag = GDALGetRasterNoDataValue(hBand, &hasNA);
	naval = hasNA ? naflag : naval;

	return true;
}




SpatRaster SpatRaster::rasterizeLyr(SpatVector x, double value, double background, bool touches, bool update, SpatOptions &opt) {

// not working well in some cases. See #552
	SpatRaster out;
	out.setNames({"ID"});

	if ( !hasValues() ) update = false;
	if (update) { // all lyrs
		out = geometry();
	} else {
		out = geometry(1);
	}

	GDALDatasetGuard vecDS(x.write_ogr("", "lyr", "Memory", false, true, std::vector<std::string>()));
	if (x.hasError()) {
		out.setError(x.getError());
		return out;
	}

	OGRLayer *poLayer = vecDS->GetLayer(0);
#if GDAL_VERSION_NUM < 2030000
	OGRLayerH hLyr = poLayer;
#else
	OGRLayerH hLyr = poLayer->ToHandle(poLayer);
#endif
    std::vector<OGRLayerH> ahLayers;
	ahLayers.push_back( hLyr );

	std::string driver, filename;
	GDALDatasetH rawRstDS = NULL;
	double naval;

	if (!opt.datatype_set) {
		if ((value < -16777216) || (value > 16777216)) {
			opt.datatype = "FLT8S";
		}
	}


	if (!getDSh(rawRstDS, out, filename, driver, naval, update, background, opt)) {
		return out;
	}
	GDALDatasetGuard rstDS(rawRstDS);
	if (std::isnan(value)) {
		// passing NULL instead may also work.
		value = naval;
	}

	std::vector<int> bands(out.nlyr());
	std::iota(bands.begin(), bands.end(), 1);
	std::vector<double> values(out.nlyr(), value);

	CSLGuard papszOptions;
	CPLErr err;
	if (touches) {
		papszOptions.setNameValue("ALL_TOUCHED", "TRUE");
	}
	err = GDALRasterizeLayers(rstDS, static_cast<int>(bands.size()), &(bands[0]),
			1, &(ahLayers[0]), NULL, NULL, &(values[0]), papszOptions, NULL, NULL);

	papszOptions.reset();
	vecDS.close();

	if ( err != CE_None ) {
		out.setError("rasterization failed");
		return out;
	}

	if (driver == "MEM") {
		if (!out.from_gdalMEM(rstDS, false, true)) {
			out.setError("rasterization failed (mem)");
		}
	}

	GDALRasterBandH band = GDALGetRasterBand(rstDS, 1);
	double adfMinMax[2];
	GDALComputeRasterMinMax(band, false, adfMinMax);
	GDALSetRasterStatistics(band, adfMinMax[0], adfMinMax[1], -9999, -9999);

	rstDS.close();
	if (driver != "MEM") {
		out = SpatRaster(filename, {-1}, {""}, {}, {}, false, false, {});
	}
	return out;
}

#include "vecmath.h"
SpatRaster SpatRaster::rasterize(SpatVector x, std::string field, std::vector<double> values,
	double background, bool touches, std::string fun, bool weights, bool update, bool minmax, SpatOptions &opt) {

	std::string gtype = x.type();
	bool ispol = gtype == "polygons";
	if (weights) update = false;

	if (weights && ispol) {
		SpatOptions sopts(opt);
		SpatRaster wout = geometry(1);
		field = "";
		unsigned agx = 1000 / ncol();
		agx = std::max((unsigned)10, agx);
		unsigned agy = 1000 / nrow();
		agy = std::max((unsigned)10, agy);
		//unsigned agx = 100;
		//unsigned agy = 100;
		wout = wout.disaggregate({agx, agy}, sopts);
		double f = agx * agy;
		wout = wout.rasterize(x, field, {1/f}, background, touches, fun, false, false, false, sopts);
		wout = wout.aggregate({agx, agy}, "sum", true, opt);
		return wout;
	}

//	Rcpp::Rcout << "x" << std::endl;

	bool add = fun == "sum";

	SpatRaster out;
	if ( !hasValues() ) update = false;
	if (update) {
		out = geometry();
	} else {
		out = geometry(1);
	}
	if (field.empty()) {
		out.setNames({"layer"});
	} else {
		out.setNames({field});
	}

	size_t nGeoms = x.size();
	if (nGeoms == 0) {
		if (update) {
			out = *this;
		} else {
			out = out.init({background}, opt);
		} 
		return out;
	}

	if (ispol && touches && add) {
		add = false;
		out.addWarning("you cannot use 'sum' and 'touches' at the same time");
	}

	if (!field.empty()) {
		int i = x.df.get_fieldindex(field);
		if (i < 0) {
			out.setError("field " + field + " not found");
			return out;
		}
		std::string dt = x.df.get_datatype(field);
		if (dt == "double") {
			values = x.df.getD(i);
		} else if (dt == "long") {
			values = x.df.as_double(i);
			out.setValueType(1);
		} else if (dt == "bool") {
			values = x.df.as_double(i);
			out.setValueType(3);
		} else if (dt == "time") {
			// tbd
			values = x.df.as_double(i);
		} else {
			std::vector<std::string> sv = x.df.as_string(i);
			// NA is not a category
			std::vector<std::string> u;
			u.reserve(sv.size());
			for (const std::string &s : sv) {
				if (s != x.df.NAS) u.push_back(s);
			}
			SpatFactor f(u);
			values.resize(sv.size(), NAN);
			for (size_t j=0, k=0; j<values.size(); j++) {
				if (sv[j] != x.df.NAS) values[j] = f.v[k++];
			}
			if (!add && !update) {
				std::vector<long> u(f.labels.size());
				std::iota(u.begin(), u.end(), 0);
				std::vector<std::string> nms = getNames();
				out.setLabels(0, u, f.labels, field);
			}
			if (add) {
				add = false;
				addWarning("cannot add factors");
			}
			out.setValueType(1);
		}
	}

	if (values.size() != nGeoms) {
		recycle(values, nGeoms);
	}

	if (!opt.datatype_set) {
		double vmn = vmin(values, true);
		double vmx = vmax(values, true);
		if ((vmn < -16777216) || (vmx > 16777216)) {
			opt.set_datatype("FLT8S");
		}
	}


	GDALDatasetGuard vecDS(x.write_ogr("", "lyr", "Memory", false, true, std::vector<std::string>()));
	if (x.hasError()) {
		out.setError(x.getError());
		return out;
	}
    std::vector<OGRGeometry *> ogrGeoms;
	ogrGeoms.reserve(nGeoms);

	OGRLayer *poLayer = vecDS->GetLayer(0);
	poLayer->ResetReading();

	OGRFeature *poFeature;
	while( (poFeature = poLayer->GetNextFeature()) != NULL ) {
		OGRGeometry *poGeometry = poFeature->GetGeometryRef();
		if (poGeometry != NULL) {
			OGRGeometry *copyGeom = poGeometry->clone();
			ogrGeoms.push_back( copyGeom );
		}
		OGRFeature::DestroyFeature( poFeature );
	}
	vecDS.close();

	std::string driver;
	double naval;
	if (add) {	background = 0;	}
	std::vector<int> bands(out.nlyr());
	std::iota(bands.begin(), bands.end(), 1);
	rep_each(values, out.nlyr());

	SpatRaster temp = out;
	SpatWriteGuard wg(out);
  	if (!wg.start(opt, filenames())) {
		for (size_t i=0; i<ogrGeoms.size(); i++) {
			OGR_G_DestroyGeometry(ogrGeoms[i]);
		}
		return out;
	}

	bool hasError = false;
	SpatExtent e = temp.getExtent();
	SpatRaster tmp;
	SpatOptions topt(opt);

	CSLGuard papszOptions;

	for (size_t i = 0; i < out.bs.n; i++) {

		if (out.bs.n > 1) {
			double halfres = temp.yres() / 2;
			e.ymax = temp.yFromRow(out.bs.row[i]) + halfres;
			e.ymin = temp.yFromRow(out.bs.row[i] + out.bs.nrows[i] - 1) - halfres;
			if (update) {
				tmp = crop(e, "near", false, topt);	
			} else {
				tmp = temp.crop(e, "near", false, topt);
			}
		} else {
			if (update) {
				tmp = hardCopy(topt);
			} else {
				tmp = temp;
			}
		}
		GDALDatasetH rawRstDS = NULL;
		if (update) {
			std::string filename;
			if (!tmp.getDSh(rawRstDS, tmp, filename, driver, naval, update, background, topt)) {
				hasError = true; break;
			}
		} else if (!tmp.getDShMEM(rawRstDS, tmp, naval, background, opt)) {
			hasError = true; break;
		}
		GDALDatasetGuard rstDS(rawRstDS);

		if (i == 0) for (double &d : values) d = std::isnan(d) ? naval : d;

		CPLErr err;
		if (ispol && touches && (nGeoms > 1)) {
			// first to get the touches
			if (i == 0) papszOptions.setNameValue("ALL_TOUCHED", "TRUE");
			err = GDALRasterizeGeometries(rstDS,
					static_cast<int>(bands.size()), &(bands[0]),
					static_cast<int>(ogrGeoms.size()),
					(OGRGeometryH *) &(ogrGeoms[0]),
					NULL, NULL, &(values[0]), papszOptions, NULL, NULL);

			if ( err != CE_None ) {
				tmp.setError("rasterization failed");
				hasError = true; break;
			}
			//GDALFlushCache(rstDS);
			// second time to fix the internal area
			err = GDALRasterizeGeometries(rstDS,
					static_cast<int>(bands.size()), &(bands[0]),
					static_cast<int>(ogrGeoms.size()),
					(OGRGeometryH *) &(ogrGeoms[0]),
					NULL, NULL, &(values[0]), NULL, NULL, NULL);

		} else {
			if (i == 0)  {
				if (touches) {
					papszOptions.setNameValue("ALL_TOUCHED", "TRUE");
				} else if (add) {
					papszOptions.setNameValue("MERGE_ALG", "ADD");
				}
			}
			err = GDALRasterizeGeometries(rstDS,
					static_cast<int>(bands.size()), &(bands[0]),
					static_cast<int>(ogrGeoms.size()),
					(OGRGeometryH *) &(ogrGeoms[0]),
					NULL, NULL, &(values[0]), papszOptions, NULL, NULL);

		}

		if ( err != CE_None ) {
			tmp.setError("rasterization failed");
			hasError = true; break;
		}

		if (!tmp.from_gdalMEM(rstDS, false, true)) {
			tmp.setError("rasterization failed");
			hasError = true; break;
		}
		rstDS.close();

		std::vector<double> v = tmp.getValues(-1, topt);
		if (!out.writeBlock(v, i)) {
			for (size_t j=0; j<ogrGeoms.size(); j++) {
				OGR_G_DestroyGeometry(ogrGeoms[j]);
			}
			return out;
		}
	}

	papszOptions.reset();
	for (size_t i=0; i<ogrGeoms.size(); i++) {
		OGR_G_DestroyGeometry(ogrGeoms[i]);
	}
	if (hasError) {
		wg.abort();
		return tmp;
	}
	wg.stop();

	return out;
}


std::vector<double> SpatRaster::rasterizeCells(SpatVector &v, bool touches, bool small, SpatOptions &opt) {
// note that this is only for lines and polygons
    SpatOptions ropt(opt);
	SpatRaster r = geometry(1);
	SpatExtent e = getExtent();
	SpatExtent ev = v.getExtent();
	if (ev.xmin >= ev.xmax) {
		double xr = 0.1 * xres();
		ev.xmin -= xr;
		ev.xmax += xr;
	}
	if (ev.ymin >= ev.ymax) {
		double yr = 0.1 * yres();
		ev.ymin -= yr;
		ev.ymax += yr;
	}

	e = e.intersect(ev);
	if ( !e.valid() ) {
		std::vector<double> out(1, NAN);
		return out;
	}

	SpatRaster rc = r.crop(e, "out", false, ropt);
	std::vector<double> feats(1, 1) ;
    SpatRaster rcr = rc.rasterize(v, "", feats, NAN, touches, "", false, false, false, ropt);
	SpatVector pts = rcr.as_points(false, true, false, ropt);
	std::vector<double> cells;
	if (pts.empty()) {
		if (small) {
			pts = v.as_points(false, true);
			SpatDataFrame vd = pts.getGeometryDF();
			std::vector<double> x = vd.getD(0);
			std::vector<double> y = vd.getD(1);
			cells = r.cellFromXY(x, y);	
			cells.erase(std::remove_if(cells.begin(), cells.end(),
						[](const double& value) { return std::isnan(value); }), cells.end());
			std::sort( cells.begin(), cells.end() );
			cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
			if (cells.empty()) {
				cells.resize(1, NAN);
			}
		} else {
			cells.resize(1, NAN);			
		}
	} else {
		SpatDataFrame vd = pts.getGeometryDF();
		std::vector<double> x = vd.getD(0);
		std::vector<double> y = vd.getD(1);
		cells = r.cellFromXY(x, y);
//		cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
		if (cells.empty()) {
			cells.resize(1, NAN);
		}
	}
	return cells;
}

void SpatRaster::rasterizeCellsWeights(std::vector<double> &cells, std::vector<double> &weights, SpatVector &v, SpatOptions &opt) {
// note that this is only for polygons
    SpatOptions ropt(opt);
	//opt.progress = nrow()+1;
	SpatRaster r = geometry(1);
	//std::vector<unsigned> fact = {10, 10};
	SpatExtent e = getExtent();
	SpatExtent ve = v.getExtent();
	e = e.intersect(ve);
	if ( !e.valid() ) {
		return;
	}
	bool cropped = false;
	SpatRaster rc = r.crop(v.extent, "out", false, ropt);
	if ( ((ncol() > 1000) && ((ncol() / rc.ncol()) > 1.5))
			|| ((nrow() > 1000) && ((nrow() / rc.nrow()) > 1.5) )) {
		cropped = true;
		r = rc;
	}
	std::vector<double> feats;
	r = r.rasterize(v, "", feats, NAN, false, "", true, false, false, ropt);
	std::vector<std::vector<double>> cv = r.cells_notna(ropt);

	if (cv[0].empty()) {
		weights.resize(1);
		weights[0] = NAN;
		cells.resize(1);
		cells[0] = NAN;
	} else {
		weights = cv[1];
		if (cropped) {
			cv = r.xyFromCell(cv[0]);
			cells = cellFromXY(cv[0], cv[1]);
		} else {
			cells = cv[0];
		}
	}
	return;
}

// Is the cell on the outline of a polygon? 
// Cells that are only touched by the outline are included.
static std::vector<bool> outline_cells(SpatRaster &r, SpatVector &v) {
	const int64_t nr = r.nrow();
	const int64_t nc = r.ncol();
	std::vector<bool> out(nr * nc, false);
	const SpatExtent e = r.getExtent();
	const double xr = r.xres();
	const double yr = r.yres();
	const double eps = 1e-6; // of a cell
	auto clamp = [](double x, int64_t n) {
		return (int64_t) std::min(std::max(std::floor(x), 0.0), (double)(n-1));
	};
	auto trace = [&](const std::vector<double> &x, const std::vector<double> &y) {
		for (size_t i=1; i<x.size(); i++) {
			// column and row coordinates, from left to right
			double x0 = (x[i-1] - e.xmin) / xr;
			double x1 = (x[i] - e.xmin) / xr;
			double y0 = (e.ymax - y[i-1]) / yr;
			double y1 = (e.ymax - y[i]) / yr;
			if (std::isnan(x0) || std::isnan(x1) || std::isnan(y0) || std::isnan(y1)) continue;
			if (x0 > x1) {
				std::swap(x0, x1);
				std::swap(y0, y1);
			}
			const double dy = y1 - y0;
			const int64_t r0 = clamp(std::min(y0, y1) - eps, nr);
			const int64_t r1 = clamp(std::max(y0, y1) + eps, nr);
			for (int64_t row=r0; row<=r1; row++) {
				double a = x0;
				double b = x1;
				if ((r0 != r1) && (std::abs(dy) > eps)) {
					// the part of the segment that is in this row
					double p = (row - eps - y0) / dy;
					double q = (row + 1 + eps - y0) / dy;
					if (p > q) std::swap(p, q);
					a = x0 + (x1 - x0) * std::max(p, 0.0);
					b = x0 + (x1 - x0) * std::min(q, 1.0);
				}
				const int64_t c1 = clamp(b + eps, nc);
				for (int64_t col=clamp(a - eps, nc); col<=c1; col++) {
					out[row * nc + col] = true;
				}
			}
		}
	};
	for (size_t i=0; i<v.geoms.size(); i++) {
		for (const SpatPart &p : v.geoms[i].parts) {
			trace(p.x, p.y);
			for (const SpatHole &h : p.holes) {
				trace(h.x, h.y);
			}
		}
	}
	return out;
}


void SpatRaster::rasterizeCellsExact(std::vector<double> &cells, std::vector<double> &weights, SpatVector &v, SpatOptions &opt) {
#ifdef GEOS3140
	// GEOS fractions are planar. On lon/lat the weight is the share of the cell's ellipsoidal area.
	if (!is_lonlat()) {
		rasterizeCellsExactGEOS(cells, weights, v, opt);
		return;
	}
#endif

	SpatOptions ropt(opt);
	opt.progress = nrow()+1;
	SpatRaster r = geometry(1);
	r = r.crop(v.extent, "out", false, ropt);

//	if (r.ncell() < 1000) {
		std::vector<double> feats(1, 1) ;
		r = r.rasterize(v, "", feats, NAN, true, "", false, false, false, ropt);

		std::vector<double> rcells = r.cells_notna(ropt)[0];
		if (rcells.empty()) {
			weights.resize(1);
			weights[0] = NAN;
			cells.resize(1);
			cells[0] = NAN;
		} else {
			std::vector<std::vector<double>> xy = r.xyFromCell(rcells);
			const std::vector<double> &x = xy[0];
			const std::vector<double> &y = xy[1];
			std::vector<double> allcells = cellFromXY(x, y);

			// Cells that are not on the outline are entirely covered. 
			// Only make (and intersect) polygons for the other cells
			std::vector<bool> outline = outline_cells(r, v);
			std::vector<double> w(allcells.size(), 1);
			std::vector<long> id;
			SpatVector rv;
			rv.srs = source[0].srs;
			double xr = xres() / 2;
			double yr = yres() / 2;
			for (size_t i=0; i<allcells.size(); i++) {
				if (!outline[rcells[i]]) continue;
				SpatPart p(std::vector<double>{x[i]-xr, x[i]-xr, x[i]+xr, x[i]+xr, x[i]-xr}, 
						std::vector<double>{y[i]-yr, y[i]+yr, y[i]+yr, y[i]-yr, y[i]-yr});
				rv.addGeom(SpatGeom(p, polygons));
				id.push_back(i);
				w[i] = NAN;
			}
			if (!id.empty()) {
				std::vector<double> csize = rv.area("m", true, {});
				rv.df.add_column(csize, "area");
				rv.df.add_column(id, "id");
				rv = rv.crop(v);
				if (rv.hasError()) {
					setError(rv.getError());
					return;
				}
				if ((rv.nrow() > 0) && (rv.df.ncol() == 2)) {
					std::vector<double> area = rv.area("m", true, {});
					for (size_t i=0; i<area.size(); i++) {
						w[rv.df.iv[0][i]] = area[i] / rv.df.dv[0][i];
					}
				}
			}
			cells.clear();
			weights.clear();
			cells.reserve(w.size());
			weights.reserve(w.size());
			for (size_t i=0; i<w.size(); i++) {
				if (!std::isnan(w[i])) {
					cells.push_back(allcells[i]);
					weights.push_back(w[i]);
				}
			}
			if (cells.empty()) {
				cells.push_back(NAN);
				weights.push_back(NAN);
			}
		}
//	}

/*
// the below would need to remove all cells already included in the above
// because touches=false includes partly overlapped cells [#346]

	else {
		std::vector<double> feats(1, 1) ;
		SpatVector vv = v.as_lines();
		SpatRaster b = r.rasterize(vv, "", feats, NAN, true, false, false, false, false, opt);
		SpatVector pts = b.as_points(true, true, opt);
		if (pts.nrow() > 0) {
			SpatDataFrame vd = pts.getGeometryDF();
			std::vector<double> x = vd.getD(0);
			std::vector<double> y = vd.getD(1);
			cells = cellFromXY(x, y);

			SpatVector bv = b.as_polygons(false, false, false, true, opt);
			std::vector<double> csize = bv.area("m", true, {});
			bv.df.add_column(csize, "cellsize");
			bv.df.add_column(cells, "cellnr");
			bv = bv.crop(v);
			weights = bv.area("m", true, {});
			for (size_t i=0; i<weights.size(); i++) {
				weights[i] /= bv.df.dv[0][i];
			}
			cells = bv.df.dv[1];
		}
		// touches = false
		r = r.rasterize(v, "", feats, NAN, false, false, false, false, false, opt);
		pts = r.as_points(true, true, opt);
		if (pts.nrow() > 0) {
			SpatDataFrame vd = pts.getGeometryDF();
			std::vector<double> x = vd.getD(0);
			std::vector<double> y = vd.getD(1);
			std::vector<double> cells2 = cellFromXY(x, y);
			cells.insert(cells.end(), cells2.begin(), cells2.end());
			weights.resize(weights.size() + cells2.size(), 1);
		}

		if (cells.size() == 0) {
			weights.resize(1);
			weights[0] = NAN;
			cells.resize(1);
			cells[0] = NAN;
		}
	}
*/
}


#ifdef GEOS3140
static void exact_no_overlap(std::vector<double> &cells, std::vector<double> &weights) {
	cells.assign(1, NAN);
	weights.assign(1, NAN);
}

// Cell coverage from GEOS >= 3.14 (GEOSGridIntersectionFractions, formerly exactextract).
// The grid is the raster window aligned to the polygon extent. Row 0 is the north row.
void SpatRaster::rasterizeCellsExactGEOS(std::vector<double> &cells, std::vector<double> &weights, SpatVector &v, SpatOptions &opt) {

	cells.clear();
	weights.clear();
	if (v.size() == 0) {
		exact_no_overlap(cells, weights);
		return;
	}

	SpatOptions ropt(opt);
	SpatRaster r = geometry(1);
	r = r.crop(v.extent, "out", false, ropt);
	if (r.hasError() || r.nrow() == 0 || r.ncol() == 0) {
		exact_no_overlap(cells, weights);
		return;
	}
	if (r.ncol() > std::numeric_limits<unsigned>::max() || r.nrow() > std::numeric_limits<unsigned>::max()) {
		setError("exact extract window is too large");
		return;
	}
	unsigned nx = (unsigned)r.ncol();
	unsigned ny = (unsigned)r.nrow();
	size_t ncell = (size_t)nx * (size_t)ny;
	std::vector<float> buf(ncell, 0.f);

	GEOSContextScope hGEOSCtxt;
	std::vector<GeomPtr> g = geos_geoms(&v, hGEOSCtxt);
	const GEOSGeometry* geom = nullptr;
	for (size_t i = 0; i < g.size(); i++) {
		if (g[i]) {
			geom = g[i].get();
			break;
		}
	}
	if (geom == nullptr) {
		exact_no_overlap(cells, weights);
		return;
	}

	SpatExtent e = r.getExtent();
	int ok = GEOSGridIntersectionFractions_r(hGEOSCtxt, geom,
			e.xmin, e.ymin, e.xmax, e.ymax, nx, ny, buf.data());
	if (!ok) {
		setError("GEOS exact extract failed");
		return;
	}

	int64_t row0 = rowFromY(e.ymax - r.yres() * 0.5);
	int64_t col0 = colFromX(e.xmin + r.xres() * 0.5);
	cells.reserve(64);
	weights.reserve(64);
	for (unsigned i = 0; i < ny; i++) {
		for (unsigned j = 0; j < nx; j++) {
			float f = buf[(size_t)i * nx + j];
			if (f > 0.f) {
				cells.push_back(cellFromRowCol(row0 + (int64_t)i, col0 + (int64_t)j));
				weights.push_back((double)f);
			}
		}
	}
	if (cells.empty()) {
		exact_no_overlap(cells, weights);
	}
}
#endif


void SpatRaster::rasterizeLinesLength(std::vector<double> &cells, std::vector<double> &weights, SpatVector &v, SpatOptions &opt) {

	if (v.type() != "lines") {
		setError("expected lines");
		return;
	}

/*
	double m = 1;
	if (!v.is_lonlat()) {
		double tom = v.srs.to_meter();
		tom = std::isnan(tom) ? 1 : tom;
		m *= tom;
	}
*/

	SpatOptions xopt(opt);
	xopt.ncopies = std::max(xopt.ncopies, (size_t)4) * 8;
	SpatRaster x = geometry(1);

	SpatExtent ev = v.getExtent();
	x = x.crop(ev, "out", false, xopt);
	BlockSize bs = x.getBlockSize(xopt);

	SpatExtent e = x.getExtent();
	double rsy = x.yres() / 2;
	for (size_t i=0; i < bs.n; i++) {
		e.ymax = yFromRow(bs.row[i]) + rsy;
		e.ymin = yFromRow(bs.row[i] + bs.nrows[i] - 1) - rsy;
		SpatRaster tmp = x.crop(e, "near", false, xopt);
		std::vector<double> cell(tmp.ncell());
		std::iota(cell.begin(), cell.end(), 0);
		std::vector<std::vector<double>> xy = tmp.xyFromCell(cell);
		cell = cellFromXY(xy[0], xy[1]);
		SpatVector p = tmp.as_polygons(true, false, false, false, false, 0, xopt);
		p.df.add_column(cell, "cell");
		p = p.intersect(v, true);
		if (p.nrow() > 1) {
			cells.insert(cells.end(), p.df.dv[0].begin(), p.df.dv[0].end());
			std::vector<double> w = p.length();
			double sm = std::accumulate(w.begin(), w.end(), 0.0);
			for (double &d : w) d /= sm;
			weights.insert(weights.end(), w.begin(), w.end());
		}
	}
}


