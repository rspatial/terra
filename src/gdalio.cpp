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

#include <unordered_map>
#include <numeric>

#include "ogr_spatialref.h"

#include "spatRaster.h"
#include "string_utils.h"
#include "file_utils.h"
#include "crs.h"
#include "vecmath.h"


#include "cpl_port.h"
#include "cpl_conv.h" // CPLFree()
#include "cpl_error.h"

#include <mutex>
#include <vector>
#include <string>


// Temporarily buffer GDAL error/warning messages to probe a source with one GDAL open mode (classic API)
// without surfacing its failure when retried with another mode (multidim API).

namespace {
	struct CapturedGDALMsg {
		CPLErr eErrClass;
		int err_no;
		std::string msg;
	};
	std::mutex terra_capture_mtx;
	std::vector<CapturedGDALMsg> terra_capture_msgs;

	void CPL_STDCALL terra_capture_handler(CPLErr eErrClass, int err_no, const char *msg) {
		if (msg == NULL) return;
		if (eErrClass < CE_Warning) return; // ignore CE_None / CE_Debug
		std::lock_guard<std::mutex> lock(terra_capture_mtx);
		if (terra_capture_msgs.size() < 100) {
			terra_capture_msgs.push_back({eErrClass, err_no, std::string(msg)});
		}
	}
}

void gdal_capture_messages_begin() {
	{
		std::lock_guard<std::mutex> lock(terra_capture_mtx);
		terra_capture_msgs.clear();
	}
	CPLPushErrorHandler((CPLErrorHandler) terra_capture_handler);
}

static bool is_multidim_convert_noise_msg(const std::string &msg) {
	return msg.find("Array data type is not convertible to buffer data type") != std::string::npos;
}

static std::vector<CapturedGDALMsg> gdal_capture_messages_pop() {
	CPLPopErrorHandler();
	std::vector<CapturedGDALMsg> msgs;
	{
		std::lock_guard<std::mutex> lock(terra_capture_mtx);
		msgs.swap(terra_capture_msgs);
	}
	return msgs;
}

std::vector<std::string> gdal_capture_messages_end_take() {
	std::vector<CapturedGDALMsg> msgs = gdal_capture_messages_pop();
	std::vector<std::string> out;
	out.reserve(msgs.size());
	for (size_t i = 0; i < msgs.size(); i++) {
		if (is_multidim_convert_noise_msg(msgs[i].msg)) {
			continue;
		}
		out.push_back(msgs[i].msg);
	}
	return out;
}

void gdal_capture_messages_end(bool emit) {
	std::vector<CapturedGDALMsg> msgs = gdal_capture_messages_pop();
	if (emit) {
		for (size_t i = 0; i < msgs.size(); i++) {
			// Cosmetic HDF-EOS / multidim metadata noise (#2161); do not replay
			// into whatever handler is underneath (often sf's).
			if (is_multidim_convert_noise_msg(msgs[i].msg)) {
				continue;
			}
			// CE_Fatal would not return; never replay it as fatal.
			CPLErr cls = (msgs[i].eErrClass >= CE_Fatal) ? CE_Failure : msgs[i].eErrClass;
			CPLError(cls, msgs[i].err_no, "%s", msgs[i].msg.c_str());
		}
	}
}


namespace {
	CPLErrorHandler terra_cpl_error_handler = nullptr;
}

void gdal_set_terra_error_handler(CPLErrorHandler h) {
	terra_cpl_error_handler = h;
}

void gdal_push_terra_error_handler() {
	if (terra_cpl_error_handler != nullptr) {
		CPLPushErrorHandler(terra_cpl_error_handler);
	}
}

void gdal_pop_terra_error_handler() {
	if (terra_cpl_error_handler != nullptr) {
		CPLPopErrorHandler();
	}
}




void getGDALdriver(std::string &filename, std::string &driver) {

	lrtrim(filename);
	lrtrim(driver);

	if (!driver.empty()) {
		if (driver == "RST") {
			filename = noext(filename) + ".rst";
		}
		return;
	}

	std::string ext = getFileExt(filename);
    lowercase(ext);

	std::unordered_map<std::string, std::string>
	drivers = {
		{".tif","GTiff"}, {".tiff","GTiff"},
		{".nc","netCDF"}, {".cdf","netCDF"},
		{".gpkg","GPKG"},
		{".img","HFA"}, {".ige","HFA"},
		{".bmp","BMP"},
		{".flt","EHdr"},
		{".grd","RRASTER"}, {".gri","RRASTER"},
		{".sgrd","SAGA"}, {".sdat","SAGA"},
		{".rst","RST"}, {".rdc","RST"},
		{".envi","ENVI"},
		{".asc","AAIGrid"},
		{".bmp","BMP"},
//		{".jpg","JPEG"}, or JPEG2000?
		{".png","PNG"},
		{".gif","GIF"},
		{".vrt","VRT"}		
	};

    auto i = drivers.find(ext);
    if (i != drivers.end()) {
		driver = i->second;
	}
}

bool SpatRaster::getTempFile(std::string &filename, std::string &driver, SpatOptions& opt) {

	driver = opt.get_def_filetype();
	if (driver.empty() || (driver == "GTiff")) {
		driver = "GTiff";
		filename = tempFile(opt.get_tempdir(), opt.tmpfile, ".tif");
		return true;
	}
	filename = tempFile(opt.get_tempdir(), opt.tmpfile, "");
	std::unordered_map<std::string, std::string>
	exts = {
		{"GTiff", ".tif"},
		{"NetCDF", ".nc"},
		{"GPKG", ".gpkg"},
		{"HFA", ".img"},
		{"RRASTER", ".grd"},
		{"SAGA", ".sgrd"},
		{"RST", ".rst"},
		{"ENVI", ".envi"},
		{"AAIGrid", ".asc"},
	};
    auto i = exts.find(driver);
    if (i != exts.end()) {
		filename += i->second;
	}
	return true;
}


/*
std::string sectostr(int x) {
	char buffer[20];
	time_t now = x;
	tm *utc = gmtime(&now);
	strftime (buffer, 20, "%Y-%m-%d %H:%M:%S", utc);
	std::string s = buffer;
	return s;
}
*/

GDALDataset* openGDAL(std::string filename, unsigned OpenFlag, std::vector<std::string> allowed_drivers, std::vector<std::string> open_options) {

	// for ncdf
//	openops = CSLSetNameValue(openops, "@HONOUR_VALID_RANGE", "NO");

	CSLGuard openops;
	for (size_t i=0; i<open_options.size(); i++) {
		std::vector<std::string> opt = strsplit(open_options[i], "=");
		if (opt.size() == 2) {
			openops.setNameValue(opt[0].c_str(), opt[1].c_str());
		}
	}
	CSLGuard drivers;
	for (size_t i=0; i<allowed_drivers.size(); i++) {
		drivers.addString(allowed_drivers[i].c_str());
	}

	GDALDataset *poDataset = static_cast<GDALDataset*>(GDALOpenEx( filename.c_str(), OpenFlag, drivers, openops, NULL));
	return poDataset;
}


std::vector<std::string> get_metadata(std::string filename) {

	std::vector<std::string> out;

	std::vector<std::string> ops;
    GDALDatasetGuard poDataset(openGDAL(filename, GDAL_OF_RASTER | GDAL_OF_READONLY, ops, ops));
    if( !poDataset )  {
		return out;
	}

  CSLConstList m = poDataset->GetMetadata();
	if (m != NULL) {
		while (*m != nullptr) {
			out.push_back(*m++);
		}
	}
	return out;
}


std::vector<std::string> get_metadata_sds(std::string filename) {
	std::vector<std::string> meta;
    GDALDatasetGuard poDataset(openGDAL(filename, GDAL_OF_RASTER | GDAL_OF_READONLY, meta, meta));
    if( !poDataset )  {
		return meta;
	}
  CSLConstList metadata = poDataset->GetMetadata("SUBDATASETS");
	if (metadata != NULL) {
		for (size_t i=0; metadata[i] != NULL; i++) {
			meta.push_back(metadata[i]);
		}
	}
	return meta;
}

std::vector<std::vector<std::string>> parse_metadata_sds(std::vector<std::string> meta) {

	std::vector<std::string> name, var, desc, nr, nc, nl;
	std::string ndelim = "NAME=";
	std::string ddelim = "DESC=";

    for (size_t i=0; i<meta.size(); i++) {
		std::string s = meta[i];
		size_t pos = s.find(ndelim);
		if (pos != std::string::npos) {
			s.erase(0, pos + ndelim.length());
			name.push_back(s);
			std::string vdelim = ":";
			size_t pos = s.find_last_of(vdelim);
			if (pos != std::string::npos) {
				s.erase(0, pos + vdelim.length());
				var.push_back(s);
			} else {
				std::string v = "v" + std::to_string(i);
				var.push_back(v);
			}
		} else {
			size_t pos = s.find(ddelim);
			if (pos != std::string::npos) {
				s.erase(0, pos + ddelim.length());
				pos = s.find(']');
				std::string dims = s.substr(1, pos-1);

				std::vector<std::string> d = strsplit(dims, "x");
				if (d.size() < 2) {
					nl.push_back("0");
					nr.push_back("0");
					nc.push_back("0");
				} else if (d.size() == 2) {
					// GDAL SDS DESC: [nrow x ncol]
					nl.push_back("1");
					nr.push_back(d[0]);
					nc.push_back(d[1]);
				} else if (d.size() == 3) {
					// GDAL SDS DESC: [nrow x ncol x nlyr] (HDF-EOS, GeoTIFF, …)
					nr.push_back(d[0]);
					nc.push_back(d[1]);
					nl.push_back(d[2]);
				} else {
					// 4+ dims, e.g. netCDF [t x z x y x x]: last two are
					// spatial; product of the leading dims is nlyr
					size_t ds = d.size()-1;
					size_t nls = 1;
					try {
						for (size_t i=0; i<(ds-1); i++) {
							nls *= std::stol(d[i]);
						}
					} catch(...) {
						nls = 0;
					}
					nl.push_back(std::to_string(nls));
					nr.push_back(d[ds-1]);
					nc.push_back(d[ds]);
				}
				//desc.push_back(std::string(pos, s.size()));
				s = s.substr(pos+2, s.size());
				pos = s.find(' ');
				s = s.substr(0, pos);
				desc.push_back(s);


			//	nr.push_back( std::to_string(sub.nrow()));
			//	nc.push_back(std::to_string(sub.ncol()));
			//	nl.push_back(std::to_string(sub.nlyr()));

			} else {
				desc.push_back("");
			}
		}
	}
	std::vector<std::vector<std::string>> out(6);
	out[0] = name;
	out[1] = var;
	out[2] = desc;
	out[3] = nr;
	out[4] = nc;
	out[5] = nl;
	return out;
}



std::vector<std::vector<std::string>> sdinfo(std::string fname) {

	std::vector<std::vector<std::string>> out(6);
	std::vector<std::string> ops;
	GDALDatasetGuard poDataset(openGDAL(fname, GDAL_OF_RASTER | GDAL_OF_READONLY, ops, ops));

    if( !poDataset ) {
		if (!file_exists(fname)) {
			out[0] = std::vector<std::string> {"no such file"};
		} else {
			out[0] = std::vector<std::string> {"cannot open file"};
		}
		return out;
	}
  CSLConstList metadata = poDataset->GetMetadata("SUBDATASETS");
	if (metadata == NULL) {
		out[0] = std::vector<std::string> {"no subdatasets"};
		return out;
	}
	std::vector<std::string> meta;
	for (size_t i=0; metadata[i] != NULL; i++) {
		meta.push_back(metadata[i]);
	}
	if (meta.empty()) {
		out[0] = std::vector<std::string> {"no subdatasets"};
		return out;
	}

	SpatRaster sub;
	std::vector<std::string> name, var, desc, nr, nc, nl;
	std::string ndelim = "NAME=";
	std::string ddelim = "DESC=";

    for (size_t i=0; i<meta.size(); i++) {
		std::string s = meta[i];
		//Rcpp::Rcout << s << std::endl;
		size_t pos = s.find(ndelim);
		if (pos != std::string::npos) {
			s.erase(0, pos + ndelim.length());
			name.push_back(s);
			std::string vdelim = ":";
			size_t pos = s.find_last_of(vdelim);
			if (sub.constructFromFile(s, {-1}, {""}, {}, {}, {}, false, false, {}, 0)) {
				nr.push_back(std::to_string(sub.nrow()));
				nc.push_back(std::to_string(sub.ncol()));
				nl.push_back(std::to_string(sub.nlyr()));
			}
			if (pos != std::string::npos) {
				s.erase(0, pos + vdelim.length());
				var.push_back(s);
			} else {
				var.push_back("v" + std::to_string(i));
			}
		} else {
			size_t pos = s.find(ddelim);
			if (pos != std::string::npos) {
				s.erase(0, pos + ddelim.length());
				desc.push_back(s);
			} else {
				desc.push_back("");
			}
		}
	}
	poDataset.close();
	//var.resize(name.size());
	out[0] = name;
	out[1] = var;
	out[2] = desc;
	out[3] = nr;
	out[4] = nc;
	out[5] = nl;
	return out;
}




#if GDAL_VERSION_NUM < 2010000

std::string SpatRaster::make_vrt(std::vector<std::string> filenames, std::vector<std::string> options, SpatOptions &opt) {
	setError( "GDAL version >= 2.1 required for vrt");
	return("");
}


std::string gdalinfo(std::string filename, std::vector<std::string> options, std::vector<std::string> oo) {
	std::string out = "GDAL version >= 2.1 required for gdalinfo";
	return out;
}


#else

# include "gdal_utils.h" // requires >= 2.1

std::string SpatRaster::make_vrt(std::vector<std::string> filenames, std::vector<std::string> options, SpatOptions &opt) {

	std::string outfile = opt.get_filename();
	if (outfile.empty()) {
		outfile = tempFile(opt.get_tempdir(), opt.tmpfile, ".vrt");
	} else if (file_exists(outfile) && (!opt.get_overwrite())) {
		setError("output file exists. You can use 'overwrite=TRUE' to overwrite it");
		return("");
	}


	std::vector<char*> vops = string_to_charpnt(options);
	GDALBuildVRTOptions* vrtops = GDALBuildVRTOptionsNew(vops.data(), NULL);
	if (vrtops == NULL) {
		setError("options error");
		return("");
	}

	CSLGuard names;
	for (std::string& f : filenames) {
		names.addString(f.c_str());
	}
	int pbUsageError;
	GDALDatasetGuard ds((GDALDataset *) GDALBuildVRT(outfile.c_str(), filenames.size(), NULL, names, vrtops, &pbUsageError));
	GDALBuildVRTOptionsFree(vrtops);
	names.reset();

	if(!ds)  {
		setError("cannot create vrt. Error #"+ std::to_string(pbUsageError));
		return("");
	}

    size_t nSources = 0;
	CSLGuard fileList(ds->GetFileList());
	if (fileList) {
		for (size_t i=0; fileList.get()[i] != NULL; i++) {
			nSources++;
		}
	}
	fileList.reset();
	ds.close();

	std::vector<std::string> ufo = vunique(filenames);
	if (ufo.size() > nSources) {
		opt.msg.has_warning = true;
		opt.msg.warnings = {"vrt did not use " + std::to_string(ufo.size() - nSources) + " of the " + std::to_string(ufo.size()) + " files"};
	}

	return outfile;
}



std::string gdalinfo(std::string filename, std::vector<std::string> options, std::vector<std::string> openopts) {
// adapted from the 'sf' package by Edzer Pebesma et al

	std::string out = "";
	CSLGuard opops;
	for (size_t i=0; i<openopts.size(); i++) {
		std::vector<std::string> opt = strsplit(openopts[i], "=");
		if (opt.size() == 2) {
			opops.setNameValue(opt[0].c_str(), opt[1].c_str());
		}
	}
	GDALDatasetGuard ds(GDALOpenEx(filename.c_str(), GA_ReadOnly, NULL, opops, NULL));
	opops.reset();
	if (!ds) return out;

	std::vector <char *> options_char = string_to_charpnt(options);
	GDALInfoOptions* opt = GDALInfoOptionsNew(options_char.data(), NULL);
	char *val = GDALInfo(ds, opt);
	if (val != NULL) {
		out = val;
		CPLFree(val);
	}
	GDALInfoOptionsFree(opt);
	return out;
}


#endif


#if GDAL_VERSION_NUM >= 3040000
std::string gdalMDinfo(std::string filename, std::vector<std::string> options) {

	GDALDatasetGuard ds(GDALOpenEx(filename.c_str(), GDAL_OF_MULTIDIM_RASTER, NULL, NULL, NULL));
	if (!ds) return("not a good dataset");

	std::vector <char *> options_char = string_to_charpnt(options);
	GDALMultiDimInfoOptions* opt = GDALMultiDimInfoOptionsNew(options_char.data(), NULL);

	char *val = GDALMultiDimInfo(ds, opt);
	std::string out = "";
	if (val != NULL) {
		out = val;
		CPLFree(val);
	}
	GDALMultiDimInfoOptionsFree(opt);
	return out;
}

#else 

std::string gdalMDinfo(std::string filename, std::vector<std::string> options) {
	return "not supported with GDAL < 3.4";
}

#endif 

bool getNAvalue(GDALDataType gdt, double &naval) {
	if (gdt == GDT_Float32) {
		naval = NAN;
	} else if (gdt == GDT_Int32) {
		naval = INT32_MIN;
	} else if (gdt == GDT_Float64) {
		naval = NAN;
	} else if (gdt == GDT_Int16) {
		naval = INT16_MIN;
	} else if (gdt == GDT_UInt32) {
		naval = UINT32_MAX;
	} else if (gdt == GDT_UInt16) {
		naval = UINT16_MAX;
	} else if (gdt == GDT_Byte) {
		naval = 255;

#if GDAL_VERSION_NUM < 3050000
// no Int64
#else 
	} else if (gdt == GDT_UInt64) {
		naval = 18446744073709549568.; //UINT64_MAX - 1101; 
	} else if (gdt == GDT_Int64) {
		naval = INT64_MIN;
#endif

#if GDAL_VERSION_NUM < 3070000
// no INT1S
#else 
	} else if (gdt == GDT_Int8) {
		naval = -128;
#endif
	} else {
		naval = NAN;
		return false;
	}
	return true;
}

// True if naflag can actually appear in cells of type gdt. GDAL sometimes
// reports NoData outside the storage type (e.g. Byte NoData=-1 on RGB
// GeoTIFFs). Treating those as real NA metadata makes writers invent a
// different integer sentinel (255) and turns valid data into NA.
bool naflagValidForType(GDALDataType gdt, double naflag) {
	if (std::isnan(naflag)) {
		return (gdt == GDT_Float32 || gdt == GDT_Float64);
	}
	if (gdt == GDT_Byte) {
		return naflag >= 0.0 && naflag <= 255.0 && naflag == std::floor(naflag);
	}
	if (gdt == GDT_UInt16) {
		return naflag >= 0.0 && naflag <= (double)UINT16_MAX && naflag == std::floor(naflag);
	}
	if (gdt == GDT_Int16) {
		return naflag >= (double)INT16_MIN && naflag <= (double)INT16_MAX && naflag == std::floor(naflag);
	}
	if (gdt == GDT_UInt32) {
		return naflag >= 0.0 && naflag <= (double)UINT32_MAX && naflag == std::floor(naflag);
	}
	if (gdt == GDT_Int32) {
		return naflag >= (double)INT32_MIN && naflag <= (double)INT32_MAX && naflag == std::floor(naflag);
	}
#if GDAL_VERSION_NUM >= 3070000
	if (gdt == GDT_Int8) {
		return naflag >= -128.0 && naflag <= 127.0 && naflag == std::floor(naflag);
	}
#endif
#if GDAL_VERSION_NUM >= 3050000
	if (gdt == GDT_UInt64) {
		return naflag >= 0.0 && naflag == std::floor(naflag);
	}
	if (gdt == GDT_Int64) {
		return naflag == std::floor(naflag);
	}
#endif
	if (gdt == GDT_Float32 || gdt == GDT_Float64) {
		return true;
	}
	return true;
}



bool getGDALDataType(std::string datatype, GDALDataType &gdt) {
	if (datatype=="FLT4S") {
		gdt = GDT_Float32;
	} else if (datatype == "INT4S") {
		gdt = GDT_Int32;
	} else if (datatype == "FLT8S") {
		gdt = GDT_Float64;
	} else if (datatype == "INT2S") {
		gdt = GDT_Int16;
	} else if (datatype == "INT4U") {
		gdt = GDT_UInt32;
	} else if (datatype == "INT2U") {
		gdt = GDT_UInt16;
	} else if (datatype == "INT1U") {
		gdt = GDT_Byte;

#if GDAL_VERSION_NUM < 3050000
// no Int64
#else 
	} else if (datatype == "INT8U") {
		gdt = GDT_UInt64;
	} else if (datatype == "INT8S") {
		gdt = GDT_Int64;
#endif

#if GDAL_VERSION_NUM < 3070000
// no Int8
#else 
	} else if (datatype == "INT1S") {
		// GDAL 3.7
		gdt = GDT_Int8;
#endif
	} else {
		gdt = GDT_Float32;
		return false;
	}
	return true;
}





bool GDALsetSRS(GDALDatasetH &hDS, const std::string &crs) {
	OSRGuard hSRS(OSRNewSpatialReference( NULL ));
	OGRErr erro = OSRSetFromUserInput(hSRS, crs.c_str());
	if (erro == 4) {
		return false ;
	}
	char *pszSRS_WKT = NULL;
#if GDAL_VERSION_MAJOR >= 3
	const char *options[3] = { "MULTILINE=YES", "FORMAT=WKT2", NULL };
	OSRExportToWktEx( hSRS, &pszSRS_WKT, options);
#else
	OSRExportToWkt( hSRS, &pszSRS_WKT );
#endif
	GDALSetProjection( hDS, pszSRS_WKT );
	CPLFree( pszSRS_WKT );
	return true;
}


bool SpatRaster::as_gdalvrt(GDALDatasetH &hVRT, SpatOptions &opt) {
// all sources should be on disk
	GDALDriverH hDrv = GDALGetDriverByName("MEM");
	hVRT = GDALCreate(hDrv, "", ncol(), nrow(), nlyr(), GDT_Float64, NULL);

	std::vector<double> rs = resolution();
	SpatExtent extent = getExtent();

	double adfGeoTransform[6] = { extent.xmin, rs[0], 0, extent.ymax, 0, -1 * rs[1] };
	GDALSetGeoTransform(hVRT, adfGeoTransform);

	if (!GDALsetSRS(hVRT, source[0].srs.wkt)) {
		addWarning("cannot set SRS");
	}

	CSLGuard papszOptions;
	SpatRaster RS;
	GDALDatasetH DS;
	for (size_t i=0; i<nlyr(); i++) {
		RS = SpatRaster(source[i]);
		std::string filename = source[i].filename;
		if (!SpatRaster::open_gdal(DS, i, false, opt)) {
			setError("cannot open datasource");
			return false;
		}
		papszOptions.setNameValue("SourceFilename", filename.c_str());
		size_t n = source[i].layers.size();
		for (size_t j=0; j<n; j++) {
			std::string sband = std::to_string(source[i].layers[j] + 1);
			papszOptions.setNameValue("SourceBand", sband.c_str());
			GDALAddBand(hVRT, GDT_Float64, papszOptions);
		}
	}
	return true;
}



bool SpatRaster::open_gdal(GDALDatasetH &hDS, int src, bool update, SpatOptions &opt, std::vector<size_t> *bands) {

	size_t isrc = src < 0 ? 0 : src;
	if (bands) *bands = source[isrc].layers;

	bool fromfile = !source[isrc].memory;

	if (fromfile & (nsrc() > 1) & (src < 0)) {
		if (canProcessInMemory(opt)) {
			fromfile = false;
		} else {
			// make VRT
			setError("right now this method can only handle one file source at a time");
			return false;
		}
	}

#if GDAL_VERSION_NUM >= 3040000
    // Expose multidim API as classic
	// only safe when the layer<->band mapping is trivial; otherwise use memory
	if (fromfile && (!update) && source[isrc].is_multidim) {
		// Prefer classic NETCDF/HDF subdataset when GEOLOCATION is known so
		// GDAL warp sees native GEOLOCATION (AsClassicDataset does not) (#1175).
		if (source[isrc].has_geolocation) {
			std::string an = source[isrc].m_arrayname;
			if (!an.empty()) {
				if (an[0] != '/') an = "/" + an;
				std::string dsn = "NETCDF:\"" + source[isrc].filename + "\":" + an;
				gdal_capture_messages_begin();
				hDS = openGDAL(dsn, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_SHARED,
					source[isrc].open_drivers, source[isrc].open_ops);
				gdal_capture_messages_end(hDS != NULL);
				if (hDS != NULL) return true;
			}
		}
		bool simple = (source[isrc].m_dims.size() == 2) || (source[isrc].m_dims.size() == 3);
		if (simple && open_gdal_multidim(hDS, isrc)) {
			return true;
		}
		// Cannot expose the array as a classic dataset directly
		if (canProcessInMemory(opt)) {
			fromfile = false;
		} else {
			SpatRaster tmp(source[isrc]);
			tmp = tmp.writeTempRaster(opt);
			if (tmp.hasError()) {
				setError(tmp.getError());
				return false;
			}
			return tmp.open_gdal(hDS, 0, update, opt, bands);
		}
	}
#endif

	if (fromfile) {
		std::string f;
		//if (source[isrc].parameters_changed) {
			// make a copy to get the write the new crs or extent
			// can we use a VRT instead?
		//	f = tempFile(opt.get_tempdir(), ".tif");
		//	SpatRaster tmp(source[src]);
		//	SpatOptions topt(opt);
		//	topt.set_filenames({f});
		//	tmp.writeRaster(topt);
		//} else {
		f = source[isrc].filename;
		//}
		//hDS = GDALOpenShared(f.c_str(), GA_ReadOnly);

		if (update) {
			hDS = openGDAL(f, GDAL_OF_RASTER | GDAL_OF_UPDATE | GDAL_OF_SHARED, source[isrc].open_drivers, source[isrc].open_ops);
		/*
			if (hDS != NULL) { // for user-set extents
				std::vector<double> rs = resolution();
				SpatExtent extent = getExtent();
				double adfGeoTransform[6] = { extent.xmin, rs[0], 0, extent.ymax, 0, -1 * rs[1] };
				GDALSetGeoTransform(hDS, adfGeoTransform);
			}
		*/
		} else {
			hDS = openGDAL(f, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_SHARED, source[isrc].open_drivers, source[isrc].open_ops);
		}
		return (hDS != NULL);

	} else { // in memory


		bool hasval = source[isrc].hasValues;

		size_t nl;
		if (src < 0) {
			nl = nlyr();
		} else {
			nl = source[src].layers.size();
		}
		// The memory dataset already contains the selected layers in order.
		if (bands) {
			bands->resize(nl);
			std::iota(bands->begin(), bands->end(), 0);
		}

		size_t ncls = nrow() * ncol();
		GDALDriverH hDrv = GDALGetDriverByName("MEM");

/*https://gis.stackexchange.com/questions/196048/how-to-reuse-memory-pointer-of-gdal-memory-driver
		char **papszOptions = NULL;
		hDS = GDALCreate(hDrv, "", ncol(), nrow(), 0, GDT_Float64, papszOptions);
		if (hDS == NULL) return false;
		std::vector<double> vals;
		for(size_t i=0; i<nl; i++)	{
			size_t off = ncls * i;
			vals = std::vector<double>(source[0].values.begin() +off, source[0].values.begin() +off+ncls);
			char szPtrValue[128] = { '\0' };
			int nRet = CPLPrintPointer( szPtrValue, reinterpret_cast<void*>(&vals[0]), sizeof(szPtrValue) );
			szPtrValue[nRet] = 0;
			papszOptions = CSLSetNameValue(papszOptions, "DATAPOINTER", szPtrValue);
			GDALAddBand(hDS, GDT_Float64, papszOptions);
		}
		CSLDestroy(papszOptions);
*/

		size_t nr = nrow();
		size_t nc = ncol();
		GDALDatasetGuard hDSGuard(GDALCreate(hDrv, "", nc, nr, nl, GDT_Float64, NULL));
		if (!hDSGuard) return false;

		std::vector<double> rs = resolution();
		SpatExtent extent = getExtent();
		double adfGeoTransform[6] = { extent.xmin, rs[0], 0, extent.ymax, 0, -1 * rs[1] };
		GDALSetGeoTransform(hDSGuard, adfGeoTransform);

		GDALDatasetH hTmp = hDSGuard.get();
		if (!GDALsetSRS(hTmp, source[0].srs.wkt)) {
			setError("cannot set SRS");
			return false;
		}

		CPLErr err = CE_None;

		if (hasval) {
			std::vector<std::string> nms;
			if (src < 0) {
				nms = getNames();
			} else {
				nms = source[src].names;
			}

			std::vector<double> vv, vals;
			if (src < 0) {
				vv = getValues(-1, opt);
			} else {
				if (!getValuesSource(src, vv)) {
					setError("cannot read from source");
					return false;
				}
			}

			for (size_t i=0; i < nl; i++) {
				GDALRasterBandH hBand = GDALGetRasterBand(hDSGuard, i+1);
				GDALSetRasterNoDataValue(hBand, NAN);
				GDALSetDescription(hBand, nms[i].c_str());

				size_t offset = ncls * i;
				vals = std::vector<double>(vv.begin() + offset, vv.begin() + offset+ncls);
				err = GDALRasterIO(hBand, GF_Write, 0, 0, nc, nr, &vals[0], nc, nr, GDT_Float64, 0, 0);
				if (err != CE_None) {
					return false;
				}
			}
		}
		hDS = hDSGuard.release();
	}

	return true;
}


bool SpatRaster::from_gdalMEM(GDALDatasetH hDS, bool set_geometry, bool get_values) {

	if (set_geometry) {
		SpatRasterSource s;
		s.ncol = GDALGetRasterXSize( hDS );
		s.nrow = GDALGetRasterYSize( hDS );
		s.nlyr = GDALGetRasterCount( hDS );

		double adfGeoTransform[6];
		if( GDALGetGeoTransform( hDS, adfGeoTransform ) != CE_None ) {
			setError("Cannot get geotransform");
			return false;
		}
		double xmin = adfGeoTransform[0];
		double xmax = xmin + adfGeoTransform[1] * s.ncol;
		double ymax = adfGeoTransform[3];
		double ymin = ymax + s.nrow * adfGeoTransform[5];
		s.extent = SpatExtent(xmin, xmax, ymin, ymax);

		s.memory = true;
		s.names = source[0].names;
		std::string wkt;

#if GDAL_VERSION_MAJOR >= 3

		std::string errmsg;
		OGRSpatialReferenceH srs = GDALGetSpatialRef( hDS );
		if (srs == NULL) {
			return false;
		}
		const char *options[3] = { "MULTILINE=YES", "FORMAT=WKT2", NULL };
		char *cp;
		OGRErr err = OSRExportToWktEx(srs, &cp, options);
		if (is_ogr_error(err, errmsg)) {
			CPLFree(cp);
			return false;
		}
		wkt = std::string(cp);
		CPLFree(cp);
#else
		const char *pszSrc = GDALGetProjectionRef( hDS );
		if (pszSrc != NULL) {
			wkt = std::string(pszSrc);
		} else {
			return false;
		}

		//OGRSpatialReferenceH srs = GDALGetProjectionRef( hDS );
		//OGRSpatialReference oSRS(poDataset->GetProjectionRef());
		//OGRErr err = oSRS.exportToPrettyWkt(&cp);
#endif
		std::string msg;
		if (!s.srs.set({wkt}, msg)) {
			setError(msg);
			return false;
		} else if (!msg.empty()) {
			addWarning(msg);
		}

		setSource(s);

	}

	if (get_values) {
		source[0].values.resize(0);
		source[0].values.reserve(ncell() * nlyr());
		CPLErr err = CE_None;
		int hasNA;
		size_t nl = nlyr();
		for (size_t i=0; i < nl; i++) {
			GDALRasterBandH hBand = GDALGetRasterBand(hDS, i+1);
			std::vector<double> lyrout( ncell() );
			err = GDALRasterIO(hBand, GF_Read, 0, 0, ncol(), nrow(), &lyrout[0], ncol(), nrow(), GDT_Float64, 0, 0);
			if (err != CE_None ) {
				setError("CE_None");
				return false;
			}
			//double naflag = -3.4e+38;
			double naflag = GDALGetRasterNoDataValue(hBand, &hasNA);
			if (hasNA && (!std::isnan(naflag))) {
				if (naflag < -3.4e+37) {
					naflag = -3.4e+37;
					for (size_t i=0; i<lyrout.size(); i++) {
						if (lyrout[i] < naflag) {
							lyrout[i] = NAN;
						}
					}
				} else {
					std::replace(lyrout.begin(), lyrout.end(), naflag, (double) NAN);
				}
			}


// mem should never has scale/offset? 
			bool has_so = false;;
			int success;
			double moffset = GDALGetRasterOffset(hBand, &success);
			if (success) {
				if (moffset != 0) {
					has_so = true;
				}
			} else {
				moffset = 0;
			}

			double mscale = GDALGetRasterScale(hBand, &success);
			if (success) {
				if (mscale != 1) {
					has_so = true;
				}
			} else {
				mscale = 1;
			}
			if (has_so) {
				for (double &d : lyrout) { d = d * mscale + moffset;}
			}
			source[0].values.insert(source[0].values.end(), lyrout.begin(), lyrout.end());
		}

		source[0].hasValues = true;
		source[0].memory = true;
		source[0].driver = "memory";
		source[0].setRange();
	}

	return true;
}



char ** set_GDAL_options(std::string driver, double diskNeeded, bool writeRGB, bool parallel, unsigned threads, std::vector<std::string> gdal_options) {

	char ** gdalops = NULL;
	if (driver == "GTiff") {
		bool lzw = true;
		bool compressed = true;
		for (size_t i=0; i<gdal_options.size(); i++) {
			if (gdal_options[i].substr(0, 8) == "COMPRESS") {
				lzw = false;
				if (gdal_options[i].substr(9, 4) == "NONE") {
					compressed = false;
				}
				break;
			}
		}
		if (lzw) {
			gdalops = CSLSetNameValue( gdalops, "COMPRESS", "LZW");
		}
		if (compressed & (diskNeeded > 4194304000)) {
			bool big = true;
			for (size_t i=0; i<gdal_options.size(); i++) {
				if (gdal_options[i].substr(0, 7) == "BIGTIFF") {
					big = false;
					break;
				}
			}
			if (big) {
				gdalops = CSLSetNameValue( gdalops, "BIGTIFF", "YES");
			}
		}
		if (compressed && parallel) {
			bool numt = true;
			for (size_t i=0; i<gdal_options.size(); i++) {
				if (gdal_options[i].substr(0, 11) == "NUM_THREADS") {
					numt = false;
					break;
				}
			}
			if (numt) {
				if (threads > 0) {
					gdalops = CSLSetNameValue( gdalops, "NUM_THREADS", std::to_string(threads).c_str());
				} else {
					gdalops = CSLSetNameValue( gdalops, "NUM_THREADS", "ALL_CPUS");
				}
			}
		}
		if (writeRGB) {
			gdalops = CSLSetNameValue( gdalops, "PROFILE", "GeoTIFF");
		}
	} else if (writeRGB) {
		gdalops = CSLSetNameValue( gdalops, "PHOTOMETRIC", "RGB");
	}

	for (size_t i=0; i<gdal_options.size(); i++) {
		std::vector<std::string> gopt = strsplit(gdal_options[i], "=");
		if (gopt.size() == 2) {
			gdalops = CSLSetNameValue(gdalops, gopt[0].c_str(), gopt[1].c_str() );
		}
	}
	return gdalops;
}



bool SpatRaster::create_gdalDS(GDALDatasetH &hDS, std::string filename, std::string driver, bool fill, double fillvalue, std::vector<bool> has_so, std::vector<double> scale, std::vector<double> offset, SpatOptions& opt) {

	has_so.resize(nlyr(), false);

	const char *pszFormat = driver.c_str();
	GDALDriverH hDrv = GDALGetDriverByName(pszFormat);

	double naflag = opt.NAflag; //NAN;
	GDALDataType gdt;
	CSLGuard papszOptions;
	if (driver != "MEM") {
		std::string datatype = opt.get_datatype();
		if (!getGDALDataType(datatype, gdt)) {
			addWarning("unknown datatype = " + datatype);
			getGDALDataType("FLT4S", gdt);
		}
		int dsize = std::stoi(datatype.substr(3,1));
		GIntBig diskNeeded = ncell() * nlyr() * dsize;
		std::string dname = dirname(filename);
		GIntBig diskAvailable = VSIGetDiskFreeSpace(dname.c_str());
		if ((diskAvailable > -1) && (diskAvailable < diskNeeded)) {
			setError("insufficient disk space (perhaps from temporary files?)");
			return(false);
		}

		papszOptions.reset(set_GDAL_options(driver, diskNeeded, false, opt.parallel, opt.threads, opt.gdal_options));

		if (datatype == "INT4S") {
			naflag = INT32_MIN; //-2147483648;
		} else if (datatype == "INT2S") {
			naflag = INT16_MIN;
		} else if (datatype == "INT4U") {
			naflag = UINT32_MAX;
		} else if (datatype == "INT2U") {
			naflag = UINT16_MAX;			
		} else if (datatype == "INT1U") {
			naflag = 255; // ?;
		} else if (datatype == "INT1S") {
			naflag = -128; 
#if GDAL_VERSION_NUM < 3050000
// no Int64
#else 
		} else if (datatype == "INT8S") {
			//INT64_MIN == -9223372036854775808;
			naflag = (double) INT64_MIN;
		} else if (datatype == "INT8U") {
			naflag = (double) (UINT64_MAX-1101);
#endif
		}
	} else {
		getGDALDataType(opt.get_datatype(), gdt);
	}
	const char *pszFilename = filename.c_str();
	GDALDatasetGuard dsGuard(GDALCreate(hDrv, pszFilename, ncol(), nrow(), nlyr(), gdt, papszOptions ));
	papszOptions.reset();
	if (!dsGuard) {
		setError("cannot create GDAL dataset");
		return false;
	}

	std::vector<std::string> nms = getNames();
	std::vector<bool> hasCats = hasCategories();

	for (size_t i=0; i < nlyr(); i++) {
		GDALRasterBandH hBand = GDALGetRasterBand(dsGuard, i+1);
		GDALSetDescription(hBand, nms[i].c_str());
		GDALSetRasterNoDataValue(hBand, naflag);
		//GDALSetRasterNoDataValue(hBand, -3.4e+38);
		if (fill) GDALFillRaster(hBand, fillvalue, 0);

		if (has_so[i]) {
			GDALSetRasterOffset(hBand, offset[i]);
			GDALSetRasterScale(hBand, scale[i]);
		}

		if (hasCats[i]) {
			std::vector<std::string> cats = getLabels(i);
			CSLGuard names;
			for (size_t j = 0; j < cats.size(); j++) {
				names.addString(cats[j].c_str());
			}
			CPLErr err = GDALSetRasterCategoryNames(hBand, names);
			if (err != CE_None) {
				addWarning("could not write categories");
			}
		}
	}

	std::vector<double> rs = resolution();
	SpatExtent e = getExtent();
	double adfGeoTransform[6] = { e.xmin, rs[0], 0, e.ymax, 0, -1 * rs[1] };
	GDALSetGeoTransform( dsGuard, adfGeoTransform);

	std::string wkt = getSRS("wkt");
	if (!wkt.empty()) {
		OSRGuard hSRS(OSRNewSpatialReference( NULL ));
		OGRErr erro = OSRSetFromUserInput(hSRS, wkt.c_str());
		if (erro == 4) {
			setError("CRS failure");
			return false;
		}
		char *pszSRS_WKT = NULL;
		#if GDAL_VERSION_MAJOR >= 3
			const char *options[3] = { "MULTILINE=YES", "FORMAT=WKT2", NULL };
			OSRExportToWktEx( hSRS, &pszSRS_WKT, options);
		#else
			OSRExportToWkt( hSRS, &pszSRS_WKT );
		#endif

		GDALSetProjection( dsGuard, pszSRS_WKT );
		CPLFree(pszSRS_WKT);
	}
	hDS = dsGuard.release();
	return true;
}



std::vector<std::string> SpatRaster::getAllFiles() {

	std::vector <std::string> files;
	files.reserve(nsrc()*2);

	for (size_t src=0; src < nsrc(); src++) {

		if (source[src].memory) continue;

		GDALDatasetGuard poDS(openGDAL(source[src].filename, GDAL_OF_RASTER | GDAL_OF_READONLY | GDAL_OF_VERBOSE_ERROR, source[src].open_drivers, source[src].open_ops));
		if( !poDS )  {
			continue;
		}

		CSLGuard filelist(poDS->GetFileList());
		if (filelist) {
			for (size_t i=0; filelist.get()[i] != NULL; i++) {
				files.push_back(filelist.get()[i]);
			}

			std::vector<std::string> exts = {".vat.dbf", ".vat.cpg", ".json", ".aux.xml"};
			for (size_t j=0; j<exts.size(); j++) {
				std::string f = source[src].filename + exts[j];
				if (file_exists(f)) {
					files.push_back(f);
				}
			}
		}
	}

	for (size_t i=0; i<files.size(); i++) {
		std::replace(files[i].begin(), files[i].end(), '\\', '/');
	}

	return files;
}

std::vector<std::string> ncdf_filternames(std::vector<std::string> const &s) {
	std::vector<std::string> out;
	out.reserve(s.size());
	std::vector<std::string> end = {"_bnds", "_bounds", "lat", "lon", "longitude", "latitude", "northing", "easting"};
	for (size_t j=0; j<s.size(); j++) {
		bool add = true;
		std::string name = lower_case(s[j]);
		for (size_t i=0; i<end.size(); i++) {
			if (name.length() >= end[i].length()) {
				if (name.compare(name.length() - end[i].length(), name.length(), end[i]) == 0) {
					add = false;
					continue;
				}
			}
		}
		if (add && (!(name == "/x" || name == "/y" || name == "/time"))) {
			out.push_back(s[j]);
		}
	}
	return out;
}


/*

bool SpatRaster::setValuesMEM(GDALDatasetH hDS, bool set_geometry) {

	if (set_geometry) {
		SpatRasterSource s;
		s.ncol = GDALGetRasterXSize( hDS );
		s.nrow = GDALGetRasterYSize( hDS );
		s.nlyr = GDALGetRasterCount( hDS );

		double adfGeoTransform[6];
		if( GDALGetGeoTransform( hDS, adfGeoTransform ) != CE_None ) {
			setError("Cannot get geotransform");
			return false;
		}
		double xmin = adfGeoTransform[0];
		double xmax = xmin + adfGeoTransform[1] * s.ncol;
		double ymax = adfGeoTransform[3];
		double ymin = ymax + s.nrow * adfGeoTransform[5];
		s.extent = SpatExtent(xmin, xmax, ymin, ymax);

		s.driver = "memory";
		s.names = source[0].names;
		setSource(s);

		OGRSpatialReferenceH srs = GDALGetSpatialRef( hDS );
		char *cp;
		const char *options[3] = { "MULTILINE=YES", "FORMAT=WKT2", NULL };
		OGRErr err = OSRExportToWktEx(srs, &cp, options);
		std::string errmsg;
		if (is_ogr_error(err, errmsg)) {
			CPLFree(cp);
			return false;
		}
		std::string wkt = std::string(cp);
		CPLFree(cp);
		std::string msg;
		if (!s.srs.set({wkt}, msg)) {
			setError(msg);
			return false;
		}
	}


	source[0].values.reserve(ncell() * nlyr());
	CPLErr err = CE_None;
	int hasNA;
	for (size_t i=0; i < nlyr(); i++) {
		GDALRasterBandH hBand = GDALGetRasterBand(hDS, i+1);
		std::vector<double> lyrout( ncell() );
		err = GDALRasterIO(hBand, GF_Read, 0, 0, ncol(), nrow(), &lyrout[0], ncol(), nrow(), GDT_Float64, 0, 0);
		if (err != CE_None ) {
			setError("CE_None");
			return false;
		}

		//double naflag = -3.4e+38;
		double naflag = GDALGetRasterNoDataValue(hBand, &hasNA);
		if (hasNA) std::replace(lyrout.begin(), lyrout.end(), naflag, (double) NAN);
		source[0].values.insert(source[0].values.end(), lyrout.begin(), lyrout.end());

	}
	source[0].hasValues = TRUE;
	source[0].memory = TRUE;
	source[0].driver = "memory";
	source[0].setRange();
	return true;
}



bool gdal_ds_create(SpatRaster x, GDALDatasetH &hDS, std::string filename, std::string driver, std::vector<std::string> foptions, bool fill, std::string &msg) {

	msg = "";

	CSLGuard papszOptions;
	for (size_t i=0; i < foptions.size(); i++) {
		std::vector<std::string> wopt = strsplit(foptions[i], "=");
		if (wopt.size() == 2) {
			papszOptions.setNameValue(wopt[0].c_str(), wopt[1].c_str());
		}
	}

	const char *pszFormat = driver.c_str();
	GDALDriverH hDrv = GDALGetDriverByName(pszFormat);

	const char *pszFilename = filename.c_str();
	GDALDatasetGuard dsGuard(GDALCreate(hDrv, pszFilename, x.ncol(), x.nrow(), x.nlyr(), GDT_Float64, papszOptions ));
	papszOptions.reset();
	if (!dsGuard) {
		msg = "cannot create GDAL dataset";
		return false;
	}

	GDALRasterBandH hBand;
	std::vector<std::string> nms = x.getNames();
	for (size_t i=0; i < x.nlyr(); i++) {
		hBand = GDALGetRasterBand(dsGuard, i+1);
		GDALSetDescription(hBand, nms[i].c_str());
		GDALSetRasterNoDataValue(hBand, NAN);
		//GDALSetRasterNoDataValue(hBand, -3.4e+38);
		if (fill) GDALFillRaster(hBand, NAN, 0);
	}

	std::vector<double> rs = x.resolution();
	SpatExtent e = x.getExtent();
	double adfGeoTransform[6] = { e.xmin, rs[0], 0, e.ymax, 0, -1 * rs[1] };
	GDALSetGeoTransform( dsGuard, adfGeoTransform);

	OSRGuard hSRS(OSRNewSpatialReference( NULL ));
	std::vector<std::string> srs = x.getSRS();
	std::string wkt = srs[1];
	OGRErr erro = OSRSetFromUserInput(hSRS, wkt.c_str());
	if (erro == 4) {
		msg = "CRS failure";
		return false;
	}

	char *pszSRS_WKT = NULL;
	OSRExportToWkt( hSRS, &pszSRS_WKT );
	GDALSetProjection( dsGuard, pszSRS_WKT );
	CPLFree(pszSRS_WKT);
	hDS = dsGuard.release();
	return true;
}



bool SpatRaster::open_gdal(GDALDatasetH &hDS) {
	// needs to loop over sources. thus should vector of GDALDatasetH
	// for now just doing the first
	if (!source[0].hasValues) {
		return false;

	} else if (source[0].driver == "gdal") {
		std::string f = source[0].filename;
		hDS = GDALOpen(f.c_str(), GA_ReadOnly);
		return(hDS != NULL);

	} else { // in memory

		size_t nl = nlyr();
		size_t ncls = nrow() * ncol();
		GDALDriverH hDrv = GDALGetDriverByName("MEM");

//https://gis.stackexchange.com/questions/196048/how-to-reuse-memory-pointer-of-gdal-memory-driver
//		char **papszOptions = NULL;
//		hDS = GDALCreate(hDrv, "", ncol(), nrow(), 0, GDT_Float64, papszOptions);
//		if (hDS == NULL) return false;
//		std::vector<double> vals;
//		for(size_t i=0; i<nl; i++)	{
//			size_t off = ncls * i;
//			vals = std::vector<double>(source[0].values.begin() +off, source[0].values.begin() +off+ncls);
//			char szPtrValue[128] = { '\0' };
//			int nRet = CPLPrintPointer( szPtrValue, reinterpret_cast<void*>(&vals[0]), sizeof(szPtrValue) );
//			szPtrValue[nRet] = 0;
//			papszOptions = CSLSetNameValue(papszOptions, "DATAPOINTER", szPtrValue);
//			GDALAddBand(hDS, GDT_Float64, papszOptions);
//		}
//		CSLDestroy(papszOptions);


		size_t nr = nrow();
		size_t nc = ncol();
		hDS = GDALCreate(hDrv, "", nc, nr, nl, GDT_Float64, NULL);
		if (hDS == NULL) return false;

		std::vector<double> rs = resolution();
		double adfGeoTransform[6] = { extent.xmin, rs[0], 0, extent.ymax, 0, -1 * rs[1] };
		GDALSetGeoTransform(hDS, adfGeoTransform);

		OSRGuard hSRS(OSRNewSpatialReference( NULL ));
		std::string crs = srs.wkt;
		OGRErr erro = OSRSetFromUserInput(hSRS, crs.c_str());
		if (erro == 4) {
			GDALClose(hDS);
			hDS = NULL;
			setError("CRS failure");
			return false ;
		}
		char *pszSRS_WKT = NULL;
		OSRExportToWkt( hSRS, &pszSRS_WKT );
		GDALSetProjection( hDS, pszSRS_WKT );
		CPLFree( pszSRS_WKT );

		CPLErr err = CE_None;
		std::vector<double> vals;

		std::vector<std::string> nms = getNames();

		for (size_t i=0; i < nl; i++) {
			GDALRasterBandH hBand = GDALGetRasterBand(hDS, i+1);
			GDALSetRasterNoDataValue(hBand, NAN);
			GDALSetDescription(hBand, nms[i].c_str());

			size_t offset = ncls * i;
			vals = std::vector<double>(source[0].values.begin() + offset, source[0].values.begin() + offset + ncls);
			err = GDALRasterIO(hBand, GF_Write, 0, 0, nc, nr, &vals[0], nc, nr, GDT_Float64, 0, 0 );
			if (err != CE_None) {
				return false;
			}
		}
	}

	return true;
}




*/

