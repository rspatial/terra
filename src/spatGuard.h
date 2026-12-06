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

#ifdef useGDAL
#ifndef SPATGUARD_GDAL_H
#define SPATGUARD_GDAL_H

#include "gdal_priv.h"
#include "cpl_conv.h"
#include "cpl_string.h"
#include "cpl_error.h"
#include "ogr_srs_api.h"

class CSLGuard {
	char **p = NULL;
public:
	CSLGuard() = default;
	explicit CSLGuard(char **ptr) : p(ptr) {}
	~CSLGuard() { reset(); }
	CSLGuard(const CSLGuard&) = delete;
	CSLGuard& operator=(const CSLGuard&) = delete;
	CSLGuard(CSLGuard &&other) noexcept : p(other.p) { other.p = NULL; }
	CSLGuard& operator=(CSLGuard &&other) noexcept {
		if (this != &other) { reset(other.p); other.p = NULL; }
		return *this;
	}
	char** get() const { return p; }
	char**& ref() { return p; }
	operator char**() const { return p; }
	explicit operator bool() const { return p != NULL; }
	void reset(char **ptr = NULL) {
		if (p != NULL) {
			CSLDestroy(p);
		}
		p = ptr;
	}
	char** release() {
		char **tmp = p;
		p = NULL;
		return tmp;
	}
	void setNameValue(const char *name, const char *value) {
		p = CSLSetNameValue(p, name, value);
	}
	void addString(const char *str) {
		p = CSLAddString(p, str);
	}
};

class GDALDatasetGuard {
	GDALDatasetH ds = NULL;
public:
	GDALDatasetGuard() = default;
	explicit GDALDatasetGuard(GDALDatasetH h) : ds(h) {}
	explicit GDALDatasetGuard(GDALDataset *p) : ds(static_cast<GDALDatasetH>(p)) {}
	~GDALDatasetGuard() { close(); }
	GDALDatasetGuard(const GDALDatasetGuard&) = delete;
	GDALDatasetGuard& operator=(const GDALDatasetGuard&) = delete;
	GDALDatasetGuard(GDALDatasetGuard &&other) noexcept : ds(other.ds) { other.ds = NULL; }
	GDALDatasetGuard& operator=(GDALDatasetGuard &&other) noexcept {
		if (this != &other) { reset(other.ds); other.ds = NULL; }
		return *this;
	}
	GDALDatasetH get() const { return ds; }
	GDALDataset* ptr() const { return static_cast<GDALDataset*>(ds); }
	GDALDataset* operator->() const { return static_cast<GDALDataset*>(ds); }
	operator GDALDatasetH() const { return ds; }
	explicit operator bool() const { return ds != NULL; }
	void close() {
		if (ds != NULL) {
			GDALClose(ds);
			ds = NULL;
		}
	}
	void reset(GDALDatasetH h = NULL) {
		if (ds != h) {
			close();
			ds = h;
		}
	}
	void reset(GDALDataset *p) { reset(static_cast<GDALDatasetH>(p)); }
	GDALDatasetH release() {
		GDALDatasetH tmp = ds;
		ds = NULL;
		return tmp;
	}
	GDALDataset* releasePtr() {
		return static_cast<GDALDataset*>(release());
	}
};

class OSRGuard {
	OGRSpatialReferenceH srs = NULL;
public:
	OSRGuard() = default;
	explicit OSRGuard(OGRSpatialReferenceH h) : srs(h) {}
	~OSRGuard() { reset(); }
	OSRGuard(const OSRGuard&) = delete;
	OSRGuard& operator=(const OSRGuard&) = delete;
	OSRGuard(OSRGuard &&other) noexcept : srs(other.srs) { other.srs = NULL; }
	OSRGuard& operator=(OSRGuard &&other) noexcept {
		if (this != &other) { reset(other.srs); other.srs = NULL; }
		return *this;
	}
	OGRSpatialReferenceH get() const { return srs; }
	operator OGRSpatialReferenceH() const { return srs; }
	explicit operator bool() const { return srs != NULL; }
	void reset(OGRSpatialReferenceH h = NULL) {
		if (srs != NULL) {
			OSRDestroySpatialReference(srs);
		}
		srs = h;
	}
	OGRSpatialReferenceH release() {
		OGRSpatialReferenceH tmp = srs;
		srs = NULL;
		return tmp;
	}
};

class CPLErrorHandlerGuard {
public:
	explicit CPLErrorHandlerGuard(CPLErrorHandler h = CPLQuietErrorHandler) {
		CPLPushErrorHandler(h);
	}
	~CPLErrorHandlerGuard() {
		CPLPopErrorHandler();
	}
	CPLErrorHandlerGuard(const CPLErrorHandlerGuard&) = delete;
	CPLErrorHandlerGuard& operator=(const CPLErrorHandlerGuard&) = delete;
};

#endif // SPATGUARD_GDAL_H
#endif // useGDAL


#if defined(SPATRASTER_GUARD) && !defined(SPATGUARD_RASTER_H)
#define SPATGUARD_RASTER_H

template <typename T = SpatRaster>
class SpatReadGuard {
	T *r = nullptr;
	bool active = false;
public:
	SpatReadGuard() = default;
	explicit SpatReadGuard(T &rast) : r(&rast) {}
	bool start() {
		if (!r) return false;
		active = r->readStart();
		return active;
	}
	bool start(T &rast) {
		stop();
		r = &rast;
		active = r->readStart();
		return active;
	}
	void stop() {
		if (active && r) {
			active = false;
			r->readStop();
		}
	}
	~SpatReadGuard() { stop(); }
	SpatReadGuard(const SpatReadGuard&) = delete;
	SpatReadGuard& operator=(const SpatReadGuard&) = delete;
	SpatReadGuard(SpatReadGuard &&other) noexcept : r(other.r), active(other.active) {
		other.r = nullptr;
		other.active = false;
	}
	SpatReadGuard& operator=(SpatReadGuard &&other) noexcept {
		if (this != &other) {
			stop();
			r = other.r;
			active = other.active;
			other.r = nullptr;
			other.active = false;
		}
		return *this;
	}
};

class SpatReadGuardList {
	std::vector<SpatRaster*> rasters;
public:
	SpatReadGuardList() = default;
	bool start(SpatRaster &r) {
		if (!r.readStart()) return false;
		rasters.push_back(&r);
		return true;
	}
	void stop() {
		for (size_t i = rasters.size(); i > 0; i--) {
			rasters[i - 1]->readStop();
		}
		rasters.clear();
	}
	~SpatReadGuardList() { stop(); }
	SpatReadGuardList(const SpatReadGuardList&) = delete;
	SpatReadGuardList& operator=(const SpatReadGuardList&) = delete;
};

class SpatWriteGuard {
	SpatRaster *r = nullptr;
	bool active = false;
public:
	SpatWriteGuard() = default;
	explicit SpatWriteGuard(SpatRaster &rast) : r(&rast) {}
	bool start(SpatOptions &opt, const std::vector<std::string> &srcnames) {
		if (!r) return false;
		active = r->writeStart(opt, srcnames);
		return active;
	}
	bool start(SpatRaster &rast, SpatOptions &opt, const std::vector<std::string> &srcnames) {
		abort();
		r = &rast;
		active = r->writeStart(opt, srcnames);
		return active;
	}
	bool stop() {
		if (!active || !r) return true;
		active = false;
		return r->writeStop();
	}
	void abort() {
		if (active && r) {
			active = false;
			r->writeAbort();
		}
	}
	~SpatWriteGuard() { abort(); }
	SpatWriteGuard(const SpatWriteGuard&) = delete;
	SpatWriteGuard& operator=(const SpatWriteGuard&) = delete;
	SpatWriteGuard(SpatWriteGuard &&other) noexcept : r(other.r), active(other.active) {
		other.r = nullptr;
		other.active = false;
	}
	SpatWriteGuard& operator=(SpatWriteGuard &&other) noexcept {
		if (this != &other) {
			abort();
			r = other.r;
			active = other.active;
			other.r = nullptr;
			other.active = false;
		}
		return *this;
	}
};

#endif // SPATRASTER_GUARD && !SPATGUARD_RASTER_H
