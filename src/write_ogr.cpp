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

#include "spatVector.h"
#include <fstream>
#include "string_utils.h"
#include <stdexcept>
#include <stdint.h>
#include "vecmath.h"

#ifdef useGDAL

#include "file_utils.h"
#include "ogrsf_frmts.h"
#include "spatGuard.h"

/*
bool driverSupports(std::string driver, std::string option) {
	if (driver == "GPKG") {
		if (option == "ENCODING") {
			return false;
		}
	}
    return true;
}
*/

bool driverSupports(GDALDriver* poDriver, std::string option) {
    if (poDriver == nullptr) return false;
    const char* pszOptions = poDriver->GetMetadataItem(GDAL_DS_LAYER_CREATIONOPTIONLIST);
    if (pszOptions == nullptr) return false;
    return (std::string(pszOptions).find(option) != std::string::npos);
}


GDALDataset* SpatVector::write_ogr(std::string filename, std::string lyrname, std::string driver, bool append, bool overwrite, std::vector<std::string> options) {

	#if (GDAL_VERSION_MAJOR == 3 && GDAL_VERSION_MINOR >= 11) || (GDAL_VERSION_MAJOR >= 4)
	if (driver == "Memory") {
		driver = "MEM";
	}
	#endif


    GDALDataset *poDS = NULL;
//	if (nrow() == 0) {
//		setError("SpatVector has no records to write");
//		return(poDS);		
//	}


	if (!filename.empty()) {
		if (file_exists(filename)) { // || path_exists(filename)) {
			if ((!overwrite) && (!append)) {
				setError("file exists. Use 'overwrite=TRUE' to overwrite it");
				return(poDS);
			} else {
				options.push_back("OVERWRITE=YES");
			}
		} else {
			append = false;
		}
//		if (nrow() == 0) {
//			addWarning("no geometries to write");
			//return(poDS);
//		}
	}


	GDALDriver *poDriver = GetGDALDriverManager()->GetDriverByName( driver.c_str() );

	if (append) {

		#if GDAL_VERSION_MAJOR < 3
			setError("GDAL >= 3 required for inserting layers into an existing file");
			return(poDS);
		#endif

		poDS = static_cast<GDALDataset*>(GDALOpenEx(filename.c_str(), GDAL_OF_VECTOR | GDAL_OF_UPDATE,
				NULL, NULL, NULL ));
		if (poDS == NULL) {
			setError("cannot open this file to add a layer to it");
			return poDS;
		}

		std::vector<std::string> lyrnms;

		size_t n = poDS->GetLayerCount();
		for (size_t i=0; i<n; i++) {
			OGRLayer *poLayer = poDS->GetLayer(i);
			if (poLayer != NULL) {
				lyrnms.push_back((std::string)poLayer->GetName());
			}
		}
		if (is_in_vector(lyrname, lyrnms)) {
			if (!overwrite) {
				setError("layer exists. Use 'overwrite=TRUE' to overwrite it");
				return(poDS);
			} else {
				options.push_back("OVERWRITE=YES");
			}
		}
	} else {
		if ( poDriver == NULL )  {
			setError( driver + " driver not available");
			return poDS;
		}
		CSLConstList papszMetadata;
		papszMetadata = poDriver->GetMetadata();
		if (!CSLFetchBoolean( papszMetadata, GDAL_DCAP_VECTOR, FALSE)) {
			setError(driver + " is not a vector format");
			return poDS;
		}
		if (!CSLFetchBoolean( papszMetadata, GDAL_DCAP_CREATE, FALSE)) {
			setError("cannot create a "+ driver + " dataset");
			return poDS;
		}
		poDS = poDriver->Create(filename.c_str(), 0, 0, 0, GDT_Unknown, NULL );
	}

    if( poDS == NULL ) {
        setError("Creation of output dataset failed");
        return poDS;
    }

	OGRwkbGeometryType wkb;
	bool usez = has_z();
	if (nrow() > 0) {
		// the first geometries can be empty
		std::string gtp = type();
		SpatGeomType geomtype = gtp == "points" ? points : (gtp == "lines" ? lines : (gtp == "polygons" ? polygons : null));
		if (geomtype == points) {
			if (is_multipoint()) {
				wkb = usez ? wkbMultiPoint25D : wkbMultiPoint;
			} else {
				wkb = usez ? wkbPoint25D : wkbPoint;
			}
		} else if (geomtype == lines) {
			wkb = usez ? wkbMultiLineString25D : wkbMultiLineString;
		} else if (geomtype == polygons) {
			wkb = usez ? wkbMultiPolygon25D : wkbMultiPolygon;
		} else {
			setError("this geometry type is not supported: " + type());
			return poDS;
		}
	} else {
		wkb = wkbUnknown;
	}

	std::string s = srs.wkt;

	OGRSpatialReference oSRS;
	OGRSpatialReference *SRS = NULL;
	if (!s.empty()) {
		OGRErr err = oSRS.SetFromUserInput(s.c_str());
#if GDAL_VERSION_NUM >= 2050000
		oSRS.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
#endif
		if (err != OGRERR_NONE) {
			setError("crs error");
			return poDS;
		}
		SRS = &oSRS;
	}

	size_t nGroupTransactions = 0;

    OGRLayer *poLayer;
	CSLGuard papszOptions;
	if (!options.empty()) {
		for (size_t i=0; i<options.size(); i++) {
			// the value may include "="
			size_t pos = options[i].find('=');
			if ((pos != std::string::npos) && (pos > 0) && ((pos + 1) < options[i].size())) {
				std::vector<std::string> gopt = {options[i].substr(0, pos), options[i].substr(pos + 1)};
				if (gopt[0] == "nGroupTransactions") {
					try  {
						nGroupTransactions = std::stoi(gopt[1]);
					} catch (std::invalid_argument &e)  {
						nGroupTransactions = 0;
					}
				} else {
					if (driverSupports(poDriver,  gopt[0])) {
						papszOptions.setNameValue(gopt[0].c_str(), gopt[1].c_str());
					}
				}
			}
		}
		// papszOptions = CSLSetNameValue( papszOptions, "ENCODING", "UTF-8" );
    }
	// GPX has fixed layer names and pre-defined fields; a default layer of the file basename
	// would not match the schema, and numeric field indices would mis-map attributes (see #1231).
	if (lower_case(driver) == "gpx") {
		std::vector<std::string> gpx_lyr = {"waypoints", "routes", "tracks", "route_points", "track_points"};
		if (!is_in_vector(lyrname, gpx_lyr)) {
			OGRwkbGeometryType wkbflat = wkbFlatten(wkb);
			if (wkbflat == wkbPoint || wkbflat == wkbMultiPoint) {
				lyrname = "waypoints";
			} else if (wkbflat == wkbMultiLineString) {
				lyrname = "tracks";
			} else {
				lyrname = "waypoints";
			}
		}
	}
	poLayer = poDS->CreateLayer(lyrname.c_str(), SRS, wkb, papszOptions);
	papszOptions.reset();
    if( poLayer == NULL ) {
        setError( "Layer creation failed" );
        return poDS;
    }


	std::vector<std::string> nms = get_names();
	make_unique_names(nms);

	std::vector<std::string> tps = df.get_datatypes();
	OGRFieldType otype;
	int nfields = nms.size();
	size_t ngeoms = size();


	// The name of a field can be changed by the driver (e.g. truncated), and field names are
	// not case-sensitive. So keep track of the index of each field.
	std::vector<int> field_index(nfields, -1);
	int npredefined = poLayer->GetLayerDefn()->GetFieldCount();

	for (int i=0; i<nfields; i++) {
		OGRFeatureDefn *poDefn = poLayer->GetLayerDefn();
		int fidx = poDefn->GetFieldIndex(nms[i].c_str());
		if (fidx >= 0) {
			if (fidx < npredefined) {
				field_index[i] = fidx;
				continue;
			}
			// same name as another field if case is ignored
			std::string nm;
			size_t k = 1;
			bool used = true;
			while (used) {
				nm = nms[i] + "_" + std::to_string(k);
				k++;
				used = poDefn->GetFieldIndex(nm.c_str()) >= 0;
				for (int j=(i+1); (j<nfields) && (!used); j++) {
					used = lower_case(nm) == lower_case(nms[j]);
				}
			}
			nms[i] = nm;
		}

		OGRFieldSubType eSubType = OFSTNone;
		if (tps[i] == "double") {
			otype = OFTReal;
		} else if (tps[i] == "long") {
			if (ngeoms == 0) {
				otype = OFTInteger;
			} else {
				std::vector<long> rge = vrange(df.getI(i), true);
				if ((rge[0] >= INT32_MIN) && (rge[1] <= INT32_MAX)) {
					otype = OFTInteger;
				} else { 
					otype = OFTInteger64;
				}
			}
		} else if (tps[i] == "bool") {
			otype = OFTInteger;
			eSubType = OFSTBoolean;
		} else if (tps[i] == "time") {
			if (ngeoms == 0) {
				otype = OFTDateTime;
			} else {
				SpatTime_v tm = df.getT(i);
				if (tm.step == "days") {
					otype = OFTDate;				
				} else {
					otype = OFTDateTime;
				}
			}
		} else {
			otype = OFTString;
		}

		OGRFieldDefn oField(nms[i].c_str(), otype);
		oField.SetSubType(eSubType);
		if (otype == OFTString) {
			size_t w = 10;
			if (ngeoms > 0) {
				w = std::max(w, df.strwidth(i));
			}
			oField.SetWidth(w); 
		}
		int nprev = poDefn->GetFieldCount();
		if( poLayer->CreateField( &oField ) != OGRERR_NONE ) {
			setError( "Field creation failed for: " + nms[i]);
			return poDS;
		}
		int nfld = poLayer->GetLayerDefn()->GetFieldCount();
		if (nfld > nprev) field_index[i] = nfld - 1;
	}


	if (ngeoms == 0) {
		return poDS;
	}


	// use a single transaction as in sf
	// makes a big difference for gpkg by avoiding many INSERTs
	bool can_do_transaction = poDS->TestCapability(ODsCTransactions); // == TRUE);
	bool transaction = false;
	if (can_do_transaction) {
		transaction = (poDS->StartTransaction() == OGRERR_NONE);
		if (! transaction) {
			setError("transaction failed");
			return poDS;
		}
	}
	// chunks

	if (nGroupTransactions == 0) {
		nGroupTransactions = 50000;
	}
	size_t gcntr = 0;
	long longNA = NA<long>::value;
	SpatTime_t timeNA = NA<SpatTime_t>::value;

	for (size_t i=0; i<ngeoms; i++) {

		OGRFeature *poFeature;
        poFeature = OGRFeature::CreateFeature( poLayer->GetLayerDefn() );
		for (int j=0; j<nfields; j++) {
			int fidx = field_index[j];
			if (fidx < 0) {
				continue;
			}
			if (tps[j] == "double") {
				double dval = df.getDvalue(i, j);
				if (!std::isnan(dval)) {
					poFeature->SetField(fidx, df.getDvalue(i, j));
				}
			} else if (tps[j] == "long") {
				long ival = df.getIvalue(i, j);
				if (ival != longNA) {
					poFeature->SetField(fidx, (GIntBig)ival);
				}
			} else if (tps[j] == "bool") {
				int8_t b = df.getBvalue(i, j);
				if (b < 2) {
					poFeature->SetField(fidx, b);
				} else {
					poFeature->SetFieldNull(fidx);
				}
			} else if (tps[j] == "time") {
				SpatTime_t tval = df.getTvalue(i, j);
				if (tval != timeNA) {
					std::vector<int> dt = get_date(tval);
					poFeature->SetField(fidx, dt[0], dt[1], dt[2], dt[3], dt[4], dt[5], 100);
				} else {
					poFeature->SetFieldNull(fidx);
				}
			} else if (tps[j] == "factor") {
				SpatFactor f = df.getFvalue(i, j);
				if (f.v[0] != 0) {
					poFeature->SetField(fidx, f.getLabel(0).c_str());
				}
			} else {
				std::string s = df.getSvalue(i, j);
				if (s != df.NAS) {
					poFeature->SetField(fidx, df.getSvalue(i, j).c_str());
				}
			}
		}
		//r++;

// points -- also need to do multi-points
		OGRPoint pt;
		OGRwkbGeometryType wkbflat = wkbFlatten(wkb);
		if (wkbflat == wkbPoint) {
			if (geoms[i].parts.size() > 0) {
				if (!std::isnan(geoms[i].parts[0].x[0])) {
					pt.setX( geoms[i].parts[0].x[0] );
					pt.setY( geoms[i].parts[0].y[0] );
					if (usez && geoms[i].parts[0].hasZ()) {
						pt.setZ( geoms[i].parts[0].z[0] );
					}
				}
			}
			poFeature->SetGeometry( &pt );

		} else if (wkbflat == wkbMultiPoint) {

			OGRMultiPoint poGeom;
			for (size_t j=0; j<geoms[i].size(); j++) {
				if (!std::isnan(geoms[i].parts[j].x[0])) {
					pt.setX( geoms[i].parts[j].x[0] );
					pt.setY( geoms[i].parts[j].y[0] );
					if (usez && geoms[i].parts[j].hasZ()) {
						pt.setZ( geoms[i].parts[j].z[0] );
					}
					poGeom.addGeometry(&pt);
				}
			}

			if (poFeature->SetGeometry( &poGeom ) != OGRERR_NONE) {
				setError("cannot set geometry");
				return poDS;
			}

// lines
		} else if (wkbflat == wkbMultiLineString) {
			OGRMultiLineString poGeom;
			for (size_t j=0; j<geoms[i].size(); j++) {
				OGRLineString poLine = OGRLineString();
				bool pz = usez && geoms[i].parts[j].hasZ() && (geoms[i].parts[j].z.size() == geoms[i].parts[j].size());
				for (size_t k=0; k<geoms[i].parts[j].size(); k++) {
					if (!std::isnan(geoms[i].parts[j].x[k])) {
						pt.setX(geoms[i].parts[j].x[k]);
						pt.setY(geoms[i].parts[j].y[k]);
						if (pz) pt.setZ(geoms[i].parts[j].z[k]);
						poLine.addPoint(&pt);
					}
				}
				if (poGeom.addGeometry(&poLine) != OGRERR_NONE ) {
					setError("cannot add line");
					return poDS;
				}
			}
			if (poFeature->SetGeometry( &poGeom ) != OGRERR_NONE) {
				setError("cannot set geometry");
				return poDS;
			}

// polygons
		} else if (wkbflat == wkbMultiPolygon) {
			SpatGeom g = getGeom(i);
			OGRMultiPolygon poGeom;
			for (size_t j=0; j<g.size(); j++) {
				OGRLinearRing poRing;
				SpatPart p = g.getPart(j);
				bool pz = usez && p.hasZ() && (p.z.size() == p.size());
				for (size_t k=0; k<p.size(); k++) {
					if (!std::isnan(p.x[k])) {
						pt.setX(p.x[k]);
						pt.setY(p.y[k]);
						if (pz) pt.setZ(p.z[k]);
						poRing.addPoint(&pt);
					}
				}
				OGRPolygon polyGeom;
				if (polyGeom.addRing(&poRing) != OGRERR_NONE ) {
					setError("cannot add ring");
					return poDS;
				}

				if (p.hasHoles()) {
					for (size_t h=0; h < p.nHoles(); h++) {
						SpatHole hole = p.getHole(h);
						bool hz = usez && hole.hasZ() && (hole.z.size() == hole.size());
						OGRLinearRing poHole;
						for (size_t k=0; k<hole.size(); k++) {
							pt.setX(hole.x[k]);
							pt.setY(hole.y[k]);
							if (hz) pt.setZ(hole.z[k]);
							poHole.setPoint(k, &pt);
						}
						if (polyGeom.addRing(&poHole) != OGRERR_NONE ) {
							setError("cannot add hole");
							return poDS;
						}
					}
				}
				poGeom.addGeometry( &polyGeom);
				//closeRings
			}

			//OGRMultiPolygon* mGeom = poGeom.toMultiPolygon();
			if (poFeature->SetGeometry( &poGeom ) != OGRERR_NONE) {
				setError("cannot set geometry");
				return poDS;
			}
		} else {
			setError("Only points, lines and polygons are currently supported");
			return poDS;
		}

		if( poLayer->CreateFeature( poFeature ) != OGRERR_NONE ) {
			setError("Failed to create feature");
			return poDS;
        }
        OGRFeature::DestroyFeature( poFeature );
		gcntr++;
		if (transaction && (gcntr == nGroupTransactions)) {
			if (poDS->CommitTransaction() != OGRERR_NONE) {
				poDS->RollbackTransaction();
				setError("transaction commit failed");
			}
			gcntr = 0;
			transaction = (poDS->StartTransaction() == OGRERR_NONE);
			if (! transaction) {
				setError("transaction failed");
				return poDS;
			}
		}
    }

	if (transaction && (gcntr>0) && (poDS->CommitTransaction() != OGRERR_NONE)) {
		poDS->RollbackTransaction();
		setError("transaction commit failed");
	}

	return poDS;
}



bool SpatVector::write(std::string filename, std::string lyrname, std::string driver, bool append, bool overwrite, std::vector<std::string> options) {

//	if (nrow() == 0) {
//		setError("nothing to write");
//		return false;
//	}

	GDALDatasetGuard poDS(write_ogr(filename, lyrname, driver, append, overwrite, options));
	poDS.close();
	if (hasError()) {
		return false;
	}
	return true;

}

GDALDataset* SpatVector::GDAL_ds() {
	return write_ogr("", "layer", "Memory", false, true, std::vector<std::string>());
}



bool SpatDataFrame::write_dbf(std::string filename, bool overwrite, SpatOptions &opt) {
// filename is here "raster.tif"
// to write "raster.tif.vat.dbf"

	if (!filename.empty()) {
		if (file_exists(filename) & (!overwrite)) {
			setError("file exists. Use 'overwrite=TRUE' to overwrite it");
			return(false);
		}
		if (nrow() == 0) {
			setError("nothing to write");
			return(false);
		}
	}

	std::string fbase = tempFile(opt.get_tempdir(), opt.tmpfile, "");
	std::string f = fbase + ".shp";
    GDALDriver *poDriver = GetGDALDriverManager()->GetDriverByName( "ESRI Shapefile" );
    GDALDatasetGuard poDS(poDriver->Create(f.c_str(), 0, 0, 0, GDT_Unknown, NULL ));
    if( !poDS ) {
        setError("Creation of output dataset failed" );
        return false;
    }

	OGRwkbGeometryType wkb = wkbPoint;
	OGRSpatialReference *SRS = NULL;
    OGRLayer *poLayer;
    poLayer = poDS->CreateLayer("dbf", SRS, wkb, NULL );
    if( poLayer == NULL ) {
        setError( "Layer creation failed" );
        return false;
    }
	std::vector<std::string> nms = get_names();
	std::vector<std::string> tps = get_datatypes();
	OGRFieldType otype;
	int nfields = nms.size();

	for (int i=0; i<nfields; i++) {
		if (tps[i] == "double") {
			otype = OFTReal;
		} else if (tps[i] == "long") {
			otype = OFTInteger64;
		} else if (tps[i] == "bool") {
			otype = OFTInteger;
		} else {
			otype = OFTString;
		}

		OGRFieldDefn oField(nms[i].c_str(), otype);
		if (otype == OFTString) {
			oField.SetWidth(50); // needs to be computed
		}
		if( poLayer->CreateField( &oField ) != OGRERR_NONE ) {
			setError( "Field creation failed for: " + nms[i]);
			return false;
		}
	}

	long longNA = NA<long>::value;
	SpatTime_t timeNA = NA<SpatTime_t>::value;
	std::vector<std::vector<std::string>> tstr(nfields);
	for (int i=0; i<nfields; i++) {
		if (tps[i] == "time") tstr[i] = as_string(i);
	}
	for (size_t i=0; i<nrow(); i++) {

		OGRFeature *poFeature;
        poFeature = OGRFeature::CreateFeature( poLayer->GetLayerDefn() );
		for (int j=0; j<nfields; j++) {
			if (tps[j] == "double") {
				double dval = getDvalue(i, j);
				if (!std::isnan(dval)) poFeature->SetField(j, dval);
			} else if (tps[j] == "long") {
				long ival = getIvalue(i, j);
				if (ival != longNA) poFeature->SetField(j, (GIntBig) ival);
			} else if (tps[j] == "bool") {
				int8_t b = getBvalue(i, j);
				if (b < 2) poFeature->SetField(j, b);
			} else if (tps[j] == "time") {
				if (getTvalue(i, j) != timeNA) poFeature->SetField(j, tstr[j][i].c_str());
			} else if (tps[j] == "factor") {
				SpatFactor f = getFvalue(i, j);
				if (f.v[0] != 0) poFeature->SetField(j, f.getLabel(0).c_str());
			} else {
				std::string s = getSvalue(i, j);
				if (s != NAS) poFeature->SetField(j, s.c_str());
			}
		}

		OGRPoint pt;
		pt.setX( 0.0 );
		pt.setY( 0.0 );
		poFeature->SetGeometry( &pt );

		if( poLayer->CreateFeature( poFeature ) != OGRERR_NONE ) {
			OGRFeature::DestroyFeature( poFeature );
			setError("Failed to create feature");
			return false;
        }

        OGRFeature::DestroyFeature( poFeature );
    }
    poDS.close();
	f = fbase + ".dbf";
	filename += ".vat.dbf";
	// c++17 has file_copy
    std::ifstream  src(f.c_str(), std::ios::binary);
    std::ofstream  dst(filename.c_str(),  std::ios::binary);
    dst << src.rdbuf();

	filename.erase(filename.length()-3);
	filename += "cpg";
	std::ofstream cpg;
	cpg.open (filename.c_str());
	cpg << "UTF-8";
	cpg.close();

	return true;
}


bool SpatVector::delete_layers(std::string filename, std::vector<std::string> layers, bool return_error) {

	if (filename.empty()) {
		setError("empty filename");
		return false;
	}
	if (!file_exists(filename)) {
		setError("file does not exist");
		return false;
	}
	if (layers.empty()) return(true);

    GDALDatasetGuard poDS(static_cast<GDALDataset*>(GDALOpenEx(filename.c_str(), GDAL_OF_VECTOR | GDAL_OF_UPDATE,
				NULL, NULL, NULL )));

    if( !poDS ) {
        setError("Cannot open or update this dataset" );
        return false;
    }

	std::string fails;

	size_t n = poDS->GetLayerCount();
	for (int i = ((int)n - 1); i >= 0; i--) {
		size_t m = layers.size();
		if (m == 0) break;

		OGRLayer *poLayer = poDS->GetLayer(i);
		if (poLayer == NULL) continue;
		std::string lname = poLayer->GetName();
		for (size_t j=0; j<m; j++) {
			if (lname == layers[j]) {
				OGRErr err = poDS->DeleteLayer(i);
				if (err == OGRERR_UNSUPPORTED_OPERATION) {
					setError("Deleting layer not supported for this file (format / driver)");
					return(false);
				}
				if (err != OGRERR_NONE) {
					if (fails.empty()) {
						fails = layers[j];
					} else {
						fails += ", " + layers[j];
					}
				}
				layers.erase(layers.begin() + j);
				break;
			}
		}
	}
	poDS.close();
	if (!layers.empty()) {
		if (!fails.empty()) fails += ", ";
		fails += concatenate(layers, ", ");
	}
	if (!fails.empty()) {
		if (return_error) {
			setError("deleting failed for: " + fails);
		} else {
			addWarning("deleting failed for: " + fails);
		}
	}
	return true;
}

#endif

