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

#ifndef LONLATTREE_GUARD
#define LONLATTREE_GUARD

#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include "geodesic.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// A kd-tree to find the point that is nearest to a location, for longitude/latitude
// coordinates (degrees). The number of points that needs to be considered is
// approximately log(n).
//
// The points are stored as x, y, z coordinates on a sphere ("haversine" and "cosine")
// or on an ellipsoid ("geo"), so that the poles and the date line need no special
// attention. The search uses the straight-line distance (chord) between points.
//
// For a sphere, the nearest point by chord is also the nearest by great circle.
//
// For an ellipsoid that is not exactly true. But for a point at geodesic distance s,
// the chord cannot be longer than 2 * R * sin(s / (2 * R)), where R is the largest radius
// of curvature of the ellipsoid (the chord is shorter if the surface is more curved).
// Hence points with a longer chord can be ignored, and geod_inverse is only used
// for the other points; typically one or two.
//
// The nodes are in one vector: the root of the tree for the points [start, end) is at
// the middle, with the two branches on either side. The search is thread-safe.

class LonLatTree {
public:
	static constexpr size_t npos = std::numeric_limits<size_t>::max();

	// position in the tree, and the distance (m)
	struct Nearest {
		size_t pos = npos;
		double dist = std::numeric_limits<double>::infinity();
	};

	LonLatTree(const std::vector<double> &lon, const std::vector<double> &lat, const std::string &method, double a=6378137.0, double f=1/298.257223563) {
		geo = method == "geo";
		cosine = method == "cosine";
		if (geo) {
			geod_init(&g, a, f);
			const double b = a * (1 - f);
			axis = a;
			e2 = f * (2 - f);
			Rmax = std::max(a * a / b, b * b / a);
		}
		const size_t n = std::min(lon.size(), lat.size());
		nodes.reserve(n);
		for (size_t i=0; i<n; i++) {
			if (std::isnan(lon[i]) || std::isnan(lat[i])) continue;
			Node p;
			to_xyz(lon[i], lat[i], p.c);
			p.id = (uint32_t) i;
			p.split = 0;
			nodes.push_back(p);
		}
		build(0, nodes.size());
		x.reserve(nodes.size());
		y.reserve(nodes.size());
		for (const Node &p : nodes) {
			x.push_back(lon[p.id]);
			y.push_back(lat[p.id]);
		}
	}

	bool empty() const { return nodes.empty(); }

	// index in the coordinates used to create the tree
	size_t id(size_t pos) const { return nodes[pos].id; }

	void to_xyz(const double &lon, const double &lat, double *c) const {
		const double sy = sin(lat * D2R);
		const double cy = cos(lat * D2R);
		// radius of curvature in the prime vertical
		const double N = geo ? axis / sqrt(1 - e2 * sy * sy) : 1;
		c[0] = N * cy * cos(lon * D2R);
		c[1] = N * cy * sin(lon * D2R);
		c[2] = N * (1 - e2) * sy;
	}

	double distance(const double &lon, const double &lat, const size_t &pos) const {
		if (geo) {
			double d, azi1, azi2;
			geod_inverse(&g, lat, lon, y[pos], x[pos], &d, &azi1, &azi2);
			return d;
		}
		const double y1 = lat * D2R;
		const double y2 = y[pos] * D2R;
		const double dx = (lon - x[pos]) * D2R;
		if (cosine) {
			double p = sin(y1) * sin(y2) + cos(y1) * cos(y2) * cos(dx);
			return acos(std::max(-1.0, std::min(1.0, p))) * R;
		}
		const double sy = sin((y1 - y2) * 0.5);
		const double sx = sin(dx * 0.5);
		double p = sy * sy + cos(y1) * cos(y2) * sx * sx;
		p = std::max(0.0, std::min(1.0, p));
		return 2 * atan2(sqrt(p), sqrt(1 - p)) * R;
	}

	// The point nearest to (lon, lat). Points further than maxdist (m) may be ignored.
	// It is much faster if there is a good guess: the position of a point that is near;
	// for example the point that was nearest to the previous location.
	Nearest nearest(const double &lon, const double &lat, const double &maxdist, const size_t &guess1=npos, const size_t &guess2=npos) const {
		Search s;
		s.lon = lon;
		s.lat = lat;
		to_xyz(lon, lat, s.c);
		s.bound = max_chord2(maxdist);
		if (guess1 != npos) test(guess1, s);
		if ((guess2 != npos) && (guess2 != guess1)) test(guess2, s);
		search(0, nodes.size(), s);
		if ((!geo) && (s.best.pos != npos)) {
			s.best.dist = distance(lon, lat, s.best.pos);
		}
		return s.best;
	}

	// If there are multiple points at the same (nearest) distance, get the one that came first
	// in the coordinates used to create the tree, such that the result does not depend on
	// the guesses.
	size_t first_nearest(const double &lon, const double &lat, const Nearest &p) const {
		if (p.pos == npos) return npos;
		Search s;
		s.lon = lon;
		s.lat = lat;
		s.ties = true;
		to_xyz(lon, lat, s.c);
		s.best = p;
		if (geo) {
			s.best.dist = p.dist * (1 + 1e-12) + 1e-7;
			s.bound = max_chord2(s.best.dist);
		} else {
			s.bound = chord2(p.pos, s.c) * (1 + 1e-12) + 1e-24;
		}
		search(0, nodes.size(), s);
		return s.best.pos;
	}


private:
	struct Node {
		double c[3];
		uint32_t id;
		uint8_t split; // dimension
	};
	struct Search {
		double lon, lat;
		double c[3];
		double bound; // squared chord
		bool ties = false;
		Nearest best;
	};

	static constexpr double D2R = 0.017453292519943295;
	static constexpr double R = 6378137.0;
	static constexpr size_t leaf = 8;

	bool geo = false;
	bool cosine = false;
	double axis = 1;
	double e2 = 0;
	double Rmax = 1;
	struct geod_geodesic g;
	std::vector<Node> nodes;
	std::vector<double> x, y;

	void build(size_t start, size_t end) {
		if ((end - start) <= leaf) return;
		// split the dimension with the largest range
		double mn[3], mx[3];
		for (size_t k=0; k<3; k++) mn[k] = mx[k] = nodes[start].c[k];
		for (size_t i=start+1; i<end; i++) {
			for (size_t k=0; k<3; k++) {
				mn[k] = std::min(mn[k], nodes[i].c[k]);
				mx[k] = std::max(mx[k], nodes[i].c[k]);
			}
		}
		uint8_t s = 0;
		for (uint8_t k=1; k<3; k++) {
			if ((mx[k] - mn[k]) > (mx[s] - mn[s])) s = k;
		}
		const size_t mid = start + (end - start) / 2;
		std::nth_element(nodes.begin()+start, nodes.begin()+mid, nodes.begin()+end,
			[s](const Node &a, const Node &b) { return a.c[s] < b.c[s]; });
		nodes[mid].split = s;
		build(start, mid);
		build(mid+1, end);
	}

	// The square of the longest possible chord for a distance (m), and a bit
	// more to allow for rounding errors
	double max_chord2(const double &d) const {
		const double radius = geo ? Rmax : R;
		const double h = d / (2 * radius);
		double chord = h < (0.5 * M_PI) ? sin(h) : 1;
		if (geo) {
			chord = chord * 2 * radius + 1e-6;
		} else {
			chord = chord * 2 + 1e-13;
		}
		return chord * chord * (1 + 1e-9);
	}

	double chord2(const size_t &i, const double *c) const {
		const double *p = nodes[i].c;
		const double d0 = p[0] - c[0];
		const double d1 = p[1] - c[1];
		const double d2 = p[2] - c[2];
		return d0 * d0 + d1 * d1 + d2 * d2;
	}

	void test(const size_t &i, Search &s) const {
		const double d = chord2(i, s.c);
		if (d > s.bound) return;
		if (s.ties) {
			if (nodes[i].id >= nodes[s.best.pos].id) return;
			if (geo && (distance(s.lon, s.lat, i) > s.best.dist)) return;
			s.best.pos = i;
		} else if (geo) {
			if (i == s.best.pos) return;
			const double dd = distance(s.lon, s.lat, i);
			if (dd < s.best.dist) {
				s.best.pos = i;
				s.best.dist = dd;
				s.bound = std::min(s.bound, max_chord2(dd));
			}
		} else if ((d < s.bound) || (s.best.pos == npos)) {
			s.best.pos = i;
			s.bound = d;
		}
	}

	void search(const size_t start, const size_t end, Search &s) const {
		if ((end - start) <= leaf) {
			for (size_t i=start; i<end; i++) test(i, s);
			return;
		}
		const size_t mid = start + (end - start) / 2;
		const uint8_t k = nodes[mid].split;
		const double d = s.c[k] - nodes[mid].c[k];
		// first the side that the location is in, the other side only if it is near enough
		if (d < 0) {
			search(start, mid, s);
		} else {
			search(mid+1, end, s);
		}
		if ((d * d) <= s.bound) {
			test(mid, s);
			if (d < 0) {
				search(mid+1, end, s);
			} else {
				search(start, mid, s);
			}
		}
	}
};

#endif
