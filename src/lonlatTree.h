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
#include <utility>
#include "geodesic.h"
#include "geosphere.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Search trees for (mostly) longitude/latitude coordinates (degrees)
//
// LonLatTree      to find the nearest point(s)
// LonLatSegments  to find the distance to the nearest line segment
//
// ----------------------------------------------------------------------------
// LonLatTree is a kd-tree. The number of points that needs to be considered to find the
// nearest point is approximately log(n).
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
//
// With method "planar" the coordinates are used as they are.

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
		planar = method == "planar";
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
		if (planar) {
			c[0] = lon;
			c[1] = lat;
			c[2] = 0;
			return;
		}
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
		if (planar) {
			const double dx = lon - x[pos];
			const double dy = lat - y[pos];
			return sqrt(dx * dx + dy * dy);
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
		search(s);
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
		search(s);
		return s.best.pos;
	}

	// The k nearest points, sorted by distance (and by id if there are ties). The pairs have the
	// distance and the index in the coordinates used to create the tree.
	// Points for which skip(id) is true, or that are further than maxdist, are ignored.
	template <class Skip>
	void knearest(const double &lon, const double &lat, const size_t &k, const double &maxdist, Skip skip, std::vector<std::pair<double, size_t>> &out) const {
		out.clear();
		if (std::isnan(lon) || std::isnan(lat) || (k == 0)) return;
		double c[3];
		to_xyz(lon, lat, c);
		double bound = max_chord2(maxdist);
		auto f = [&](const size_t &i) {
			if (chord2(i, c) > bound) return;
			const size_t id = nodes[i].id;
			if (skip(id)) return;
			const std::pair<double, size_t> p(distance(lon, lat, i), id);
			if (p.first > maxdist) return;
			// the first element is the one that is furthest away
			if (out.size() == k) {
				if (!(p < out.front())) return;
				std::pop_heap(out.begin(), out.end());
				out.back() = p;
			} else {
				out.push_back(p);
			}
			std::push_heap(out.begin(), out.end());
			if (out.size() == k) bound = std::min(bound, max_chord2(out.front().first));
		};
		visit(0, nodes.size(), c, bound, f);
		std::sort_heap(out.begin(), out.end());
	}

	// All points within a distance, sorted by id
	template <class Skip>
	void within(const double &lon, const double &lat, const double &maxdist, Skip skip, std::vector<std::pair<size_t, double>> &out) const {
		out.clear();
		if (std::isnan(lon) || std::isnan(lat)) return;
		double c[3];
		to_xyz(lon, lat, c);
		const double bound = max_chord2(maxdist);
		auto f = [&](const size_t &i) {
			if (chord2(i, c) > bound) return;
			const size_t id = nodes[i].id;
			if (skip(id)) return;
			const double d = distance(lon, lat, i);
			if (d <= maxdist) out.push_back(std::make_pair(id, d));
		};
		visit(0, nodes.size(), c, bound, f);
		std::sort(out.begin(), out.end());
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
	bool planar = false;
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
	double max_chord2(double d) const {
		if (planar) return d * d * (1 + 1e-9);
		// "cosine" distances are not precise if they are small
		if (cosine) d += 0.2;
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

	void search(Search &s) const {
		auto f = [&](const size_t &i) { test(i, s); };
		visit(0, nodes.size(), s.c, s.bound, f);
	}

	// call f for all nodes that may be within the (squared) distance "bound" of c. f can lower the bound
	template <class F>
	void visit(const size_t start, const size_t end, const double *c, const double &bound, F &f) const {
		if ((end - start) <= leaf) {
			for (size_t i=start; i<end; i++) f(i);
			return;
		}
		const size_t mid = start + (end - start) / 2;
		const uint8_t k = nodes[mid].split;
		const double d = c[k] - nodes[mid].c[k];
		// first the side that the location is in, the other side only if it is near enough
		if (d < 0) {
			visit(start, mid, c, bound, f);
		} else {
			visit(mid+1, end, c, bound, f);
		}
		if ((d * d) <= bound) {
			f(mid);
			if (d < 0) {
				visit(mid+1, end, c, bound, f);
			} else {
				visit(start, mid, c, bound, f);
			}
		}
	}
};


// ----------------------------------------------------------------------------
// A tree of the segments of lines or polygons, to find the distance to the nearest one.
//
// The segments are great circle arcs on a sphere with radius 1. Each node of the tree has a
// box (x, y, z) around its segments, and the straight-line distance to that box is used to
// ignore segments that are further away than the nearest one so far.
//
// "geo" distances are computed with dist2segment_geo_ell. These can be smaller than
// the distance on a sphere with the ellipsoid's semi-major axis "a" as radius,
// but not smaller than (1 - e2) times that distance.

class LonLatSegments {
public:
	static constexpr size_t npos = std::numeric_limits<size_t>::max();

	LonLatSegments(const std::string &method="haversine", double a=6378137.0, double f=1/298.257223563) {
		geo = method == "geo";
		if (geo) {
			radius = a;
			scale = 1 - f * (2 - f);
			geod_init(&g, a, f);
		}
	}

	// add the segments between consecutive nodes
	void add(const std::vector<double> &lon, const std::vector<double> &lat) {
		for (size_t i=1; i<lon.size(); i++) {
			if (std::isnan(lon[i-1]) || std::isnan(lat[i-1]) || std::isnan(lon[i]) || std::isnan(lat[i])) continue;
			Segment s;
			s.x1 = lon[i-1];
			s.y1 = lat[i-1];
			s.x2 = lon[i];
			s.y2 = lat[i];
			to_xyz(s.x1, s.y1, s.a);
			to_xyz(s.x2, s.y2, s.b);
			cross(s.a, s.b, s.n);
			const double len = sqrt(dot(s.n, s.n));
			// no direction if the nodes are the same (or opposite)
			s.arc = len > 1e-15;
			for (size_t k=0; k<3; k++) s.n[k] = s.arc ? s.n[k] / len : 0;
			segs.push_back(s);
		}
	}

	// to be called after adding all segments
	void build() {
		nodes.clear();
		if (!segs.empty()) {
			nodes.reserve(segs.size());
			build(0, segs.size());
		}
	}

	bool empty() const { return segs.empty(); }

	// The distance (m) to the nearest segment, or infinite if there is none within maxdist.
	// "guess" is the position of a segment that may be near (or npos). It is set to the nearest segment.
	double distance(const double &lon, const double &lat, const double &maxdist, size_t &guess) const {
		Search s;
		s.lon = lon;
		s.lat = lat;
		to_xyz(lon, lat, s.p);
		s.dist = maxdist;
		s.bound = max_chord2(maxdist);
		if (guess < segs.size()) test(guess, s);
		if (!nodes.empty()) search(0, s);
		if (s.best == npos) return std::numeric_limits<double>::infinity();
		guess = s.best;
		if (!geo) {
			s.dist = 2 * asin(std::min(1.0, sqrt(s.bound) / 2)) * radius;
			if (s.dist > maxdist) return std::numeric_limits<double>::infinity();
		}
		return s.dist;
	}

	// a distance (m) that is not larger than the distance between any two segments of x and this
	double min_distance(const LonLatSegments &x) const {
		if (nodes.empty() || x.nodes.empty()) return std::numeric_limits<double>::infinity();
		double d2 = 0;
		for (size_t k=0; k<3; k++) {
			const double d = std::max(nodes[0].mn[k] - x.nodes[0].mx[k], x.nodes[0].mn[k] - nodes[0].mx[k]);
			if (d > 0) d2 += d * d;
		}
		return std::max(0.0, 2 * asin(std::min(1.0, sqrt(d2) / 2)) * radius * scale - 0.01);
	}

private:
	struct Segment {
		double x1, y1, x2, y2; // degrees
		double a[3], b[3], n[3];  // end nodes, and normal
		bool arc;
	};
	struct Node {
		double mn[3], mx[3];
		size_t start, end;
		size_t right;  // the left branch is the next node; zero for a leaf
	};
	struct Search {
		double lon, lat;
		double p[3];
		double dist;
		double bound;
		size_t best = npos;
	};

	static constexpr double D2R = 0.017453292519943295;
	static constexpr size_t leaf = 4;
	bool geo = false;
	double radius = 6378137.0;
	double scale = 1;
	struct geod_geodesic g;
	std::vector<Segment> segs;
	std::vector<Node> nodes;

	static double dot(const double *a, const double *b) {
		return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
	}
	static void cross(const double *a, const double *b, double *n) {
		n[0] = a[1]*b[2] - a[2]*b[1];
		n[1] = a[2]*b[0] - a[0]*b[2];
		n[2] = a[0]*b[1] - a[1]*b[0];
	}
	static double chord2(const double *a, const double *b) {
		const double d0 = a[0] - b[0];
		const double d1 = a[1] - b[1];
		const double d2 = a[2] - b[2];
		return d0*d0 + d1*d1 + d2*d2;
	}
	static void to_xyz(const double &lon, const double &lat, double *c) {
		const double cy = cos(lat * D2R);
		c[0] = cy * cos(lon * D2R);
		c[1] = cy * sin(lon * D2R);
		c[2] = sin(lat * D2R);
	}

	// squared longest possible straight-line distance, on a sphere with radius 1, for a distance (m)
	double max_chord2(const double &d) const {
		const double h = d / (2 * radius * scale);
		const double chord = (h < (0.5 * M_PI) ? 2 * sin(h) : 2) + 1e-10;
		return chord * chord;
	}

	// squared straight-line distance to the nearest point on a segment
	static double chord2(const double *p, const Segment &s) {
		if (s.arc) {
			double t[3];
			cross(s.n, s.a, t);
			if (dot(t, p) >= 0) {
				cross(s.b, s.n, t);
				if (dot(t, p) >= 0) {
					const double d = dot(s.n, p);
					const double d2 = std::min(1.0, d * d);
					return 2 * d2 / (1 + sqrt(1 - d2));
				}
			}
		}
		return std::min(chord2(p, s.a), chord2(p, s.b));
	}

	size_t build(const size_t start, const size_t end) {
		const size_t id = nodes.size();
		nodes.push_back(Node());
		Node nd;
		for (size_t k=0; k<3; k++) {
			nd.mn[k] = 2;
			nd.mx[k] = -2;
		}
		double cmn[3] = {2, 2, 2};
		double cmx[3] = {-2, -2, -2};
		for (size_t i=start; i<end; i++) {
			const Segment &s = segs[i];
			// the arc is at most this far from the straight line between the nodes
			const double bulge = 1 - sqrt(std::max(0.0, 1 - chord2(s.a, s.b) / 4)) + 1e-15;
			for (size_t k=0; k<3; k++) {
				nd.mn[k] = std::min(nd.mn[k], std::min(s.a[k], s.b[k]) - bulge);
				nd.mx[k] = std::max(nd.mx[k], std::max(s.a[k], s.b[k]) + bulge);
				cmn[k] = std::min(cmn[k], s.a[k] + s.b[k]);
				cmx[k] = std::max(cmx[k], s.a[k] + s.b[k]);
			}
		}
		nd.start = start;
		nd.end = end;
		nd.right = 0;
		if ((end - start) > leaf) {
			size_t k = 0;
			for (size_t i=1; i<3; i++) {
				if ((cmx[i] - cmn[i]) > (cmx[k] - cmn[k])) k = i;
			}
			const size_t mid = start + (end - start) / 2;
			std::nth_element(segs.begin()+start, segs.begin()+mid, segs.begin()+end,
				[k](const Segment &a, const Segment &b) { return (a.a[k] + a.b[k]) < (b.a[k] + b.b[k]); });
			build(start, mid);
			nd.right = build(mid, end);
		}
		nodes[id] = nd;
		return id;
	}

	static double box_chord2(const Node &nd, const double *p) {
		double d2 = 0;
		for (size_t k=0; k<3; k++) {
			const double d = std::max(nd.mn[k] - p[k], p[k] - nd.mx[k]);
			if (d > 0) d2 += d * d;
		}
		return d2;
	}

	void test(const size_t &i, Search &s) const {
		const Segment &sg = segs[i];
		const double c = chord2(s.p, sg);
		if (c > s.bound) return;
		if (geo) {
			if (i == s.best) return;
			double d = dist2segment_geo_ell(s.lon, s.lat, sg.x1, sg.y1, sg.x2, sg.y2, radius, g);
			if (std::isnan(d)) {
				double d2, azi1, azi2;
				geod_inverse(&g, s.lat, s.lon, sg.y1, sg.x1, &d, &azi1, &azi2);
				geod_inverse(&g, s.lat, s.lon, sg.y2, sg.x2, &d2, &azi1, &azi2);
				d = std::min(d, d2);
			}
			if ((d < s.dist) || ((s.best == npos) && (d <= s.dist))) {
				s.best = i;
				s.dist = d;
				s.bound = std::min(s.bound, max_chord2(d));
			}
		} else if ((c < s.bound) || (s.best == npos)) {
			s.best = i;
			s.bound = c;
		}
	}

	void search(const size_t &node, Search &s) const {
		const Node &nd = nodes[node];
		if (nd.right == 0) {
			for (size_t i=nd.start; i<nd.end; i++) test(i, s);
			return;
		}
		// first the nearest branch
		size_t n1 = node + 1;
		size_t n2 = nd.right;
		double d1 = box_chord2(nodes[n1], s.p);
		double d2 = box_chord2(nodes[n2], s.p);
		if (d2 < d1) {
			std::swap(n1, n2);
			std::swap(d1, d2);
		}
		if (d1 <= s.bound) search(n1, s);
		if (d2 <= s.bound) search(n2, s);
	}
};

#endif
