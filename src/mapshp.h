// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
// From mapshp, a C++ port of mapshaper (https://github.com/mbloch/mapshaper/), Copyright Matthew
// Bloch. Adapted for terra.

#ifndef MAPSHP_GUARD
#define MAPSHP_GUARD

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace mapshp {

// --- trig ------------------------------------------------------------------------

// mapshp has its own versions of these functions, to get the same last digit as JavaScript.
// terra uses the standard library.

namespace trig {
using std::acos;
using std::atan2;
using std::cos;
using std::log2;
using std::pow;
using std::sin;
}  // namespace trig

// --- geom ------------------------------------------------------------------------

namespace geom {

constexpr double kWgs84Radius = 6378137.0;
constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;

inline double distanceSq(double ax, double ay, double bx, double by) {
  const double dx = ax - bx;
  const double dy = ay - by;
  return dx * dx + dy * dy;
}

inline double distance2D(double ax, double ay, double bx, double by) {
  return std::sqrt(distanceSq(ax, ay, bx, by));
}

inline double distanceSq3D(double ax, double ay, double az, double bx, double by, double bz) {
  const double dx = ax - bx;
  const double dy = ay - by;
  const double dz = az - bz;
  return dx * dx + dy * dy + dz * dz;
}

inline double distance3D(double ax, double ay, double az, double bx, double by, double bz) {
  return std::sqrt(distanceSq3D(ax, ay, az, bx, by, bz));
}

inline double triangleArea(double ax, double ay, double bx, double by, double cx, double cy) {
  return std::abs(((ay - cy) * (bx - cx) + (by - cy) * (cx - ax)) / 2.0);
}

inline double cosine(double ax, double ay, double bx, double by, double cx, double cy) {
  const double den = distance2D(ax, ay, bx, by) * distance2D(bx, by, cx, cy);
  if (!(den > 0)) return 0;
  double cos = ((ax - bx) * (cx - bx) + (ay - by) * (cy - by)) / den;
  if (cos > 1) cos = 1;
  else if (cos < -1) cos = -1;
  return cos;
}

inline double cosine3D(double ax, double ay, double az, double bx, double by, double bz,
                       double cx, double cy, double cz) {
  const double den = distance3D(ax, ay, az, bx, by, bz) * distance3D(bx, by, bz, cx, cy, cz);
  if (!(den > 0)) return 0;
  double cos = ((ax - bx) * (cx - bx) + (ay - by) * (cy - by) + (az - bz) * (cz - bz)) / den;
  if (cos > 1) cos = 1;
  else if (cos < -1) cos = -1;
  return cos;
}

inline double detSq(double ax, double ay, double bx, double by, double cx, double cy) {
  const double det = ax * by - ax * cy + bx * cy - bx * ay + cx * ay - cx * by;
  return det * det;
}

inline double triangleArea3D(double ax, double ay, double az, double bx, double by, double bz,
                             double cx, double cy, double cz) {
  return 0.5 * std::sqrt(detSq(ax, ay, bx, by, cx, cy) + detSq(ax, az, bx, bz, cx, cz) +
                          detSq(ay, az, by, bz, cy, cz));
}

// Squared distance from P to segment AC, given squared lengths AB, BC, and AC
// where B is the query point. Ported from mapshaper's apexDistSq.
inline double apexDistSq(double ab2, double bc2, double ac2) {
  double dist2;
  if (ac2 == 0) {
    dist2 = ab2;
  } else if (ab2 >= bc2 + ac2) {
    dist2 = bc2;
  } else if (bc2 >= ab2 + ac2) {
    dist2 = ab2;
  } else {
    const double dval = ab2 + ac2 - bc2;
    dist2 = ab2 - dval * dval / ac2 * 0.25;
  }
  if (dist2 < 0) dist2 = 0;
  return dist2;
}

// Point (ax, ay), segment (bx, by)-(cx, cy). Matches mapshaper's argument order.
inline double pointSegDistSq(double ax, double ay, double bx, double by, double cx, double cy) {
  const double ab2 = distanceSq(ax, ay, bx, by);
  const double ac2 = distanceSq(ax, ay, cx, cy);
  const double bc2 = distanceSq(bx, by, cx, cy);
  return apexDistSq(ab2, ac2, bc2);
}

inline double pointSegDistSq3D(double ax, double ay, double az, double bx, double by, double bz,
                               double cx, double cy, double cz) {
  const double ab2 = distanceSq3D(ax, ay, az, bx, by, bz);
  const double ac2 = distanceSq3D(ax, ay, az, cx, cy, cz);
  const double bc2 = distanceSq3D(bx, by, bz, cx, cy, cz);
  return apexDistSq(ab2, ac2, bc2);
}

inline double pointSegDistance(double px, double py, double ax, double ay, double bx, double by) {
  return std::sqrt(pointSegDistSq(px, py, ax, ay, bx, by));
}

struct Xyz {
  double x, y, z;
};

inline Xyz lngLatToXyz(double lng, double lat) {
  const double lon = lng * kDegToRad;
  const double phi = lat * kDegToRad;
  const double cosLat = trig::cos(phi);
  return {trig::cos(lon) * cosLat * kWgs84Radius, trig::sin(lon) * cosLat * kWgs84Radius,
          trig::sin(phi) * kWgs84Radius};
}

inline double degreesToMeters(double deg) { return deg * kDegToRad * kWgs84Radius; }

// Hash an x,y pair the way mapshaper's topology builder does (little-endian bit mix).
inline std::uint32_t hashXy(double x, double y, std::uint32_t limit) {
  double coords[2] = {x, y};
  std::uint32_t words[4];
  static_assert(sizeof(double) == 8, "double must be 8 bytes");
  const auto* bytes = reinterpret_cast<const unsigned char*>(coords);
  for (int i = 0; i < 4; i++) {
    std::uint32_t w = 0;
    for (int b = 0; b < 4; b++) w |= static_cast<std::uint32_t>(bytes[i * 4 + b]) << (8 * b);
    words[i] = w;
  }
  std::uint32_t h = words[0] ^ words[1];
  h = (h << 5) ^ (h >> 7) ^ words[2] ^ words[3];
  return (h & 0x7fffffffu) % limit;
}

inline int orient(double ax, double ay, double bx, double by, double cx, double cy) {
  const double v = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
  if (v > 0) return 1;
  if (v < 0) return -1;
  return 0;
}

// True when the open segments cross. Touching at an endpoint is not a hit.
inline bool properIntersection(double ax, double ay, double bx, double by, double cx, double cy,
                               double dx, double dy) {
  const int o1 = orient(ax, ay, bx, by, cx, cy);
  const int o2 = orient(ax, ay, bx, by, dx, dy);
  const int o3 = orient(cx, cy, dx, dy, ax, ay);
  const int o4 = orient(cx, cy, dx, dy, bx, by);
  return o1 * o2 < 0 && o3 * o4 < 0;
}

inline double roundToPrecision(double value, double precision) {
  if (!(precision > 0)) return value;
  // Multiplying by the inverse, such as 100 for 0.01, gives the closest number to the decimal
  // value. Halves are rounded up, also below zero.
  double inverse = 1 / precision;
  if (inverse > 1) inverse = std::round(inverse);
  const double scaled = value * inverse;
  const double low = std::floor(scaled);
  return (scaled - low >= 0.5 ? low + 1 : low) / inverse;
}

}  // namespace geom

// --- arcs ------------------------------------------------------------------------

inline std::int32_t absArcId(std::int32_t id) { return id < 0 ? ~id : id; }

struct Bounds {
  double xmin = 0;
  double ymin = 0;
  double xmax = 0;
  double ymax = 0;
  bool empty = true;

  void add(double x, double y);
  void add(const Bounds& other);
  double width() const;
  double height() const;
  double area() const;
  bool contains(const Bounds& inner) const;
};

// Concatenated arc table. Shapes refer to arcs by id.
// A negative id means the arc is used in reverse: -(id + 1), which is ~id.
class ArcCollection {
 public:
  std::int32_t size() const { return static_cast<std::int32_t>(nn_.size()); }
  std::int32_t pointCount() const { return static_cast<std::int32_t>(xx_.size()); }
  bool empty() const { return nn_.empty(); }

  const std::vector<double>& xx() const { return xx_; }
  const std::vector<double>& yy() const { return yy_; }
  std::vector<double>& xx() { return xx_; }
  std::vector<double>& yy() { return yy_; }
  const std::vector<double>& zz() const { return zz_; }
  std::vector<double>& zz() { return zz_; }
  const std::vector<std::int32_t>& nn() const { return nn_; }
  const std::vector<std::int32_t>& ii() const { return ii_; }

  std::int32_t appendPath(const std::vector<double>& xs, const std::vector<double>& ys);
  void updateVertexData(std::vector<std::int32_t> nn, std::vector<double> xx, std::vector<double> yy,
                        std::vector<double> zz);

  void setThresholds(std::vector<double> zz);
  double retainedInterval() const { return zlimit_; }
  void setRetainedInterval(double z) { zlimit_ = z; }
  void setRetainedPct(double pct);

  Bounds bounds() const;
  // True when coordinates are not longitude/latitude. In terra this is set from the CRS, and not
  // guessed from the coordinates as in mapshp.
  bool isPlanar() const { return planar_; }
  void setPlanar(bool planar) { planar_ = planar; }

  std::int32_t arcStart(std::int32_t arcId) const;
  bool retained(std::int32_t pointIndex) const;
  std::vector<std::int32_t> retainedIndices(std::int32_t arcId) const;
  std::vector<double> removableThresholds() const;

  void dedupCoords();
  // Bake the current simplification threshold into the coordinates.
  void flatten();

  void appendPoints(std::int32_t arcId, std::vector<double>& xs, std::vector<double>& ys, bool skipFirst,
                    bool filter) const;

 private:
  void rebuildStarts();

  std::vector<double> xx_;
  std::vector<double> yy_;
  std::vector<double> zz_;
  std::vector<std::int32_t> nn_;
  std::vector<std::int32_t> ii_;
  double zlimit_ = 0;
  bool planar_ = true;
};

// --- dataset ---------------------------------------------------------------------

enum class GeometryType { Polygon, Polyline, Point };

struct Part {
  std::vector<std::int32_t> arcs;
};

// One feature. Polygon rings (and polyline parts) live in `parts`.
// As in mapshaper, the first ring of a polygon is clockwise and its holes are
// counterclockwise. readGeoJson turns rings around if needed.
// For a MultiPolygon, `groupStarts` indexes the first ring of each polygon.
// A single Polygon has groupStarts == {0} when it has any rings.
struct Shape {
  std::vector<Part> parts;
  std::vector<int> groupStarts;
  bool multi = false;
  std::vector<std::pair<double, double>> points;
};

struct Properties {
  std::vector<std::pair<std::string, std::string>> entries;
};

struct Layer {
  std::string name;
  GeometryType type = GeometryType::Polygon;
  std::vector<Shape> shapes;
  std::vector<Properties> properties;
};

struct Dataset {
  ArcCollection arcs;
  std::vector<Layer> layers;
};

// --- topology --------------------------------------------------------------------

// Rebuild the arc table so identical boundaries are stored once.
// Shape arc ids are rewritten in place. Negative ids traverse an arc backwards.
// Arcs that no layer uses are dropped.
void buildTopology(Dataset& dataset);

void dropUnusedArcs(Dataset& dataset);

// Join arcs where they meet end to end and no other arc or end of a line does. The first arc
// of a ring still starts at a node. Arcs that no layer uses are dropped.
void joinArcs(Dataset& dataset);

// --- snap ------------------------------------------------------------------------

struct SnapOptions {
  bool hasInterval = false;
  double interval = 0;
  // interval is meters and must be converted when the coordinates are degrees.
  bool intervalMetric = false;
  bool endpointsOnly = false;
  bool hasPrecision = false;
  double precision = 0;
  bool fixGeometry = false;
};

struct SnapResult {
  int snapped = 0;
  double interval = 0;
  int intersectionsRemoved = 0;
  int intersectionsRemaining = 0;
  bool originalIntersections = false;
};

// Default interval is mapshaper's high-precision snap: ceil2(max |coord|) / 2^51.
double highPrecisionSnapInterval(const Bounds& bounds);

// Move vertices that are within distance of each other onto one location. Returns the
// number moved. Topology is not rebuilt.
int snapVertices(ArcCollection& arcs, double distance);

SnapResult snapDataset(Dataset& dataset, const SnapOptions& options);

// --- planar ----------------------------------------------------------------------

// Sign of the turn a -> b -> c: 1 for left, -1 for right, 0 for collinear.
// The sign is exact for any finite coordinates that do not overflow.
int orientExact(double ax, double ay, double bx, double by, double cx, double cy);

// One segment between two consecutive vertices of an arc.
struct SegmentRef {
  std::int32_t i0 = 0;
  std::int32_t i1 = 0;
};

// Call visit(a, b) once for each pair of segments whose bounding boxes come within
// `pad` of each other. a and b index `segments`. Stops when visit returns false.
void forEachSegmentPair(const std::vector<double>& xx, const std::vector<double>& yy,
                        const std::vector<SegmentRef>& segments, double pad,
                        const std::function<bool(int, int)>& visit);

// Points where two segments cross or touch, as x, y pairs in `out` (room for four pairs).
// A vertex that lies within eps of the other segment counts as a touch. Two segments that
// meet at their ends do not intersect. An eps of zero or less uses mapshaper's
// high-precision interval for the eight coordinates. Returns the number of points.
int segmentIntersection(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy,
                        double eps, double* out);

// Snap vertices within snapDistance, add a vertex wherever segments cross or touch,
// and rebuild topology, repeating until nothing is left to cut. After this, arcs meet
// only at their endpoints. A distance of zero or less uses 1.5 times mapshaper's
// high-precision interval. With snap false, vertices stay where they are and only one
// pass is made. Returns the number of vertices added.
int cutPaths(Dataset& dataset, double snapDistance = 0, bool snap = true);

// The faces that a set of arcs divides the plane into. Arcs must meet only at their
// endpoints (see cutPaths). Half-edge 2k runs along an arc and 2k+1 runs against it,
// so h ^ 1 is the other side of h. A half-edge belongs to the face on its left.
class PlanarGraph {
 public:
  // use[arc] selects the arcs to include.
  PlanarGraph(const ArcCollection& arcs, const std::vector<char>& use);

  static constexpr int kOutside = 0;

  int faceCount() const { return static_cast<int>(faces_.size()); }
  // Half-edges around a face. The first cycle is the outer ring, and any others
  // are the edges of whatever sits inside it. kOutside has no outer ring.
  const std::vector<std::vector<int>>& faceCycles(int face) const { return faces_[static_cast<std::size_t>(face)]; }
  int faceOf(int half) const { return halfFace_[static_cast<std::size_t>(half)]; }
  // Arc id of a half-edge. ~id means the arc is used in reverse.
  std::int32_t arcOf(int half) const { return halfArc_[static_cast<std::size_t>(half)]; }

  // For each face, the ascending indexes of the shapes that cover it. A shape covers the
  // places where its rings have a winding number above zero, so a loop that is wound against
  // its polygon is empty, and a part that goes around twice is not.
  std::vector<std::vector<int>> coveringShapes(const ArcCollection& arcs, const std::vector<const Shape*>& shapes) const;

  // The rings of a face: the outer ring clockwise, then the holes counterclockwise. Each
  // starts with its lowest arc id.
  std::vector<std::vector<std::int32_t>> ringsOf(int face) const;

  // The same faces, in the order that mapshaper finds them by following the rings of a shape
  // and moving inwards. It decides which ring comes first, and where each ring starts.
  std::vector<int> facesAlong(const ArcCollection& arcs, const Shape& shape, const std::vector<int>& faces) const;

  // Arcs that separate the marked faces from the rest, with the marked side on the left.
  std::vector<std::int32_t> boundaryOf(const std::vector<int>& faces, const std::vector<char>& marked) const;

 private:
  // The cycles of a face in the other direction, each starting with its lowest arc id.
  std::vector<std::vector<int>> clockwiseCycles(int face) const;

  std::vector<std::int32_t> halfArc_;
  std::vector<int> halfFace_;
  std::vector<std::vector<std::vector<int>>> faces_;
  std::int32_t arcTotal_ = 0;
};

// Arcs used by the shapes of a layer, as a filter for PlanarGraph.
void markLayerArcs(const Layer& layer, std::vector<char>& use);

// Link directed arcs into polygons. The interior is on the left of every arc. Each
// polygon is a counterclockwise shell followed by its clockwise holes. A ring starts with the
// first of its arcs in the list.
std::vector<std::vector<std::vector<std::int32_t>>> linkPolygons(const ArcCollection& arcs,
                                                                 const std::vector<std::int32_t>& directed);

// The same rings as a shape, with shells clockwise and holes counterclockwise.
Shape polygonShape(const std::vector<std::vector<std::vector<std::int32_t>>>& polygons);

// A shape made of clockwise shells and counterclockwise holes in any order.
Shape shapeFromRings(const ArcCollection& arcs, const std::vector<std::vector<std::int32_t>>& rings);

// --- gaps ------------------------------------------------------------------------

// Measurements used to tell gaps from holes. As in mapshaper, lengths and areas are in
// meters if the coordinates are longitude and latitude, and in map units otherwise.

double arcPathLength(const ArcCollection& arcs, const std::vector<std::int32_t>& ids, bool geographic);
// Positive if the path is counterclockwise.
double arcPathArea(const ArcCollection& arcs, const std::vector<std::int32_t>& ids, bool geographic);
// Widths of gaps that -clean fills by default, and the area this is based on.
double defaultSliverArea(const Layer& layer, const ArcCollection& arcs);
double defaultGapWidth(const Layer& layer, const ArcCollection& arcs);

// Which gaps to fill: those narrower than `width`, or if that is zero, those with an area
// below `area`, where sliverControl (0-1) gives less weight to the area of thin gaps.
struct GapTest {
  double width = 0;
  double area = 0;
  double sliverControl = 0;
  bool geographic = false;  // coordinates are longitude and latitude

  bool active() const { return width > 0 || area > 0; }
  bool accepts(const ArcCollection& arcs, const std::vector<std::int32_t>& ring) const;
};

// Arcs of the outer ring of a face, without the ends of lines that stick into it.
std::vector<std::int32_t> faceRing(const PlanarGraph& graph, int face);

// Merge boundaries that were meant to be the same line and differ only by rounding.
// Returns the number of boundaries that were merged.
int collapseDuplicateBoundaries(Dataset& dataset, int layer);

// Close the mouths of cracks that open to the outside, so they become enclosed gaps.
// Arcs must meet only at their endpoints. Run cutPaths afterwards if this returns more
// than zero, the number of mouths that were closed.
int pinchOuterGaps(Dataset& dataset, int layer, double width);

// Divide the gaps that border three or more polygons along the lines midway between
// their neighbors. owner[face] is the polygon that has a face, or -1. The lines are
// added to the dataset and cut. Returns a flag for each arc of the dataset that is part of
// a dividing line, or an empty list if there was nothing to divide.
std::vector<char> partitionGaps(Dataset& dataset, int layer, const PlanarGraph& graph, const std::vector<int>& owner,
                                const GapTest& test, double snapDistance);

// --- clean -----------------------------------------------------------------------

struct CleanOptions {
  enum class OverlapRule { MaxArea, MinArea, MinId, MaxId };

  bool hasSnapInterval = false;
  double snapInterval = 0;
  bool snapIntervalMetric = false;
  bool hasGapWidth = false;
  double gapWidth = 0;
  bool gapWidthMetric = false;
  // Legacy area test, used only when gap-width= is omitted.
  bool hasGapFillArea = false;
  double gapFillArea = 0;
  bool gapFillAreaMetric = false;
  bool hasSliverControl = false;
  double sliverControl = 0;
  bool closeOuterGaps = false;
  bool allowOverlaps = false;
  bool allowEmpty = false;
  // Merge boundaries that differ only by rounding. -dissolve does not do this,
  // or join arcs.
  bool mergeDuplicateBoundaries = true;
  // Join arcs at nodes that are no longer needed (see joinArcs).
  bool joinArcs = true;
  // Leave line and point layers as they are, except for vertices added where lines cross.
  bool polygonsOnly = false;
  OverlapRule overlapRule = OverlapRule::MaxArea;
  // Empty target cleans every layer. + keeps the originals and appends the result.
  std::string target;
  bool keepOriginal = false;
};

struct CleanResult {
  int gapsFilled = 0;
  int overlapsAssigned = 0;
  double snapInterval = 0;
  double gapWidth = 0;
};

// Snap near-duplicate vertices, split crossings, remove polygon overlaps,
// and fill enclosed gaps thinner than gap-width. Gaps that touch three or
// more polygons are divided between them. close-outer-gaps also closes
// cracks that open onto the outside of the mosaic.
CleanResult cleanDataset(Dataset& dataset, const CleanOptions& options);

// Layers whose name matches target. An empty target matches every layer.
std::vector<int> matchingLayerIndexes(const Dataset& dataset, const std::string& target);
Dataset copyLayers(const Dataset& source, const std::vector<int>& indexes);
// Replace `replaced` with the layers of `processed`, in order. keepOriginal
// leaves the input layers in place and appends the processed ones.
void spliceLayers(Dataset& dataset, const std::vector<int>& replaced, Dataset processed, bool keepOriginal);

// --- simplify --------------------------------------------------------------------

struct SimplifyOptions {
  enum class Method { WeightedVisvalingam, Visvalingam, DouglasPeucker };

  Method method = Method::WeightedVisvalingam;
  double weighting = 0.7;
  bool planar = false;
  bool keepShapes = false;
  bool repair = true;
  bool hasPercentage = false;
  double percentage = 1;
  bool hasInterval = false;
  double interval = 0;
};

struct SimplifyResult {
  double interval = 0;
  int repaired = 0;
  // Crossings that were there before simplification.
  int unfixable = 0;
  // Lines doubled back on themselves, and rings on the wrong side of a boundary.
  int spikes = 0;
  int rings = 0;
};

SimplifyResult simplifyDataset(Dataset& dataset, const SimplifyOptions& options);

}  // namespace mapshp

#endif
