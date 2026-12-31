// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
// From mapshp, a C++ port of mapshaper (https://github.com/mbloch/mapshaper/), Copyright Matthew
// Bloch. Adapted for terra.

#include "mapshp.h"

#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace mapshp {

// --- arcs ------------------------------------------------------------------------

void Bounds::add(double x, double y) {
  if (empty) {
    xmin = xmax = x;
    ymin = ymax = y;
    empty = false;
    return;
  }
  xmin = std::min(xmin, x);
  ymin = std::min(ymin, y);
  xmax = std::max(xmax, x);
  ymax = std::max(ymax, y);
}

void Bounds::add(const Bounds& other) {
  if (other.empty) return;
  if (empty) {
    *this = other;
    return;
  }
  xmin = std::min(xmin, other.xmin);
  ymin = std::min(ymin, other.ymin);
  xmax = std::max(xmax, other.xmax);
  ymax = std::max(ymax, other.ymax);
}

double Bounds::width() const { return empty ? 0 : xmax - xmin; }
double Bounds::height() const { return empty ? 0 : ymax - ymin; }
double Bounds::area() const { return width() * height(); }

bool Bounds::contains(const Bounds& inner) const {
  if (inner.empty) return true;
  if (empty) return false;
  return xmin <= inner.xmin && xmax >= inner.xmax && ymin <= inner.ymin && ymax >= inner.ymax;
}

void ArcCollection::rebuildStarts() {
  ii_.resize(nn_.size());
  std::int32_t cursor = 0;
  for (std::size_t i = 0; i < nn_.size(); i++) {
    ii_[i] = cursor;
    cursor += nn_[i];
  }
}

std::int32_t ArcCollection::appendPath(const std::vector<double>& xs, const std::vector<double>& ys) {
  if (xs.size() != ys.size()) throw std::runtime_error("Arc x/y length mismatch");
  if (xs.size() > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
    throw std::runtime_error("Path is too long");
  }
  const auto id = static_cast<std::int32_t>(nn_.size());
  nn_.push_back(static_cast<std::int32_t>(xs.size()));
  ii_.push_back(static_cast<std::int32_t>(xx_.size()));
  xx_.insert(xx_.end(), xs.begin(), xs.end());
  yy_.insert(yy_.end(), ys.begin(), ys.end());
  zz_.clear();
  zlimit_ = 0;
  return id;
}

void ArcCollection::updateVertexData(std::vector<std::int32_t> nn, std::vector<double> xx,
                                     std::vector<double> yy, std::vector<double> zz) {
  if (xx.size() != yy.size()) throw std::runtime_error("Arc x/y length mismatch");
  if (!zz.empty() && zz.size() != xx.size()) throw std::runtime_error("Arc threshold length mismatch");
  std::int32_t sum = 0;
  for (std::int32_t n : nn) {
    if (n < 0) throw std::runtime_error("Negative arc length");
    sum += n;
  }
  if (static_cast<std::size_t>(sum) != xx.size()) throw std::runtime_error("Arc lengths do not match coordinates");
  nn_ = std::move(nn);
  xx_ = std::move(xx);
  yy_ = std::move(yy);
  zz_ = std::move(zz);
  if (zz_.empty()) zlimit_ = 0;
  rebuildStarts();
}

void ArcCollection::setThresholds(std::vector<double> zz) {
  if (zz.size() != xx_.size()) throw std::runtime_error("Threshold array length mismatch");
  zz_ = std::move(zz);
  zlimit_ = 0;
}

bool ArcCollection::retained(std::int32_t pointIndex) const {
  if (zz_.empty()) return true;
  return zz_[static_cast<std::size_t>(pointIndex)] >= zlimit_;
}

std::int32_t ArcCollection::arcStart(std::int32_t arcId) const {
  if (arcId < 0 || arcId >= size()) throw std::runtime_error("Arc id out of range");
  return ii_[static_cast<std::size_t>(arcId)];
}

std::vector<std::int32_t> ArcCollection::retainedIndices(std::int32_t arcId) const {
  const std::int32_t start = arcStart(arcId);
  const std::int32_t len = nn_[static_cast<std::size_t>(arcId)];
  std::vector<std::int32_t> ids;
  ids.reserve(static_cast<std::size_t>(len));
  for (std::int32_t i = 0; i < len; i++) {
    const std::int32_t id = start + i;
    if (retained(id)) ids.push_back(id);
  }
  return ids;
}

std::vector<double> ArcCollection::removableThresholds() const {
  std::vector<double> values;
  if (zz_.empty()) return values;
  std::int32_t cursor = 0;
  for (std::int32_t len : nn_) {
    for (std::int32_t i = 1; i < len - 1; i++) {
      const double z = zz_[static_cast<std::size_t>(cursor + i)];
      if (std::isfinite(z)) values.push_back(z);
    }
    cursor += len;
  }
  return values;
}

void ArcCollection::setRetainedPct(double pct) {
  auto values = removableThresholds();
  std::sort(values.begin(), values.end());
  const int n = static_cast<int>(values.size());
  int rank;
  if (n == 0 || pct >= 1) {
    rank = 0;
  } else if (pct <= 0) {
    rank = n + 1;
  } else {
    rank = static_cast<int>(std::floor((1.0 - pct) * (n + 2)));
  }
  if (rank < 1) {
    zlimit_ = 0;
  } else if (rank > n) {
    zlimit_ = std::numeric_limits<double>::infinity();
  } else {
    zlimit_ = values[static_cast<std::size_t>(rank - 1)];
  }
}

Bounds ArcCollection::bounds() const {
  Bounds b;
  for (std::size_t i = 0; i < xx_.size(); i++) b.add(xx_[i], yy_[i]);
  return b;
}

void ArcCollection::dedupCoords() {
  std::vector<double> nx;
  std::vector<double> ny;
  std::vector<double> nz;
  std::vector<std::int32_t> nlen;
  const bool hasZ = !zz_.empty();
  nx.reserve(xx_.size());
  ny.reserve(yy_.size());
  std::int32_t cursor = 0;
  for (std::int32_t len : nn_) {
    std::int32_t kept = 0;
    for (std::int32_t i = 0; i < len; i++) {
      const double x = xx_[static_cast<std::size_t>(cursor + i)];
      const double y = yy_[static_cast<std::size_t>(cursor + i)];
      if (kept > 0 && x == nx.back() && y == ny.back()) continue;
      nx.push_back(x);
      ny.push_back(y);
      if (hasZ) nz.push_back(zz_[static_cast<std::size_t>(cursor + i)]);
      kept++;
    }
    // A single point is not a path, and would become a node of the paths that touch it.
    if (kept == 1) {
      nx.pop_back();
      ny.pop_back();
      if (hasZ) nz.pop_back();
      kept = 0;
    }
    nlen.push_back(kept);
    cursor += len;
  }
  xx_.swap(nx);
  yy_.swap(ny);
  zz_.swap(nz);
  nn_.swap(nlen);
  rebuildStarts();
}

void ArcCollection::flatten() {
  if (zz_.empty()) return;
  std::vector<double> nx;
  std::vector<double> ny;
  std::vector<std::int32_t> nlen;
  std::int32_t cursor = 0;
  for (std::int32_t len : nn_) {
    std::int32_t kept = 0;
    for (std::int32_t i = 0; i < len; i++) {
      const std::int32_t id = cursor + i;
      if (!retained(id)) continue;
      nx.push_back(xx_[static_cast<std::size_t>(id)]);
      ny.push_back(yy_[static_cast<std::size_t>(id)]);
      kept++;
    }
    nlen.push_back(kept);
    cursor += len;
  }
  xx_.swap(nx);
  yy_.swap(ny);
  zz_.clear();
  nn_.swap(nlen);
  zlimit_ = 0;
  rebuildStarts();
}

void ArcCollection::appendPoints(std::int32_t arcId, std::vector<double>& xs, std::vector<double>& ys,
                                 bool skipFirst, bool filter) const {
  const bool reversed = arcId < 0;
  const std::int32_t id = absArcId(arcId);
  const std::int32_t start = arcStart(id);
  const std::int32_t len = nn_[static_cast<std::size_t>(id)];
  std::vector<std::int32_t> ids;
  ids.reserve(static_cast<std::size_t>(len));
  for (std::int32_t i = 0; i < len; i++) {
    const std::int32_t point = start + i;
    if (!filter || retained(point)) ids.push_back(point);
  }
  if (reversed) std::reverse(ids.begin(), ids.end());
  std::size_t begin = 0;
  if (skipFirst && !ids.empty()) begin = 1;
  for (std::size_t i = begin; i < ids.size(); i++) {
    xs.push_back(xx_[static_cast<std::size_t>(ids[i])]);
    ys.push_back(yy_[static_cast<std::size_t>(ids[i])]);
  }
}

// --- topology --------------------------------------------------------------------

namespace {

struct BuiltArc {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
};

class ArcIndex {
 public:
  explicit ArcIndex(std::int32_t pointCount) {
    const int size = std::max(1, static_cast<int>(pointCount * 0.25 + 1));
    hashLimit_ = static_cast<std::uint32_t>(size);
    hashTable_.assign(static_cast<std::size_t>(hashLimit_), -1);
  }

  std::int32_t addArc(const std::vector<double>& xx, const std::vector<double>& yy,
                      const std::vector<double>* zz, std::int32_t start, std::int32_t end) {
    if (end < start) throw std::runtime_error("Arc index received an empty range");
    BuiltArc arc;
    const std::size_t s = static_cast<std::size_t>(start);
    const std::size_t n = static_cast<std::size_t>(end - start + 1);
    arc.x.assign(xx.begin() + static_cast<std::ptrdiff_t>(s), xx.begin() + static_cast<std::ptrdiff_t>(s + n));
    arc.y.assign(yy.begin() + static_cast<std::ptrdiff_t>(s), yy.begin() + static_cast<std::ptrdiff_t>(s + n));
    if (zz && !zz->empty()) {
      arc.z.assign(zz->begin() + static_cast<std::ptrdiff_t>(s), zz->begin() + static_cast<std::ptrdiff_t>(s + n));
      hasZ_ = true;
    }
    const std::int32_t arcId = static_cast<std::int32_t>(arcs_.size());
    const std::uint32_t key = geom::hashXy(arc.x.back(), arc.y.back(), hashLimit_);
    chainIds_.push_back(hashTable_[key]);
    hashTable_[key] = arcId;
    arcs_.push_back(std::move(arc));
    return arcId;
  }

  // Returns a positive id for a forward duplicate and ~id for a reverse duplicate.
  // nullopt is represented by returning false.
  bool findDuplicateArc(const std::vector<double>& xx, const std::vector<double>& yy, std::int32_t start,
                        std::int32_t end, const std::vector<std::int32_t>& nextPoint,
                        const std::vector<std::int32_t>& prevPoint, std::int32_t& outId) const {
    std::int32_t arcId = findArcNeighbor(xx, yy, start, end, nextPoint);
    if (arcId < 0) {
      arcId = findArcNeighbor(xx, yy, end, start, prevPoint);
      if (arcId < 0) return false;
      outId = arcId;
      return true;
    }
    outId = ~arcId;
    return true;
  }

  void getVertexData(std::vector<std::int32_t>& nn, std::vector<double>& xx, std::vector<double>& yy,
                     std::vector<double>& zz) const {
    nn.clear();
    xx.clear();
    yy.clear();
    zz.clear();
    std::size_t total = 0;
    for (const BuiltArc& arc : arcs_) total += arc.x.size();
    xx.reserve(total);
    yy.reserve(total);
    if (hasZ_) zz.reserve(total);
    nn.reserve(arcs_.size());
    for (const BuiltArc& arc : arcs_) {
      const std::size_t n = arc.x.size();
      const std::size_t base = xx.size();
      xx.insert(xx.end(), arc.x.begin(), arc.x.end());
      yy.insert(yy.end(), arc.y.begin(), arc.y.end());
      if (hasZ_) {
        if (arc.z.empty()) {
          zz.insert(zz.end(), n, std::numeric_limits<double>::infinity());
        } else {
          zz.insert(zz.end(), arc.z.begin(), arc.z.end());
          zz[base] = std::numeric_limits<double>::infinity();
          zz[base + n - 1] = std::numeric_limits<double>::infinity();
        }
      }
      nn.push_back(static_cast<std::int32_t>(n));
    }
  }

 private:
  std::int32_t findArcNeighbor(const std::vector<double>& xx, const std::vector<double>& yy, std::int32_t start,
                               std::int32_t end, const std::vector<std::int32_t>& nextOf) const {
    if (start < 0) return -1;
    const std::int32_t next = nextOf[static_cast<std::size_t>(start)];
    if (next < 0) return -1;
    const std::uint32_t key = geom::hashXy(xx[static_cast<std::size_t>(start)], yy[static_cast<std::size_t>(start)],
                                           hashLimit_);
    std::int32_t arcId = hashTable_[key];
    while (arcId != -1) {
      const BuiltArc& arc = arcs_[static_cast<std::size_t>(arcId)];
      const std::size_t last = arc.x.size() - 1;
      if (last >= 1 && arc.x.front() == xx[static_cast<std::size_t>(end)] &&
          arc.y.front() == yy[static_cast<std::size_t>(end)] &&
          arc.x[last] == xx[static_cast<std::size_t>(start)] &&
          arc.y[last] == yy[static_cast<std::size_t>(start)] &&
          arc.x[last - 1] == xx[static_cast<std::size_t>(next)] &&
          arc.y[last - 1] == yy[static_cast<std::size_t>(next)]) {
        return arcId;
      }
      arcId = chainIds_[static_cast<std::size_t>(arcId)];
    }
    return -1;
  }

  std::uint32_t hashLimit_ = 1;
  std::vector<std::int32_t> hashTable_;
  std::vector<std::int32_t> chainIds_;
  std::vector<BuiltArc> arcs_;
  bool hasZ_ = false;
};

std::vector<std::int32_t> initHashChains(const std::vector<double>& xx, const std::vector<double>& yy) {
  const std::int32_t n = static_cast<std::int32_t>(xx.size());
  const std::uint32_t m = static_cast<std::uint32_t>(std::max<std::int32_t>(1, static_cast<std::int32_t>(n * 1.3)));
  std::vector<std::int32_t> hashTable(m, 0);
  std::vector<std::int32_t> chainIds(static_cast<std::size_t>(n));
  for (std::int32_t i = 0; i < n; i++) {
    const double x = xx[static_cast<std::size_t>(i)];
    const double y = yy[static_cast<std::size_t>(i)];
    std::int32_t previous;
    if (x != x || y != y) {
      previous = -1;
    } else {
      const std::uint32_t key = geom::hashXy(x, y, m);
      previous = hashTable[key] - 1;
      hashTable[key] = i + 1;
    }
    chainIds[static_cast<std::size_t>(i)] = previous >= 0 ? previous : i;
  }
  return chainIds;
}

std::vector<std::int32_t> initPointChains(const std::vector<double>& xx, const std::vector<double>& yy) {
  auto chainIds = initHashChains(xx, yy);
  const std::int32_t n = static_cast<std::int32_t>(xx.size());
  for (std::int32_t i = n - 1; i >= 0; i--) {
    std::int32_t next = chainIds[static_cast<std::size_t>(i)];
    if (next >= i) continue;
    std::int32_t prevMatchId = i;
    std::int32_t prevUnmatchId = -1;
    std::int32_t j = i;
    do {
      j = next;
      next = chainIds[static_cast<std::size_t>(j)];
      if (yy[static_cast<std::size_t>(j)] == yy[static_cast<std::size_t>(i)] &&
          xx[static_cast<std::size_t>(j)] == xx[static_cast<std::size_t>(i)]) {
        chainIds[static_cast<std::size_t>(j)] = prevMatchId;
        prevMatchId = j;
      } else {
        if (prevUnmatchId > -1) chainIds[static_cast<std::size_t>(prevUnmatchId)] = j;
        prevUnmatchId = j;
      }
    } while (next < j);
    if (prevUnmatchId > -1) chainIds[static_cast<std::size_t>(prevUnmatchId)] = prevUnmatchId;
    chainIds[static_cast<std::size_t>(i)] = prevMatchId;
  }
  return chainIds;
}

struct PathTopology {
  std::vector<std::int32_t> nn;
  std::vector<double> xx;
  std::vector<double> yy;
  std::vector<double> zz;
  std::vector<std::vector<std::int32_t>> paths;
};

PathTopology buildPathTopology(const std::vector<std::int32_t>& nn, const std::vector<double>& xx,
                               const std::vector<double>& yy, const std::vector<double>* zz,
                               const std::vector<char>& isLine) {
  const std::int32_t pointCount = static_cast<std::int32_t>(xx.size());
  const std::int32_t pathCount = static_cast<std::int32_t>(nn.size());
  auto chainIds = initPointChains(xx, yy);

  std::vector<std::int32_t> pathIds(static_cast<std::size_t>(pointCount));
  std::int32_t cursor = 0;
  for (std::int32_t pathId = 0; pathId < pathCount; pathId++) {
    const std::int32_t len = nn[static_cast<std::size_t>(pathId)];
    for (std::int32_t i = 0; i < len; i++, cursor++) pathIds[static_cast<std::size_t>(cursor)] = pathId;
  }

  std::vector<std::uint8_t> pathIsRing(static_cast<std::size_t>(pathCount), 0);
  std::int32_t pathStart = 0;
  for (std::int32_t p = 0; p < pathCount; p++) {
    const std::int32_t len = nn[static_cast<std::size_t>(p)];
    if (len > 1 && xx[static_cast<std::size_t>(pathStart)] == xx[static_cast<std::size_t>(pathStart + len - 1)] &&
        yy[static_cast<std::size_t>(pathStart)] == yy[static_cast<std::size_t>(pathStart + len - 1)]) {
      pathIsRing[static_cast<std::size_t>(p)] = 1;
    }
    pathStart += len;
  }

  std::vector<std::int32_t> nextPoint(static_cast<std::size_t>(pointCount), -1);
  std::vector<std::int32_t> prevPoint(static_cast<std::size_t>(pointCount), -1);
  for (std::int32_t id = 0; id < pointCount; id++) {
    const std::int32_t part = pathIds[static_cast<std::size_t>(id)];
    const std::int32_t len = nn[static_cast<std::size_t>(part)];
    const std::int32_t nid = id + 1;
    if (nid < pointCount && pathIds[static_cast<std::size_t>(nid)] == part) {
      nextPoint[static_cast<std::size_t>(id)] = nid;
    } else if (pathIsRing[static_cast<std::size_t>(part)]) {
      nextPoint[static_cast<std::size_t>(id)] = id - len + 2;
    }
    const std::int32_t pid = id - 1;
    if (pid >= 0 && pathIds[static_cast<std::size_t>(pid)] == part) {
      prevPoint[static_cast<std::size_t>(id)] = pid;
    } else if (pathIsRing[static_cast<std::size_t>(part)]) {
      prevPoint[static_cast<std::size_t>(id)] = id + len - 2;
    }
  }

  std::vector<std::uint8_t> isNode(static_cast<std::size_t>(pointCount), 0);
  std::vector<std::uint8_t> done(static_cast<std::size_t>(pointCount), 0);
  for (std::int32_t i = 0; i < pointCount; i++) {
    if (done[static_cast<std::size_t>(i)]) continue;
    const std::int32_t prev = prevPoint[static_cast<std::size_t>(i)];
    const std::int32_t next = nextPoint[static_cast<std::size_t>(i)];
    std::uint8_t broken = 0;
    // The far end of a line that goes out and back along the same route is a node, so that
    // simplification keeps it.
    const bool doubled = prev >= 0 && next >= 0 && xx[static_cast<std::size_t>(prev)] == xx[static_cast<std::size_t>(next)] &&
                         yy[static_cast<std::size_t>(prev)] == yy[static_cast<std::size_t>(next)];
    auto turnsBack = [&](std::int32_t id) {
      return doubled && isLine[static_cast<std::size_t>(pathIds[static_cast<std::size_t>(id)])] != 0;
    };
    if (prev < 0 || next < 0 || turnsBack(i)) {
      broken = 1;
    } else {
      const double refPx = xx[static_cast<std::size_t>(prev)];
      const double refPy = yy[static_cast<std::size_t>(prev)];
      const double refNx = xx[static_cast<std::size_t>(next)];
      const double refNy = yy[static_cast<std::size_t>(next)];
      std::int32_t id = chainIds[static_cast<std::size_t>(i)];
      int guard = 0;
      while (id != i) {
        const std::int32_t p = prevPoint[static_cast<std::size_t>(id)];
        const std::int32_t q = nextPoint[static_cast<std::size_t>(id)];
        if (p < 0 || q < 0 || turnsBack(id)) {
          broken = 1;
          break;
        }
        const double px = xx[static_cast<std::size_t>(p)];
        const double py = yy[static_cast<std::size_t>(p)];
        const double qx = xx[static_cast<std::size_t>(q)];
        const double qy = yy[static_cast<std::size_t>(q)];
        const bool fwd = px == refPx && py == refPy && qx == refNx && qy == refNy;
        const bool rev = px == refNx && py == refNy && qx == refPx && qy == refPy;
        if (!fwd && !rev) {
          broken = 1;
          break;
        }
        id = chainIds[static_cast<std::size_t>(id)];
        if (++guard > pointCount + 1) throw std::runtime_error("Point chain did not close");
      }
    }
    std::int32_t id = i;
    int guard = 0;
    do {
      isNode[static_cast<std::size_t>(id)] = broken;
      done[static_cast<std::size_t>(id)] = 1;
      id = chainIds[static_cast<std::size_t>(id)];
      if (++guard > pointCount + 1) throw std::runtime_error("Point chain did not close");
    } while (id != i);
  }

  ArcIndex index(pointCount);
  PathTopology result;
  result.paths.resize(static_cast<std::size_t>(pathCount));

  auto addEdge = [&](std::int32_t start, std::int32_t end) {
    std::int32_t existing = 0;
    if (index.findDuplicateArc(xx, yy, start, end, nextPoint, prevPoint, existing)) return existing;
    return index.addArc(xx, yy, zz, start, end);
  };

  auto addSplitEdge = [&](std::int32_t start1, std::int32_t end1, std::int32_t start2, std::int32_t end2) {
    std::int32_t existing = 0;
    if (index.findDuplicateArc(xx, yy, start1, end2, nextPoint, prevPoint, existing)) return existing;
    std::vector<double> mx;
    std::vector<double> my;
    std::vector<double> mz;
    const std::vector<double>* zp = nullptr;
    auto appendRange = [&](std::int32_t a, std::int32_t b) {
      for (std::int32_t i = a; i <= b; i++) {
        mx.push_back(xx[static_cast<std::size_t>(i)]);
        my.push_back(yy[static_cast<std::size_t>(i)]);
        if (zz && !zz->empty()) mz.push_back((*zz)[static_cast<std::size_t>(i)]);
      }
    };
    appendRange(start1, end1);
    appendRange(start2, end2);
    if (!mz.empty()) zp = &mz;
    return index.addArc(mx, my, zp, 0, static_cast<std::int32_t>(mx.size()) - 1);
  };

  std::int32_t pointId = 0;
  for (std::int32_t pathIndex = 0; pathIndex < pathCount; pathIndex++) {
    const std::int32_t pathLen = nn[static_cast<std::size_t>(pathIndex)];
    const std::int32_t start = pointId;
    const std::int32_t end = pointId + pathLen - 1;
    pointId += pathLen;
    if (pathLen < 2) continue;

    std::vector<std::int32_t> arcIds;
    std::int32_t firstNodeId = -1;
    std::int32_t arcStartId = start;
    for (std::int32_t i = start; i < end; i++) {
      if (!isNode[static_cast<std::size_t>(i)]) continue;
      if (firstNodeId == -1) {
        firstNodeId = i;
      } else {
        arcIds.push_back(addEdge(arcStartId, i));
      }
      arcStartId = i;
    }

    if (firstNodeId == -1) {
      const std::int32_t chainIdStart = chainIds[static_cast<std::size_t>(start)];
      std::int32_t chainId = chainIdStart;
      const std::int32_t pathId = pathIds[static_cast<std::size_t>(start)];
      int guard = 0;
      while (chainId != start) {
        if (pathIds[static_cast<std::size_t>(chainId)] < pathId) break;
        chainId = chainIds[static_cast<std::size_t>(chainId)];
        if (++guard > pointCount + 1) throw std::runtime_error("Point chain did not close");
      }
      if (chainId == start) {
        arcIds.push_back(addEdge(start, end));
      } else {
        bool matched = false;
        for (std::int32_t i = start; i < end; i++) {
          std::int32_t existing = 0;
          if (index.findDuplicateArc(xx, yy, i, i, nextPoint, prevPoint, existing)) {
            arcIds.push_back(existing);
            matched = true;
            break;
          }
        }
        // The other path goes around the same ring a different number of times.
        if (!matched) arcIds.push_back(index.addArc(xx, yy, zz, start, end));
      }
    } else if (firstNodeId == start) {
      if (!isNode[static_cast<std::size_t>(end)]) throw std::runtime_error("Topology error: open ring endpoint");
      arcIds.push_back(addEdge(arcStartId, end));
    } else {
      arcIds.push_back(addSplitEdge(arcStartId, end, start + 1, firstNodeId));
    }
    result.paths[static_cast<std::size_t>(pathIndex)] = std::move(arcIds);
  }

  index.getVertexData(result.nn, result.xx, result.yy, result.zz);
  return result;
}

std::vector<std::int32_t> replacePath(const std::vector<std::int32_t>& path,
                                      const std::vector<std::vector<std::int32_t>>& replacements) {
  std::vector<std::int32_t> out;
  for (std::int32_t id : path) {
    const bool reversed = id < 0;
    const std::int32_t absId = absArcId(id);
    if (absId < 0 || static_cast<std::size_t>(absId) >= replacements.size()) {
      throw std::runtime_error("Shape references an arc that is not in the dataset");
    }
    const auto& topo = replacements[static_cast<std::size_t>(absId)];
    if (!reversed) {
      out.insert(out.end(), topo.begin(), topo.end());
    } else {
      for (std::size_t i = topo.size(); i-- > 0;) out.push_back(~topo[i]);
    }
  }
  return out;
}

// Flags for the arcs that are used by the layers of one type.
void markArcs(const Dataset& dataset, GeometryType type, std::vector<char>& flags) {
  for (const Layer& layer : dataset.layers) {
    if (layer.type != type) continue;
    for (const Shape& shape : layer.shapes) {
      for (const Part& part : shape.parts) {
        for (std::int32_t id : part.arcs) {
          const std::size_t arc = static_cast<std::size_t>(absArcId(id));
          if (arc < flags.size()) flags[arc] = 1;
        }
      }
    }
  }
}

}  // namespace

void dropUnusedArcs(Dataset& dataset) {
  const ArcCollection& arcs = dataset.arcs;
  std::vector<char> used(static_cast<std::size_t>(arcs.size()), 0);
  markArcs(dataset, GeometryType::Polygon, used);
  markArcs(dataset, GeometryType::Polyline, used);
  if (std::find(used.begin(), used.end(), 0) == used.end()) return;
  std::vector<std::int32_t> newIds(used.size(), -1);
  std::vector<std::int32_t> nn;
  std::vector<double> xx;
  std::vector<double> yy;
  std::vector<double> zz;
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::size_t a = static_cast<std::size_t>(arc);
    if (!used[a]) continue;
    newIds[a] = static_cast<std::int32_t>(nn.size());
    nn.push_back(arcs.nn()[a]);
    const std::ptrdiff_t start = arcs.arcStart(arc);
    const std::ptrdiff_t end = start + arcs.nn()[a];
    xx.insert(xx.end(), arcs.xx().begin() + start, arcs.xx().begin() + end);
    yy.insert(yy.end(), arcs.yy().begin() + start, arcs.yy().begin() + end);
    if (!arcs.zz().empty()) zz.insert(zz.end(), arcs.zz().begin() + start, arcs.zz().begin() + end);
  }
  const double interval = arcs.retainedInterval();
  dataset.arcs.updateVertexData(std::move(nn), std::move(xx), std::move(yy), std::move(zz));
  dataset.arcs.setRetainedInterval(interval);
  for (Layer& layer : dataset.layers) {
    if (layer.type == GeometryType::Point) continue;
    for (Shape& shape : layer.shapes) {
      for (Part& part : shape.parts) {
        for (std::int32_t& id : part.arcs) {
          const std::int32_t mapped = newIds[static_cast<std::size_t>(absArcId(id))];
          id = id < 0 ? ~mapped : mapped;
        }
      }
    }
  }
}

namespace {

// Put the rings of a shape in the order of their keys, with the holes after their shell.
void sortRings(Shape& shape, std::vector<std::pair<std::vector<std::int32_t>, std::size_t>>& keys) {
  std::vector<std::size_t> groups(shape.groupStarts.begin(), shape.groupStarts.end());
  if (groups.empty()) groups.push_back(0);
  groups.push_back(shape.parts.size());
  auto before = [&](std::size_t a, std::size_t b) { return keys[a] < keys[b]; };
  std::vector<std::vector<std::size_t>> polygons;
  for (std::size_t g = 0; g + 1 < groups.size(); g++) {
    if (groups[g] >= groups[g + 1]) continue;
    std::vector<std::size_t> rings;
    for (std::size_t p = groups[g]; p < groups[g + 1]; p++) rings.push_back(p);
    std::sort(rings.begin() + 1, rings.end(), before);
    polygons.push_back(std::move(rings));
  }
  std::sort(polygons.begin(), polygons.end(), [&](const auto& a, const auto& b) { return before(a[0], b[0]); });
  std::vector<Part> parts;
  std::vector<std::pair<std::vector<std::int32_t>, std::size_t>> sorted;
  shape.groupStarts.clear();
  for (const std::vector<std::size_t>& rings : polygons) {
    shape.groupStarts.push_back(static_cast<int>(parts.size()));
    for (std::size_t p : rings) {
      sorted.push_back({std::move(keys[p].first), parts.size()});
      parts.push_back(std::move(shape.parts[p]));
    }
  }
  shape.parts.swap(parts);
  keys.swap(sorted);
}

}  // namespace

// Ported from mapshaper-arc-dissolve.mjs.
void joinArcs(Dataset& dataset) {
  const ArcCollection& arcs = dataset.arcs;
  if (arcs.empty()) return;
  const std::size_t count = static_cast<std::size_t>(arcs.size());
  std::vector<char> used(count, 0);
  markArcs(dataset, GeometryType::Polygon, used);
  markArcs(dataset, GeometryType::Polyline, used);

  // Nodes, and how many ends of arcs there are at each.
  auto slot = [](std::int32_t id) { return static_cast<std::size_t>(absArcId(id)) * 2 + (id < 0 ? 1 : 0); };
  std::map<std::pair<double, double>, int> nodes;
  std::vector<int> nodeAt(count * 2, -1);  // the node where a directed arc ends
  std::vector<int> degree;
  std::vector<char> lineEnd;
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::int32_t len = arcs.nn()[static_cast<std::size_t>(arc)];
    if (!used[static_cast<std::size_t>(arc)] || len < 1) continue;
    const std::int32_t first = arcs.arcStart(arc);
    for (const std::int32_t id : {arc, ~arc}) {
      const std::size_t i = static_cast<std::size_t>(id < 0 ? first : first + len - 1);
      const auto entry = nodes.emplace(std::make_pair(arcs.xx()[i], arcs.yy()[i]), static_cast<int>(nodes.size()));
      if (entry.second) {
        degree.push_back(0);
        lineEnd.push_back(0);
      }
      degree[static_cast<std::size_t>(entry.first->second)]++;
      nodeAt[slot(id)] = entry.first->second;
    }
  }
  for (const Layer& layer : dataset.layers) {
    if (layer.type != GeometryType::Polyline) continue;
    for (const Shape& shape : layer.shapes) {
      for (const Part& part : shape.parts) {
        if (part.arcs.empty()) continue;
        for (const std::int32_t id : {~part.arcs.front(), part.arcs.back()}) {
          if (nodeAt[slot(id)] >= 0) lineEnd[static_cast<std::size_t>(nodeAt[slot(id)])] = 1;
        }
      }
    }
  }
  auto canJoin = [&](std::int32_t a, std::int32_t b) {
    const int node = nodeAt[slot(a)];
    return absArcId(a) != absArcId(b) && node >= 0 && node == nodeAt[slot(~b)] &&
           degree[static_cast<std::size_t>(node)] == 2 && !lineEnd[static_cast<std::size_t>(node)];
  };

  std::vector<std::vector<std::int32_t>> joined;
  enum Status : char { kNew, kDropped, kForward, kReversed };
  std::vector<char> status(count, kNew);
  std::vector<std::int32_t> newIds(count, -1);
  for (Layer& layer : dataset.layers) {
    if (layer.type == GeometryType::Point) continue;
    for (Shape& shape : layer.shapes) {
      // Rings are visited by ascending arc id, which is also the order that they end up in.
      std::vector<std::pair<std::vector<std::int32_t>, std::size_t>> order;
      for (std::size_t p = 0; p < shape.parts.size(); p++) {
        std::vector<std::int32_t> key;
        if (layer.type == GeometryType::Polygon) {
          key.push_back(0);
          for (std::int32_t id : shape.parts[p].arcs) key.push_back(absArcId(id));
          if (key.size() > 1) key[0] = *std::min_element(key.begin() + 1, key.end());
        }
        order.push_back({std::move(key), p});
      }
      if (layer.type == GeometryType::Polygon) sortRings(shape, order);
      std::sort(order.begin(), order.end());
      for (const auto& entry : order) {
        const std::vector<std::int32_t> path = std::move(shape.parts[entry.second].arcs);
        std::vector<std::int32_t> newPath;
        bool open = false;
        for (std::size_t i = 0; i < path.size(); i++) {
          const std::int32_t id = path[i];
          const std::size_t arc = static_cast<std::size_t>(absArcId(id));
          if (arcs.nn()[arc] < 2) continue;
          if (status[arc] != kNew) {
            open = false;
          } else if (open && canJoin(path[i - 1], id)) {
            joined.back().push_back(id);
            status[arc] = kDropped;
          } else {
            newIds[arc] = static_cast<std::int32_t>(joined.size());
            joined.push_back({id});
            status[arc] = id < 0 ? kReversed : kForward;
            open = true;
          }
          if (status[arc] == kDropped) continue;
          newPath.push_back((id < 0) == (status[arc] == kReversed) ? newIds[arc] : ~newIds[arc]);
        }
        shape.parts[entry.second].arcs = std::move(newPath);
      }
    }
  }
  std::vector<std::int32_t> nn;
  std::vector<double> xx;
  std::vector<double> yy;
  for (const std::vector<std::int32_t>& ids : joined) {
    const std::size_t before = xx.size();
    for (std::int32_t id : ids) arcs.appendPoints(id, xx, yy, xx.size() > before, false);
    nn.push_back(static_cast<std::int32_t>(xx.size() - before));
  }
  dataset.arcs.updateVertexData(std::move(nn), std::move(xx), std::move(yy), {});
}

void buildTopology(Dataset& dataset) {
  if (dataset.arcs.empty()) return;
  // An unused arc would add nodes to the arcs that it touches.
  bool hasPaths = false;
  for (const Layer& layer : dataset.layers) {
    for (const Shape& shape : layer.shapes) hasPaths = hasPaths || !shape.parts.empty();
  }
  if (hasPaths) dropUnusedArcs(dataset);
  std::vector<char> isLine(static_cast<std::size_t>(dataset.arcs.size()), 0);
  markArcs(dataset, GeometryType::Polyline, isLine);
  const bool keepZ = !dataset.arcs.zz().empty();
  const double interval = dataset.arcs.retainedInterval();
  const std::vector<double>* zz = keepZ ? &dataset.arcs.zz() : nullptr;
  PathTopology cooked = buildPathTopology(dataset.arcs.nn(), dataset.arcs.xx(), dataset.arcs.yy(), zz, isLine);
  dataset.arcs.updateVertexData(std::move(cooked.nn), std::move(cooked.xx), std::move(cooked.yy),
                                std::move(cooked.zz));
  if (keepZ) dataset.arcs.setRetainedInterval(interval);

  for (Layer& layer : dataset.layers) {
    if (layer.type != GeometryType::Polygon && layer.type != GeometryType::Polyline) continue;
    for (Shape& shape : layer.shapes) {
      for (Part& part : shape.parts) part.arcs = replacePath(part.arcs, cooked.paths);
    }
  }
}

// --- snap ------------------------------------------------------------------------

namespace {

// Vertices are snapped to the first one in sorted order, so vertices with the same x must
// come in the same order as in mapshaper. That is why std::sort is not used here.
void quicksortIds(const std::vector<double>& xx, std::vector<std::int32_t>& ids, std::ptrdiff_t lo,
                  std::ptrdiff_t hi) {
  auto id = [&](std::ptrdiff_t i) -> std::int32_t& { return ids[static_cast<std::size_t>(i)]; };
  auto x = [&](std::int32_t i) { return xx[static_cast<std::size_t>(i)]; };
  while (hi - lo > 24) {
    const double pivot = x(id((lo + hi) / 2));
    std::ptrdiff_t i = lo;
    std::ptrdiff_t j = hi;
    while (i <= j) {
      while (x(id(i)) < pivot) i++;
      while (x(id(j)) > pivot) j--;
      if (i <= j) std::swap(id(i++), id(j--));
    }
    // Recurse into the smaller side only, to limit the depth.
    if (j - lo < hi - i) {
      quicksortIds(xx, ids, lo, j);
      lo = i;
    } else {
      quicksortIds(xx, ids, i, hi);
      hi = j;
    }
  }
  for (std::ptrdiff_t j = lo + 1; j <= hi; j++) {
    const std::int32_t moved = id(j);
    std::ptrdiff_t i = j - 1;
    for (; i >= lo && x(moved) < x(id(i)); i--) id(i + 1) = id(i);
    id(i + 1) = moved;
  }
}

void sortIdsByX(const std::vector<double>& xx, std::vector<std::int32_t>& ids) {
  const std::size_t n = ids.size();
  if (n < 2) return;
  if (n < 64) {
    quicksortIds(xx, ids, 0, static_cast<std::ptrdiff_t>(n) - 1);
    return;
  }
  double min = std::numeric_limits<double>::infinity();
  double max = -min;
  for (std::int32_t id : ids) {
    min = std::min(min, xx[static_cast<std::size_t>(id)]);
    max = std::max(max, xx[static_cast<std::size_t>(id)]);
  }
  if (!(max > min)) return;
  const std::size_t buckets = n / 8;
  const double scale = static_cast<double>(buckets) / (max - min);
  auto bucketOf = [&](std::int32_t id) {
    const double b = (xx[static_cast<std::size_t>(id)] - min) * scale;
    return b < static_cast<double>(buckets) ? static_cast<std::size_t>(b) : buckets - 1;
  };
  std::vector<std::size_t> starts(buckets + 1, 0);
  for (std::int32_t id : ids) starts[bucketOf(id) + 1]++;
  for (std::size_t b = 0; b < buckets; b++) starts[b + 1] += starts[b];
  std::vector<std::size_t> next(starts.begin(), starts.end() - 1);
  std::vector<std::int32_t> out(n);
  for (std::int32_t id : ids) out[next[bucketOf(id)]++] = id;
  for (std::size_t b = 0; b < buckets; b++) {
    if (starts[b + 1] - starts[b] > 1) {
      quicksortIds(xx, out, static_cast<std::ptrdiff_t>(starts[b]), static_cast<std::ptrdiff_t>(starts[b + 1]) - 1);
    }
  }
  ids = std::move(out);
}

int snapSorted(std::vector<double>& xx, std::vector<double>& yy, const std::vector<std::int32_t>& ids,
               double limit) {
  int snaps = 0;
  const std::int32_t n = static_cast<std::int32_t>(ids.size());
  const double limitSq = limit * limit;
  for (std::int32_t i = 0; i < n; i++) {
    const std::int32_t id = ids[static_cast<std::size_t>(i)];
    const double x = xx[static_cast<std::size_t>(id)];
    const double y = yy[static_cast<std::size_t>(id)];
    for (std::int32_t j = i + 1; j < n; j++) {
      const std::int32_t id2 = ids[static_cast<std::size_t>(j)];
      const double dx = xx[static_cast<std::size_t>(id2)] - x;
      if (dx > limit) break;
      const double dy = yy[static_cast<std::size_t>(id2)] - y;
      if ((dx == 0 && dy == 0) || dx * dx + dy * dy > limitSq) continue;
      xx[static_cast<std::size_t>(id2)] = x;
      yy[static_cast<std::size_t>(id2)] = y;
      snaps++;
    }
  }
  return snaps;
}

struct Hit {
  std::int32_t a0 = 0;
  std::int32_t a1 = 0;
  std::int32_t b0 = 0;
  std::int32_t b1 = 0;
};

std::vector<Hit> findCrossings(const std::vector<double>& xx, const std::vector<double>& yy,
                               const std::vector<std::int32_t>& ii, const std::vector<std::int32_t>& nn) {
  std::vector<SegmentRef> segs;
  for (std::size_t arc = 0; arc < nn.size(); arc++) {
    for (std::int32_t i = ii[arc]; i + 1 < ii[arc] + nn[arc]; i++) segs.push_back({i, i + 1});
  }
  std::vector<Hit> hits;
  forEachSegmentPair(xx, yy, segs, 0, [&](int i, int j) {
    const SegmentRef& a = segs[static_cast<std::size_t>(i)];
    const SegmentRef& b = segs[static_cast<std::size_t>(j)];
    if (a.i1 == b.i0) return true;
    if (geom::properIntersection(xx[static_cast<std::size_t>(a.i0)], yy[static_cast<std::size_t>(a.i0)],
                                 xx[static_cast<std::size_t>(a.i1)], yy[static_cast<std::size_t>(a.i1)],
                                 xx[static_cast<std::size_t>(b.i0)], yy[static_cast<std::size_t>(b.i0)],
                                 xx[static_cast<std::size_t>(b.i1)], yy[static_cast<std::size_t>(b.i1)])) {
      hits.push_back({a.i0, a.i1, b.i0, b.i1});
    }
    return true;
  });
  return hits;
}

bool isArcEndpoint(std::int32_t index, const std::vector<std::int32_t>& ii, const std::vector<std::int32_t>& nn) {
  for (std::size_t arc = 0; arc < nn.size(); arc++) {
    if (nn[arc] <= 0) continue;
    const std::int32_t start = ii[arc];
    const std::int32_t end = start + nn[arc] - 1;
    if (index == start || index == end) return true;
  }
  return false;
}

void revertVertex(std::int32_t index, std::vector<double>& xx, std::vector<double>& yy,
                  const std::vector<double>& origX, const std::vector<double>& origY,
                  const std::vector<std::int32_t>& ii, const std::vector<std::int32_t>& nn) {
  std::vector<std::int32_t> ids{index};
  if (isArcEndpoint(index, ii, nn)) {
    const double x = xx[static_cast<std::size_t>(index)];
    const double y = yy[static_cast<std::size_t>(index)];
    for (std::size_t arc = 0; arc < nn.size(); arc++) {
      if (nn[arc] <= 0) continue;
      const std::int32_t start = ii[arc];
      const std::int32_t end = start + nn[arc] - 1;
      if (start != index && xx[static_cast<std::size_t>(start)] == x && yy[static_cast<std::size_t>(start)] == y) {
        ids.push_back(start);
      }
      if (end != start && end != index && xx[static_cast<std::size_t>(end)] == x && yy[static_cast<std::size_t>(end)] == y) {
        ids.push_back(end);
      }
    }
  }
  for (std::int32_t id : ids) {
    xx[static_cast<std::size_t>(id)] = origX[static_cast<std::size_t>(id)];
    yy[static_cast<std::size_t>(id)] = origY[static_cast<std::size_t>(id)];
  }
}

void repairSnapCrossings(ArcCollection& arcs, const std::vector<double>& origX, const std::vector<double>& origY,
                         SnapResult& result) {
  const std::vector<std::int32_t>& ii = arcs.ii();
  const std::vector<std::int32_t>& nn = arcs.nn();
  if (!findCrossings(origX, origY, ii, nn).empty()) {
    result.originalIntersections = true;
    return;
  }
  std::vector<Hit> hits = findCrossings(arcs.xx(), arcs.yy(), ii, nn);
  const int started = static_cast<int>(hits.size());
  for (int pass = 0; pass < 10 && !hits.empty(); pass++) {
    for (const Hit& hit : hits) {
      revertVertex(hit.a0, arcs.xx(), arcs.yy(), origX, origY, ii, nn);
      revertVertex(hit.a1, arcs.xx(), arcs.yy(), origX, origY, ii, nn);
      revertVertex(hit.b0, arcs.xx(), arcs.yy(), origX, origY, ii, nn);
      revertVertex(hit.b1, arcs.xx(), arcs.yy(), origX, origY, ii, nn);
    }
    hits = findCrossings(arcs.xx(), arcs.yy(), ii, nn);
  }
  result.intersectionsRemaining = static_cast<int>(hits.size());
  if (hits.empty()) result.intersectionsRemoved = started;
}

}  // namespace

double highPrecisionSnapInterval(const Bounds& bounds) {
  const double n = std::max(std::max(std::abs(bounds.xmin), std::abs(bounds.xmax)),
                            std::max(std::abs(bounds.ymin), std::abs(bounds.ymax)));
  const double ceil2 = n <= 1 ? 1.0 : trig::pow(2.0, std::ceil(trig::log2(n)));
  return ceil2 / trig::pow(2.0, 51.0);
}

int snapVertices(ArcCollection& arcs, double distance) {
  if (!(distance > 0)) return 0;
  std::vector<std::int32_t> ids(static_cast<std::size_t>(arcs.pointCount()));
  for (std::int32_t i = 0; i < arcs.pointCount(); i++) ids[static_cast<std::size_t>(i)] = i;
  sortIdsByX(arcs.xx(), ids);
  return snapSorted(arcs.xx(), arcs.yy(), ids, distance);
}

SnapResult snapDataset(Dataset& dataset, const SnapOptions& options) {
  if (dataset.arcs.empty() || dataset.arcs.bounds().empty) {
    throw std::runtime_error("Dataset is missing path data");
  }
  dataset.arcs.flatten();
  dropUnusedArcs(dataset);  // they would pull in the vertices near them

  SnapResult result;
  const std::vector<double> origX = options.fixGeometry ? dataset.arcs.xx() : std::vector<double>{};
  const std::vector<double> origY = options.fixGeometry ? dataset.arcs.yy() : std::vector<double>{};
  if (options.hasPrecision) {
    for (double& x : dataset.arcs.xx()) x = geom::roundToPrecision(x, options.precision);
    for (double& y : dataset.arcs.yy()) y = geom::roundToPrecision(y, options.precision);
    for (Layer& layer : dataset.layers) {
      for (Shape& shape : layer.shapes) {
        for (auto& point : shape.points) {
          point.first = geom::roundToPrecision(point.first, options.precision);
          point.second = geom::roundToPrecision(point.second, options.precision);
        }
      }
    }
    result.interval = options.precision;
  } else if (options.hasInterval) {
    result.interval = options.interval;
  } else {
    result.interval = highPrecisionSnapInterval(dataset.arcs.bounds());
  }

  if (result.interval > 0 && !options.hasPrecision) {
    if (options.endpointsOnly) {
      std::vector<std::int32_t> ids;
      std::int32_t cursor = 0;
      for (std::int32_t len : dataset.arcs.nn()) {
        if (len > 0) {
          ids.push_back(cursor);
          ids.push_back(cursor + len - 1);
        }
        cursor += len;
      }
      sortIdsByX(dataset.arcs.xx(), ids);
      result.snapped = snapSorted(dataset.arcs.xx(), dataset.arcs.yy(), ids, result.interval);
    } else {
      result.snapped = snapVertices(dataset.arcs, result.interval);
    }
  }

  if (options.fixGeometry && (result.snapped > 0 || options.hasPrecision)) {
    repairSnapCrossings(dataset.arcs, origX, origY, result);
  }
  if (result.snapped > 0 || options.hasPrecision) {
    dataset.arcs.dedupCoords();
    buildTopology(dataset);
  }
  return result;
}

// --- planar ----------------------------------------------------------------------

namespace {

template <typename T>
std::size_t at(T i) {
  return static_cast<std::size_t>(i);
}

// --- Extended precision -----------------------------------------------------

// An unevaluated sum of two doubles.
struct Wide {
  double hi = 0;
  double lo = 0;
};

Wide twoSum(double a, double b) {
  const double s = a + b;
  const double bb = s - a;
  return {s, (a - (s - bb)) + (b - bb)};
}

Wide twoProduct(double a, double b) {
  const double p = a * b;
  return {p, std::fma(a, b, -p)};
}

Wide wideAdd(Wide a, Wide b) {
  Wide s = twoSum(a.hi, b.hi);
  const Wide t = twoSum(a.lo, b.lo);
  s = twoSum(s.hi, s.lo + t.hi);
  return twoSum(s.hi, s.lo + t.lo);
}

Wide wideNegate(Wide a) { return {-a.hi, -a.lo}; }

Wide wideMultiply(Wide a, Wide b) {
  const Wide p = twoProduct(a.hi, b.hi);
  return twoSum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}

Wide wideDivide(Wide a, Wide b) {
  const double q1 = a.hi / b.hi;
  const Wide r = wideAdd(a, wideNegate(wideMultiply({q1, 0}, b)));
  const double q2 = r.hi / b.hi;
  const Wide r2 = wideAdd(r, wideNegate(wideMultiply({q2, 0}, b)));
  return wideAdd(twoSum(q1, q2), {r2.hi / b.hi, 0});
}

// (bx - ax)(cy - ay) - (by - ay)(cx - ax), summed without rounding error and then
// rounded once, so the sign is exact.
double orientValueExact(double ax, double ay, double bx, double by, double cx, double cy) {
  const Wide products[6] = {twoProduct(bx, cy), twoProduct(-bx, ay), twoProduct(-ax, cy),
                            twoProduct(-by, cx), twoProduct(by, ax), twoProduct(ay, cx)};
  // A nonoverlapping expansion, smallest component first.
  double parts[12];
  int count = 0;
  for (const Wide& product : products) {
    for (double term : {product.lo, product.hi}) {
      double carry = term;
      int kept = 0;
      for (int i = 0; i < count; i++) {
        const Wide sum = twoSum(carry, parts[i]);
        if (sum.lo != 0) parts[kept++] = sum.lo;
        carry = sum.hi;
      }
      if (carry != 0) parts[kept++] = carry;
      count = kept;
    }
  }
  double total = 0;
  for (int i = 0; i < count; i++) total += parts[i];
  return total;
}

double orientValue(double ax, double ay, double bx, double by, double cx, double cy) {
  const double left = (bx - ax) * (cy - ay);
  const double right = (by - ay) * (cx - ax);
  const double value = left - right;
  const double bound = 4e-16 * (std::abs(left) + std::abs(right));
  if (std::abs(value) > bound) return value;
  return orientValueExact(ax, ay, bx, by, cx, cy);
}

// --- Segment intersection ---------------------------------------------------

struct Pt {
  double x = 0;
  double y = 0;
  bool operator==(const Pt& other) const { return x == other.x && y == other.y; }
  bool operator!=(const Pt& other) const { return !(*this == other); }
};

double distanceSq(const Pt& a, const Pt& b) {
  const double dx = a.x - b.x;
  const double dy = a.y - b.y;
  return dx * dx + dy * dy;
}

// True when p lies within eps of the inside of segment ab, and is not at either end.
bool touchesSegment(const Pt& p, const Pt& a, const Pt& b, double eps) {
  const double dx = b.x - a.x;
  const double dy = b.y - a.y;
  if ((a.x - p.x) * dx + (a.y - p.y) * dy >= 0 || (b.x - p.x) * dx + (b.y - p.y) * dy <= 0) return false;
  if (distanceSq(p, a) <= eps * eps || distanceSq(p, b) <= eps * eps) return false;
  const double left = (a.x - p.x) * (b.y - p.y);
  const double right = (a.y - p.y) * (b.x - p.x);
  const double limit = eps * std::sqrt(dx * dx + dy * dy);
  const double value = std::abs(left - right);
  const double error = 1e-15 * (std::abs(left) + std::abs(right) + limit);
  if (value > limit + error) return false;
  if (value < limit - error) return true;
  return std::abs(orientValueExact(p.x, p.y, a.x, a.y, b.x, b.y)) <= limit;
}

double clampBetween(double value, double a, double b) {
  if (a > b) std::swap(a, b);
  return std::min(std::max(value, a), b);
}

// True when a crossing needs extended precision: the segments meet at a small angle, or one
// is much shorter than the other.
bool nearlyParallel(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
  const double ux = b.x - a.x, uy = b.y - a.y;
  const double vx = d.x - c.x, vy = d.y - c.y;
  const double uu = ux * ux + uy * uy;
  const double vv = vx * vx + vy * vy;
  if (uu == 0 || vv == 0 || std::min(uu, vv) < std::max(uu, vv) * 1e-6) return true;
  const double angle = trig::acos(std::min(1.0, std::abs(ux * vx + uy * vy) / std::sqrt(uu * vv)));
  return angle < 0.1;
}

// Move a crossing to a vertex that is within eps, and keep it inside both segments.
Pt snapCrossing(const Pt& p, const Pt& a, const Pt& b, const Pt& c, const Pt& d, double eps) {
  Pt out = p;
  double best = eps * eps;
  for (const Pt& vertex : {a, b, c, d}) {
    const double dist = distanceSq(p, vertex);
    if (dist < best) {
      best = dist;
      out = vertex;
    }
  }
  out.x = clampBetween(clampBetween(out.x, a.x, b.x), c.x, d.x);
  out.y = clampBetween(clampBetween(out.y, a.y, b.y), c.y, d.y);
  return out;
}

bool crossingPoint(const Pt& a, const Pt& b, const Pt& c, const Pt& d, double eps, Pt& out) {
  const int o1 = orientExact(a.x, a.y, b.x, b.y, c.x, c.y);
  const int o2 = orientExact(a.x, a.y, b.x, b.y, d.x, d.y);
  if (o1 * o2 >= 0) return false;
  const int o3 = orientExact(c.x, c.y, d.x, d.y, a.x, a.y);
  const int o4 = orientExact(c.x, c.y, d.x, d.y, b.x, b.y);
  if (o3 * o4 >= 0) return false;
  if (!nearlyParallel(a, b, c, d)) {
    // mapshaper's formula, with the segments in the same order, to round in the same way.
    Pt p = a, q = b, r = c, s = d;
    if (p.x > q.x) std::swap(p, q);
    if (r.x > s.x) std::swap(r, s);
    if (r.x < p.x) {
      std::swap(p, r);
      std::swap(q, s);
    }
    const double t = ((r.x - p.x) * (s.y - p.y) - (r.y - p.y) * (s.x - p.x)) /
                     ((q.x - p.x) * (s.y - r.y) - (q.y - p.y) * (s.x - r.x));
    out = snapCrossing({p.x + t * (q.x - p.x), p.y + t * (q.y - p.y)}, a, b, c, d, eps);
    return true;
  }
  const Wide abx = twoSum(b.x, -a.x);
  const Wide aby = twoSum(b.y, -a.y);
  const Wide cdx = twoSum(d.x, -c.x);
  const Wide cdy = twoSum(d.y, -c.y);
  const Wide acx = twoSum(c.x, -a.x);
  const Wide acy = twoSum(c.y, -a.y);
  const Wide den = wideAdd(wideMultiply(abx, cdy), wideNegate(wideMultiply(aby, cdx)));
  const Wide num = wideAdd(wideMultiply(acx, cdy), wideNegate(wideMultiply(acy, cdx)));
  if (den.hi == 0) return false;
  const Wide t = wideDivide(num, den);
  out = snapCrossing({wideAdd({a.x, 0}, wideMultiply(t, abx)).hi, wideAdd({a.y, 0}, wideMultiply(t, aby)).hi}, a, b, c, d, eps);
  return true;
}

int intersectSegments(const Pt& a, const Pt& b, const Pt& c, const Pt& d, double eps, Pt* out) {
  if (!(eps > 0)) {
    Bounds bounds;
    for (const Pt& p : {a, b, c, d}) bounds.add(p.x, p.y);
    eps = highPrecisionSnapInterval(bounds);
  }
  int count = 0;
  if (touchesSegment(a, c, d, eps)) out[count++] = a;
  if (touchesSegment(b, c, d, eps)) out[count++] = b;
  if (touchesSegment(c, a, b, eps)) out[count++] = c;
  if (touchesSegment(d, a, b, eps)) out[count++] = d;
  if (count > 0) return count;
  const double epsSq = eps * eps;
  if (distanceSq(a, c) <= epsSq || distanceSq(a, d) <= epsSq || distanceSq(b, c) <= epsSq || distanceSq(b, d) <= epsSq) {
    return 0;
  }
  return crossingPoint(a, b, c, d, eps, out[0]) ? 1 : 0;
}

struct Cut {
  std::int32_t segment = 0;
  double order = 0;
  Pt point;
};

// Divide the arcs where they cross or touch. The start of an arc stays a node, as in mapshaper.
int cutOnce(Dataset& dataset, double eps) {
  ArcCollection& arcs = dataset.arcs;
  const std::vector<double>& xx = arcs.xx();
  const std::vector<double>& yy = arcs.yy();
  std::vector<SegmentRef> segments;
  segments.reserve(xx.size());
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::int32_t start = arcs.arcStart(arc);
    for (std::int32_t i = start; i + 1 < start + arcs.nn()[at(arc)]; i++) segments.push_back({i, i + 1});
  }
  std::vector<Cut> cuts;
  auto point = [&](std::int32_t i) { return Pt{xx[at(i)], yy[at(i)]}; };
  auto add = [&](int segment, const Pt& p) {
    const Pt a = point(segments[at(segment)].i0);
    const Pt b = point(segments[at(segment)].i1);
    // A touched vertex becomes a node, unless its arc starts or ends there.
    if (p == b) {
      if (at(segment) + 1 == segments.size() || segments[at(segment) + 1].i0 != segments[at(segment)].i1) return;
      cuts.push_back({segment + 1, 0, p});
      return;
    }
    if (p == a && (segment == 0 || segments[at(segment) - 1].i1 != segments[at(segment)].i0)) return;
    cuts.push_back({segment, distanceSq(a, p), p});
  };
  forEachSegmentPair(xx, yy, segments, eps, [&](int s, int t) {
    const SegmentRef& first = segments[at(s)];
    const SegmentRef& second = segments[at(t)];
    const Pt a = point(first.i0);
    const Pt b = point(first.i1);
    const Pt c = point(second.i0);
    const Pt d = point(second.i1);
    if (first.i1 == second.i0 || first.i0 == second.i1) return true;
    Pt hits[4];
    const int count = intersectSegments(a, b, c, d, eps, hits);
    for (int k = 0; k < count; k++) {
      // A point at the end of one segment only cuts the other.
      add(s, hits[k]);
      add(t, hits[k]);
    }
    return true;
  });
  if (cuts.empty()) return 0;

  std::sort(cuts.begin(), cuts.end(), [](const Cut& a, const Cut& b) {
    if (a.segment != b.segment) return a.segment < b.segment;
    if (a.order != b.order) return a.order < b.order;
    if (a.point.x != b.point.x) return a.point.x < b.point.x;
    return a.point.y < b.point.y;
  });
  std::vector<double> nx;
  std::vector<double> ny;
  std::vector<std::int32_t> nn;
  nx.reserve(xx.size() + cuts.size());
  ny.reserve(xx.size() + cuts.size());
  int added = 0;
  std::size_t next = 0;
  std::int32_t segment = 0;
  std::vector<std::int32_t> firstPiece;
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::int32_t start = arcs.arcStart(arc);
    const std::int32_t len = arcs.nn()[at(arc)];
    std::size_t before = nx.size();
    firstPiece.push_back(static_cast<std::int32_t>(nn.size()));
    for (std::int32_t i = start; i < start + len; i++) {
      nx.push_back(xx[at(i)]);
      ny.push_back(yy[at(i)]);
      if (i + 1 == start + len) break;
      for (; next < cuts.size() && cuts[next].segment == segment; next++) {
        const Pt& p = cuts[next].point;
        if (nx.back() == p.x && ny.back() == p.y) {
          if (nx.size() - before < 2) continue;
        } else {
          nx.push_back(p.x);
          ny.push_back(p.y);
          added++;
        }
        nn.push_back(static_cast<std::int32_t>(nx.size() - before));
        before = nx.size();
        nx.push_back(p.x);
        ny.push_back(p.y);
      }
      segment++;
    }
    nn.push_back(static_cast<std::int32_t>(nx.size() - before));
  }
  firstPiece.push_back(static_cast<std::int32_t>(nn.size()));
  arcs.updateVertexData(std::move(nn), std::move(nx), std::move(ny), {});
  for (Layer& layer : dataset.layers) {
    if (layer.type == GeometryType::Point) continue;
    for (Shape& shape : layer.shapes) {
      for (Part& part : shape.parts) {
        std::vector<std::int32_t> ids;
        ids.reserve(part.arcs.size());
        for (std::int32_t id : part.arcs) {
          const std::int32_t begin = firstPiece[at(absArcId(id))];
          const std::int32_t end = firstPiece[at(absArcId(id)) + 1];
          if (id < 0) {
            for (std::int32_t piece = end - 1; piece >= begin; piece--) ids.push_back(~piece);
          } else {
            for (std::int32_t piece = begin; piece < end; piece++) ids.push_back(piece);
          }
        }
        part.arcs.swap(ids);
      }
    }
  }
  return added;
}

// --- Directions around a node -----------------------------------------------

int halfPlane(const Pt& node, const Pt& toward) {
  return toward.y > node.y || (toward.y == node.y && toward.x > node.x) ? 0 : 1;
}

// Counterclockwise order of two directions, starting from the positive x axis.
bool directionLess(const Pt& node, const Pt& a, const Pt& b) {
  const int ha = halfPlane(node, a);
  const int hb = halfPlane(node, b);
  if (ha != hb) return ha < hb;
  return orientExact(node.x, node.y, a.x, a.y, b.x, b.y) > 0;
}

struct NodeIndex {
  struct Hash {
    std::size_t operator()(const Pt& p) const {
      std::uint64_t x = 0;
      std::uint64_t y = 0;
      // Adding zero turns -0 into 0, which compares equal.
      const double px = p.x + 0.0;
      const double py = p.y + 0.0;
      std::memcpy(&x, &px, sizeof(x));
      std::memcpy(&y, &py, sizeof(y));
      x ^= y * 0x9E3779B97F4A7C15ull;
      x ^= x >> 32;
      x *= 0xD6E8FEB86659FD93ull;
      x ^= x >> 32;
      return static_cast<std::size_t>(x);
    }
  };
  std::unordered_map<Pt, int, Hash> ids;
  std::vector<Pt> points;
  int add(const Pt& p) {
    const auto entry = ids.emplace(p, static_cast<int>(points.size()));
    if (entry.second) points.push_back(p);
    return entry.first->second;
  }
};

struct Dart {
  int from = 0;
  int to = 0;
  Pt first;  // the vertex after `from`
  Pt last;   // the vertex before `to`
};

// Read an arc in its given direction. False for an arc that encloses no area and
// separates nothing: a single point, or a path that retraces itself.
bool readDart(const ArcCollection& arcs, std::int32_t id, NodeIndex& nodes, Dart& dart) {
  const std::int32_t arc = absArcId(id);
  const std::int32_t len = arcs.nn()[at(arc)];
  if (len < 2) return false;
  const std::int32_t start = arcs.arcStart(arc);
  auto point = [&](std::int32_t i) { return Pt{arcs.xx()[at(start + i)], arcs.yy()[at(start + i)]}; };
  if (point(0) == point(len - 1)) {
    bool retraced = true;
    for (std::int32_t i = 1; i < len / 2 && retraced; i++) retraced = point(i) == point(len - 1 - i);
    if (retraced) return false;
  }
  std::int32_t second = 1;
  while (second < len - 1 && point(second) == point(0)) second++;
  std::int32_t penultimate = len - 2;
  while (penultimate > 0 && point(penultimate) == point(len - 1)) penultimate--;
  dart.from = nodes.add(point(0));
  dart.to = nodes.add(point(len - 1));
  dart.first = point(second);
  dart.last = point(penultimate);
  if (id < 0) {
    std::swap(dart.from, dart.to);
    std::swap(dart.first, dart.last);
  }
  return true;
}

// The darts that leave each node, counterclockwise.
std::vector<std::vector<int>> sortDarts(const std::vector<Dart>& darts, const NodeIndex& nodes) {
  std::vector<std::vector<int>> outgoing(nodes.points.size());
  for (int i = 0; i < static_cast<int>(darts.size()); i++) outgoing[at(darts[at(i)].from)].push_back(i);
  for (std::size_t node = 0; node < outgoing.size(); node++) {
    std::sort(outgoing[node].begin(), outgoing[node].end(), [&](int a, int b) {
      const Pt& pa = darts[at(a)].first;
      const Pt& pb = darts[at(b)].first;
      if (directionLess(nodes.points[node], pa, pb)) return true;
      if (directionLess(nodes.points[node], pb, pa)) return false;
      return a < b;
    });
  }
  return outgoing;
}

// The dart to follow after arriving along `dart`, keeping the same face on the left:
// the first one clockwise from the direction back along `dart`.
int nextDart(const Dart& dart, const std::vector<int>& edges, const std::vector<Dart>& darts, const Pt& node) {
  const auto pos = std::partition_point(edges.begin(), edges.end(), [&](int edge) {
    return directionLess(node, darts[at(edge)].first, dart.last);
  });
  return pos == edges.begin() ? edges.back() : *(pos - 1);
}

// --- Rings ------------------------------------------------------------------

std::vector<Pt> ringPoints(const ArcCollection& arcs, const std::vector<std::int32_t>& ids) {
  std::vector<double> xs;
  std::vector<double> ys;
  bool first = true;
  for (std::int32_t id : ids) {
    arcs.appendPoints(id, xs, ys, !first, false);
    first = false;
  }
  std::vector<Pt> ring;
  ring.reserve(xs.size());
  for (std::size_t i = 0; i < xs.size(); i++) {
    if (ring.empty() || ring.back() != Pt{xs[i], ys[i]}) ring.push_back({xs[i], ys[i]});
  }
  return ring;
}

// 1 for a counterclockwise ring, -1 for clockwise, and 0 for a collapsed one. The turn
// at the lowest-left vertex decides, so a very thin ring is still classified correctly.
int ringDirection(const std::vector<Pt>& ring) {
  const std::size_t n = ring.size() - 1;
  if (ring.size() < 4) return 0;
  std::size_t low = 0;
  for (std::size_t i = 1; i < n; i++) {
    if (ring[i].x < ring[low].x || (ring[i].x == ring[low].x && ring[i].y < ring[low].y)) low = i;
  }
  const Pt& before = ring[(low + n - 1) % n];
  const Pt& after = ring[(low + 1) % n];
  return orientExact(before.x, before.y, ring[low].x, ring[low].y, after.x, after.y);
}

// 1 inside, 0 outside, -1 on the ring.
int locate(const Pt& p, const std::vector<Pt>& ring) {
  bool inside = false;
  for (std::size_t i = 1; i < ring.size(); i++) {
    const Pt& a = ring[i - 1];
    const Pt& b = ring[i];
    if ((p.x < a.x && p.x < b.x) || (p.y > a.y && p.y > b.y) || (p.y < a.y && p.y < b.y)) continue;
    const int side = orientExact(a.x, a.y, b.x, b.y, p.x, p.y);
    if (side == 0 && p.x >= std::min(a.x, b.x) && p.x <= std::max(a.x, b.x)) return -1;
    // Count the edges to the left of p.
    if ((a.y > p.y) != (b.y > p.y) && (side < 0) == (b.y > a.y)) inside = !inside;
  }
  return inside ? 1 : 0;
}

bool ringContains(const std::vector<Pt>& outer, const std::vector<Pt>& inner) {
  for (const Pt& p : inner) {
    const int place = locate(p, outer);
    if (place >= 0) return place == 1;
  }
  for (std::size_t i = 1; i < inner.size(); i++) {
    const int place = locate({(inner[i - 1].x + inner[i].x) * 0.5, (inner[i - 1].y + inner[i].y) * 0.5}, outer);
    if (place >= 0) return place == 1;
  }
  return false;
}

Bounds boundsOf(const std::vector<Pt>& ring) {
  Bounds bounds;
  for (const Pt& p : ring) bounds.add(p.x, p.y);
  return bounds;
}

struct LinkedRing {
  std::vector<std::int32_t> ids;
  std::vector<Pt> points;
  Bounds bounds;
};

// Put each hole after the smallest shell around it.
std::vector<std::vector<std::vector<std::int32_t>>> nestRings(const std::vector<LinkedRing>& shells,
                                                              const std::vector<LinkedRing>& holes) {
  std::vector<std::vector<std::vector<std::int32_t>>> polygons;
  for (const LinkedRing& shell : shells) polygons.push_back({shell.ids});
  for (const LinkedRing& hole : holes) {
    int best = shells.size() == 1 && shells[0].bounds.contains(hole.bounds) ? 0 : -1;
    for (int i = 0; shells.size() > 1 && i < static_cast<int>(shells.size()); i++) {
      if (!shells[at(i)].bounds.contains(hole.bounds)) continue;
      if (best >= 0 && shells[at(i)].bounds.area() >= shells[at(best)].bounds.area()) continue;
      if (ringContains(shells[at(i)].points, hole.points)) best = i;
    }
    if (best >= 0) polygons[at(best)].push_back(hole.ids);
  }
  return polygons;
}

}  // namespace

int orientExact(double ax, double ay, double bx, double by, double cx, double cy) {
  const double value = orientValue(ax, ay, bx, by, cx, cy);
  return value > 0 ? 1 : value < 0 ? -1 : 0;
}

int segmentIntersection(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy,
                        double eps, double* out) {
  Pt hits[4];
  const int count = intersectSegments({ax, ay}, {bx, by}, {cx, cy}, {dx, dy}, eps, hits);
  for (int i = 0; i < count; i++) {
    out[2 * i] = hits[i].x;
    out[2 * i + 1] = hits[i].y;
  }
  return count;
}

void forEachSegmentPair(const std::vector<double>& xx, const std::vector<double>& yy,
                        const std::vector<SegmentRef>& segments, double pad,
                        const std::function<bool(int, int)>& visit) {
  struct Box {
    double xmin, ymin, xmax, ymax;
    int first, last;
  };
  const int n = static_cast<int>(segments.size());
  if (n < 2) return;
  std::vector<Box> boxes(segments.size());
  double ymin = std::numeric_limits<double>::infinity();
  double ymax = -ymin;
  for (int i = 0; i < n; i++) {
    const SegmentRef& s = segments[at(i)];
    Box& box = boxes[at(i)];
    box.xmin = std::min(xx[at(s.i0)], xx[at(s.i1)]);
    box.xmax = std::max(xx[at(s.i0)], xx[at(s.i1)]) + pad;
    box.ymin = std::min(yy[at(s.i0)], yy[at(s.i1)]);
    box.ymax = std::max(yy[at(s.i0)], yy[at(s.i1)]) + pad;
    ymin = std::min(ymin, box.ymin);
    ymax = std::max(ymax, box.ymax);
  }
  // Horizontal stripes, each sorted by x. The count follows mapshaper.
  const int stripes = ymax > ymin ? std::max(1, static_cast<int>(std::ceil(trig::pow(n * 10.0, 0.6) / 40.0))) : 1;
  auto stripeOf = [&](double y) {
    if (stripes == 1) return 0;
    const int id = static_cast<int>((stripes - 1) * (y - ymin) / (ymax - ymin));
    return std::min(std::max(id, 0), stripes - 1);
  };
  std::vector<std::vector<int>> members(at(stripes));
  for (int i = 0; i < n; i++) {
    Box& box = boxes[at(i)];
    box.first = stripeOf(box.ymin);
    box.last = stripeOf(box.ymax);
    for (int s = box.first; s <= box.last; s++) members[at(s)].push_back(i);
  }
  for (int stripe = 0; stripe < stripes; stripe++) {
    std::vector<int>& ids = members[at(stripe)];
    std::sort(ids.begin(), ids.end(), [&](int a, int b) {
      if (boxes[at(a)].xmin != boxes[at(b)].xmin) return boxes[at(a)].xmin < boxes[at(b)].xmin;
      return a < b;
    });
    for (std::size_t i = 0; i < ids.size(); i++) {
      const Box& a = boxes[at(ids[i])];
      for (std::size_t j = i + 1; j < ids.size(); j++) {
        const Box& b = boxes[at(ids[j])];
        if (b.xmin > a.xmax) break;
        if (a.ymin > b.ymax || b.ymin > a.ymax) continue;
        // A pair that shares several stripes is reported in the first of them.
        if (std::max(a.first, b.first) != stripe) continue;
        if (!visit(std::min(ids[i], ids[j]), std::max(ids[i], ids[j]))) return;
      }
    }
  }
}

namespace {

// True for an arc without length, and for one that goes out and back along the same route.
bool isCollapsed(const ArcCollection& arcs, std::int32_t arc) {
  std::int32_t i = arcs.arcStart(arc);
  std::int32_t j = i + arcs.nn()[at(arc)] - 1;
  for (; i < j; i++, j--) {
    if (arcs.xx()[at(i)] != arcs.xx()[at(j)] || arcs.yy()[at(i)] != arcs.yy()[at(j)]) return false;
  }
  return true;
}

// Remove collapsed arcs, spikes and rings without area, which would divide the arcs that they
// touch. A ring that is removed leaves an empty part.
void cleanPaths(Dataset& dataset) {
  const ArcCollection& arcs = dataset.arcs;
  std::vector<char> collapsed(at(arcs.size()), 0);
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) collapsed[at(arc)] = isCollapsed(arcs, arc);
  for (Layer& layer : dataset.layers) {
    if (layer.type == GeometryType::Point) continue;
    for (Shape& shape : layer.shapes) {
      for (Part& part : shape.parts) {
        std::vector<std::int32_t> kept;
        const bool ring = layer.type == GeometryType::Polygon;
        for (std::int32_t id : part.arcs) {
          if (collapsed[at(absArcId(id))]) continue;
          if (ring && !kept.empty() && kept.back() == ~id) kept.pop_back();
          else kept.push_back(id);
        }
        // A line that goes out and back along the same route is not defective.
        if (!ring && kept.empty()) continue;
        if (ring) {
          std::size_t first = 0;
          while (kept.size() >= first + 2 && kept[first] == ~kept.back()) {
            kept.pop_back();
            first++;
          }
          kept.erase(kept.begin(), kept.begin() + static_cast<std::ptrdiff_t>(first));
          const std::vector<Pt> points = ringPoints(arcs, kept);
          double sum = 0;
          for (std::size_t i = 2; i < points.size(); i++) {
            sum += (points[i - 1].x - points[0].x) * (points[i].y - points[0].y) -
                   (points[i].x - points[0].x) * (points[i - 1].y - points[0].y);
          }
          if (sum == 0) kept.clear();
        }
        part.arcs.swap(kept);
      }
    }
  }
  dropUnusedArcs(dataset);
}

}  // namespace

int cutPaths(Dataset& dataset, double snapDistance, bool snap) {
  if (dataset.arcs.empty()) return 0;
  dataset.arcs.flatten();
  dropUnusedArcs(dataset);
  const Bounds bounds = dataset.arcs.bounds();
  if (bounds.empty) return 0;
  // Snapping has to reach further than touch detection. With equal distances, three
  // vertices can be too far apart to snap while each touches the segment between the
  // other two, and every pass then creates new touches.
  constexpr double kSnapRatio = 1.5;
  if (!(snapDistance > 0)) snapDistance = highPrecisionSnapInterval(bounds) * kSnapRatio;
  if (!snap) {
    dataset.arcs.dedupCoords();
    const int added = cutOnce(dataset, 0);
    dataset.arcs.dedupCoords();
    buildTopology(dataset);
    cleanPaths(dataset);
    return added;
  }
  int total = 0;
  // A cut point is rounded, which can bend a segment across its neighbor, so repeat.
  for (int pass = 0; pass < 10; pass++) {
    snapVertices(dataset.arcs, snapDistance);
    dataset.arcs.dedupCoords();
    const int added = cutOnce(dataset, snapDistance / kSnapRatio);
    total += added;
    if (added == 0) break;
  }
  dataset.arcs.dedupCoords();
  buildTopology(dataset);
  cleanPaths(dataset);
  return total;
}

PlanarGraph::PlanarGraph(const ArcCollection& arcs, const std::vector<char>& use) : arcTotal_(arcs.size()) {
  NodeIndex nodes;
  std::vector<Dart> darts;
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    if (at(arc) >= use.size() || !use[at(arc)]) continue;
    Dart dart;
    if (!readDart(arcs, arc, nodes, dart)) continue;
    darts.push_back(dart);
    std::swap(dart.from, dart.to);
    std::swap(dart.first, dart.last);
    darts.push_back(dart);
    halfArc_.push_back(arc);
    halfArc_.push_back(~arc);
  }
  faces_.emplace_back();
  const int n = static_cast<int>(darts.size());
  if (n == 0) return;
  const std::vector<std::vector<int>> outgoing = sortDarts(darts, nodes);

  // Walk every cycle.
  std::vector<int> next(at(n), -1);
  for (const std::vector<int>& edges : outgoing) {
    for (std::size_t i = 0; i < edges.size(); i++) next[at(edges[i] ^ 1)] = edges[(i + edges.size() - 1) % edges.size()];
  }
  std::vector<int> cycleOf(at(n), -1);
  std::vector<std::vector<int>> cycles;
  for (int i = 0; i < n; i++) {
    const int start = i ^ 1;  // the order in which mapshaper numbers its tiles
    if (cycleOf[at(start)] >= 0) continue;
    std::vector<int> cycle;
    for (int h = start; cycleOf[at(h)] < 0; h = next[at(h)]) {
      cycleOf[at(h)] = static_cast<int>(cycles.size());
      cycle.push_back(h);
    }
    cycles.push_back(std::move(cycle));
  }

  // Group nodes into connected components.
  std::vector<int> parent(nodes.points.size());
  std::iota(parent.begin(), parent.end(), 0);
  auto root = [&](int i) {
    while (parent[at(i)] != i) i = parent[at(i)] = parent[at(parent[at(i)])];
    return i;
  };
  for (int i = 0; i < n; i += 2) parent[at(root(darts[at(i)].from))] = root(darts[at(i)].to);

  // The lowest-left vertex of each component. It can fall inside an arc.
  struct Extreme {
    Pt point;
    int half = -1;      // a half-edge that passes through the point
    std::int32_t k = 0;  // its position in the arc
  };
  std::unordered_map<int, Extreme> extremes;
  struct Edge {
    Pt left, right;
    int above = 0;  // the half-edge that runs left to right
  };
  std::vector<Edge> edges;
  for (int i = 0; i < n; i += 2) {
    const std::int32_t arc = halfArc_[at(i)];
    const std::int32_t start = arcs.arcStart(arc);
    Extreme& extreme = extremes[root(darts[at(i)].from)];
    for (std::int32_t k = 0; k < arcs.nn()[at(arc)]; k++) {
      const Pt p{arcs.xx()[at(start + k)], arcs.yy()[at(start + k)]};
      if (extreme.half < 0 || p.x < extreme.point.x || (p.x == extreme.point.x && p.y < extreme.point.y)) {
        extreme = {p, i, k};
      }
      if (k == 0) continue;
      const Pt q{arcs.xx()[at(start + k - 1)], arcs.yy()[at(start + k - 1)]};
      if (q.x < p.x) edges.push_back({q, p, i});
      else if (p.x < q.x) edges.push_back({p, q, i ^ 1});
    }
  }

  // The space around a component is on the clockwise side of its first edge at that
  // vertex, which makes the outer cycle exact even for a component with no area.
  struct Component {
    Pt point;
    int cycle = 0;
    int below = -1;  // the half-edge under the vertex
  };
  std::vector<Component> components;
  for (const auto& entry : extremes) {
    const Extreme& extreme = entry.second;
    const std::int32_t arc = halfArc_[at(extreme.half)];
    const std::int32_t start = arcs.arcStart(arc);
    const std::int32_t len = arcs.nn()[at(arc)];
    int outer = -1;
    if (extreme.k > 0 && extreme.k < len - 1) {
      const Pt before{arcs.xx()[at(start + extreme.k - 1)], arcs.yy()[at(start + extreme.k - 1)]};
      const Pt after{arcs.xx()[at(start + extreme.k + 1)], arcs.yy()[at(start + extreme.k + 1)]};
      // Turning left around the vertex puts the inside on the left.
      const int turn = orientExact(before.x, before.y, extreme.point.x, extreme.point.y, after.x, after.y);
      outer = turn > 0 ? extreme.half ^ 1 : extreme.half;
    } else {
      // Every edge leaves to the right. The last one counterclockwise from straight
      // down has the outside on its left.
      const std::vector<int>& around = outgoing[at(nodes.ids.at(extreme.point))];
      outer = around.front();
      for (int h : around) {
        const Pt& a = darts[at(outer)].first;
        const Pt& b = darts[at(h)].first;
        if (orientExact(extreme.point.x, extreme.point.y, a.x, a.y, b.x, b.y) > 0) outer = h;
      }
    }
    components.push_back({extreme.point, cycleOf[at(outer)], -1});
  }
  std::sort(components.begin(), components.end(), [](const Component& a, const Component& b) {
    return a.point.x != b.point.x ? a.point.x < b.point.x : a.point.y < b.point.y;
  });

  if (components.size() > 1) {
    // Look straight down from each vertex, using vertical strips of edges.
    double xmin = edges.empty() ? 0 : edges[0].left.x;
    double xmax = xmin;
    for (const Edge& edge : edges) {
      xmin = std::min(xmin, edge.left.x);
      xmax = std::max(xmax, edge.right.x);
    }
    const int strips = xmax > xmin ? std::max(1, static_cast<int>(std::sqrt(static_cast<double>(edges.size())))) : 1;
    auto stripOf = [&](double x) {
      if (strips == 1) return 0;
      return std::min(std::max(static_cast<int>((x - xmin) / (xmax - xmin) * strips), 0), strips - 1);
    };
    std::vector<char> wanted(at(strips), 0);
    for (const Component& component : components) wanted[at(stripOf(component.point.x))] = 1;
    std::vector<std::vector<int>> members(at(strips));
    for (int i = 0; i < static_cast<int>(edges.size()); i++) {
      for (int s = stripOf(edges[at(i)].left.x); s <= stripOf(edges[at(i)].right.x); s++) {
        if (wanted[at(s)]) members[at(s)].push_back(i);
      }
    }
    // Both edges span the same x and do not cross.
    auto higher = [](const Edge& a, const Edge& b) {
      if (a.left.x == b.left.x && a.left.y != b.left.y) return a.left.y > b.left.y;
      if (a.left.x < b.left.x) {
        int side = orientExact(a.left.x, a.left.y, a.right.x, a.right.y, b.left.x, b.left.y);
        if (side == 0) side = orientExact(a.left.x, a.left.y, a.right.x, a.right.y, b.right.x, b.right.y);
        return side < 0;
      }
      int side = orientExact(b.left.x, b.left.y, b.right.x, b.right.y, a.left.x, a.left.y);
      if (side == 0) side = orientExact(b.left.x, b.left.y, b.right.x, b.right.y, a.right.x, a.right.y);
      return side > 0;
    };
    for (Component& component : components) {
      const Pt& p = component.point;
      int best = -1;
      for (int id : members[at(stripOf(p.x))]) {
        const Edge& edge = edges[at(id)];
        if (edge.left.x > p.x || edge.right.x <= p.x) continue;
        if (std::min(edge.left.y, edge.right.y) > p.y) continue;
        if (orientExact(edge.left.x, edge.left.y, edge.right.x, edge.right.y, p.x, p.y) <= 0) continue;
        if (best < 0 || higher(edge, edges[at(best)])) best = id;
      }
      if (best >= 0) component.below = edges[at(best)].above;
    }
  }

  // Every cycle is the outer ring of a face, except the one around each component.
  std::vector<int> cycleFace(cycles.size(), -1);
  std::vector<char> surrounds(cycles.size(), 0);
  for (const Component& component : components) surrounds[at(component.cycle)] = 1;
  for (std::size_t c = 0; c < cycles.size(); c++) {
    if (surrounds[c]) continue;
    cycleFace[c] = static_cast<int>(faces_.size());
    faces_.push_back({cycles[c]});
  }
  // The edge below a vertex belongs to a component further left, which is already placed.
  for (const Component& component : components) {
    const int below = component.below < 0 ? kOutside : cycleFace[at(cycleOf[at(component.below)])];
    const int face = below < 0 ? kOutside : below;
    cycleFace[at(component.cycle)] = face;
    faces_[at(face)].push_back(cycles[at(component.cycle)]);
  }
  halfFace_.resize(at(n));
  for (int h = 0; h < n; h++) halfFace_[at(h)] = cycleFace[at(cycleOf[at(h)])];
}

std::vector<std::vector<int>> PlanarGraph::coveringShapes(const ArcCollection& arcs,
                                                          const std::vector<const Shape*>& shapes) const {
  // Winding numbers, by ascending shape index. Zeros are left out.
  using Windings = std::vector<std::pair<int, int>>;
  auto add = [](Windings& list, int shape, int count) {
    const auto pos = std::lower_bound(list.begin(), list.end(), std::make_pair(shape, std::numeric_limits<int>::min()));
    if (pos == list.end() || pos->first != shape) list.insert(pos, {shape, count});
    else if (pos->second + count == 0) list.erase(pos);
    else pos->second += count;
  };
  // How many times each shape uses an arc, minus the times it uses the arc in reverse.
  std::vector<Windings> uses(at(arcTotal_));
  for (int s = 0; s < static_cast<int>(shapes.size()); s++) {
    const Shape& shape = *shapes[at(s)];
    for (int p = 0; p < static_cast<int>(shape.parts.size()); p++) {
      const std::vector<std::int32_t>& ids = shape.parts[at(p)].arcs;
      const bool shell = p == 0 || std::find(shape.groupStarts.begin(), shape.groupStarts.end(), p) != shape.groupStarts.end();
      const std::vector<Pt> points = ringPoints(arcs, ids);
      double turn = 0;
      for (std::size_t i = 2; i < points.size(); i++) {
        turn += (points[i - 1].x - points[0].x) * (points[i].y - points[0].y) -
                (points[i].x - points[0].x) * (points[i - 1].y - points[0].y);
      }
      // Shells count as clockwise and holes as counterclockwise, however they are stored.
      const bool flip = turn != 0 && (turn > 0) == shell;
      for (std::int32_t id : ids) add(uses[at(absArcId(id))], s, (id < 0) == flip ? 1 : -1);
    }
  }

  std::vector<Windings> windings(faces_.size());
  std::vector<char> seen(faces_.size(), 0);
  std::vector<int> stack{kOutside};
  seen[kOutside] = 1;
  while (!stack.empty()) {
    const int face = stack.back();
    stack.pop_back();
    for (const std::vector<int>& cycle : faces_[at(face)]) {
      for (int h : cycle) {
        const int other = halfFace_[at(h ^ 1)];
        if (seen[at(other)]) continue;
        seen[at(other)] = 1;
        windings[at(other)] = windings[at(face)];
        // The other face is to the right of h, which is inside a clockwise ring.
        const std::int32_t id = halfArc_[at(h)];
        for (const auto& use : uses[at(absArcId(id))]) add(windings[at(other)], use.first, id < 0 ? -use.second : use.second);
        stack.push_back(other);
      }
    }
  }

  std::vector<std::vector<int>> covering(faces_.size());
  for (std::size_t face = 1; face < faces_.size(); face++) {
    for (const auto& winding : windings[face]) {
      if (winding.second > 0) covering[face].push_back(winding.first);
    }
  }
  return covering;
}

std::vector<std::vector<int>> PlanarGraph::clockwiseCycles(int face) const {
  auto lower = [&](int a, int b) { return absArcId(halfArc_[at(a)]) < absArcId(halfArc_[at(b)]); };
  std::vector<std::vector<int>> cycles = faces_[at(face)];
  for (std::vector<int>& cycle : cycles) {
    std::reverse(cycle.begin(), cycle.end());
    std::rotate(cycle.begin(), std::min_element(cycle.begin(), cycle.end(), lower), cycle.end());
  }
  if (cycles.size() > 2) {
    std::sort(cycles.begin() + 1, cycles.end(), [&](const auto& a, const auto& b) { return lower(a[0], b[0]); });
  }
  return cycles;
}

std::vector<std::vector<std::int32_t>> PlanarGraph::ringsOf(int face) const {
  std::vector<std::vector<std::int32_t>> rings;
  for (const std::vector<int>& cycle : clockwiseCycles(face)) {
    rings.emplace_back();
    for (int h : cycle) rings.back().push_back(~halfArc_[at(h)]);
  }
  return rings;
}

std::vector<std::int32_t> PlanarGraph::boundaryOf(const std::vector<int>& faces, const std::vector<char>& marked) const {
  std::vector<std::int32_t> shells;
  std::vector<std::int32_t> holes;
  for (int face : faces) {
    std::vector<std::int32_t>* ids = &shells;
    for (const std::vector<int>& cycle : clockwiseCycles(face)) {
      for (int h : cycle) {
        if (!marked[at(halfFace_[at(h ^ 1)])]) ids->push_back(halfArc_[at(h)]);
      }
      ids = &holes;
    }
  }
  shells.insert(shells.end(), holes.begin(), holes.end());
  return shells;
}

std::vector<int> PlanarGraph::facesAlong(const ArcCollection& arcs, const Shape& shape, const std::vector<int>& faces) const {
  auto slot = [](std::int32_t id) { return at(absArcId(id)) * 2 + (id < 0 ? 1 : 0); };
  // The face inside each arc, for rings that run clockwise, and the marks of each arc.
  std::unordered_map<std::size_t, int> inside;
  std::unordered_map<int, std::vector<std::vector<std::int32_t>>> rings;
  for (int face : faces) {
    for (const auto& ring : rings.emplace(face, ringsOf(face)).first->second) {
      for (std::int32_t id : ring) inside[slot(id)] = face;
    }
  }
  // Rings that touch themselves or each other are followed last, by ascending arc id.
  std::vector<char> tangled(shape.parts.size(), 0);
  NodeIndex nodes;
  std::unordered_map<int, std::size_t> visitor;
  for (std::size_t p = 0; p < shape.parts.size(); p++) {
    for (std::int32_t id : shape.parts[p].arcs) {
      Dart dart;
      if (!readDart(arcs, id, nodes, dart)) continue;
      const auto entry = visitor.emplace(dart.to, p);
      if (!entry.second) tangled[p] = tangled[entry.first->second] = 1;
    }
  }
  std::unordered_set<std::int32_t> borders;
  std::vector<std::vector<std::int32_t>> shells;
  std::vector<std::int32_t> last;
  for (std::size_t p = 0; p < shape.parts.size(); p++) {
    const std::vector<std::int32_t>& ids = shape.parts[p].arcs;
    if (tangled[p]) {
      last.insert(last.end(), ids.begin(), ids.end());
    } else if (ringDirection(ringPoints(arcs, ids)) < 0) {
      shells.push_back(ids);
    } else {
      for (std::int32_t id : ids) borders.insert(absArcId(id));
    }
  }
  // An arc that is used equally in both directions is not part of the outline.
  std::unordered_map<std::int32_t, int> uses;
  for (std::int32_t id : last) uses[absArcId(id)] += id < 0 ? -1 : 1;
  last.erase(std::remove_if(last.begin(), last.end(), [&](std::int32_t id) { return uses[absArcId(id)] == 0; }), last.end());
  std::sort(last.begin(), last.end(), [](std::int32_t a, std::int32_t b) { return absArcId(a) > absArcId(b); });
  shells.push_back(std::move(last));
  std::vector<int> order;
  std::unordered_set<int> taken;
  for (const std::vector<std::int32_t>& shell : shells) {
    std::unordered_set<std::int32_t> ring;
    for (std::int32_t id : shell) ring.insert(absArcId(id));
    std::unordered_set<int> seen;
    std::vector<std::int32_t> stack = shell;
    while (!stack.empty()) {
      const auto found = inside.find(slot(stack.back()));
      stack.pop_back();
      if (found == inside.end() || !seen.insert(found->second).second) continue;
      if (taken.insert(found->second).second) order.push_back(found->second);
      for (const auto& tile : rings[found->second]) {
        for (std::int32_t id : tile) {
          if (!ring.count(absArcId(id)) && !borders.count(absArcId(id))) stack.push_back(~id);
        }
      }
    }
  }
  for (int face : faces) {
    if (taken.insert(face).second) order.push_back(face);
  }
  return order;
}

void markLayerArcs(const Layer& layer, std::vector<char>& use) {
  for (const Shape& shape : layer.shapes) {
    for (const Part& part : shape.parts) {
      for (std::int32_t id : part.arcs) {
        if (at(absArcId(id)) < use.size()) use[at(absArcId(id))] = 1;
      }
    }
  }
}

std::vector<std::vector<std::vector<std::int32_t>>> linkPolygons(const ArcCollection& arcs,
                                                                 const std::vector<std::int32_t>& directed) {
  NodeIndex nodes;
  std::vector<Dart> darts;
  std::vector<std::int32_t> ids;
  for (std::int32_t id : directed) {
    Dart dart;
    if (!readDart(arcs, id, nodes, dart)) continue;
    darts.push_back(dart);
    ids.push_back(id);
  }
  const std::vector<std::vector<int>> outgoing = sortDarts(darts, nodes);

  std::vector<LinkedRing> shells;
  std::vector<LinkedRing> holes;
  auto finish = [&](std::vector<int> path) {
    LinkedRing ring;
    std::rotate(path.begin(), std::min_element(path.begin(), path.end()), path.end());
    for (int i : path) ring.ids.push_back(ids[at(i)]);
    ring.points = ringPoints(arcs, ring.ids);
    const int direction = ringDirection(ring.points);
    if (direction == 0) return;
    ring.bounds = boundsOf(ring.points);
    (direction > 0 ? shells : holes).push_back(std::move(ring));
  };
  std::vector<char> used(darts.size(), 0);
  std::vector<int> position(nodes.points.size(), -1);
  for (int start = 0; start < static_cast<int>(darts.size()); start++) {
    if (used[at(start)]) continue;
    // A ring that returns to a node it has already visited is split there, so a hole
    // that touches the shell at one point becomes a ring of its own.
    std::vector<int> path;
    for (int i = start; i >= 0 && !used[at(i)];) {
      used[at(i)] = 1;
      position[at(darts[at(i)].from)] = static_cast<int>(path.size());
      path.push_back(i);
      const int node = darts[at(i)].to;
      const int back = position[at(node)];
      if (back >= 0) {
        const std::vector<int> loop(path.begin() + back, path.end());
        for (int j : loop) position[at(darts[at(j)].from)] = -1;
        path.resize(at(back));
        finish(loop);
      }
      const std::vector<int>& edges = outgoing[at(node)];
      i = edges.empty() ? -1 : nextDart(darts[at(i)], edges, darts, nodes.points[at(node)]);
    }
    for (int i : path) position[at(darts[at(i)].from)] = -1;
  }

  return nestRings(shells, holes);
}

Shape shapeFromRings(const ArcCollection& arcs, const std::vector<std::vector<std::int32_t>>& rings) {
  std::vector<LinkedRing> shells;
  std::vector<LinkedRing> holes;
  for (const std::vector<std::int32_t>& ids : rings) {
    if (ids.empty()) continue;
    // linkPolygons has the interior on the left, so turn the rings around.
    LinkedRing ring;
    ring.ids.push_back(~ids[0]);
    for (std::size_t i = ids.size(); i-- > 1;) ring.ids.push_back(~ids[i]);
    ring.points = ringPoints(arcs, ring.ids);
    ring.bounds = boundsOf(ring.points);
    double turn = 0;
    for (std::size_t i = 2; i < ring.points.size(); i++) {
      const Pt& o = ring.points[0];
      const Pt& a = ring.points[i - 1];
      const Pt& b = ring.points[i];
      turn += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
    }
    if (turn != 0) (turn > 0 ? shells : holes).push_back(std::move(ring));
  }
  return polygonShape(nestRings(shells, holes));
}

Shape polygonShape(const std::vector<std::vector<std::vector<std::int32_t>>>& polygons) {
  Shape shape;
  for (const auto& polygon : polygons) {
    shape.groupStarts.push_back(static_cast<int>(shape.parts.size()));
    for (const std::vector<std::int32_t>& ring : polygon) {
      Part part;
      part.arcs.push_back(~ring[0]);
      for (std::size_t i = ring.size(); i-- > 1;) part.arcs.push_back(~ring[i]);
      shape.parts.push_back(std::move(part));
    }
  }
  shape.multi = polygons.size() > 1;
  return shape;
}

// --- gaps ------------------------------------------------------------------------

// Ported from mapshaper-close-gaps.mjs, mapshaper-partition-gaps.mjs and
// mapshaper-slivers.mjs.

namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();
// A fraction of the median segment length: the narrowest gap worth dividing.
constexpr double kGapWidthSegmentFraction = 0.01;

struct PtHash {
  std::size_t operator()(const Pt& p) const {
    return std::hash<double>{}(p.x) * 31 + std::hash<double>{}(p.y);
  }
};

double greatCircleDistance(const Pt& a, const Pt& b) {
  const double phi1 = a.y * geom::kDegToRad;
  const double phi2 = b.y * geom::kDegToRad;
  const double s1 = trig::sin((phi2 - phi1) / 2);
  const double s2 = trig::sin((b.x - a.x) * geom::kDegToRad / 2);
  const double h = s1 * s1 + trig::cos(phi1) * trig::cos(phi2) * s2 * s2;
  return 2 * trig::atan2(std::sqrt(h), std::sqrt(1 - h)) * geom::kWgs84Radius;
}

// Good enough for points that are close together, and faster.
double localDistance(const Pt& a, const Pt& b, bool spherical) {
  if (!spherical) return std::hypot(b.x - a.x, b.y - a.y);
  const double dx = (b.x - a.x) * trig::cos(a.y * geom::kDegToRad);
  const double dy = b.y - a.y;
  return geom::degreesToMeters(std::sqrt(dx * dx + dy * dy));
}

Pt vertexOf(const ArcCollection& arcs, std::int32_t i) { return {arcs.xx()[at(i)], arcs.yy()[at(i)]}; }

// Vertices of a path. Arcs share their endpoints, which are listed once.
std::vector<Pt> pathVertices(const ArcCollection& arcs, const std::vector<std::int32_t>& ids) {
  std::vector<double> xs;
  std::vector<double> ys;
  for (std::int32_t id : ids) arcs.appendPoints(id, xs, ys, !xs.empty(), false);
  std::vector<Pt> points;
  points.reserve(xs.size());
  for (std::size_t i = 0; i < xs.size(); i++) points.push_back({xs[i], ys[i]});
  return points;
}

double planarArea(const std::vector<Pt>& ring) {
  double sum = 0;
  for (std::size_t i = 2; i < ring.size(); i++) {
    sum += (ring[i - 1].x - ring[0].x) * (ring[i].y - ring[0].y) - (ring[i].x - ring[0].x) * (ring[i - 1].y - ring[0].y);
  }
  return sum / 2;
}

double planarLength(const std::vector<Pt>& path) {
  double sum = 0;
  for (std::size_t i = 1; i < path.size(); i++) sum += localDistance(path[i - 1], path[i], false);
  return sum;
}

double roundToSignificantDigits(double value, int digits) {
  if (!std::isfinite(value)) return 0;
  char text[40];
  std::snprintf(text, sizeof(text), "%.*e", digits - 1, value);
  return std::strtod(text, nullptr);
}

// Median length of the segments of every ring.
double medianSegmentLength(const Layer& layer, const ArcCollection& arcs) {
  const bool spherical = !arcs.isPlanar();
  std::vector<double> lengths;
  for (const Shape& shape : layer.shapes) {
    for (const Part& part : shape.parts) {
      for (std::int32_t id : part.arcs) {
        const std::vector<Pt> points = pathVertices(arcs, {id});
        for (std::size_t i = 1; i < points.size(); i++) {
          const double len = localDistance(points[i - 1], points[i], spherical);
          if (len > 0 && std::isfinite(len)) lengths.push_back(len);
        }
      }
    }
  }
  if (lengths.empty()) return 0;
  const auto middle = lengths.begin() + static_cast<std::ptrdiff_t>(lengths.size() / 2);
  std::nth_element(lengths.begin(), middle, lengths.end());
  return *middle;
}

// Finds the boxes that overlap a rectangle. Works best if neighboring boxes in the list
// are close together, as the segments of a path are.
class BoxIndex {
 public:
  void add(const Pt& a, const Pt& b) {
    boxes_.push_back({std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y)});
  }

  void finish() {
    starts_.assign(1, 0);
    std::size_t begin = 0;
    std::size_t end = boxes_.size();
    while (end - begin > 1) {
      starts_.push_back(end);
      for (std::size_t i = begin; i < end; i += kFanout) {
        Box box = boxes_[i];
        for (std::size_t j = i + 1; j < std::min(end, i + kFanout); j++) {
          box.x0 = std::min(box.x0, boxes_[j].x0);
          box.y0 = std::min(box.y0, boxes_[j].y0);
          box.x1 = std::max(box.x1, boxes_[j].x1);
          box.y1 = std::max(box.y1, boxes_[j].y1);
        }
        boxes_.push_back(box);
      }
      begin = end;
      end = boxes_.size();
    }
  }

  // Calls visit(i) for each box, in list order.
  template <typename Visit>
  void search(double x0, double y0, double x1, double y1, Visit visit) const {
    if (!boxes_.empty()) search(starts_.size() - 1, 0, {x0, y0, x1, y1}, visit);
  }

 private:
  static constexpr std::size_t kFanout = 8;
  struct Box {
    double x0, y0, x1, y1;
  };

  template <typename Visit>
  void search(std::size_t level, std::size_t i, const Box& q, Visit& visit) const {
    const Box& box = boxes_[starts_[level] + i];
    if (box.x0 > q.x1 || box.x1 < q.x0 || box.y0 > q.y1 || box.y1 < q.y0) return;
    if (level == 0) {
      visit(static_cast<int>(i));
      return;
    }
    const std::size_t count = starts_[level] - starts_[level - 1];
    for (std::size_t j = i * kFanout; j < std::min(count, (i + 1) * kFanout); j++) search(level - 1, j, q, visit);
  }

  std::vector<Box> boxes_;
  std::vector<std::size_t> starts_;
};

// ---- Seams: stretches where the boundaries of two polygons run close together ----

struct Vertex {
  Pt p;
  std::int32_t i = 0;  // index in the arc collection
  int arc = 0;
  int k = 0;  // position in the arc
  int owner = 0;
};

struct Seed {
  Vertex a;
  Vertex b;
};

struct Seam {
  int arcA = 0;
  int arcB = 0;
  int loA = 0;
  int hiA = 0;
  int loB = 0;
  int hiB = 0;
  double lengthA = 0;
  double lengthB = 0;
};

using ArcPair = std::pair<int, int>;

ArcPair arcPair(int a, int b) { return {std::min(a, b), std::max(a, b)}; }

Pt searchPad(double distance, double lat, bool spherical) {
  if (!spherical) return {distance, distance};
  const double deg = distance / geom::kWgs84Radius * geom::kRadToDeg;
  return {deg / std::max(trig::cos(lat * geom::kDegToRad), 0.01), deg};
}

// Finds the nearest point on an arc. An index is made for each arc that is searched.
class ArcFootpoints {
 public:
  ArcFootpoints(const std::unordered_map<int, std::vector<Vertex>>& sides, bool spherical)
      : sides_(sides), spherical_(spherical) {}

  bool closest(const Pt& p, int arc, double maxDist, Pt* foot = nullptr, double* footDistance = nullptr) {
    const std::vector<Vertex>& side = sides_.at(arc);
    if (side.size() < 2) return false;
    auto found = indexes_.find(arc);
    if (found == indexes_.end()) {
      found = indexes_.emplace(arc, BoxIndex{}).first;
      for (std::size_t i = 1; i < side.size(); i++) found->second.add(side[i - 1].p, side[i].p);
      found->second.finish();
    }
    const Pt pad = searchPad(maxDist, p.y, spherical_);
    double best = kInfinity;
    Pt nearest;
    found->second.search(p.x - pad.x, p.y - pad.y, p.x + pad.x, p.y + pad.y, [&](int i) {
      const Pt& a = side[at(i)].p;
      const double dx = side[at(i) + 1].p.x - a.x;
      const double dy = side[at(i) + 1].p.y - a.y;
      const double len2 = dx * dx + dy * dy;
      const double t = len2 > 0 ? std::min(1.0, std::max(0.0, ((p.x - a.x) * dx + (p.y - a.y) * dy) / len2)) : 0;
      const Pt q{a.x + t * dx, a.y + t * dy};
      const double d2 = geom::distanceSq(p.x, p.y, q.x, q.y);
      if (d2 < best) {
        best = d2;
        nearest = q;
      }
    });
    if (best == kInfinity) return false;
    const double distance = localDistance(p, nearest, spherical_);
    if (!(distance <= maxDist)) return false;
    if (foot) *foot = nearest;
    if (footDistance) *footDistance = distance;
    return true;
  }

 private:
  const std::unordered_map<int, std::vector<Vertex>>& sides_;
  std::unordered_map<int, BoxIndex> indexes_;
  bool spherical_;
};

bool containsSeed(const std::vector<Seam>& seams, const Seed& seed) {
  auto inside = [](int k, int lo, int hi) { return k >= lo && k <= hi; };
  for (const Seam& seam : seams) {
    if (seed.a.arc == seam.arcA && seed.b.arc == seam.arcB && inside(seed.a.k, seam.loA, seam.hiA) &&
        inside(seed.b.k, seam.loB, seam.hiB)) {
      return true;
    }
    if (seed.a.arc == seam.arcB && seed.b.arc == seam.arcA && inside(seed.a.k, seam.loB, seam.hiB) &&
        inside(seed.b.k, seam.loA, seam.hiA)) {
      return true;
    }
  }
  return false;
}

struct SeamSearch {
  std::vector<Seam> seams;
  std::vector<Seed> seeds;
  std::unordered_map<int, std::vector<Vertex>> sides;  // vertices by arc
};

// Pairs of vertices on different polygons that are each other's nearest.
std::vector<Seed> findSeeds(const std::vector<Vertex>& vertices, double distance, bool spherical) {
  BoxIndex index;
  for (const Vertex& v : vertices) index.add(v.p, v.p);
  index.finish();
  std::vector<int> nearest(vertices.size(), -1);
  std::vector<double> distances(vertices.size(), kInfinity);
  for (std::size_t i = 0; i < vertices.size(); i++) {
    const Vertex& a = vertices[i];
    const Pt pad = searchPad(distance, a.p.y, spherical);
    index.search(a.p.x - pad.x, a.p.y - pad.y, a.p.x + pad.x, a.p.y + pad.y, [&](int j) {
      const Vertex& b = vertices[at(j)];
      if (b.owner == a.owner || b.arc == a.arc) return;
      const double d = localDistance(a.p, b.p, spherical);
      if (d <= distance && d < distances[i]) {
        distances[i] = d;
        nearest[i] = j;
      }
    });
  }
  std::vector<Seed> seeds;
  for (std::size_t i = 0; i < vertices.size(); i++) {
    const int j = nearest[i];
    if (j < static_cast<int>(i) || !(distances[i] > 0) || nearest[at(j)] != static_cast<int>(i)) continue;
    seeds.push_back({vertices[i], vertices[at(j)]});
  }
  return seeds;
}

// Grow a seam along both arcs from every seed, as far as each vertex is within `distance`
// of the other arc.
std::vector<Seam> growSeams(const SeamSearch& search, ArcFootpoints& footpoints, double distance, bool spherical,
                            double minLength) {
  struct Range {
    int lo = -1;
    int hi = -1;
    double length = 0;
  };
  auto expand = [&](int arc, int k, int other) {
    const std::vector<Vertex>& side = search.sides.at(arc);
    Range range;
    if (!footpoints.closest(side[at(k)].p, other, distance)) return range;
    range.lo = range.hi = k;
    while (range.lo > 0 && footpoints.closest(side[at(range.lo - 1)].p, other, distance)) range.lo--;
    while (range.hi + 1 < static_cast<int>(side.size()) && footpoints.closest(side[at(range.hi + 1)].p, other, distance)) {
      range.hi++;
    }
    for (int i = range.lo; i < range.hi; i++) range.length += localDistance(side[at(i)].p, side[at(i + 1)].p, spherical);
    return range;
  };
  std::map<ArcPair, std::vector<Seam>> grown;
  std::vector<Seam> seams;
  std::map<ArcPair, std::vector<std::size_t>> kept;
  for (const Seed& seed : search.seeds) {
    const ArcPair key = arcPair(seed.a.arc, seed.b.arc);
    // Seams that are too short are remembered too, so they are not walked again.
    if (containsSeed(grown[key], seed)) continue;
    Range a = expand(seed.a.arc, seed.a.k, seed.b.arc);
    Range b = expand(seed.b.arc, seed.b.k, seed.a.arc);
    if (a.lo < 0 || b.lo < 0) continue;
    if (seed.a.arc > seed.b.arc) std::swap(a, b);
    const Seam seam{key.first, key.second, a.lo, a.hi, b.lo, b.hi, a.length, b.length};
    grown[key].push_back(seam);
    if (a.length < minLength || b.length < minLength) continue;
    bool merged = false;
    for (std::size_t i : kept[key]) {
      Seam& other = seams[i];
      if (other.loA > seam.hiA || seam.loA > other.hiA || other.loB > seam.hiB || seam.loB > other.hiB) continue;
      other.loA = std::min(other.loA, seam.loA);
      other.hiA = std::max(other.hiA, seam.hiA);
      other.loB = std::min(other.loB, seam.loB);
      other.hiB = std::max(other.hiB, seam.hiB);
      other.lengthA = std::max(other.lengthA, seam.lengthA);
      other.lengthB = std::max(other.lengthB, seam.lengthB);
      merged = true;
      break;
    }
    if (merged) continue;
    kept[key].push_back(seams.size());
    seams.push_back(seam);
  }
  return seams;
}

// Look for seams between arcs that belong to one polygon each. keepArc, if it is not
// empty, flags the arcs to consider.
SeamSearch findSeams(const Layer& layer, const ArcCollection& arcs, double searchDistance,
                     const std::vector<char>& keepArc) {
  std::vector<int> owner(at(arcs.size()), -1);
  std::vector<char> shared(at(arcs.size()), 0);
  for (int s = 0; s < static_cast<int>(layer.shapes.size()); s++) {
    for (const Part& part : layer.shapes[at(s)].parts) {
      for (std::int32_t id : part.arcs) {
        int& first = owner[at(absArcId(id))];
        if (first == -1) first = s;
        else if (first != s) shared[at(absArcId(id))] = 1;
      }
    }
  }
  SeamSearch search;
  std::vector<Vertex> vertices;
  for (int arc = 0; arc < arcs.size(); arc++) {
    if (owner[at(arc)] < 0 || shared[at(arc)] || (!keepArc.empty() && !keepArc[at(arc)])) continue;
    const std::int32_t start = arcs.arcStart(arc);
    std::vector<Vertex>& side = search.sides[arc];
    for (int k = 0; k < arcs.nn()[at(arc)]; k++) {
      side.push_back({vertexOf(arcs, start + k), start + k, arc, k, owner[at(arc)]});
    }
    vertices.insert(vertices.end(), side.begin(), side.end());
  }
  if (vertices.size() >= 4) search.seeds = findSeeds(vertices, searchDistance, !arcs.isPlanar());
  return search;
}

using Targets = std::unordered_map<Pt, Pt, PtHash>;

Pt midpoint(const Pt& a, const Pt& b) { return {(a.x + b.x) / 2, (a.y + b.y) / 2}; }

// Move every vertex that has the coordinates of a target, so arcs stay connected.
void applyTargets(Dataset& dataset, const Targets& targets) {
  std::vector<double>& xx = dataset.arcs.xx();
  std::vector<double>& yy = dataset.arcs.yy();
  for (std::size_t i = 0; i < xx.size(); i++) {
    const auto found = targets.find({xx[i], yy[i]});
    if (found == targets.end()) continue;
    xx[i] = found->second.x;
    yy[i] = found->second.y;
  }
  dataset.arcs.dedupCoords();
  buildTopology(dataset);
}

// ---- Dividing gaps ----

constexpr int kMinGapOwners = 3;
// How far to look for the opposite side of a gap, as a multiple of its mean width.
constexpr double kMaxFacingDistance = 16;
// Facing points this close together are combined, relative to the local width.
constexpr double kFacingTolerance = 0.25;
// How far a dividing line may be from the middle of the gap, relative to the local width.
constexpr double kMaxFacingOffset = 0.12;
constexpr double kMaxSlantingOffset = 0.3;
constexpr int kMaxStraightenedPoints = 100;

struct GapPoint {
  Pt p;       // source coordinates
  Pt local;   // coordinates with the same scale in both directions
  std::vector<int> owners;
};

struct GapBoundary {
  std::vector<GapPoint> points;
  std::vector<int> ring;       // point ids
  std::vector<int> segOwners;  // the polygon along the segment that follows each ring point
  std::set<std::pair<int, int>> facing;
};

struct GapArc {
  std::int32_t id = 0;
  int owner = -1;
};

double distance(const GapPoint& a, const GapPoint& b) {
  return std::hypot(a.local.x - b.local.x, a.local.y - b.local.y);
}

bool hasOwner(const GapPoint& point, int owner) {
  return std::find(point.owners.begin(), point.owners.end(), owner) != point.owners.end();
}

GapBoundary gapBoundary(const std::vector<GapArc>& tile, const ArcCollection& arcs) {
  GapBoundary boundary;
  std::vector<std::vector<Pt>> paths;
  Bounds bounds;
  int owner = -1;
  for (const GapArc& arc : tile) {
    paths.push_back(pathVertices(arcs, {arc.id}));
    for (const Pt& p : paths.back()) bounds.add(p.x, p.y);
    if (arc.owner >= 0) owner = arc.owner;
  }
  const double kx = arcs.isPlanar() ? 1 : trig::cos((bounds.ymin + bounds.ymax) / 2 * geom::kDegToRad);
  std::unordered_map<Pt, int, PtHash> ids;
  std::vector<int>& ring = boundary.ring;
  for (std::size_t i = 0; i < tile.size(); i++) {
    // An arc without a neighbor goes with the one before it.
    if (tile[i].owner >= 0) owner = tile[i].owner;
    for (const Pt& p : paths[i]) {
      const auto entry = ids.emplace(p, static_cast<int>(boundary.points.size()));
      if (entry.second) boundary.points.push_back({p, {(p.x - bounds.xmin) * kx, p.y - bounds.ymin}, {}});
      if (!ring.empty() && ring.back() == entry.first->second) {
        boundary.segOwners.back() = owner;  // the first vertex of the next arc
      } else {
        ring.push_back(entry.first->second);
        boundary.segOwners.push_back(owner);
      }
    }
  }
  if (ring.size() > 1 && ring.front() == ring.back()) {
    ring.pop_back();
    boundary.segOwners.pop_back();
  }
  for (std::size_t i = 0; i < ring.size(); i++) {
    GapPoint& point = boundary.points[at(ring[i])];
    for (int id : {boundary.segOwners[i], boundary.segOwners[(i == 0 ? ring.size() : i) - 1]}) {
      if (!hasOwner(point, id)) point.owners.push_back(id);
    }
  }
  return boundary;
}

// Add the point directly across the gap from each vertex, so the triangles connect opposite
// points even if one side of the gap has far fewer vertices than the other.
GapBoundary addFacingPoints(const GapBoundary& boundary, double maxDist) {
  struct Addition {
    double t;
    double dist;
    int from;
  };
  GapBoundary out;
  out.points = boundary.points;
  const std::vector<int>& ring = boundary.ring;
  const int n = static_cast<int>(ring.size());
  auto pointAt = [&](int i) -> const GapPoint& { return boundary.points[at(ring[at(i % n)])]; };
  BoxIndex index;
  for (int i = 0; i < n; i++) index.add(pointAt(i).local, pointAt(i + 1).local);
  index.finish();
  std::vector<std::vector<Addition>> additions(ring.size());
  for (int i = 0; i < n; i++) {
    const GapPoint& point = pointAt(i);
    const Pt p = point.local;
    int seg = -1;
    double bestT = 0;
    double best = kInfinity;
    // The search area starts small, so in a long gap only nearby segments are compared.
    for (double r = maxDist / 16; r <= maxDist && seg < 0; r *= 2) {
      index.search(p.x - r, p.y - r, p.x + r, p.y + r, [&](int j) {
        if (hasOwner(point, boundary.segOwners[at(j)])) return;
        const Pt a = pointAt(j).local;
        const Pt b = pointAt(j + 1).local;
        const double dx = b.x - a.x;
        const double dy = b.y - a.y;
        const double t = std::max(0.0, std::min(1.0, ((p.x - a.x) * dx + (p.y - a.y) * dy) / (dx * dx + dy * dy)));
        const double dist = std::hypot(a.x + dx * t - p.x, a.y + dy * t - p.y);
        if (dist > 0 && dist <= r && dist < best) {
          best = dist;
          bestT = t;
          seg = j;
        }
      });
    }
    if (seg < 0) continue;
    additions[at(seg)].push_back({bestT, best, ring[at(i)]});
    if (point.owners.size() < 2) continue;
    // Where two polygons meet, a point on either side keeps the triangles here compact.
    const int prev = (i == 0 ? n : i) - 1;
    const double t = best / distance(point, pointAt(i + 1));
    const double t2 = best / distance(point, pointAt(prev));
    if (t < 1) additions[at(i)].push_back({t, best, -1});
    if (t2 < 1) additions[at(prev)].push_back({1 - t2, best, -1});
  }
  auto face = [&](int a, int b) { out.facing.insert({std::min(a, b), std::max(a, b)}); };
  for (int i = 0; i < n; i++) {
    const int owner = boundary.segOwners[at(i)];
    const GapPoint& a = pointAt(i);
    const GapPoint& b = pointAt(i + 1);
    const int endId = ring[at((i + 1) % n)];
    const double len = distance(a, b);
    int prevId = ring[at(i)];
    double prevT = 0;
    out.ring.push_back(prevId);
    out.segOwners.push_back(owner);
    std::stable_sort(additions[at(i)].begin(), additions[at(i)].end(),
                     [](const Addition& x, const Addition& y) { return x.t < y.t; });
    for (const Addition& add : additions[at(i)]) {
      const double tolerance = add.dist * kFacingTolerance;
      if ((add.t - prevT) * len > tolerance) {
        if ((1 - add.t) * len <= tolerance) {
          if (add.from >= 0) face(add.from, endId);
          continue;
        }
        prevId = static_cast<int>(out.points.size());
        prevT = add.t;
        auto along = [&](const Pt& p, const Pt& q) { return Pt{p.x + (q.x - p.x) * add.t, p.y + (q.y - p.y) * add.t}; };
        out.points.push_back({along(a.p, b.p), along(a.local, b.local), {owner}});
        out.ring.push_back(prevId);
        out.segOwners.push_back(owner);
      }
      if (add.from >= 0) face(add.from, prevId);
    }
  }
  return out;
}

int nextEdge(int e) { return e % 3 == 2 ? e - 2 : e + 1; }
int prevEdge(int e) { return e % 3 == 0 ? e + 2 : e - 1; }

// Triangles inside a ring. Edge e runs from triangles[e] to triangles[nextEdge(e)], and
// halfedges[e] is the same edge in the next triangle, or -1 at the edge of the ring.
struct Mesh {
  std::vector<int> triangles;
  std::vector<int> halfedges;
};

// Constrained Delaunay triangulation of the inside of a ring, by cutting off ears and then
// flipping edges. A ring may touch itself at a point. Returns false if it crosses itself.
bool triangulateRing(const std::vector<GapPoint>& points, std::vector<int> ring, Mesh& mesh) {
  const int n = static_cast<int>(ring.size());
  if (n < 3) return false;
  auto local = [&](int id) -> const Pt& { return points[at(id)].local; };
  auto turn = [&](int a, int b, int c) {
    return orientExact(local(a).x, local(a).y, local(b).x, local(b).y, local(c).x, local(c).y);
  };
  double area = 0;
  for (int i = 1; i + 1 < n; i++) {
    const Pt& o = local(ring[0]);
    const Pt& a = local(ring[at(i)]);
    const Pt& b = local(ring[at(i + 1)]);
    area += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
  }
  if (area < 0) std::reverse(ring.begin(), ring.end());

  std::vector<int> next(ring.size());
  std::vector<int> prev(ring.size());
  // For the edge that follows each position: the triangle edge on its other side, or -1.
  std::vector<int> twin(ring.size(), -1);
  for (int i = 0; i < n; i++) {
    next[at(i)] = (i + 1) % n;
    prev[at(i)] = (i + n - 1) % n;
  }
  auto idAt = [&](int i) { return ring[at(i)]; };
  // Vertices that turn right stay in the way of ears. Others never become so, because
  // cutting off an ear only makes the angles next to it smaller.
  std::vector<int> blockers;
  for (int i = 0; i < n; i++) {
    if (turn(idAt(prev[at(i)]), idAt(i), idAt(next[at(i)])) <= 0) blockers.push_back(i);
  }
  // Repeated points can block an ear even where the ring turns left.
  std::vector<int> uses(points.size(), 0);
  for (int id : ring) uses[at(id)]++;
  for (int i = 0; i < n; i++) {
    if (uses[at(idAt(i))] > 1 && turn(idAt(prev[at(i)]), idAt(i), idAt(next[at(i)])) > 0) blockers.push_back(i);
  }
  std::vector<char> gone(ring.size(), 0);
  // Is direction v-w strictly inside the corner a-v-b, where the ring turns left at v?
  auto entersCorner = [&](int a, int v, int b, int w) { return turn(v, b, w) > 0 && turn(a, v, w) > 0; };
  auto isEar = [&](int i) {
    const int a = idAt(prev[at(i)]);
    const int v = idAt(i);
    const int b = idAt(next[at(i)]);
    if (a == b || turn(a, v, b) <= 0) return false;
    const Pt& pa = local(a);
    const Pt& pv = local(v);
    const Pt& pb = local(b);
    const double x0 = std::min({pa.x, pv.x, pb.x});
    const double x1 = std::max({pa.x, pv.x, pb.x});
    const double y0 = std::min({pa.y, pv.y, pb.y});
    const double y1 = std::max({pa.y, pv.y, pb.y});
    for (int j : blockers) {
      if (gone[at(j)] || j == i || j == prev[at(i)] || j == next[at(i)]) continue;
      const int w = idAt(j);
      const Pt& p = local(w);
      if (p.x < x0 || p.x > x1 || p.y < y0 || p.y > y1) continue;
      if (w == a || w == v || w == b) {
        for (int end : {idAt(prev[at(j)]), idAt(next[at(j)])}) {
          if ((w == a && entersCorner(b, a, v, end)) || (w == v && entersCorner(a, v, b, end)) ||
              (w == b && entersCorner(v, b, a, end))) {
            return false;
          }
        }
        continue;
      }
      if (turn(a, v, w) >= 0 && turn(v, b, w) >= 0 && turn(b, a, w) >= 0) return false;
    }
    return true;
  };
  auto link = [&](int e, int f) {
    mesh.halfedges[at(e)] = f;
    if (f >= 0) mesh.halfedges[at(f)] = e;
  };
  int left = n;
  int current = 0;
  int misses = 0;
  while (left > 3) {
    if (!isEar(current)) {
      if (++misses > left) return false;
      current = next[at(current)];
      continue;
    }
    misses = 0;
    const int p = prev[at(current)];
    const int q = next[at(current)];
    const int e = static_cast<int>(mesh.triangles.size());
    for (int i : {p, current, q}) mesh.triangles.push_back(idAt(i));
    mesh.halfedges.resize(mesh.triangles.size(), -1);
    link(e, twin[at(p)]);
    link(e + 1, twin[at(current)]);
    twin[at(p)] = e + 2;
    next[at(p)] = q;
    prev[at(q)] = p;
    gone[at(current)] = 1;
    left--;
    // Skip a vertex, which gives better shapes than cutting a fan.
    current = next[at(q)];
  }
  const int b = next[at(current)];
  const int c = next[at(b)];
  if (turn(idAt(current), idAt(b), idAt(c)) <= 0) return false;
  const int e = static_cast<int>(mesh.triangles.size());
  for (int i : {current, b, c}) mesh.triangles.push_back(idAt(i));
  mesh.halfedges.resize(mesh.triangles.size(), -1);
  link(e, twin[at(current)]);
  link(e + 1, twin[at(b)]);
  link(e + 2, twin[at(c)]);

  std::vector<int> stack;
  for (int i = 0; i < static_cast<int>(mesh.halfedges.size()); i++) {
    if (mesh.halfedges[at(i)] > i) stack.push_back(i);
  }
  long long budget = 200LL * static_cast<long long>(mesh.triangles.size()) + 1000;
  while (!stack.empty() && budget-- > 0) {
    const int f = stack.back();
    stack.pop_back();
    const int g = mesh.halfedges[at(f)];
    if (g < 0) continue;
    const int from = mesh.triangles[at(f)];
    const int to = mesh.triangles[at(nextEdge(f))];
    const int apex = mesh.triangles[at(prevEdge(f))];
    const int other = mesh.triangles[at(prevEdge(g))];
    if (other == apex) continue;
    const Pt& d = local(other);
    const double ax = local(from).x - d.x, ay = local(from).y - d.y;
    const double bx = local(to).x - d.x, by = local(to).y - d.y;
    const double cx = local(apex).x - d.x, cy = local(apex).y - d.y;
    const double a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    const double det = ax * (by * c2 - b2 * cy) - ay * (bx * c2 - b2 * cx) + a2 * (bx * cy - by * cx);
    const double scale = std::max({a2, b2, c2});
    if (!(det > 1e-13 * scale * scale)) continue;
    if (turn(apex, from, other) <= 0 || turn(other, to, apex) <= 0) continue;
    // Replace from-to with other-apex.
    const int toApex = mesh.halfedges[at(nextEdge(f))];
    const int apexFrom = mesh.halfedges[at(prevEdge(f))];
    const int fromOther = mesh.halfedges[at(nextEdge(g))];
    const int otherTo = mesh.halfedges[at(prevEdge(g))];
    const int t = f / 3 * 3;
    const int u = g / 3 * 3;
    const int first[3] = {apex, from, other};
    const int second[3] = {other, to, apex};
    for (int i = 0; i < 3; i++) {
      mesh.triangles[at(t + i)] = first[i];
      mesh.triangles[at(u + i)] = second[i];
    }
    link(t, apexFrom);
    link(t + 1, fromOther);
    link(u, otherTo);
    link(u + 1, toApex);
    link(t + 2, u + 2);
    for (int i : {t, t + 1, u, u + 1}) stack.push_back(i);
  }
  return true;
}

// The dividing lines as a graph. A node is a boundary point, the middle of a triangle edge
// (a and b are the ends of the edge) or a junction of three lines.
struct CutNode {
  Pt p;
  int a = -1;
  int b = -1;
  bool facing = false;
  std::vector<int> links;

  bool partWay() const { return a >= 0 && links.size() == 2; }
};

class GapDivider {
 public:
  explicit GapDivider(const GapBoundary& boundary) : boundary_(boundary) {}

  std::vector<std::vector<Pt>> divide() {
    if (!triangulateRing(boundary_.points, boundary_.ring, mesh_)) return {};
    halfOwners_.assign(mesh_.triangles.size() * 2, -1);
    for (int t = 0; t < static_cast<int>(mesh_.triangles.size()); t += 3) addTriangle(t);
    addEdgeCuts();
    std::vector<std::vector<Pt>> lines;
    for (const std::vector<int>& line : traceLines()) lines.push_back(straighten(line));
    return lines;
  }

 private:
  const GapPoint& point(int id) const { return boundary_.points[at(id)]; }

  // An owner that all of the points have, or -1.
  int sharedOwner(const std::vector<int>& ids) const {
    for (int owner : point(ids[0]).owners) {
      bool all = true;
      for (int id : ids) all = all && hasOwner(point(id), owner);
      if (all) return owner;
    }
    return -1;
  }

  // Which of the polygons that meet at a corner is on the same side as the triangle?
  int nearestOwner(int id, const int* corners) const {
    if (point(id).owners.size() == 1) return point(id).owners[0];
    GapPoint center;
    for (int i = 0; i < 3; i++) {
      center.local.x += point(corners[i]).local.x / 3;
      center.local.y += point(corners[i]).local.y / 3;
    }
    const std::vector<int>& ring = boundary_.ring;
    int best = -1;
    double minDist = kInfinity;
    for (std::size_t i = 0; i < ring.size(); i++) {
      if (ring[i] != id) continue;
      const std::size_t prev = (i == 0 ? ring.size() : i) - 1;
      const std::pair<int, std::size_t> sides[2] = {{ring[(i + 1) % ring.size()], i}, {ring[prev], prev}};
      for (const auto& side : sides) {
        const double dist = distance(point(side.first), center);
        if (dist >= minDist) continue;
        minDist = dist;
        best = boundary_.segOwners[side.second];
      }
    }
    return best;
  }

  int pointNode(int id) {
    const auto entry = pointNodes_.emplace(id, static_cast<int>(nodes_.size()));
    if (entry.second) nodes_.push_back({point(id).p, -1, -1, false, {}});
    return entry.first->second;
  }

  int edgeNode(int e) {
    const auto entry = edgeNodes_.emplace(std::max(e, mesh_.halfedges[at(e)]), static_cast<int>(nodes_.size()));
    if (entry.second) {
      const int a = mesh_.triangles[at(e)];
      const int b = mesh_.triangles[at(nextEdge(e))];
      const bool facing = boundary_.facing.count({std::min(a, b), std::max(a, b)}) > 0;
      nodes_.push_back({midpoint(point(a).p, point(b).p), a, b, facing, {}});
    }
    return entry.first->second;
  }

  void link(int a, int b) {
    nodes_[at(a)].links.push_back(b);
    nodes_[at(b)].links.push_back(a);
  }

  // Divide a triangle between the owners of its corners. A corner has more than one owner
  // if polygons meet there.
  void addTriangle(int t) {
    const int ids[3] = {mesh_.triangles[at(t)], mesh_.triangles[at(t + 1)], mesh_.triangles[at(t + 2)]};
    const int common = sharedOwner({ids[0], ids[1], ids[2]});
    if (common >= 0) {
      for (int i = 0; i < 6; i++) halfOwners_[at(t * 2 + i)] = common;
      return;
    }
    int edgeOwners[3];
    for (int i = 0; i < 3; i++) edgeOwners[i] = sharedOwner({ids[i], ids[(i + 1) % 3]});
    std::vector<int> ends;
    for (int i = 0; i < 3; i++) {
      const int prev = (i + 2) % 3;
      int next = edgeOwners[i];
      int last = edgeOwners[prev];
      if (next < 0 && last < 0) next = last = nearestOwner(ids[i], ids);
      else if (next < 0) next = last;
      else if (last < 0) last = next;
      halfOwners_[at((t + i) * 2)] = next;
      halfOwners_[at((t + prev) * 2 + 1)] = last;
      if (next != last) ends.push_back(pointNode(ids[i]));
      if (edgeOwners[i] < 0) ends.push_back(edgeNode(t + i));
    }
    if (ends.size() == 2) {
      link(ends[0], ends[1]);
    } else if (!ends.empty()) {
      const int hub = static_cast<int>(nodes_.size());
      nodes_.push_back({junction(point(ids[0]), point(ids[1]), point(ids[2])), -1, -1, false, {}});
      for (int end : ends) link(hub, end);
    }
  }

  // Cuts along the edges between triangles that go to different polygons. This happens
  // where an edge leads out of a place where polygons meet.
  void addEdgeCuts() {
    for (int e = 0; e < static_cast<int>(mesh_.triangles.size()); e++) {
      const int twin = mesh_.halfedges[at(e)];
      if (twin < e || halfOwners_[at(e * 2)] < 0 || halfOwners_[at(twin * 2)] < 0) continue;
      const int a = mesh_.triangles[at(e)];
      const int b = mesh_.triangles[at(nextEdge(e))];
      const bool cutA = halfOwners_[at(e * 2)] != halfOwners_[at(twin * 2 + 1)];
      const bool cutB = halfOwners_[at(e * 2 + 1)] != halfOwners_[at(twin * 2)];
      if (!cutA && !cutB) continue;
      const int mid = sharedOwner({a, b}) >= 0 ? -1 : edgeNode(e);
      if (mid < 0) {
        link(pointNode(a), pointNode(b));
        continue;
      }
      if (cutA) link(pointNode(a), mid);
      if (cutB) link(pointNode(b), mid);
    }
  }

  // The point at the same distance from the corners of a triangle, or its center if that
  // point is outside the triangle or close to its edge.
  static Pt junction(const GapPoint& a, const GapPoint& b, const GapPoint& c) {
    const double a2 = trig::pow(distance(b, c), 2);
    const double b2 = trig::pow(distance(c, a), 2);
    const double c2 = trig::pow(distance(a, b), 2);
    double wa = a2 * (b2 + c2 - a2);
    double wb = b2 * (c2 + a2 - b2);
    double wc = c2 * (a2 + b2 - c2);
    double sum = wa + wb + wc;
    if (!(std::min({wa, wb, wc}) > sum * 0.1)) {
      wa = wb = wc = 1;
      sum = 3;
    }
    return {(a.p.x * wa + b.p.x * wb + c.p.x * wc) / sum, (a.p.y * wa + b.p.y * wb + c.p.y * wc) / sum};
  }

  // Lines between junctions and boundary points, as node ids.
  std::vector<std::vector<int>> traceLines() const {
    std::vector<std::vector<int>> lines;
    std::set<std::pair<int, int>> used;  // each line can be followed from both ends
    for (int start = 0; start < static_cast<int>(nodes_.size()); start++) {
      if (nodes_[at(start)].partWay()) continue;
      for (int next : nodes_[at(start)].links) {
        if (used.count({start, next})) continue;
        std::vector<int> line{start};
        int prev = start;
        while (nodes_[at(next)].partWay()) {
          line.push_back(next);
          const std::vector<int>& links = nodes_[at(next)].links;
          const int following = links[0] == prev ? links[1] : links[0];
          prev = next;
          next = following;
        }
        line.push_back(next);
        used.insert({next, prev});
        lines.push_back(std::move(line));
      }
    }
    return lines;
  }

  // How far from the middle of a triangle edge does the line p-q cross it? 0 is the middle
  // and 0.5 is either end.
  double crossingOffset(const Pt& p, const Pt& q, const CutNode& node) const {
    const Pt& a = point(node.a).p;
    const Pt& b = point(node.b).p;
    const double da = (p.x - a.x) * (q.y - a.y) - (p.y - a.y) * (q.x - a.x);
    const double db = (p.x - b.x) * (q.y - b.y) - (p.y - b.y) * (q.x - b.x);
    return da * db < 0 ? std::abs(da / (da - db) - 0.5) : kInfinity;
  }

  // Replace parts of a line with straight lines that cross the same triangle edges close
  // to the middle. There is more leeway for edges that slant across the gap.
  std::vector<Pt> straighten(const std::vector<int>& line) const {
    auto node = [&](int i) -> const CutNode& { return nodes_[at(line[at(i)])]; };
    std::vector<Pt> out{node(0).p};
    std::vector<std::pair<int, int>> stack{{0, static_cast<int>(line.size()) - 1}};
    while (!stack.empty()) {
      const int start = stack.back().first;
      const int end = stack.back().second;
      stack.pop_back();
      int split = -1;
      if (end - start > kMaxStraightenedPoints) {
        // Dividing a long line first keeps the running time proportional to its length.
        const int mid = split = (start + end) / 2;
        for (int i = 0; mid - i > start && mid + i < end; i++) {
          if (node(mid - i).facing) split = mid - i;
          else if (node(mid + i).facing) split = mid + i;
          else continue;
          break;
        }
      } else {
        double worst = 1;
        for (int i = start + 1; i < end; i++) {
          const double offset = crossingOffset(node(start).p, node(end).p, node(i)) /
                                (node(i).facing ? kMaxFacingOffset : kMaxSlantingOffset);
          if (offset <= worst) continue;
          worst = offset;
          split = i;
        }
      }
      if (split < 0) {
        out.push_back(node(end).p);
      } else {
        stack.push_back({split, end});
        stack.push_back({start, split});
      }
    }
    return out;
  }

  const GapBoundary& boundary_;
  Mesh mesh_;
  std::vector<CutNode> nodes_;
  std::unordered_map<int, int> pointNodes_;
  std::unordered_map<int, int> edgeNodes_;
  std::vector<int> halfOwners_;  // owners of the two halves of each triangle edge
};

}  // namespace

double arcPathLength(const ArcCollection& arcs, const std::vector<std::int32_t>& ids, bool geographic) {
  const std::vector<Pt> path = pathVertices(arcs, ids);
  if (!geographic) return planarLength(path);
  double sum = 0;
  for (std::size_t i = 1; i < path.size(); i++) sum += greatCircleDistance(path[i - 1], path[i]);
  return sum;
}

double arcPathArea(const ArcCollection& arcs, const std::vector<std::int32_t>& ids, bool geographic) {
  const std::vector<Pt> ring = pathVertices(arcs, ids);
  if (!geographic) return planarArea(ring);
  double sum = 0;
  for (std::size_t i = 1; i < ring.size(); i++) {
    sum += (ring[i].x - ring[i - 1].x) * geom::kDegToRad *
           (2 + trig::sin(ring[i].y * geom::kDegToRad) + trig::sin(ring[i - 1].y * geom::kDegToRad));
  }
  return -sum / 2 * geom::kWgs84Radius * geom::kWgs84Radius;
}

double defaultSliverArea(const Layer& layer, const ArcCollection& arcs) {
  const bool planar = arcs.isPlanar();
  double average = 0;
  double segments = 0;
  double rings = 0;
  for (const Shape& shape : layer.shapes) {
    for (const Part& part : shape.parts) {
      rings++;
      for (std::int32_t id : part.arcs) {
        const std::vector<Pt> points = pathVertices(arcs, {id});
        for (std::size_t i = 1; i < points.size(); i++) {
          const double len = planar ? localDistance(points[i - 1], points[i], false) : greatCircleDistance(points[i - 1], points[i]);
          segments++;
          average += (len - average) / segments;
        }
      }
    }
  }
  if (!(segments > 0)) return 0;
  return roundToSignificantDigits(average * average / 50 * trig::pow(segments / rings, 0.75), 2);
}

double defaultGapWidth(const Layer& layer, const ArcCollection& arcs) {
  return std::sqrt(defaultSliverArea(layer, arcs) / geom::kPi);
}

bool GapTest::accepts(const ArcCollection& arcs, const std::vector<std::int32_t>& ring) const {
  double size = std::abs(arcPathArea(arcs, ring, geographic));
  if (width > 0) {
    const double perimeter = arcPathLength(arcs, ring, geographic);
    return perimeter > 0 && 2 * size / perimeter < width;
  }
  if (!(area > 0)) return false;
  if (sliverControl > 0) {
    const double perimeter = arcPathLength(arcs, ring, geographic);
    const double compactness = perimeter > 0 ? 4 * geom::kPi * size / (perimeter * perimeter) : 0;
    const double k = std::sqrt(std::min(1.0, sliverControl));
    size *= k * compactness + 1 - k;
  }
  return size < area;
}

std::vector<std::int32_t> faceRing(const PlanarGraph& graph, int face) {
  std::vector<std::int32_t> ids;
  for (int half : graph.faceCycles(face)[0]) {
    if (graph.faceOf(half ^ 1) != face) ids.push_back(graph.arcOf(half));
  }
  return ids;
}

int collapseDuplicateBoundaries(Dataset& dataset, int layerIndex) {
  const Layer& layer = dataset.layers[at(layerIndex)];
  if (layer.shapes.size() < 2 || dataset.arcs.empty()) return 0;
  const ArcCollection& arcs = dataset.arcs;
  const bool spherical = !arcs.isPlanar();
  // Far below any gap that a map could show, but more than vertex snapping repairs.
  constexpr double kSeamIntervals = 100;
  constexpr double kMinSeamSegments = 3;
  const double interval = highPrecisionSnapInterval(arcs.bounds()) * kSeamIntervals;
  const double distance = spherical ? geom::degreesToMeters(interval) : interval;
  if (!(distance > 0)) return 0;
  const double median = medianSegmentLength(layer, arcs);
  // Looking further than the closing distance lets a seam be accepted or rejected whole.
  SeamSearch search = findSeams(layer, arcs, std::max(distance, median * kGapWidthSegmentFraction), {});
  if (search.seeds.empty()) return 0;
  ArcFootpoints footpoints(search.sides, spherical);
  search.seams = growSeams(search, footpoints, distance, spherical, median * kMinSeamSegments);

  Targets targets;
  std::vector<ArcPair> closed;
  std::map<ArcPair, std::vector<Seam>> byPair;
  for (const Seam& seam : search.seams) {
    byPair[{seam.arcA, seam.arcB}].push_back(seam);
    const std::size_t before = targets.size();
    auto snapSide = [&](int arc, int lo, int hi, int other) {
      for (int k = lo; k <= hi; k++) {
        const Pt& p = search.sides.at(arc)[at(k)].p;
        Pt foot;
        double gap = 0;
        if (footpoints.closest(p, other, distance, &foot, &gap) && gap > 0) targets[p] = midpoint(p, foot);
      }
    };
    snapSide(seam.arcA, seam.loA, seam.hiA, seam.arcB);
    snapSide(seam.arcB, seam.loB, seam.hiB, seam.arcA);
    if (targets.size() > before) closed.push_back({seam.arcA, seam.arcB});
  }
  // Pairs of nearest vertices go to the same point, so the end of a crack closes exactly.
  for (const Seed& seed : search.seeds) {
    const auto group = byPair.find(arcPair(seed.a.arc, seed.b.arc));
    if (group == byPair.end() || !containsSeed(group->second, seed)) continue;
    targets[seed.a.p] = targets[seed.b.p] = midpoint(seed.a.p, seed.b.p);
  }
  if (targets.empty()) return 0;
  applyTargets(dataset, targets);

  // Seams that share an arc count as one.
  std::map<int, int> parents;
  auto root = [&](int id) {
    parents.emplace(id, id);
    while (parents[id] != id) id = parents[id];
    return id;
  };
  for (const ArcPair& pair : closed) parents[root(pair.first)] = root(pair.second);
  std::set<int> roots;
  for (const ArcPair& pair : closed) roots.insert(root(pair.first));
  return static_cast<int>(roots.size());
}

int pinchOuterGaps(Dataset& dataset, int layerIndex, double width) {
  const Layer& layer = dataset.layers[at(layerIndex)];
  if (layer.shapes.size() < 2 || dataset.arcs.empty() || !(width > 0)) return 0;
  const ArcCollection& arcs = dataset.arcs;
  const bool spherical = !arcs.isPlanar();
  std::vector<char> outside(at(arcs.size()), 0);
  {
    std::vector<char> use(at(arcs.size()), 0);
    markLayerArcs(layer, use);
    const PlanarGraph graph(arcs, use);
    for (const std::vector<int>& cycle : graph.faceCycles(PlanarGraph::kOutside)) {
      for (int half : cycle) outside[at(absArcId(graph.arcOf(half)))] = 1;
    }
  }
  SeamSearch search = findSeams(layer, arcs, width, outside);
  if (search.seeds.empty()) return 0;
  ArcFootpoints footpoints(search.sides, spherical);
  search.seams = growSeams(search, footpoints, width, spherical, medianSegmentLength(layer, arcs) * 3);
  if (search.seams.empty()) return 0;

  // For each node, the arcs that end there and the vertex next to the node in each.
  std::unordered_map<Pt, std::vector<std::pair<std::int32_t, Pt>>, PtHash> ends;
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::int32_t first = arcs.arcStart(arc);
    const std::int32_t last = first + arcs.nn()[at(arc)] - 1;
    if (last <= first) continue;
    ends[vertexOf(arcs, last)].push_back({arc, vertexOf(arcs, last - 1)});
    ends[vertexOf(arcs, first)].push_back({~arc, vertexOf(arcs, first + 1)});
  }
  // Has the boundary left the other arc behind by the vertex after k?
  auto isOpen = [&](int arc, int k, int step, int other) {
    const std::vector<Vertex>& side = search.sides.at(arc);
    const int next = k + step;
    if (next >= 0 && next < static_cast<int>(side.size())) return !footpoints.closest(side[at(next)].p, other, width);
    const std::int32_t entering = step > 0 ? arc : ~arc;
    for (const auto& end : ends[side[at(k)].p]) {
      if (end.first != entering && footpoints.closest(end.second, other, width)) return false;
    }
    return true;
  };

  Targets targets;
  int pinched = 0;
  for (const Seam& seam : search.seams) {
    const std::vector<Vertex>& sideA = search.sides.at(seam.arcA);
    const std::vector<Vertex>& sideB = search.sides.at(seam.arcB);
    for (int step : {-1, 1}) {
      const int kA = step < 0 ? seam.loA : seam.hiA;
      const Pt& a = sideA[at(kA)].p;
      int kB = -1;
      double best = kInfinity;
      for (int k = seam.loB; k <= seam.hiB; k++) {
        const double d = localDistance(a, sideB[at(k)].p, spherical);
        if (d < best) {
          best = d;
          kB = k;
        }
      }
      if (kB < 0 || !(best > 0) || best > width) continue;
      const int stepB = kB - seam.loB < seam.hiB - kB ? -1 : 1;
      if (!isOpen(seam.arcA, kA, step, seam.arcB) && !isOpen(seam.arcB, kB, stepB, seam.arcA)) continue;
      const Pt& b = sideB[at(kB)].p;
      const std::size_t before = targets.size();
      targets[a] = targets[b] = midpoint(a, b);
      if (targets.size() > before) pinched++;
    }
  }
  if (targets.empty()) return 0;
  applyTargets(dataset, targets);
  return pinched;
}

std::vector<char> partitionGaps(Dataset& dataset, int layerIndex, const PlanarGraph& graph, const std::vector<int>& owner,
                                const GapTest& test, double snapDistance) {
  const Layer& layer = dataset.layers[at(layerIndex)];
  if (static_cast<int>(layer.shapes.size()) < kMinGapOwners || !test.active()) return {};
  const ArcCollection& arcs = dataset.arcs;
  double minWidth = -1;
  std::vector<std::vector<Pt>> cuts;
  for (int face = 1; face < graph.faceCount(); face++) {
    if (owner[at(face)] >= 0) continue;
    std::vector<GapArc> tile;
    std::set<int> owners;
    for (int half : graph.faceCycles(face)[0]) {
      const int neighbor = graph.faceOf(half ^ 1);
      if (neighbor == face) continue;
      tile.push_back({graph.arcOf(half), owner[at(neighbor)]});
      if (owner[at(neighbor)] >= 0) owners.insert(owner[at(neighbor)]);
    }
    if (static_cast<int>(owners.size()) < kMinGapOwners) continue;
    const std::vector<std::int32_t> ids = faceRing(graph, face);
    if (!test.accepts(arcs, ids)) continue;
    if (minWidth < 0) {
      minWidth = medianSegmentLength(layer, arcs) * kGapWidthSegmentFraction;
      if (!arcs.isPlanar()) minWidth /= geom::degreesToMeters(1);
    }
    // Lines are drawn in map coordinates, so these measurements are planar.
    const std::vector<Pt> outline = pathVertices(arcs, ids);
    const double area = std::abs(planarArea(outline));
    const double perimeter = planarLength(outline);
    if (!(area > 0) || !(perimeter > 0)) continue;
    const double width = area / perimeter * 2;
    if (width < minWidth) continue;
    const GapBoundary boundary = gapBoundary(tile, arcs);
    if (boundary.ring.size() < 3) continue;
    const GapBoundary denser = addFacingPoints(boundary, width * kMaxFacingDistance);
    std::vector<std::vector<Pt>> lines = GapDivider(denser).divide();
    // Rounding of the added points can make a very narrow gap cross itself.
    if (lines.empty()) lines = GapDivider(boundary).divide();
    cuts.insert(cuts.end(), lines.begin(), lines.end());
  }
  if (cuts.empty()) return {};

  Layer cutLayer;
  cutLayer.type = GeometryType::Polyline;
  for (const std::vector<Pt>& cut : cuts) {
    std::vector<double> xs;
    std::vector<double> ys;
    for (const Pt& p : cut) {
      xs.push_back(p.x);
      ys.push_back(p.y);
    }
    Shape shape;
    shape.parts.push_back(Part{{dataset.arcs.appendPath(xs, ys)}});
    cutLayer.shapes.push_back(std::move(shape));
  }
  dataset.layers.push_back(std::move(cutLayer));
  cutPaths(dataset, snapDistance);
  std::vector<char> flags(at(dataset.arcs.size()), 0);
  markLayerArcs(dataset.layers.back(), flags);
  dataset.layers.pop_back();
  return flags;
}

// --- clean -----------------------------------------------------------------------

namespace {

void dedupPoints(Dataset& dataset) {
  for (Layer& layer : dataset.layers) {
    if (layer.type != GeometryType::Point) continue;
    for (Shape& shape : layer.shapes) {
      std::vector<std::pair<double, double>> unique;
      for (const auto& point : shape.points) {
        bool seen = false;
        for (const auto& kept : unique) {
          if (kept.first == point.first && kept.second == point.second) seen = true;
        }
        if (!seen) unique.push_back(point);
      }
      shape.points.swap(unique);
    }
  }
}

// Port of mapshaper-polyline-clean.mjs. Arcs must meet only at their endpoints.
class LineCleaner {
 public:
  LineCleaner(const Layer& layer, const ArcCollection& arcs) : ends_(static_cast<std::size_t>(arcs.size()) * 2, -1) {
    std::map<std::pair<double, double>, int> nodes;
    std::vector<char> used(static_cast<std::size_t>(arcs.size()), 0);
    markLayerArcs(layer, used);
    for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
      const std::int32_t len = arcs.nn()[static_cast<std::size_t>(arc)];
      if (!used[static_cast<std::size_t>(arc)] || len < 2) continue;
      const std::int32_t first = arcs.arcStart(arc);
      for (const std::int32_t id : {arc, ~arc}) {
        const std::size_t i = static_cast<std::size_t>(id < 0 ? first : first + len - 1);
        const int node = nodes.emplace(std::make_pair(arcs.xx()[i], arcs.yy()[i]), static_cast<int>(nodes.size())).first->second;
        ends_[slot(id)] = node;
        if (static_cast<std::size_t>(node) == entering_.size()) entering_.emplace_back();
        entering_[static_cast<std::size_t>(node)].push_back(id);
      }
    }
  }

  // Leave out places where a line goes to a dead end and back, unless that is all there is.
  // The arcs may then no longer meet other lines, so make a new LineCleaner afterwards.
  void removeSpikes(Shape& shape) const {
    for (Part& part : shape.parts) {
      Path trimmed;
      for (std::size_t i = 0; i < part.arcs.size(); i++) {
        const std::int32_t id = part.arcs[i];
        if (i + 1 < part.arcs.size() && part.arcs[i + 1] == ~id && ends_[slot(id)] >= 0 && degree(id) == 1) i++;
        else trimmed.push_back(id);
      }
      if (!trimmed.empty()) part.arcs.swap(trimmed);
    }
  }

  void clean(Shape& shape) {
    std::vector<Path> parts;
    seen_.clear();
    for (const Part& part : shape.parts) {
      Path path;
      for (std::int32_t id : part.arcs) {
        if (ends_[slot(id)] >= 0) path.push_back(id);
      }
      if (!path.empty()) divide(path, parts);
    }
    combine(parts);
    shape.parts.clear();
    for (Path& path : parts) {
      if (!path.empty()) shape.parts.push_back(Part{std::move(path)});
    }
    shape.groupStarts.clear();
    if (!shape.parts.empty()) shape.groupStarts.push_back(0);
    shape.multi = shape.parts.size() > 1;
  }

 private:
  using Path = std::vector<std::int32_t>;

  static std::size_t slot(std::int32_t id) { return static_cast<std::size_t>(absArcId(id)) * 2 + (id < 0 ? 1 : 0); }

  // Arcs that enter the node at the end of an arc, including the arc itself.
  const Path& entering(std::int32_t id) const { return entering_[static_cast<std::size_t>(ends_[slot(id)])]; }
  std::size_t degree(std::int32_t id) const { return entering(id).size(); }

  // Split a path at every node where other arcs meet it, and use each arc once.
  void divide(const Path& path, std::vector<Path>& parts) {
    Path current;
    auto finish = [&]() {
      if (!current.empty()) parts.push_back(std::move(current));
      current.clear();
    };
    for (std::size_t i = 0; i < path.size(); i++) {
      if (seen_.insert(absArcId(path[i])).second) current.push_back(path[i]);
      else finish();
      if (i + 1 < path.size() && degree(path[i]) > 2) finish();
    }
    finish();
  }

  // Join parts that meet where no other line does.
  void combine(std::vector<Path>& parts) const {
    std::map<std::int32_t, std::size_t> endpoints;  // arcs that lead out of a part
    for (std::size_t i = 0; i < parts.size(); i++) {
      if (parts[i].empty()) continue;
      endpoints[~parts[i].front()] = i;
      endpoints[parts[i].back()] = i;
      for (const bool tail : {true, false}) {
        // The part may have been added to an earlier one.
        const std::int32_t end = tail ? ~parts[i].front() : parts[i].back();
        if (degree(end) != 2) continue;
        const Path& pair = entering(end);
        const std::int32_t other = pair[0] == end ? pair[1] : pair[0];
        const auto found = endpoints.find(other);
        if (found == endpoints.end() || found->second >= i) continue;
        const std::size_t host = found->second;
        Path& target = parts[host];
        Path& source = parts[i];
        const std::int32_t farEnd = tail ? source.back() : ~source.front();
        if (other == target.back()) {
          if (!tail) reverse(source);
          target.insert(target.end(), source.begin(), source.end());
        } else {
          if (tail) reverse(source);
          target.insert(target.begin(), source.begin(), source.end());
        }
        source.clear();
        endpoints.erase(end);
        endpoints.erase(other);
        endpoints[farEnd] = host;
        joinEnd(parts, endpoints, host, farEnd);
        break;
      }
    }
  }

  // After a part was added to `host`, its far end may meet another earlier part.
  void joinEnd(std::vector<Path>& parts, std::map<std::int32_t, std::size_t>& endpoints, std::size_t host,
               std::int32_t end) const {
    if (degree(end) != 2) return;
    const Path& pair = entering(end);
    const std::int32_t other = pair[0] == end ? pair[1] : pair[0];
    const auto found = endpoints.find(other);
    if (found == endpoints.end() || found->second == host) return;
    const std::size_t extra = found->second;
    Path& target = parts[std::min(host, extra)];
    Path& source = parts[std::max(host, extra)];
    const std::int32_t targetEnd = host < extra ? end : other;
    const std::int32_t sourceEnd = host < extra ? other : end;
    const std::int32_t farEnd = sourceEnd == source.back() ? ~source.front() : source.back();
    const bool atBack = targetEnd == target.back();
    // Turn the source so that it continues the target.
    if ((sourceEnd == source.back()) == atBack) reverse(source);
    target.insert(atBack ? target.end() : target.begin(), source.begin(), source.end());
    source.clear();
    endpoints.erase(end);
    endpoints.erase(other);
    endpoints[farEnd] = std::min(host, extra);
  }

  static void reverse(Path& path) {
    std::reverse(path.begin(), path.end());
    for (std::int32_t& id : path) id = ~id;
  }

  std::vector<int> ends_;       // node at the end of each directed arc, or -1
  std::vector<Path> entering_;  // directed arcs that lead into each node
  std::set<std::int32_t> seen_;  // arcs of the current shape
};

// Areas of the shapes of a layer, with holes subtracted.
std::vector<double> shapeAreas(const Layer& layer, const ArcCollection& arcs) {
  const bool geographic = !arcs.isPlanar();
  std::vector<double> areas;
  for (const Shape& shape : layer.shapes) {
    double area = 0;
    for (const Part& part : shape.parts) area += arcPathArea(arcs, part.arcs, geographic);
    areas.push_back(std::abs(area));
  }
  return areas;
}

int chooseOwner(const std::vector<int>& owners, const std::vector<double>& areas, CleanOptions::OverlapRule rule) {
  if (owners.empty()) return -1;
  if (owners.size() == 1) return owners.front();
  int best = owners.front();
  for (std::size_t i = 1; i < owners.size(); i++) {
    const int candidate = owners[i];
    const double bestArea = areas[static_cast<std::size_t>(best)];
    const double area = areas[static_cast<std::size_t>(candidate)];
    bool take = false;
    switch (rule) {
      case CleanOptions::OverlapRule::MaxArea:
        take = area > bestArea || (area == bestArea && candidate < best);
        break;
      case CleanOptions::OverlapRule::MinArea:
        take = area < bestArea || (area == bestArea && candidate < best);
        break;
      case CleanOptions::OverlapRule::MinId:
        take = candidate < best;
        break;
      case CleanOptions::OverlapRule::MaxId:
        take = candidate > best;
        break;
    }
    if (take) best = candidate;
  }
  return best;
}

void dropEmptyShapes(Dataset& dataset, bool polygonsOnly) {
  for (Layer& layer : dataset.layers) {
    if (polygonsOnly && layer.type != GeometryType::Polygon) continue;
    std::vector<Shape> shapes;
    std::vector<Properties> props;
    for (std::size_t i = 0; i < layer.shapes.size(); i++) {
      const bool empty = layer.type == GeometryType::Point ? layer.shapes[i].points.empty() : layer.shapes[i].parts.empty();
      if (empty) continue;
      shapes.push_back(std::move(layer.shapes[i]));
      if (i < layer.properties.size()) props.push_back(std::move(layer.properties[i]));
    }
    layer.shapes.swap(shapes);
    layer.properties.swap(props);
  }
}

void copyLayerInto(const Dataset& source, int index, Dataset& dest) {
  const Layer& in = source.layers[static_cast<std::size_t>(index)];
  Layer out;
  out.name = in.name;
  out.type = in.type;
  out.properties = in.properties;
  for (const Shape& shape : in.shapes) {
    Shape copy;
    copy.multi = shape.multi;
    copy.groupStarts = shape.groupStarts;
    copy.points = shape.points;
    // Vertices that were removed by simplification are not copied.
    for (const Part& part : shape.parts) {
      std::vector<double> xs;
      std::vector<double> ys;
      bool first = true;
      for (std::int32_t id : part.arcs) {
        source.arcs.appendPoints(id, xs, ys, !first, true);
        first = false;
      }
      Part copied;
      if (!xs.empty()) copied.arcs.push_back(dest.arcs.appendPath(xs, ys));
      copy.parts.push_back(std::move(copied));
    }
    out.shapes.push_back(std::move(copy));
  }
  dest.layers.push_back(std::move(out));
}

}  // namespace

std::vector<int> matchingLayerIndexes(const Dataset& dataset, const std::string& target) {
  std::vector<int> indexes;
  for (int i = 0; i < static_cast<int>(dataset.layers.size()); i++) {
    if (target.empty() || dataset.layers[static_cast<std::size_t>(i)].name == target) indexes.push_back(i);
  }
  return indexes;
}

Dataset copyLayers(const Dataset& source, const std::vector<int>& indexes) {
  Dataset copy;
  copy.arcs.setPlanar(source.arcs.isPlanar());
  for (int index : indexes) copyLayerInto(source, index, copy);
  if (!copy.arcs.empty()) buildTopology(copy);
  return copy;
}

void spliceLayers(Dataset& dataset, const std::vector<int>& replaced, Dataset processed, bool keepOriginal) {
  Dataset merged;
  merged.arcs.setPlanar(dataset.arcs.isPlanar());
  if (keepOriginal) {
    for (int i = 0; i < static_cast<int>(dataset.layers.size()); i++) copyLayerInto(dataset, i, merged);
    for (int i = 0; i < static_cast<int>(processed.layers.size()); i++) copyLayerInto(processed, i, merged);
  } else {
    std::vector<char> drop(dataset.layers.size(), 0);
    for (int index : replaced) {
      if (index >= 0 && index < static_cast<int>(drop.size())) drop[static_cast<std::size_t>(index)] = 1;
    }
    std::size_t cursor = 0;
    for (int i = 0; i < static_cast<int>(dataset.layers.size()); i++) {
      if (!drop[static_cast<std::size_t>(i)]) {
        copyLayerInto(dataset, i, merged);
      } else if (cursor < processed.layers.size()) {
        copyLayerInto(processed, static_cast<int>(cursor++), merged);
      }
    }
  }
  if (!merged.arcs.empty()) buildTopology(merged);
  dataset = std::move(merged);
}

CleanResult cleanDataset(Dataset& dataset, const CleanOptions& options) {
  if (options.keepOriginal || !options.target.empty()) {
    const std::vector<int> indexes = matchingLayerIndexes(dataset, options.target);
    if (!options.target.empty() && indexes.empty()) {
      throw std::runtime_error("Missing target layer: " + options.target);
    }
    Dataset working = copyLayers(dataset, indexes);
    CleanOptions inner = options;
    inner.target.clear();
    inner.keepOriginal = false;
    const CleanResult result = cleanDataset(working, inner);
    spliceLayers(dataset, indexes, std::move(working), options.keepOriginal);
    return result;
  }

  // Layers may overlap each other, so clean the polygons of one layer at a time.
  std::vector<int> polygonLayers;
  for (int i = 0; i < static_cast<int>(dataset.layers.size()); i++) {
    if (dataset.layers[static_cast<std::size_t>(i)].type == GeometryType::Polygon) polygonLayers.push_back(i);
  }
  if (polygonLayers.size() > 1) {
    CleanResult total;
    for (int i = 0; i < static_cast<int>(dataset.layers.size()); i++) {
      Dataset working = copyLayers(dataset, {i});
      const CleanResult one = cleanDataset(working, options);
      total.gapsFilled += one.gapsFilled;
      total.overlapsAssigned += one.overlapsAssigned;
      total.snapInterval = std::max(total.snapInterval, one.snapInterval);
      total.gapWidth = std::max(total.gapWidth, one.gapWidth);
      spliceLayers(dataset, {i}, std::move(working), false);
    }
    return total;
  }

  CleanResult result;
  dataset.arcs.flatten();
  const int layerIndex = polygonLayers.empty() ? -1 : polygonLayers.front();
  if (layerIndex >= 0 && options.mergeDuplicateBoundaries) collapseDuplicateBoundaries(dataset, layerIndex);
  const double snapDistance = options.hasSnapInterval ? options.snapInterval : 0;
  if (!dataset.arcs.empty()) {
    result.snapInterval = snapDistance > 0 ? snapDistance : highPrecisionSnapInterval(dataset.arcs.bounds());
    cutPaths(dataset, snapDistance);
  }
  if (!options.polygonsOnly) dedupPoints(dataset);

  if (layerIndex >= 0 && !dataset.arcs.empty()) {
    const bool geographic = !dataset.arcs.isPlanar();
    const double unit = geographic ? geom::degreesToMeters(1.0) : 1.0;
    Layer& layer = dataset.layers[static_cast<std::size_t>(layerIndex)];
    GapTest test;
    test.geographic = geographic;
    if (!options.hasGapWidth && (options.hasGapFillArea || options.hasSliverControl)) {
      test.area = options.hasGapFillArea && options.gapFillArea >= 0 ? options.gapFillArea * unit * unit
                                                                     : defaultSliverArea(layer, dataset.arcs);
      test.sliverControl = options.hasSliverControl ? options.sliverControl : 0;
    } else {
      test.width = options.hasGapWidth ? options.gapWidth * unit : defaultGapWidth(layer, dataset.arcs);
      result.gapWidth = test.width / unit;
    }
    // As in mapshaper, an area limit alone is used as it is to choose the gaps to divide, and
    // with full sliver control to choose the gaps to fill.
    GapTest fillTest = test;
    if (test.area > 0 && !options.hasSliverControl) fillTest.sliverControl = 1;
    if (options.closeOuterGaps &&
        pinchOuterGaps(dataset, layerIndex, test.width > 0 ? test.width : defaultGapWidth(layer, dataset.arcs)) > 0) {
      cutPaths(dataset, snapDistance);
    }

    std::vector<char> use;
    std::vector<char> cutArcs;
    std::vector<double> areas;
    PlanarGraph graph(dataset.arcs, std::vector<char>(static_cast<std::size_t>(dataset.arcs.size()), 0));
    std::vector<std::vector<int>> covering;
    // Which feature owns each face. -1 is a gap, or the space outside.
    std::vector<int> faceOwner;
    auto assignFaces = [&]() {
      use = cutArcs;
      use.resize(static_cast<std::size_t>(dataset.arcs.size()), 0);
      const Layer& polygons = dataset.layers[static_cast<std::size_t>(layerIndex)];
      markLayerArcs(polygons, use);
      graph = PlanarGraph(dataset.arcs, use);
      std::vector<const Shape*> shapes;
      for (const Shape& shape : polygons.shapes) shapes.push_back(&shape);
      covering = graph.coveringShapes(dataset.arcs, shapes);
      areas = shapeAreas(polygons, dataset.arcs);
      faceOwner.assign(covering.size(), -1);
      result.overlapsAssigned = 0;
      for (std::size_t face = 0; face < covering.size(); face++) {
        if (covering[face].size() > 1) result.overlapsAssigned++;
        faceOwner[face] = chooseOwner(covering[face], areas, options.overlapRule);
      }
    };
    assignFaces();
    if (!options.allowOverlaps) {
      cutArcs = partitionGaps(dataset, layerIndex, graph, faceOwner, test, snapDistance);
      if (!cutArcs.empty()) assignFaces();
    }

    Layer& polygons = dataset.layers[static_cast<std::size_t>(layerIndex)];
    std::vector<std::vector<int>> owned(polygons.shapes.size());
    for (int face = 1; face < graph.faceCount(); face++) {
      if (options.allowOverlaps) {
        for (int feature : covering[static_cast<std::size_t>(face)]) owned[static_cast<std::size_t>(feature)].push_back(face);
      } else if (faceOwner[static_cast<std::size_t>(face)] >= 0) {
        owned[static_cast<std::size_t>(faceOwner[static_cast<std::size_t>(face)])].push_back(face);
      }
    }

    for (std::size_t feature = 0; feature < owned.size(); feature++) {
      if (owned[feature].size() < 2) continue;
      owned[feature] = graph.facesAlong(dataset.arcs, polygons.shapes[feature], owned[feature]);
    }

    if (test.active() && !options.allowOverlaps) {
      // The feature with the longest border along a gap, or -1.
      auto longestNeighbor = [&](int face) {
        int best = -1;
        double bestLength = 0;
        for (int half : graph.faceCycles(face)[0]) {
          const int owner = faceOwner[static_cast<std::size_t>(graph.faceOf(half ^ 1))];
          if (owner < 0) continue;
          const double length = arcPathLength(dataset.arcs, {graph.arcOf(half)}, geographic);
          if (length <= bestLength) continue;
          best = owner;
          bestLength = length;
        }
        return best;
      };
      std::vector<int> gaps;
      for (int face = 1; face < graph.faceCount(); face++) {
        if (faceOwner[static_cast<std::size_t>(face)] >= 0) continue;
        const std::vector<std::int32_t> ring = faceRing(graph, face);
        // A part of a divided gap can be wider than the whole gap, so it is not tested again.
        bool divided = false;
        for (std::int32_t id : ring) divided = divided || (!cutArcs.empty() && cutArcs[static_cast<std::size_t>(absArcId(id))]);
        if (divided || fillTest.accepts(dataset.arcs, ring)) gaps.push_back(face);
      }
      std::vector<std::pair<std::int32_t, int>> byArc;
      for (int face : gaps) byArc.push_back({absArcId(graph.ringsOf(face)[0][0]), face});
      std::sort(byArc.begin(), byArc.end());
      for (std::size_t i = 0; i < gaps.size(); i++) gaps[i] = byArc[i].second;
      auto fill = [&](int face, int feature) {
        owned[static_cast<std::size_t>(feature)].push_back(face);
        faceOwner[static_cast<std::size_t>(face)] = feature;
        result.gapsFilled++;
      };
      // Choose every owner before filling, so a filled gap does not count as the border of
      // the next one. A gap with only gaps around it is filled after they are.
      std::vector<int> chosen;
      for (int face : gaps) chosen.push_back(longestNeighbor(face));
      std::vector<int> deferred;
      for (std::size_t i = 0; i < gaps.size(); i++) {
        if (chosen[i] >= 0) fill(gaps[i], chosen[i]);
        else deferred.push_back(gaps[i]);
      }
      for (int face : deferred) {
        const int feature = longestNeighbor(face);
        if (feature >= 0) fill(face, feature);
      }
    }

    std::vector<char> marked(static_cast<std::size_t>(graph.faceCount()), 0);
    for (std::size_t feature = 0; feature < owned.size(); feature++) {
      for (int face : owned[feature]) marked[static_cast<std::size_t>(face)] = 1;
      polygons.shapes[feature] = polygonShape(linkPolygons(dataset.arcs, graph.boundaryOf(owned[feature], marked)));
      for (int face : owned[feature]) marked[static_cast<std::size_t>(face)] = 0;
    }
  }
  for (Layer& layer : dataset.layers) {
    if (layer.type != GeometryType::Polyline || options.polygonsOnly) continue;
    const LineCleaner trimmer(layer, dataset.arcs);
    for (Shape& shape : layer.shapes) trimmer.removeSpikes(shape);
    LineCleaner cleaner(layer, dataset.arcs);
    for (Shape& shape : layer.shapes) cleaner.clean(shape);
  }
  if (!options.allowEmpty) dropEmptyShapes(dataset, options.polygonsOnly);
  if (options.joinArcs) joinArcs(dataset);
  return result;
}

// --- simplify --------------------------------------------------------------------

namespace {

constexpr double kVisvalingamScale = 0.65;

class MinHeap {
 public:
  void init(std::vector<double>& values) {
    data_ = &values;
    const int n = static_cast<int>(values.size());
    heap_.resize(static_cast<std::size_t>(n));
    index_.resize(static_cast<std::size_t>(n));
    count_ = n;
    for (int i = 0; i < n; i++) place(i, i);
    for (int i = (n - 2) >> 1; i >= 0; i--) down(i);
  }

  int size() const { return count_; }

  int pop() {
    if (count_ <= 0) throw std::runtime_error("Tried to pop from an empty heap");
    const int popped = heap_[0];
    index_[static_cast<std::size_t>(popped)] = -1;
    place(0, heap_[static_cast<std::size_t>(--count_)]);
    down(0);
    return popped;
  }

  void updateValue(int valueIndex, double value) {
    (*data_)[static_cast<std::size_t>(valueIndex)] = value;
    const int heapIndex = index_[static_cast<std::size_t>(valueIndex)];
    if (heapIndex < 0 || heapIndex >= count_) throw std::runtime_error("Out-of-range heap index");
    down(up(heapIndex));
  }

 private:
  bool heavier(int heapA, int heapB) const {
    const int i1 = heap_[static_cast<std::size_t>(heapA)];
    const int i2 = heap_[static_cast<std::size_t>(heapB)];
    const double v1 = (*data_)[static_cast<std::size_t>(i1)];
    const double v2 = (*data_)[static_cast<std::size_t>(i2)];
    return v1 > v2 || (v1 == v2 && i1 > i2);
  }

  void place(int heapIndex, int valueIndex) {
    index_[static_cast<std::size_t>(valueIndex)] = heapIndex;
    heap_[static_cast<std::size_t>(heapIndex)] = valueIndex;
  }

  void swapItems(int a, int b) {
    const int ib = heap_[static_cast<std::size_t>(b)];
    place(b, heap_[static_cast<std::size_t>(a)]);
    place(a, ib);
  }

  int up(int idx) {
    while (idx > 0) {
      const int parent = (idx - 1) >> 1;
      if (heavier(idx, parent)) break;
      swapItems(idx, parent);
      idx = parent;
    }
    return idx;
  }

  int compareDown(int idx) const {
    const int a = 2 * idx + 1;
    const int b = a + 1;
    if (a < count_ && heavier(idx, a)) idx = a;
    if (b < count_ && heavier(idx, b)) idx = b;
    return idx;
  }

  void down(int idx) {
    int child = compareDown(idx);
    while (child > idx) {
      swapItems(idx, child);
      idx = child;
      child = compareDown(idx);
    }
  }

  std::vector<double>* data_ = nullptr;
  std::vector<int> heap_;
  std::vector<int> index_;
  int count_ = 0;
};

double weightedArea(double ax, double ay, double bx, double by, double cx, double cy, double weighting) {
  return (1.0 - geom::cosine(ax, ay, bx, by, cx, cy) * weighting) *
         geom::triangleArea(ax, ay, bx, by, cx, cy);
}

double weightedArea3(double ax, double ay, double az, double bx, double by, double bz, double cx, double cy,
                     double cz, double weighting) {
  return (1.0 - geom::cosine3D(ax, ay, az, bx, by, bz, cx, cy, cz) * weighting) *
         geom::triangleArea3D(ax, ay, az, bx, by, bz, cx, cy, cz);
}

void visvalingam(std::vector<double>& kk, const std::vector<double>& xx, const std::vector<double>& yy,
                 const std::vector<double>* zx, const std::vector<double>* zy, const std::vector<double>* zz,
                 double weighting, bool weighted) {
  const int n = static_cast<int>(kk.size());
  std::vector<int> prev(static_cast<std::size_t>(n));
  std::vector<int> next(static_cast<std::size_t>(n));
  for (int c = 0; c < n; c++) {
    const int b = c - 1;
    const int d = c + 1;
    prev[static_cast<std::size_t>(c)] = b;
    next[static_cast<std::size_t>(c)] = d;
    if (b < 0 || d >= n) {
      kk[static_cast<std::size_t>(c)] = std::numeric_limits<double>::infinity();
    } else if (zz) {
      kk[static_cast<std::size_t>(c)] =
          weighted ? weightedArea3(zx->at(static_cast<std::size_t>(b)), zy->at(static_cast<std::size_t>(b)),
                                   zz->at(static_cast<std::size_t>(b)), zx->at(static_cast<std::size_t>(c)),
                                   zy->at(static_cast<std::size_t>(c)), zz->at(static_cast<std::size_t>(c)),
                                   zx->at(static_cast<std::size_t>(d)), zy->at(static_cast<std::size_t>(d)),
                                   zz->at(static_cast<std::size_t>(d)), weighting)
                   : geom::triangleArea3D(zx->at(static_cast<std::size_t>(b)), zy->at(static_cast<std::size_t>(b)),
                                          zz->at(static_cast<std::size_t>(b)), zx->at(static_cast<std::size_t>(c)),
                                          zy->at(static_cast<std::size_t>(c)), zz->at(static_cast<std::size_t>(c)),
                                          zx->at(static_cast<std::size_t>(d)), zy->at(static_cast<std::size_t>(d)),
                                          zz->at(static_cast<std::size_t>(d)));
    } else {
      kk[static_cast<std::size_t>(c)] =
          weighted ? weightedArea(xx[static_cast<std::size_t>(b)], yy[static_cast<std::size_t>(b)],
                                  xx[static_cast<std::size_t>(c)], yy[static_cast<std::size_t>(c)],
                                  xx[static_cast<std::size_t>(d)], yy[static_cast<std::size_t>(d)], weighting)
                   : geom::triangleArea(xx[static_cast<std::size_t>(b)], yy[static_cast<std::size_t>(b)],
                                        xx[static_cast<std::size_t>(c)], yy[static_cast<std::size_t>(c)],
                                        xx[static_cast<std::size_t>(d)], yy[static_cast<std::size_t>(d)]);
    }
  }

  MinHeap heap;
  heap.init(kk);
  double maxVal = -std::numeric_limits<double>::infinity();
  while (heap.size() > 0) {
    const int c = heap.pop();
    double val = kk[static_cast<std::size_t>(c)];
    if (val == std::numeric_limits<double>::infinity()) break;
    if (val < maxVal) {
      kk[static_cast<std::size_t>(c)] = maxVal;
    } else {
      maxVal = val;
    }
    const int b = prev[static_cast<std::size_t>(c)];
    const int d = next[static_cast<std::size_t>(c)];
    auto metricAt = [&](int left, int mid, int right) {
      if (zz) {
        return weighted
                   ? weightedArea3(zx->at(static_cast<std::size_t>(left)), zy->at(static_cast<std::size_t>(left)),
                                   zz->at(static_cast<std::size_t>(left)), zx->at(static_cast<std::size_t>(mid)),
                                   zy->at(static_cast<std::size_t>(mid)), zz->at(static_cast<std::size_t>(mid)),
                                   zx->at(static_cast<std::size_t>(right)), zy->at(static_cast<std::size_t>(right)),
                                   zz->at(static_cast<std::size_t>(right)), weighting)
                   : geom::triangleArea3D(zx->at(static_cast<std::size_t>(left)), zy->at(static_cast<std::size_t>(left)),
                                          zz->at(static_cast<std::size_t>(left)), zx->at(static_cast<std::size_t>(mid)),
                                          zy->at(static_cast<std::size_t>(mid)), zz->at(static_cast<std::size_t>(mid)),
                                          zx->at(static_cast<std::size_t>(right)), zy->at(static_cast<std::size_t>(right)),
                                          zz->at(static_cast<std::size_t>(right)));
      }
      return weighted ? weightedArea(xx[static_cast<std::size_t>(left)], yy[static_cast<std::size_t>(left)],
                                     xx[static_cast<std::size_t>(mid)], yy[static_cast<std::size_t>(mid)],
                                     xx[static_cast<std::size_t>(right)], yy[static_cast<std::size_t>(right)], weighting)
                      : geom::triangleArea(xx[static_cast<std::size_t>(left)], yy[static_cast<std::size_t>(left)],
                                           xx[static_cast<std::size_t>(mid)], yy[static_cast<std::size_t>(mid)],
                                           xx[static_cast<std::size_t>(right)], yy[static_cast<std::size_t>(right)]);
    };
    if (b > 0) heap.updateValue(b, metricAt(prev[static_cast<std::size_t>(b)], b, d));
    if (d < n - 1) heap.updateValue(d, metricAt(b, d, next[static_cast<std::size_t>(d)]));
    next[static_cast<std::size_t>(b)] = d;
    prev[static_cast<std::size_t>(d)] = b;
  }

  for (int i = 1; i < n - 1; i++) {
    kk[static_cast<std::size_t>(i)] = std::sqrt(kk[static_cast<std::size_t>(i)]) * kVisvalingamScale;
  }
}

double douglasPeuckerSegment(std::vector<double>& dest, const std::vector<double>& xx, const std::vector<double>& yy,
                             const std::vector<double>* zx, const std::vector<double>* zy, const std::vector<double>* zz,
                             int start, int end, int depth, double distSqPrev) {
  const double ax = zx ? (*zx)[static_cast<std::size_t>(start)] : xx[static_cast<std::size_t>(start)];
  const double ay = zy ? (*zy)[static_cast<std::size_t>(start)] : yy[static_cast<std::size_t>(start)];
  const double az = zz ? (*zz)[static_cast<std::size_t>(start)] : 0;
  const double cx = zx ? (*zx)[static_cast<std::size_t>(end)] : xx[static_cast<std::size_t>(end)];
  const double cy = zy ? (*zy)[static_cast<std::size_t>(end)] : yy[static_cast<std::size_t>(end)];
  const double cz = zz ? (*zz)[static_cast<std::size_t>(end)] : 0;

  double maxDistSq = 0;
  int maxIdx = start;
  for (int i = start + 1; i < end; i++) {
    double distSq;
    if (zz) {
      distSq = geom::pointSegDistSq3D((*zx)[static_cast<std::size_t>(i)], (*zy)[static_cast<std::size_t>(i)],
                                      (*zz)[static_cast<std::size_t>(i)], ax, ay, az, cx, cy, cz);
    } else {
      distSq = geom::pointSegDistSq(xx[static_cast<std::size_t>(i)], yy[static_cast<std::size_t>(i)], ax, ay, cx, cy);
    }
    if (distSq >= maxDistSq) {
      maxDistSq = distSq;
      maxIdx = i;
    }
  }
  if (distSqPrev < maxDistSq) maxDistSq = distSqPrev;

  double distSqLeft = 0;
  double distSqRight = 0;
  if (maxIdx - start > 1) distSqLeft = douglasPeuckerSegment(dest, xx, yy, zx, zy, zz, start, maxIdx, depth + 1, maxDistSq);
  if (end - maxIdx > 1) distSqRight = douglasPeuckerSegment(dest, xx, yy, zx, zy, zz, maxIdx, end, depth + 1, maxDistSq);

  const double sx = xx[static_cast<std::size_t>(start)];
  const double sy = yy[static_cast<std::size_t>(start)];
  const double ex = xx[static_cast<std::size_t>(end)];
  const double ey = yy[static_cast<std::size_t>(end)];
  if (depth == 1 && sx == ex && sy == ey) maxDistSq = std::max(distSqLeft, distSqRight);

  if (maxIdx != start && maxIdx != end) dest[static_cast<std::size_t>(maxIdx)] = std::sqrt(maxDistSq);
  return maxDistSq;
}

void douglasPeucker(std::vector<double>& dest, const std::vector<double>& xx, const std::vector<double>& yy,
                    const std::vector<double>* zx, const std::vector<double>* zy, const std::vector<double>* zz) {
  const int n = static_cast<int>(dest.size());
  if (n == 0) return;
  dest[0] = std::numeric_limits<double>::infinity();
  dest[static_cast<std::size_t>(n - 1)] = std::numeric_limits<double>::infinity();
  if (n > 2) {
    douglasPeuckerSegment(dest, xx, yy, zx, zy, zz, 0, n - 1, 1, std::numeric_limits<double>::max());
  }
}

double findMaxThreshold(const std::vector<double>& zz, int start, int len) {
  double maxZ = 0;
  for (int i = 0; i < len; i++) {
    const double z = zz[static_cast<std::size_t>(start + i)];
    if (z > maxZ && z < std::numeric_limits<double>::infinity()) maxZ = z;
  }
  return maxZ;
}

void protectWorldEdges(ArcCollection& arcs) {
  const double e = 1e-12;
  const Bounds world{-180.0 + e, -90.0 + e, 180.0 - e, 90.0 - e, false};
  if (world.contains(arcs.bounds())) return;
  const auto& xx = arcs.xx();
  const auto& yy = arcs.yy();
  auto& zz = arcs.zz();
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::int32_t start = arcs.arcStart(arc);
    const std::int32_t len = arcs.nn()[static_cast<std::size_t>(arc)];
    double lockZ = 0;
    for (std::int32_t i = 0; i < len; i++) {
      const double x = xx[static_cast<std::size_t>(start + i)];
      const double y = yy[static_cast<std::size_t>(start + i)];
      if (x >= world.xmax || x <= world.xmin || y <= world.ymin || y >= world.ymax) {
        if (lockZ == 0) lockZ = findMaxThreshold(zz, start, len);
        if (zz[static_cast<std::size_t>(start + i)] != std::numeric_limits<double>::infinity()) {
          zz[static_cast<std::size_t>(start + i)] = lockZ;
        }
      }
    }
  }
}

void simplifyPaths(ArcCollection& arcs, const SimplifyOptions& options, bool spherical) {
  std::vector<double> thresholds(static_cast<std::size_t>(arcs.pointCount()), 0);
  const bool weighted = options.method == SimplifyOptions::Method::WeightedVisvalingam;
  const bool vis = options.method != SimplifyOptions::Method::DouglasPeucker;
  for (std::int32_t arc = 0; arc < arcs.size(); arc++) {
    const std::int32_t start = arcs.arcStart(arc);
    const std::int32_t len = arcs.nn()[static_cast<std::size_t>(arc)];
    if (len <= 0) continue;
    std::vector<double> xx(arcs.xx().begin() + start, arcs.xx().begin() + start + len);
    std::vector<double> yy(arcs.yy().begin() + start, arcs.yy().begin() + start + len);
    std::vector<double> kk(static_cast<std::size_t>(len));
    std::vector<double> gx, gy, gz;
    const std::vector<double>* zx = nullptr;
    const std::vector<double>* zy = nullptr;
    const std::vector<double>* zz = nullptr;
    if (spherical) {
      gx.resize(static_cast<std::size_t>(len));
      gy.resize(static_cast<std::size_t>(len));
      gz.resize(static_cast<std::size_t>(len));
      for (std::int32_t i = 0; i < len; i++) {
        const geom::Xyz p = geom::lngLatToXyz(xx[static_cast<std::size_t>(i)], yy[static_cast<std::size_t>(i)]);
        gx[static_cast<std::size_t>(i)] = p.x;
        gy[static_cast<std::size_t>(i)] = p.y;
        gz[static_cast<std::size_t>(i)] = p.z;
      }
      zx = &gx;
      zy = &gy;
      zz = &gz;
    }
    if (vis) {
      visvalingam(kk, xx, yy, zx, zy, zz, options.weighting, weighted);
    } else {
      douglasPeucker(kk, xx, yy, zx, zy, zz);
    }
    std::copy(kk.begin(), kk.end(), thresholds.begin() + start);
  }
  arcs.setThresholds(std::move(thresholds));
  if (spherical) protectWorldEdges(arcs);
}

Bounds ringBounds(const ArcCollection& arcs, const Part& ring) {
  Bounds b;
  std::vector<double> xs;
  std::vector<double> ys;
  bool first = true;
  for (std::int32_t id : ring.arcs) {
    arcs.appendPoints(id, xs, ys, !first, false);
    first = false;
  }
  for (std::size_t i = 0; i < xs.size(); i++) b.add(xs[i], ys[i]);
  return b;
}

// Positive if the ring is clockwise, so that a ring that has flipped is not counted
double ringArea(const ArcCollection& arcs, const Part& ring) {
  std::vector<double> xs;
  std::vector<double> ys;
  bool first = true;
  for (std::int32_t id : ring.arcs) {
    arcs.appendPoints(id, xs, ys, !first, true);
    first = false;
  }
  const int n = static_cast<int>(xs.size());
  double sum = 0;
  for (int i = 0; i < n; i++) {
    const int j = (i + 1) % n;
    sum += (xs[static_cast<std::size_t>(j)] - xs[0]) * (ys[static_cast<std::size_t>(i)] - ys[0]) -
           (xs[static_cast<std::size_t>(i)] - xs[0]) * (ys[static_cast<std::size_t>(j)] - ys[0]);
  }
  return sum * 0.5;
}

int lockMaxThreshold(ArcCollection& arcs, const Part& ring) {
  double targetZ = 0;
  std::int32_t targetArc = -1;
  for (std::int32_t arcId : ring.arcs) {
    const std::int32_t id = absArcId(arcId);
    const std::int32_t start = arcs.arcStart(id);
    const std::int32_t len = arcs.nn()[static_cast<std::size_t>(id)];
    for (std::int32_t i = 1; i < len - 1; i++) {
      const double z = arcs.zz()[static_cast<std::size_t>(start + i)];
      if (z < std::numeric_limits<double>::infinity() && z > targetZ) {
        targetZ = z;
        targetArc = id;
      }
    }
  }
  if (!(targetZ > 0) || targetArc < 0) return 0;
  const std::int32_t start = arcs.arcStart(targetArc);
  const std::int32_t len = arcs.nn()[static_cast<std::size_t>(targetArc)];
  int count = 0;
  for (std::int32_t i = start; i < start + len; i++) {
    if (arcs.zz()[static_cast<std::size_t>(i)] == targetZ) {
      arcs.zz()[static_cast<std::size_t>(i)] = std::numeric_limits<double>::infinity();
      count++;
    }
  }
  return count;
}

void keepEveryPolygon(Dataset& dataset) {
  const double saved = dataset.arcs.retainedInterval();
  for (Layer& layer : dataset.layers) {
    if (layer.type != GeometryType::Polygon) continue;
    for (Shape& shape : layer.shapes) {
      const Part* best = nullptr;
      double bestArea = 0;
      for (const Part& part : shape.parts) {
        const double area = ringBounds(dataset.arcs, part).area();
        if (area > bestArea) {
          bestArea = area;
          best = &part;
        }
      }
      if (!best || best->arcs.empty()) continue;
      dataset.arcs.setRetainedInterval(std::numeric_limits<double>::infinity());
      double area = ringArea(dataset.arcs, *best);
      int guard = 0;
      while (area <= 1e-10) {
        if (lockMaxThreshold(dataset.arcs, *best) == 0) break;
        area = ringArea(dataset.arcs, *best);
        if (++guard > dataset.arcs.pointCount() + 2) break;
      }
      dataset.arcs.setRetainedInterval(saved);
    }
  }
}

struct RepairCounts {
  int repaired = 0;
  int unfixable = 0;
  int spikes = 0;
  int rings = 0;
};

// Rolls back simplification where it made boundaries cross, double back on themselves,
// or move past a ring that is not connected to them. Follows mapshaper's
// post-simplify-repair and point-side-repair.
class SimplifyRepair {
 public:
  explicit SimplifyRepair(Dataset& dataset)
      : dataset_(dataset),
        arcs_(dataset.arcs),
        zlim_(dataset.arcs.retainedInterval()),
        tolerance_(highPrecisionSnapInterval(dataset.arcs.bounds())),
        used_(static_cast<std::size_t>(dataset.arcs.size()), 0),
        ringUsed_(used_) {
    for (const Layer& layer : dataset.layers) {
      for (const Shape& shape : layer.shapes) {
        for (const Part& part : shape.parts) {
          for (std::int32_t id : part.arcs) {
            used_[at(absArcId(id))] = 1;
            if (layer.type == GeometryType::Polygon) ringUsed_[at(absArcId(id))] = 1;
          }
        }
      }
    }
    findRingPoints();
  }

  RepairCounts run() {
    RepairCounts counts;
    // Spikes come first, because restoring a vertex could cause a crossing.
    counts.spikes = repairSpikes();
    std::vector<Hit> hits = findAll();
    const int before = static_cast<int>(hits.size());
    unwindAll(hits);
    while (repairSides() > 0) {
      // Restored vertices can cause new crossings.
      hits = findAll();
      unwindAll(hits);
    }
    counts.unfixable = static_cast<int>(hits.size());
    counts.repaired = std::max(0, before - counts.unfixable);
    counts.rings = static_cast<int>(std::count(misplaced_.begin(), misplaced_.end(), char{1}));
    return counts;
  }

 private:
  // Two sections of path that meet. The first and last index are equal for a vertex.
  struct Hit {
    SegmentRef a;
    SegmentRef b;
  };
  struct Target {
    SegmentRef a;  // the section to restore vertices in
    SegmentRef b;
    double z = 0;
  };
  struct RingPoint {
    double x = 0;
    double y = 0;
    int group = 0;
    std::vector<std::int32_t> arcs;
  };

  static std::size_t at(std::int32_t i) { return static_cast<std::size_t>(i); }
  double x(std::int32_t i) const { return arcs_.xx()[at(i)]; }
  double y(std::int32_t i) const { return arcs_.yy()[at(i)]; }
  double z(std::int32_t i) const { return arcs_.zz()[at(i)]; }

  // The first of the most important removed vertices inside a section, or -1.
  std::int32_t nextRemovable(const SegmentRef& span) const {
    double best = 0;
    std::int32_t found = -1;
    for (std::int32_t i = span.i0 + 1; i < span.i1; i++) {
      if (z(i) < zlim_ && z(i) > best) {
        best = z(i);
        found = i;
      }
    }
    return found;
  }

  std::vector<Hit> findHits(const std::vector<SegmentRef>& segments) const {
    std::vector<Hit> hits;
    std::set<std::array<std::int32_t, 4>> seen;
    forEachSegmentPair(arcs_.xx(), arcs_.yy(), segments, 0, [&](int s, int t) {
      const SegmentRef& a = segments[at(s)];
      const SegmentRef& b = segments[at(t)];
      if (a.i0 == b.i0 || a.i0 == b.i1 || a.i1 == b.i0 || a.i1 == b.i1) return true;
      double points[8];
      const int count = segmentIntersection(x(a.i0), y(a.i0), x(a.i1), y(a.i1), x(b.i0), y(b.i0), x(b.i1), y(b.i1),
                                            tolerance_, points);
      for (int k = 0; k < count; k++) {
        Hit hit{sectionAt(a, points[2 * k], points[2 * k + 1]), sectionAt(b, points[2 * k], points[2 * k + 1])};
        if (hit.b.i0 < hit.a.i0) std::swap(hit.a, hit.b);
        // The two segments on either side of a vertex can both report it.
        if (hit.a.i0 != hit.a.i1 && hit.b.i0 != hit.b.i1) hits.push_back(hit);
        else if (seen.insert({hit.a.i0, hit.a.i1, hit.b.i0, hit.b.i1}).second) hits.push_back(hit);
      }
      return true;
    });
    return hits;
  }

  SegmentRef sectionAt(const SegmentRef& segment, double px, double py) const {
    for (std::int32_t i : {segment.i0, segment.i1}) {
      if (x(i) == px && y(i) == py) return {i, i};
    }
    return segment;
  }

  std::vector<Hit> findAll() const {
    std::vector<SegmentRef> segments;
    for (std::int32_t arc = 0; arc < arcs_.size(); arc++) {
      if (!used_[at(arc)]) continue;
      const std::vector<std::int32_t> ids = arcs_.retainedIndices(arc);
      for (std::size_t i = 1; i < ids.size(); i++) segments.push_back({ids[i - 1], ids[i]});
    }
    return findHits(segments);
  }

  void addSection(const SegmentRef& path, const SegmentRef& other, bool simplified, std::vector<SegmentRef>& out) const {
    Bounds box;
    for (std::int32_t i = other.i0; i <= other.i1; i++) box.add(x(i), y(i));
    if (path.i0 == path.i1) {
      out.push_back(path);
      return;
    }
    std::int32_t prev = path.i0;
    for (std::int32_t i = path.i0 + 1; i <= path.i1; i++) {
      if (simplified && z(i) < zlim_) continue;
      if (std::max(x(prev), x(i)) >= box.xmin - tolerance_ && std::min(x(prev), x(i)) <= box.xmax + tolerance_ &&
          std::max(y(prev), y(i)) >= box.ymin - tolerance_ && std::min(y(prev), y(i)) <= box.ymax + tolerance_) {
        out.push_back({prev, i});
      }
      prev = i;
    }
  }

  // Where two sections meet each other, using either the simplified or original vertices.
  std::vector<Hit> pathHits(const SegmentRef& a, const SegmentRef& b, bool simplified) const {
    std::vector<SegmentRef> segments;
    addSection(a, b, simplified, segments);
    const std::size_t first = segments.size();
    if (first == 0) return {};
    addSection(b, a, simplified, segments);
    if (segments.size() == first) return {};
    std::vector<Hit> hits = findHits(segments);
    auto inside = [](const SegmentRef& section, const SegmentRef& path) {
      return section.i0 >= path.i0 && section.i1 <= path.i1;
    };
    hits.erase(std::remove_if(hits.begin(), hits.end(),
                              [&](const Hit& hit) {
                                return !(inside(hit.a, a) && inside(hit.b, b)) && !(inside(hit.a, b) && inside(hit.b, a));
                              }),
               hits.end());
    return hits;
  }

  std::vector<Target> targetsOf(const std::vector<Hit>& hits) const {
    std::vector<Target> targets;
    for (const Hit& hit : hits) {
      const std::int32_t i = nextRemovable(hit.a);
      const std::int32_t j = nextRemovable(hit.b);
      if (i < 0 && j < 0) continue;
      if (j < 0 || (i >= 0 && z(i) > z(j))) targets.push_back({hit.a, hit.b, z(i)});
      else targets.push_back({hit.b, hit.a, z(j)});
    }
    return targets;
  }

  void unwindAll(std::vector<Hit>& hits) {
    while (unwind(hits) > 0) hits = findAll();
  }

  int unwind(const std::vector<Hit>& hits) {
    std::vector<Target> queue = targetsOf(hits);
    // Vertices cannot separate lines that already met before simplification.
    queue.erase(std::remove_if(queue.begin(), queue.end(),
                               [&](const Target& target) { return !pathHits(target.a, target.b, false).empty(); }),
                queue.end());
    auto byZ = [](const Target& a, const Target& b) { return a.z < b.z; };
    std::stable_sort(queue.begin(), queue.end(), byZ);
    int changes = 0;
    while (!queue.empty()) {
      const Target target = queue.back();
      queue.pop_back();
      // Look again, because an earlier repair may have changed things.
      std::vector<Target> targets = targetsOf(pathHits(target.a, target.b, true));
      if (targets.empty()) continue;
      auto best = targets.begin();
      for (auto it = targets.begin(); it != targets.end(); ++it) {
        if (it->z > best->z) best = it;
      }
      if (best->z >= target.z) {
        const Target chosen = *best;
        targets.erase(best);
        std::int32_t from = chosen.a.i0;
        for (std::int32_t i = chosen.a.i0 + 1; i <= chosen.a.i1; i++) {
          if (z(i) != chosen.z && i != chosen.a.i1) continue;
          targets.push_back({{from, i}, chosen.b, chosen.z});
          if (i != chosen.a.i1) arcs_.zz()[at(i)] = zlim_;
          from = i;
        }
        changes++;
      }
      for (const Target& next : targets) queue.insert(std::upper_bound(queue.begin(), queue.end(), next, byZ), next);
    }
    return changes;
  }

  struct Spike {
    SegmentRef a;
    SegmentRef b;
  };

  // Places where a ring doubles back along the same line.
  void findSpikes(const Part& ring, std::vector<Spike>& out) const {
    auto lastOf = [&](std::int32_t arc) { return arcs_.arcStart(arc) + arcs_.nn()[at(arc)] - 1; };
    bool flat = false;  // an arc that has been reduced to one segment
    for (std::int32_t id : ring.arcs) {
      const std::int32_t arc = absArcId(id);
      const std::int32_t start = arcs_.arcStart(arc);
      bool reduced = lastOf(arc) - start > 1;
      for (std::int32_t i = start + 1; i < lastOf(arc) && reduced; i++) reduced = z(i) < zlim_;
      flat = flat || reduced;
    }
    flat = flat && ring.arcs.size() > 1;
    using Line = std::array<double, 4>;
    std::map<Line, SegmentRef> lines;
    std::map<std::int32_t, SegmentRef> paths;
    std::vector<Spike> found;
    int segments = 0;
    int doubled = 0;
    for (std::int32_t id : ring.arcs) {
      const std::int32_t arc = absArcId(id);
      const std::int32_t start = arcs_.arcStart(arc);
      const std::int32_t end = lastOf(arc);
      std::int32_t a = -1;
      std::int32_t b = start;
      int n = 0;
      for (std::int32_t i = start + 1; i <= end; i++) {
        if (z(i) < zlim_ || (x(i) == x(b) && y(i) == y(b))) continue;
        if (a >= 0 && x(i) == x(a) && y(i) == y(a)) {
          found.push_back({{a, b}, {b, i}});
          doubled += 2;
        }
        a = b;
        b = i;
        n++;
      }
      if (n == 0) continue;
      segments += n;
      if (ring.arcs.size() == 1) continue;
      const std::int32_t first = id < 0 ? end : start;
      const std::int32_t last = id < 0 ? start : end;
      if (flat && n == 1) {
        const auto match = lines.find(Line{x(last), y(last), x(first), y(first)});
        if (match != lines.end()) {
          found.push_back({match->second, {start, end}});
          doubled += 2;
        }
        lines[Line{x(first), y(first), x(last), y(last)}] = {start, end};
      } else {
        const auto match = paths.find(~id);
        if (match != paths.end()) {
          found.push_back({match->second, {start, end}});
          doubled += n * 2;
        }
        paths[id] = {start, end};
      }
    }
    // Rings that have collapsed completely are left out of the output.
    if (found.empty() || doubled >= segments || ringArea(arcs_, ring) == 0) return;
    out.insert(out.end(), found.begin(), found.end());
  }

  int repairSpikes() {
    std::vector<Spike> spikes;
    for (const Layer& layer : dataset_.layers) {
      if (layer.type != GeometryType::Polygon) continue;
      for (const Shape& shape : layer.shapes) {
        for (const Part& part : shape.parts) findSpikes(part, spikes);
      }
    }
    auto simplified = [&](const SegmentRef& path) {
      for (std::int32_t i = path.i0 + 1; i < path.i1; i++) {
        if (z(i) >= zlim_) return false;
      }
      return true;
    };
    auto sameVertices = [&](const SegmentRef& a, const SegmentRef& b) {
      const std::int32_t n = a.i1 - a.i0;
      if (n != b.i1 - b.i0) return false;
      bool forward = true;
      bool reverse = true;
      for (std::int32_t i = 0; i <= n; i++) {
        forward = forward && x(a.i0 + i) == x(b.i0 + i) && y(a.i0 + i) == y(b.i0 + i);
        reverse = reverse && x(a.i0 + i) == x(b.i1 - i) && y(a.i0 + i) == y(b.i1 - i);
      }
      return forward || reverse;
    };
    int count = 0;
    for (const Spike& spike : spikes) {
      if (!simplified(spike.a) || !simplified(spike.b) || sameVertices(spike.a, spike.b)) continue;
      const std::int32_t i = nextRemovable(spike.a);
      const std::int32_t j = nextRemovable(spike.b);
      const std::int32_t target = j < 0 || (i >= 0 && z(i) > z(j)) ? i : j;
      if (target < 0) continue;
      arcs_.zz()[at(target)] = zlim_;
      count++;
    }
    return count;
  }

  // One vertex from each group of connected rings. Boundaries that do not cross can only
  // change sides together, so one point is enough to notice it.
  void findRingPoints() {
    std::vector<int> parent(at(arcs_.size()));
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int i) {
      while (parent[at(i)] != i) i = parent[at(i)] = parent[at(parent[at(i)])];
      return i;
    };
    std::map<std::pair<double, double>, int> nodes;
    for (std::int32_t arc = 0; arc < arcs_.size(); arc++) {
      const std::int32_t length = arcs_.nn()[at(arc)];
      if (!ringUsed_[at(arc)] || length == 0) continue;
      const std::int32_t start = arcs_.arcStart(arc);
      for (std::int32_t i : {start, start + length - 1}) {
        const auto entry = nodes.emplace(std::make_pair(x(i), y(i)), arc);
        if (!entry.second) parent[at(root(arc))] = root(entry.first->second);
      }
    }
    groups_.assign(at(arcs_.size()), -1);
    std::map<int, std::size_t> known;
    for (std::int32_t arc = 0; arc < arcs_.size(); arc++) {
      if (!ringUsed_[at(arc)] || arcs_.nn()[at(arc)] == 0) continue;
      const int group = root(arc);
      groups_[at(arc)] = group;
      const auto entry = known.emplace(group, ringPoints_.size());
      if (entry.second) {
        const std::int32_t start = arcs_.arcStart(arc);
        ringPoints_.push_back({x(start), y(start), group, {}});
      }
      ringPoints_[entry.first->second].arcs.push_back(arc);
    }
    misplaced_.assign(ringPoints_.size(), 0);
    byX_.resize(ringPoints_.size());
    std::iota(byX_.begin(), byX_.end(), 0);
    std::sort(byX_.begin(), byX_.end(), [&](int a, int b) { return ringPoints_[at(a)].x < ringPoints_[at(b)].x; });
  }

  // True if every ring in the group has collapsed.
  bool hidden(const RingPoint& point) const {
    std::vector<std::int32_t> found;
    for (std::int32_t arc : point.arcs) {
      const std::int32_t start = arcs_.arcStart(arc);
      for (std::int32_t i = start; i < start + arcs_.nn()[at(arc)]; i++) {
        if (z(i) < zlim_) continue;
        const bool repeated =
            std::any_of(found.begin(), found.end(), [&](std::int32_t j) { return x(i) == x(j) && y(i) == y(j); });
        if (repeated) continue;
        found.push_back(i);
        if (found.size() == 3) return false;
      }
    }
    return true;
  }

  // Ring points between the original section and the straight line that replaced it.
  std::vector<int> pointsMoved(const SegmentRef& section, int group, const std::vector<char>& isHidden) const {
    std::vector<int> moved;
    Bounds box;
    for (std::int32_t i = section.i0; i <= section.i1; i++) box.add(x(i), y(i));
    auto it = std::lower_bound(byX_.begin(), byX_.end(), box.xmin,
                               [&](int id, double value) { return ringPoints_[at(id)].x < value; });
    for (; it != byX_.end() && ringPoints_[at(*it)].x <= box.xmax; ++it) {
      const RingPoint& p = ringPoints_[at(*it)];
      if (p.y < box.ymin || p.y > box.ymax || p.group == group || isHidden[at(*it)]) continue;
      int winding = 0;
      for (std::int32_t i = section.i0; i <= section.i1; i++) {
        const std::int32_t j = i == section.i1 ? section.i0 : i + 1;
        const double side = (x(j) - x(i)) * (p.y - y(i)) - (p.x - x(i)) * (y(j) - y(i));
        if (y(i) <= p.y && p.y < y(j) && side > 0) winding++;
        if (y(j) <= p.y && p.y < y(i) && side < 0) winding--;
      }
      if (winding != 0) moved.push_back(*it);
    }
    return moved;
  }

  int repairSides() {
    if (ringPoints_.size() < 2) return 0;
    std::vector<char> isHidden;
    for (const RingPoint& point : ringPoints_) isHidden.push_back(hidden(point) ? 1 : 0);
    int count = 0;
    for (std::int32_t arc = 0; arc < arcs_.size(); arc++) {
      if (!ringUsed_[at(arc)]) continue;
      std::vector<SegmentRef> sections;
      const std::vector<std::int32_t> ids = arcs_.retainedIndices(arc);
      for (std::size_t i = 1; i < ids.size(); i++) sections.push_back({ids[i - 1], ids[i]});
      while (!sections.empty()) {
        const SegmentRef section = sections.back();
        sections.pop_back();
        if (section.i1 - section.i0 < 2) continue;
        const std::vector<int> moved = pointsMoved(section, groups_[at(arc)], isHidden);
        if (moved.empty()) continue;
        const std::int32_t i = nextRemovable(section);
        if (i < 0) continue;
        for (int id : moved) misplaced_[at(id)] = 1;
        arcs_.zz()[at(i)] = zlim_;
        count++;
        sections.push_back({section.i0, i});
        sections.push_back({i, section.i1});
      }
    }
    return count;
  }

  Dataset& dataset_;
  ArcCollection& arcs_;
  double zlim_;
  double tolerance_;
  std::vector<char> used_;
  std::vector<char> ringUsed_;
  std::vector<int> groups_;  // connected rings that an arc belongs to
  std::vector<RingPoint> ringPoints_;
  std::vector<int> byX_;
  std::vector<char> misplaced_;
};

}  // namespace

SimplifyResult simplifyDataset(Dataset& dataset, const SimplifyOptions& options) {
  SimplifyResult result;
  if (dataset.arcs.empty()) return result;
  if (!options.hasPercentage && !options.hasInterval) {
    throw std::runtime_error("Missing a simplification amount");
  }
  const bool spherical = !options.planar && !dataset.arcs.isPlanar();
  simplifyPaths(dataset.arcs, options, spherical);
  if (options.hasPercentage) {
    dataset.arcs.setRetainedPct(options.percentage);
  } else {
    dataset.arcs.setRetainedInterval(options.interval);
  }
  result.interval = dataset.arcs.retainedInterval();
  if (options.keepShapes) keepEveryPolygon(dataset);
  if (options.repair && dataset.arcs.retainedInterval() > 0) {
    const RepairCounts counts = SimplifyRepair(dataset).run();
    result.repaired = counts.repaired;
    result.unfixable = counts.unfixable;
    result.spikes = counts.spikes;
    result.rings = counts.rings;
  }
  return result;
}

}  // namespace mapshp
