#include "geometry.hpp"
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>

namespace apsc {

    // Add these functions if not already present in geometry.cpp

    double signed_area(const Ring& ring) {
        if (ring.vertices.size() < 3) return 0.0;

        double area = 0.0;
        size_t n = ring.vertices.size();

        for (size_t i = 0; i < n; ++i) {
            const Point& p1 = ring.vertices[i];
            const Point& p2 = ring.vertices[(i + 1) % n];
            area += (p1.x * p2.y - p2.x * p1.y);
        }

        return area * 0.5;
    }

    double total_signed_area(const Polygon& polygon) {
        double total = 0.0;
        for (const auto& ring : polygon.rings) {
            total += signed_area(ring);
        }
        return total;
    }

    bool is_counter_clockwise(const Ring& ring) {
        return signed_area(ring) > 0;
    }

    bool is_clockwise(const Ring& ring) {
        return signed_area(ring) < 0;
    }

    bool ring_is_simple(const Ring& ring) {
        // Check for self-intersections
        size_t n = ring.vertices.size();
        if (n < 3) return false;

        auto segments_intersect = [](const Point& a1, const Point& a2,
            const Point& b1, const Point& b2) {
                auto orientation = [](const Point& p, const Point& q, const Point& r) {
                    double val = (q.y - p.y) * (r.x - q.x) - (q.x - p.x) * (r.y - q.y);
                    if (std::abs(val) < 1e-12) return 0;
                    return (val > 0) ? 1 : 2;
                    };

                int o1 = orientation(a1, a2, b1);
                int o2 = orientation(a1, a2, b2);
                int o3 = orientation(b1, b2, a1);
                int o4 = orientation(b1, b2, a2);

                if (o1 != o2 && o3 != o4) return true;

                auto on_segment = [](const Point& p, const Point& q, const Point& r) {
                    if (std::abs((q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x)) > 1e-12) return false;
                    return std::min(p.x, q.x) <= r.x + 1e-12 && r.x <= std::max(p.x, q.x) + 1e-12 &&
                        std::min(p.y, q.y) <= r.y + 1e-12 && r.y <= std::max(p.y, q.y) + 1e-12;
                    };

                if (o1 == 0 && on_segment(a1, a2, b1)) return true;
                if (o2 == 0 && on_segment(a1, a2, b2)) return true;
                if (o3 == 0 && on_segment(b1, b2, a1)) return true;
                if (o4 == 0 && on_segment(b1, b2, a2)) return true;

                return false;
            };

        for (size_t i = 0; i < n; ++i) {
            const Point& a1 = ring.vertices[i];
            const Point& a2 = ring.vertices[(i + 1) % n];

            for (size_t j = i + 2; j < n; ++j) {
                const Point& b1 = ring.vertices[j];
                const Point& b2 = ring.vertices[(j + 1) % n];

                // Skip adjacent edges
                if ((j == i + 1) || (i == 0 && j == n - 1)) continue;

                if (segments_intersect(a1, a2, b1, b2)) {
                    return false;
                }
            }
        }

        return true;
    }

    bool polygon_topology_is_valid(const Polygon& polygon) {
        // Check each ring is simple
        for (const auto& ring : polygon.rings) {
            if (!ring_is_simple(ring)) return false;
        }

        // Check ring orientations
        if (!polygon.rings.empty()) {
            if (!is_counter_clockwise(polygon.rings[0])) return false;  // Exterior must be CCW

            for (size_t i = 1; i < polygon.rings.size(); ++i) {
                if (!is_clockwise(polygon.rings[i])) return false;  // Holes must be CW
            }
        }

        // Check holes inside exterior
        if (polygon.rings.size() > 1) {
            const auto& exterior = polygon.rings[0];

            // Simple point-in-polygon test
            auto point_in_polygon = [](const Point& p, const Ring& ring) {
                bool inside = false;
                size_t n = ring.vertices.size();

                for (size_t i = 0, j = n - 1; i < n; j = i++) {
                    const Point& vi = ring.vertices[i];
                    const Point& vj = ring.vertices[j];

                    if (((vi.y > p.y) != (vj.y > p.y)) &&
                        (p.x < (vj.x - vi.x) * (p.y - vi.y) / (vj.y - vi.y) + vi.x)) {
                        inside = !inside;
                    }
                }
                return inside;
                };

            for (size_t i = 1; i < polygon.rings.size(); ++i) {
                // Check at least one vertex of hole is inside exterior
                bool inside = point_in_polygon(polygon.rings[i].vertices[0], exterior);
                if (!inside) return false;
            }
        }

        return true;
    }

}  // namespace apsc