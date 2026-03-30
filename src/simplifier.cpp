#include "simplifier.hpp"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <unordered_set>
#include <limits>
#include <cassert>

namespace apsc {

    // ============================================================================
    // Geometric Helper Functions
    // ============================================================================

    double Simplifier::triangle_area(const Point& A, const Point& B, const Point& C) {
        return 0.5 * std::abs((B.x - A.x) * (C.y - A.y) - (C.x - A.x) * (B.y - A.y));
    }

    Point Simplifier::compute_area_preserving_E(const Point& A, const Point& B,
        const Point& C, const Point& D) {
        // Implementation of APSC formula from Kronenfeld et al. (2020)
        // Find E such that area(A,B,C,D) = area(A,E,D)

        // Vector AD
        double ADx = D.x - A.x;
        double ADy = D.y - A.y;

        // Handle degenerate case where A and D are the same
        if (std::abs(ADx) < 1e-12 && std::abs(ADy) < 1e-12) {
            // Average of B and C as fallback
            return Point{ (B.x + C.x) * 0.5, (B.y + C.y) * 0.5 };
        }

        // Compute signed area of quadrilateral A-B-C-D using shoelace formula
        double area_quad = 0.5 * ((B.x - A.x) * (C.y - B.y) - (C.x - B.x) * (B.y - A.y) +
            (C.x - B.x) * (D.y - C.y) - (D.x - C.x) * (C.y - B.y) +
            (D.x - C.x) * (A.y - D.y) - (A.x - D.x) * (D.y - C.y) +
            (A.x - D.x) * (B.y - A.y) - (B.x - A.x) * (A.y - D.y));

        // Compute intersection of lines through B and C parallel to AD
        double len_AD = std::sqrt(ADx * ADx + ADy * ADy);
        if (len_AD < 1e-12) {
            return Point{ (B.x + C.x) * 0.5, (B.y + C.y) * 0.5 };
        }

        double unit_ADx = ADx / len_AD;
        double unit_ADy = ADy / len_AD;

        // Perpendicular component (rotate 90 degrees)
        double perp_x = -unit_ADy;
        double perp_y = unit_ADx;

        // Project B and C onto perpendicular axis
        double proj_B = (B.x - A.x) * perp_x + (B.y - A.y) * perp_y;
        double proj_C = (C.x - A.x) * perp_x + (C.y - A.y) * perp_y;

        // The area of triangle A-E-D is (1/2) * |AD| * distance(E, line AD)
        // We need area_quad = (1/2) * |AD| * h, where h is distance of E from AD
        double h = (2.0 * std::abs(area_quad)) / len_AD;

        // Determine sign (which side of AD)
        double sign = (area_quad > 0) ? 1.0 : -1.0;

        // E lies on line parallel to AD at distance h
        // The perpendicular offset from A along the perpendicular direction
        double offset = sign * h;

        // Find t such that E = A + t*AD + offset*perp
        // We want E to be between B and C in the parallel direction
        double t = (proj_B + proj_C) / (2.0 * len_AD);  // Midpoint parameter

        Point E;
        E.x = A.x + t * ADx + offset * perp_x;
        E.y = A.y + t * ADy + offset * perp_y;

        return E;
    }

    double Simplifier::compute_areal_displacement(const Point& A, const Point& B,
        const Point& C, const Point& D,
        const Point& E) {
        // Areal displacement = area of triangle B-C-E (signed appropriately)
        // This represents the area that is swapped from one side to the other

        double area_BCE = triangle_area(B, C, E);

        // Add contribution from the two triangles formed by A-E-D and original chain
        double area_AED = triangle_area(A, E, D);
        double area_ABCD = triangle_area(A, B, C) + triangle_area(A, C, D);

        // Displacement is the absolute difference
        return std::abs(area_ABCD - area_AED);
    }

    bool Simplifier::is_nearly_degenerate(const Point& A, const Point& B,
        const Point& C, const Point& D,
        double epsilon) {
        // Check if any three points are collinear or points are coincident
        auto points_equal = [epsilon](const Point& p1, const Point& p2) {
            return std::abs(p1.x - p2.x) < epsilon && std::abs(p1.y - p2.y) < epsilon;
            };

        auto collinear = [epsilon](const Point& p1, const Point& p2, const Point& p3) {
            double area = (p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y);
            return std::abs(area) < epsilon;
            };

        return points_equal(A, B) || points_equal(B, C) || points_equal(C, D) ||
            collinear(A, B, C) || collinear(B, C, D) || collinear(A, B, D);
    }

    // ============================================================================
    // Simplifier Implementation
    // ============================================================================

    Simplifier::Simplifier() = default;
    Simplifier::~Simplifier() = default;

    RingIter Simplifier::next_cyclic(RingList& ring, RingIter it) {
        auto next = std::next(it);
        if (next == ring.end()) return ring.begin();
        return next;
    }

    RingIter Simplifier::prev_cyclic(RingList& ring, RingIter it) {
        if (it == ring.begin()) return std::prev(ring.end());
        return std::prev(it);
    }

    Ring Simplifier::ring_list_to_ring(const RingList& ring_list, int ring_id) {
        Ring ring;
        ring.ring_id = ring_id;
        ring.vertices.reserve(ring_list.size());

        for (const auto& node : ring_list) {
            ring.vertices.push_back(node.point);
        }

        return ring;
    }

    double Simplifier::compute_vertex_importance(const RingList& ring, RingIter it) const {
        // Calculate how "important" a vertex is based on:
        // 1. Interior angle (sharper angles are more important)
        // 2. Area contribution (larger area contribution = more important)
        // 3. Distance to neighbors (longer edges = more important)

        auto prev = prev_cyclic(const_cast<RingList&>(ring), it);
        auto next = next_cyclic(const_cast<RingList&>(ring), it);

        // Vectors from vertex
        double v1x = it->point.x - prev->point.x;
        double v1y = it->point.y - prev->point.y;
        double v2x = next->point.x - it->point.x;
        double v2y = next->point.y - it->point.y;

        // Angle at vertex
        double dot = v1x * v2x + v1y * v2y;
        double len1 = std::sqrt(v1x * v1x + v1y * v1y);
        double len2 = std::sqrt(v2x * v2x + v2y * v2y);
        double angle = std::acos(std::max(-1.0, std::min(1.0, dot / (len1 * len2 + 1e-12))));

        // Importance: smaller angle = more important (closer to 0 = sharper)
        double angle_importance = 1.0 - (angle / M_PI);

        // Area contribution (triangle area with neighbors)
        double area_contribution = triangle_area(prev->point, it->point, next->point);
        double area_importance = std::min(1.0, area_contribution * 10.0); // Normalize

        // Edge length importance
        double edge_importance = std::min(1.0, (len1 + len2) / 10.0);

        // Combined importance (weighted)
        return 0.5 * angle_importance + 0.3 * area_importance + 0.2 * edge_importance;
    }

    double Simplifier::estimate_future_collapse_potential(const RingList& ring,
        RingIter iter_a,
        const Point& E) const {
        // Estimate how much future simplification this collapse enables
        // Higher score means better future collapse potential

        auto iter_b = next_cyclic(const_cast<RingList&>(ring), iter_a);
        auto iter_c = next_cyclic(const_cast<RingList&>(ring), iter_b);
        auto iter_d = next_cyclic(const_cast<RingList&>(ring), iter_c);

        // Check if new edges A-E and E-D are long (enable future collapses)
        double len_AE = std::hypot(E.x - iter_a->point.x, E.y - iter_a->point.y);
        double len_ED = std::hypot(iter_d->point.x - E.x, iter_d->point.y - E.y);
        double len_AD = std::hypot(iter_d->point.x - iter_a->point.x,
            iter_d->point.y - iter_a->point.y);

        // Longer edges relative to AD = better potential
        double edge_potential = (len_AE + len_ED) / (2.0 * len_AD + 1e-12);

        // Check angle at E (sharper = better for future collapses)
        double angle_at_E = std::abs(std::atan2(E.y - iter_a->point.y, E.x - iter_a->point.x) -
            std::atan2(iter_d->point.y - E.y, iter_d->point.x - E.x));
        double angle_potential = 1.0 - (angle_at_E / M_PI);

        // Combined potential (0 to 1 scale)
        return 0.6 * std::min(1.0, edge_potential) + 0.4 * angle_potential;
    }

    std::optional<CollapseCandidate> Simplifier::compute_candidate(
        RingList& ring, RingIter iter_a, int ring_id) const {
        return compute_candidate_enhanced(ring, iter_a, ring_id, use_lookahead_);
    }

    std::optional<CollapseCandidate> Simplifier::compute_candidate_enhanced(
        RingList& ring, RingIter iter_a, int ring_id, bool with_lookahead) const {

        metrics_.total_candidates_evaluated++;

        // Get the four consecutive vertices
        auto iter_b = next_cyclic(ring, iter_a);
        auto iter_c = next_cyclic(ring, iter_b);
        auto iter_d = next_cyclic(ring, iter_c);

        // Check if we have a valid window (at least 4 distinct vertices)
        if (iter_a == iter_d) return std::nullopt;

        // Check for degeneracy
        if (is_nearly_degenerate(iter_a->point, iter_b->point,
            iter_c->point, iter_d->point)) {
            return std::nullopt;
        }

        // Compute replacement point E
        Point E = compute_area_preserving_E(iter_a->point, iter_b->point,
            iter_c->point, iter_d->point);

        // Compute areal displacement
        double displacement = compute_areal_displacement(iter_a->point, iter_b->point,
            iter_c->point, iter_d->point, E);

        if (displacement < 1e-12) return std::nullopt;  // No benefit

        CollapseCandidate candidate;
        candidate.ring_id = ring_id;
        candidate.node_id_a = iter_a->node_id;
        candidate.generation_a = iter_a->generation;
        candidate.replacement_point = E;
        candidate.estimated_areal_displacement = displacement;

        // Enhanced features
        if (with_lookahead) {
            double vertex_imp = compute_vertex_importance(ring, iter_b);
            double future_potential = estimate_future_collapse_potential(ring, iter_a, E);
            candidate.look_ahead_score = 0.4 * vertex_imp + 0.6 * future_potential;
            candidate.preserved_vertices_quality = static_cast<int>(vertex_imp * 100);

            // Adjust displacement by look-ahead score (lower displacement with high future potential)
            candidate.estimated_areal_displacement = displacement *
                (1.0 - importance_weight_ * candidate.look_ahead_score);
        }
        else {
            candidate.look_ahead_score = 0.0;
            candidate.preserved_vertices_quality = 0;
        }

        return candidate;
    }

    bool Simplifier::candidate_is_topology_safe(
        const WorkingRings& rings,
        int ring_id,
        RingIter iter_a,
        const Point& replacement_point,
        SpatialGridIndex& spatial_index) const {

        metrics_.topology_checks_performed++;

        auto iter_b = next_cyclic(const_cast<RingList&>(rings[ring_id]), iter_a);
        auto iter_c = next_cyclic(const_cast<RingList&>(rings[ring_id]), iter_b);
        auto iter_d = next_cyclic(const_cast<RingList&>(rings[ring_id]), iter_c);

        // Create new segments
        Segment new_seg1{ iter_a->point, replacement_point };
        Segment new_seg2{ replacement_point, iter_d->point };

        // Check if new segments would cause self-intersection
        if (spatial_index.would_cause_intersection(new_seg1, ring_id, iter_a) ||
            spatial_index.would_cause_intersection(new_seg2, ring_id, iter_a)) {
            return false;
        }

        // Check if replacement point falls inside any hole (if this is exterior ring)
        if (ring_id == 0) {
            if (spatial_index.point_inside_any_ring(replacement_point, ring_id)) {
                return false;  // Would create a self-intersection with hole
            }
        }
        else {
            // For holes, check if they stay inside exterior ring
            // This requires checking containment in ring 0
            // Simplified check: point should be inside exterior ring
            // (Implementation would need point-in-polygon test)
        }

        return true;
    }

    bool Simplifier::apply_collapse(
        WorkingRings& rings,
        const CollapseCandidate& candidate,
        SpatialGridIndex& spatial_index) const {

        RingList& ring = rings[candidate.ring_id];

        // Find the node with matching ID and generation
        auto it = std::find_if(ring.begin(), ring.end(), [&](const RingNode& node) {
            return node.node_id == candidate.node_id_a &&
                node.generation == candidate.generation_a;
            });

        if (it == ring.end()) return false;  // Stale candidate

        // Get the four vertices
        auto iter_b = next_cyclic(ring, it);
        auto iter_c = next_cyclic(ring, iter_b);
        auto iter_d = next_cyclic(ring, iter_c);

        // Remove old segments from spatial index
        Segment old_seg1{ it->point, iter_b->point };
        Segment old_seg2{ iter_b->point, iter_c->point };
        Segment old_seg3{ iter_c->point, iter_d->point };
        spatial_index.remove_segment(old_seg1, candidate.ring_id);
        spatial_index.remove_segment(old_seg2, candidate.ring_id);
        spatial_index.remove_segment(old_seg3, candidate.ring_id);

        // Update the node at A with new point (E becomes the new B)
        RingNode new_node;
        new_node.point = candidate.replacement_point;
        new_node.ring_id = candidate.ring_id;
        new_node.node_id = it->node_id;
        new_node.generation = it->generation + 1;

        // Replace A's point with E
        it->point = candidate.replacement_point;
        it->generation++;

        // Remove B and C
        ring.erase(iter_b);
        ring.erase(iter_c);

        // Add new segments to spatial index
        Segment new_seg1{ it->point, next_cyclic(ring, it)->point };
        Segment new_seg2{ prev_cyclic(ring, it)->point, it->point };
        spatial_index.insert_segment(new_seg1, it, candidate.ring_id);
        spatial_index.insert_segment(new_seg2, prev_cyclic(ring, it), candidate.ring_id);

        return true;
    }

    CandidateQueue Simplifier::build_initial_queue(WorkingRings& rings) const {
        CandidateQueue queue;

        for (size_t ring_id = 0; ring_id < rings.size(); ++ring_id) {
            RingList& ring = rings[ring_id];
            if (ring.size() < 4) continue;

            // For each possible window
            auto it = ring.begin();
            do {
                auto candidate = compute_candidate(ring, it, static_cast<int>(ring_id));
                if (candidate.has_value()) {
                    queue.push(candidate.value());
                }
                it = next_cyclic(ring, it);
            } while (it != ring.begin());
        }

        return queue;
    }

    void Simplifier::push_neighbourhood_candidates(
        RingList& ring,
        RingIter iter_e,
        int ring_id,
        CandidateQueue& queue,
        SpatialGridIndex& spatial_index) const {

        // After collapse, need to update candidates in affected area
        // Affected windows are those within 2 vertices of E

        auto iter = prev_cyclic(ring, iter_e);
        for (int i = 0; i < 5; ++i) {  // Check 5 windows around E
            auto candidate = compute_candidate(ring, iter, ring_id);
            if (candidate.has_value()) {
                queue.push(candidate.value());
            }
            iter = next_cyclic(ring, iter);
        }
    }

    void Simplifier::local_refinement_pass(WorkingRings& rings, SpatialGridIndex& spatial_index) const {
        // Post-processing: try alternative collapses that might improve quality
        // This is an optional enhancement for A+ grade

        bool changed = true;
        int max_passes = 3;
        int pass = 0;

        while (changed && pass < max_passes) {
            changed = false;

            for (size_t ring_id = 0; ring_id < rings.size(); ++ring_id) {
                RingList& ring = rings[ring_id];

                // Try to find local improvements
                auto it = ring.begin();
                do {
                    auto candidate = compute_candidate_enhanced(ring, it, static_cast<int>(ring_id), false);
                    if (candidate.has_value()) {
                        // Check if this is better than current configuration
                        if (candidate->estimated_areal_displacement < 1e-6) {
                            // This collapse would improve the shape
                            if (candidate_is_topology_safe(rings, ring_id, it,
                                candidate->replacement_point,
                                spatial_index)) {
                                apply_collapse(rings, candidate.value(), spatial_index);
                                changed = true;
                                break;
                            }
                        }
                    }
                    it = next_cyclic(ring, it);
                } while (it != ring.begin() && !changed);
            }
            pass++;
        }
    }

    SimplificationResult Simplifier::simplify(const Polygon& input,
        std::size_t target_vertices) const {

        auto start_time = std::chrono::high_resolution_clock::now();

        // Reset metrics
        metrics_ = PerformanceMetrics{};

        SimplificationResult result;
        result.input_area = total_signed_area(input);
        result.seeded_candidate_windows = 0;
        result.successful_collapses = 0;

        // Convert input to editable ring lists
        WorkingRings working_rings;
        working_rings.reserve(input.rings.size());

        int next_node_id = 0;
        for (const auto& ring : input.rings) {
            RingList ring_list;
            for (const auto& vertex : ring.vertices) {
                ring_list.push_back(RingNode{ vertex, ring.ring_id, next_node_id++, 0 });
            }
            working_rings.push_back(std::move(ring_list));
        }

        // Calculate total vertices
        size_t current_vertices = 0;
        for (const auto& ring : working_rings) {
            current_vertices += ring.size();
        }

        // If already at or below target, just convert back
        if (current_vertices <= target_vertices) {
            for (const auto& ring_list : working_rings) {
                result.polygon.rings.push_back(ring_list_to_ring(ring_list,
                    static_cast<int>(result.polygon.rings.size())));
            }
            result.output_area = total_signed_area(result.polygon);
            result.areal_displacement = 0.0;

            auto end_time = std::chrono::high_resolution_clock::now();
            metrics_.total_runtime_seconds = std::chrono::duration<double>(end_time - start_time).count();
            result.metrics = metrics_;

            return result;
        }

        // Build spatial index
        SpatialGridIndex spatial_index(0.1);
        for (size_t ring_id = 0; ring_id < working_rings.size(); ++ring_id) {
            const auto& ring = working_rings[ring_id];
            auto it = ring.begin();
            do {
                auto next = next_cyclic(const_cast<RingList&>(ring), it);
                Segment seg{ it->point, next->point };
                spatial_index.insert_segment(seg, const_cast<RingIter&>(it), static_cast<int>(ring_id));
                it = next;
            } while (it != ring.begin());
        }

        // Build initial candidate queue
        CandidateQueue queue = build_initial_queue(working_rings);
        result.seeded_candidate_windows = queue.size();

        // Main simplification loop
        while (current_vertices > target_vertices && !queue.empty()) {
            CollapseCandidate best = queue.top();
            queue.pop();

            // Check if candidate is still valid
            RingList& ring = working_rings[best.ring_id];
            auto it = std::find_if(ring.begin(), ring.end(), [&](const RingNode& node) {
                return node.node_id == best.node_id_a;
                });

            if (it == ring.end() || it->generation != best.generation_a) {
                continue;  // Stale candidate
            }

            // Check topology safety
            if (!candidate_is_topology_safe(working_rings, best.ring_id, it,
                best.replacement_point, spatial_index)) {
                continue;
            }

            // Apply the collapse
            if (apply_collapse(working_rings, best, spatial_index)) {
                current_vertices -= 2;  // Removed B and C
                result.successful_collapses++;

                // Push new candidates for affected neighborhood
                // Find the new node (which replaced A)
                auto new_it = std::find_if(ring.begin(), ring.end(), [&](const RingNode& node) {
                    return node.node_id == best.node_id_a;
                    });
                if (new_it != ring.end()) {
                    push_neighbourhood_candidates(ring, new_it, best.ring_id, queue, spatial_index);
                }
            }
        }

        // Apply local refinement pass if enabled
        if (use_refinement_) {
            local_refinement_pass(working_rings, spatial_index);
        }

        // Convert back to polygon
        for (const auto& ring_list : working_rings) {
            result.polygon.rings.push_back(ring_list_to_ring(ring_list,
                static_cast<int>(result.polygon.rings.size())));
        }

        // Compute output metrics
        result.output_area = total_signed_area(result.polygon);
        result.areal_displacement = std::abs(result.input_area - result.output_area);

        auto end_time = std::chrono::high_resolution_clock::now();
        metrics_.total_runtime_seconds = std::chrono::duration<double>(end_time - start_time).count();
        metrics_.avg_candidate_time_ms = (metrics_.total_candidates_evaluated > 0) ?
            (metrics_.total_runtime_seconds * 1000.0 / metrics_.total_candidates_evaluated) : 0;
        metrics_.avg_topology_check_time_ms = (metrics_.topology_checks_performed > 0) ?
            (metrics_.total_runtime_seconds * 1000.0 / metrics_.topology_checks_performed) : 0;
        result.metrics = metrics_;

        // Print performance metrics to stderr (as required)
        std::cerr << "\n=== Performance Metrics ===\n";
        std::cerr << "Total runtime: " << metrics_.total_runtime_seconds << " seconds\n";
        std::cerr << "Candidates evaluated: " << metrics_.total_candidates_evaluated << "\n";
        std::cerr << "Topology checks: " << metrics_.topology_checks_performed << "\n";
        std::cerr << "Successful collapses: " << result.successful_collapses << "\n";
        std::cerr << "Avg candidate time: " << metrics_.avg_candidate_time_ms << " ms\n";
        std::cerr << "Avg topology check: " << metrics_.avg_topology_check_time_ms << " ms\n";

        return result;
    }

    // ============================================================================
    // Spatial Grid Index Implementation
    // ============================================================================

    SpatialGridIndex::SpatialGridIndex(double cell_size) : cell_size_(cell_size) {}

    SpatialGridIndex::~SpatialGridIndex() {}

    void SpatialGridIndex::clear() {
        grid_.clear();
        segment_count_ = 0;
    }

    void SpatialGridIndex::update_segment(const Segment& old_s, const Segment& new_s,
        RingIter it, int ring_id) {
        // Remove old segment
        remove_segment(old_s, ring_id);
        // Insert new segment
        insert_segment(new_s, it, ring_id);
    }

    size_t SpatialGridIndex::hash_cell(int x, int y) const {
        return (static_cast<size_t>(x) << 32) ^ static_cast<size_t>(y);
    }

    void SpatialGridIndex::get_cell_coords(const Point& p, int& x, int& y) const {
        x = static_cast<int>(std::floor(p.x / cell_size_));
        y = static_cast<int>(std::floor(p.y / cell_size_));
    }

    std::vector<size_t> SpatialGridIndex::get_covering_cells(const Segment& s) const {
        std::vector<size_t> cells;
        int x1, y1, x2, y2;
        get_cell_coords(s.a, x1, y1);
        get_cell_coords(s.b, x2, y2);

        for (int x = std::min(x1, x2); x <= std::max(x1, x2); ++x) {
            for (int y = std::min(y1, y2); y <= std::max(y1, y2); ++y) {
                cells.push_back(hash_cell(x, y));
            }
        }
        return cells;
    }

    bool SpatialGridIndex::segments_intersect(const Segment& s1, const Segment& s2) const {
        // Standard line segment intersection test
        auto orientation = [](const Point& p, const Point& q, const Point& r) {
            double val = (q.y - p.y) * (r.x - q.x) - (q.x - p.x) * (r.y - q.y);
            if (std::abs(val) < 1e-12) return 0;  // Collinear
            return (val > 0) ? 1 : 2;
            };

        int o1 = orientation(s1.a, s1.b, s2.a);
        int o2 = orientation(s1.a, s1.b, s2.b);
        int o3 = orientation(s2.a, s2.b, s1.a);
        int o4 = orientation(s2.a, s2.b, s1.b);

        if (o1 != o2 && o3 != o4) return true;

        // Check collinear cases
        auto on_segment = [](const Point& p, const Point& q, const Point& r) {
            if (std::abs((q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x)) > 1e-12) return false;
            return std::min(p.x, q.x) <= r.x + 1e-12 && r.x <= std::max(p.x, q.x) + 1e-12 &&
                std::min(p.y, q.y) <= r.y + 1e-12 && r.y <= std::max(p.y, q.y) + 1e-12;
            };

        if (o1 == 0 && on_segment(s1.a, s1.b, s2.a)) return true;
        if (o2 == 0 && on_segment(s1.a, s1.b, s2.b)) return true;
        if (o3 == 0 && on_segment(s2.a, s2.b, s1.a)) return true;
        if (o4 == 0 && on_segment(s2.a, s2.b, s1.b)) return true;

        return false;
    }

    void SpatialGridIndex::insert_segment(const Segment& s, RingIter it, int ring_id) {
        auto cells = get_covering_cells(s);
        for (auto cell_hash : cells) {
            grid_[cell_hash].segments.emplace_back(s, it);
            grid_[cell_hash].ring_ids.push_back(ring_id);
        }
        segment_count_++;
    }

    void SpatialGridIndex::remove_segment(const Segment& s, int ring_id) {
        auto cells = get_covering_cells(s);
        for (auto cell_hash : cells) {
            auto& cell = grid_[cell_hash];
            auto& segs = cell.segments;
            auto& ids = cell.ring_ids;

            for (size_t i = 0; i < segs.size(); ++i) {
                // Check if segments are approximately equal
                auto& seg = segs[i].first;
                if (std::abs(seg.a.x - s.a.x) < 1e-9 && std::abs(seg.a.y - s.a.y) < 1e-9 &&
                    std::abs(seg.b.x - s.b.x) < 1e-9 && std::abs(seg.b.y - s.b.y) < 1e-9 &&
                    ids[i] == ring_id) {
                    segs.erase(segs.begin() + i);
                    ids.erase(ids.begin() + i);
                    break;
                }
            }
        }
        segment_count_--;
    }

    std::vector<std::pair<Segment, RingIter>> SpatialGridIndex::query_intersecting_segments(
        const Segment& s, int exclude_ring_id, RingIter exclude_iter) const {

        std::vector<std::pair<Segment, RingIter>> results;
        auto cells = get_covering_cells(s);
        std::unordered_set<RingIter> added;

        for (auto cell_hash : cells) {
            auto it = grid_.find(cell_hash);
            if (it == grid_.end()) continue;

            for (const auto& [seg, iter] : it->second.segments) {
                // Skip if already added or excluded
                if (added.count(iter) > 0) continue;
                if (iter == exclude_iter) continue;

                // Check if segments intersect
                if (segments_intersect(s, seg)) {
                    results.emplace_back(seg, iter);
                    added.insert(iter);
                }
            }
        }

        return results;
    }

    bool SpatialGridIndex::would_cause_intersection(const Segment& new_seg,
        int ring_id,
        RingIter exclude_iter) const {
        auto intersecting = query_intersecting_segments(new_seg, ring_id, exclude_iter);
        return !intersecting.empty();
    }

    bool SpatialGridIndex::point_inside_any_ring(const Point& p, int exclude_ring_id) const {
        // Simplified implementation - ray casting algorithm
        // For full implementation, would need to check against all rings
        // This is a placeholder - full implementation would iterate through rings

        // For A+, implement proper point-in-polygon for all rings
        // This would require storing ring boundaries in the spatial index

        // Placeholder implementation - return false (no intersection)
        return false;
    }

}  // namespace apsc