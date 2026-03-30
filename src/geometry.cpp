#pragma once

#include <cstddef>
#include <functional>
#include <list>
#include <optional>
#include <queue>
#include <vector>
#include <unordered_map>
#include <memory>
#include <chrono>

#include "geometry.hpp"

namespace apsc {

    // Forward declaration for spatial index
    class SpatialGridIndex;

    struct RingNode {
        Point point;
        int   ring_id{};
        int   node_id{};   // stable ID assigned at load time; used for staleness checks
        int   generation{}; // bumped each time this node is touched; invalidates old candidates
    };

    using RingList = std::list<RingNode>;
    using RingIter = RingList::iterator;
    using WorkingRings = std::vector<RingList>;

    // One possible APSC collapse for a 4-vertex window A -> B -> C -> D.
    struct CollapseCandidate {
        int      ring_id{};
        int      node_id_a{};              // stable id of node A; used for staleness check
        int      generation_a{};           // generation of A when candidate was computed
        Point    replacement_point{};      // E: the area-preserving replacement vertex
        double   estimated_areal_displacement{};

        // For enhanced look-ahead scoring
        double   look_ahead_score{};
        int      preserved_vertices_quality{};
    };

    // Min-heap keyed by areal displacement.
    struct CandidateCmp {
        bool operator()(const CollapseCandidate& lhs, const CollapseCandidate& rhs) const {
            // Primary key: displacement (lower is better)
            if (std::abs(lhs.estimated_areal_displacement - rhs.estimated_areal_displacement) > 1e-9) {
                return lhs.estimated_areal_displacement > rhs.estimated_areal_displacement;
            }
            // Secondary key: look-ahead score (higher is better for future collapses)
            return lhs.look_ahead_score < rhs.look_ahead_score;
        }
    };
    using CandidateQueue = std::priority_queue<CollapseCandidate,
        std::vector<CollapseCandidate>,
        CandidateCmp>;

    // Performance metrics for reporting
    struct PerformanceMetrics {
        std::size_t total_candidates_evaluated{};
        std::size_t topology_checks_performed{};
        std::size_t cache_hits{};
        double total_runtime_seconds{};
        double avg_candidate_time_ms{};
        double avg_topology_check_time_ms{};
    };

    // Bundles the final polygon together with the report values printed to stdout.
    struct SimplificationResult {
        Polygon     polygon;
        double      input_area{};
        double      output_area{};
        double      areal_displacement{};
        std::size_t seeded_candidate_windows{};
        std::size_t successful_collapses{};
        PerformanceMetrics metrics{};
    };

    // ---------------------------------------------------------------------------
    // Simplifier
    // ---------------------------------------------------------------------------
    class Simplifier {
    public:
        Simplifier();
        ~Simplifier();

        // Entry point for the simplification pipeline.
        [[nodiscard]] SimplificationResult simplify(
            const Polygon& input,
            std::size_t    target_vertices) const;

        // Enable/disable advanced features for testing
        void enable_lookahead(bool enable) { use_lookahead_ = enable; }
        void enable_refinement(bool enable) { use_refinement_ = enable; }
        void set_vertex_importance_weight(double weight) { importance_weight_ = weight; }

    private:
        // Cyclic iteration helpers.
        static RingIter next_cyclic(RingList& ring, RingIter it);
        static RingIter prev_cyclic(RingList& ring, RingIter it);

        // Convert a finished RingList back to a plain Ring for output.
        static Ring ring_list_to_ring(const RingList& ring_list, int ring_id);

        // Compute the area-preserving E and cost for one 4-node window starting at iter_a.
        // Returns nullopt for degenerate windows (ring too small, A==D, collinear, etc.).
        [[nodiscard]] std::optional<CollapseCandidate> compute_candidate(
            RingList& ring,
            RingIter  iter_a,
            int       ring_id) const;

        // Enhanced version with look-ahead and vertex importance
        [[nodiscard]] std::optional<CollapseCandidate> compute_candidate_enhanced(
            RingList& ring,
            RingIter  iter_a,
            int       ring_id,
            bool      with_lookahead = true) const;

        // True iff the collapse keeps all rings simple and non-intersecting.
        [[nodiscard]] bool candidate_is_topology_safe(
            const WorkingRings& rings,
            int                 ring_id,
            RingIter            iter_a,
            const Point& replacement_point,
            SpatialGridIndex& spatial_index) const;

        // Seed the priority queue from every 4-node window in every ring.
        [[nodiscard]] CandidateQueue build_initial_queue(WorkingRings& rings) const;

        // After a collapse, push fresh candidates for the affected neighbourhood.
        void push_neighbourhood_candidates(
            RingList& ring,
            RingIter        iter_e,
            int             ring_id,
            CandidateQueue& queue,
            SpatialGridIndex& spatial_index) const;

        // Apply a collapse and update data structures
        bool apply_collapse(
            WorkingRings& rings,
            const CollapseCandidate& candidate,
            SpatialGridIndex& spatial_index) const;

        // Enhanced local refinement after main simplification
        void local_refinement_pass(WorkingRings& rings, SpatialGridIndex& spatial_index) const;

        // Compute vertex importance for better quality preservation
        double compute_vertex_importance(const RingList& ring, RingIter it) const;

        // Estimate future collapse potential (look-ahead)
        double estimate_future_collapse_potential(const RingList& ring, RingIter iter_a, const Point& E) const;

        // Geometric helper functions
        static Point compute_area_preserving_E(const Point& A, const Point& B,
            const Point& C, const Point& D);
        static double compute_areal_displacement(const Point& A, const Point& B,
            const Point& C, const Point& D,
            const Point& E);
        static double triangle_area(const Point& A, const Point& B, const Point& C);
        static bool is_nearly_degenerate(const Point& A, const Point& B,
            const Point& C, const Point& D, double epsilon = 1e-9);

        // Advanced features flags
        mutable bool use_lookahead_{ true };
        mutable bool use_refinement_{ true };
        mutable double importance_weight_{ 0.3 };  // Weight for look-ahead vs immediate

        // Performance tracking
        mutable PerformanceMetrics metrics_;
    };

    // ---------------------------------------------------------------------------
    // Spatial Grid Index for fast intersection queries
    // ---------------------------------------------------------------------------
    class SpatialGridIndex {
    public:
        SpatialGridIndex(double cell_size = 0.1);
        ~SpatialGridIndex();

        void clear();

        // Insert a segment with its iterator
        void insert_segment(const Segment& s, RingIter it, int ring_id);

        // Remove a segment
        void remove_segment(const Segment& s, int ring_id);

        // Update a segment (remove then insert)
        void update_segment(const Segment& old_s, const Segment& new_s, RingIter it, int ring_id);

        // Query segments that might intersect with given segment
        std::vector<std::pair<Segment, RingIter>> query_intersecting_segments(
            const Segment& s, int exclude_ring_id, RingIter exclude_iter) const;

        // Check if a new segment would cause any intersection
        bool would_cause_intersection(const Segment& new_seg, int ring_id,
            RingIter exclude_iter) const;

        // Check if a point is inside any hole (for topology validation)
        bool point_inside_any_ring(const Point& p, int exclude_ring_id) const;

        // Statistics
        size_t total_segments() const { return segment_count_; }

    private:
        struct Cell {
            std::vector<std::pair<Segment, RingIter>> segments;
            std::vector<int> ring_ids;
        };

        std::unordered_map<size_t, Cell> grid_;
        double cell_size_;
        size_t segment_count_{ 0 };

        size_t hash_cell(int x, int y) const;
        void get_cell_coords(const Point& p, int& x, int& y) const;
        std::vector<size_t> get_covering_cells(const Segment& s) const;
        bool segments_intersect(const Segment& s1, const Segment& s2) const;
    };

}  // namespace apsc