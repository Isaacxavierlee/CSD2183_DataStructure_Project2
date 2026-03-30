#include "csv_io.hpp"
#include "simplifier.hpp"
#include <iostream>
#include <string>
#include <cstdlib>
#include <iomanip>

int main(int argc, char* argv[]) {
    // Parse command line arguments
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <input_file.csv> <target_vertices>\n";
        return 1;
    }

    std::string input_file = argv[1];
    std::size_t target_vertices = static_cast<std::size_t>(std::stoul(argv[2]));

    // Read input polygon
    apsc::Polygon input_polygon;
    try {
        input_polygon = apsc::read_polygon_csv(input_file);
    }
    catch (const std::exception& e) {
        std::cerr << "Error reading input file: " << e.what() << "\n";
        return 1;
    }

    // Validate input topology
    if (!apsc::polygon_topology_is_valid(input_polygon)) {
        std::cerr << "Warning: Input polygon topology is invalid\n";
    }

    // Create simplifier with advanced features enabled
    apsc::Simplifier simplifier;

    // Optional: Configure advanced features via environment variables
    if (const char* env = std::getenv("APSC_LOOKAHEAD")) {
        simplifier.enable_lookahead(std::stoi(env) != 0);
    }
    if (const char* env = std::getenv("APSC_REFINEMENT")) {
        simplifier.enable_refinement(std::stoi(env) != 0);
    }
    if (const char* env = std::getenv("APSC_IMPORTANCE_WEIGHT")) {
        simplifier.set_vertex_importance_weight(std::stod(env));
    }

    // Simplify the polygon
    apsc::SimplificationResult result = simplifier.simplify(input_polygon, target_vertices);

    // Validate output topology
    if (!apsc::polygon_topology_is_valid(result.polygon)) {
        std::cerr << "Warning: Output polygon topology is invalid\n";
    }

    // Write output to stdout (exact format required)
    apsc::write_polygon_csv(std::cout, result.polygon,
        result.input_area, result.output_area,
        result.areal_displacement);

    return 0;
}