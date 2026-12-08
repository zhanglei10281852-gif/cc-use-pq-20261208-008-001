#pragma once
#include <array>
#include <cstddef>
#include <iosfwd>
#include <string>
#include <vector>

namespace thermal {

using Field = std::vector<double>;

enum class Edge : std::size_t { west, east, south, north };
enum class BoundaryKind { insulated, temperature, film, flux };

struct Rect {
    double x0, y0, x1, y1;
};

struct Material {
    double conductivity;
    double volumetric_capacity;
};

struct Tile {
    Rect region;
    Material material;
};

struct Load {
    std::string name;
    Rect region;
    double watts;
};

struct Boundary {
    BoundaryKind kind = BoundaryKind::insulated;
    double value = 0;
    double film_coefficient = 0;
};

struct Phase {
    double start = 0;
    std::array<Boundary, 4> boundaries{};
    std::vector<Load> loads;
};

struct Probe {
    std::string name;
    Rect region;
    double ceiling;
};

struct Numerics {
    double step = 0;
    double output = 0;
    double end = 0;
    double relative_tolerance = 1e-11;
    std::size_t iterations = 400;
    // Optional anti-oscillation advancement. When enabled, every nominal
    // CN interval is split into accepted subintervals no longer than the
    // envelope-safe guard  guard_scale * 2 / max(decay rate).  The default
    // (false) keeps the historical single-step CN schedule byte-for-byte.
    bool stabilize = false;
    // Alternative spelling of the same switch for callers that prefer the
    // physical name; Run normalizes it into `stabilize`.
    bool anti_oscillation = false;
    double guard_scale = 1.0;
    // Absolute cap on an internal subinterval in seconds; 0 disables the
    // extra cap and uses only the decay-rate guard.
    double max_substep = 0;
};

struct Case {
    std::size_t nx = 0, ny = 0;
    double width = 0, height = 0, thickness = 0;
    double initial = 0;
    Material substrate{};
    Numerics numerics{};
    std::vector<Tile> tiles;
    std::vector<Phase> phases;
    std::vector<Probe> probes;
};

constexpr std::size_t max_cells = 1024 * 1024;
constexpr std::size_t max_steps = 2000000;

double overlap(Rect a, Rect b);
const char* name(Edge edge);
const char* name(BoundaryKind kind);
void validate(const Case& input);
Case read_case(std::istream& stream);
void write_case(std::ostream& stream, const Case& input);
std::string case_key(const Case& input);

} // namespace thermal
