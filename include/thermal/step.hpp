#pragma once
#include "thermal/mesh.hpp"

namespace thermal {

struct HeatStep {
    double started = 0;
    double ended = 0;
    double load_joules = 0;
    std::array<double, 4> edge_joules{};
    double stored_joules = 0;
    double balance_error = 0;
    double relative_residual = 0;
    std::size_t iterations = 0;
};

class Integrator {
public:
    Integrator(const Mesh& mesh, Numerics settings);
    HeatStep step(const Forcing& phase, double from, double to, Field& state);
    // The guarded anti-oscillation path may demand a tighter linear residual
    // so that the accumulated per-substep heat ledger stays inside the
    // acceptance closure budget; explicit tighter user tolerances are kept.
    void set_relative_tolerance(double tolerance) { settings_.relative_tolerance = tolerance; }
private:
    void multiply(const Field& x, Field& result) const;
    double check_residual();
    void reset_direction();
    void solve(HeatStep& audit);

    const Mesh& mesh_;
    Numerics settings_;
    Field diagonal_, rhs_, candidate_, residual_, scaled_, direction_, product_;
    double half_dt_ = 0;
    double measure_ = 0;
};

// Largest row decay rate  (diagonal conductance + boundary loss) / capacity
// over all cells for the forcing of one phase.  This is the rate behind the
// inspection advisory step; its reciprocal controls CN coefficient signs.
struct DecayGuard {
    double rate = 0;          // 1/s, largest cell rate
    std::size_t cell = 0;    // a controlling cell
    double step = 0;         // envelope-safe CN substep cap, seconds
};

DecayGuard decay_guard(const Mesh& mesh, const Forcing& forcing, double guard_scale);

// Split one nominal advancement interval [from, to] into equal accepted
// subintervals whose length never exceeds the stabilization cap.  When the
// setting is disabled (or no cap applies) the interval is returned whole.
std::vector<double> substep_ends(const Numerics& settings, const DecayGuard& guard,
                                 double from, double to);

} // namespace thermal
