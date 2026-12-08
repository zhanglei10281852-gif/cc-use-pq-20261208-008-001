#include "thermal/step.hpp"
#include "thermal/numeric.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {

Integrator::Integrator(const Mesh& mesh, Numerics settings)
    : mesh_(mesh), settings_(settings), diagonal_(mesh.size()), rhs_(mesh.size()),
      candidate_(mesh.size()), residual_(mesh.size()), scaled_(mesh.size()),
      direction_(mesh.size()), product_(mesh.size()) {}

void Integrator::multiply(const Field& x, Field& result) const {
    const auto n = mesh_.size();
    const auto line = mesh_.nx;
    for (std::size_t i = 0; i < n; ++i)
        result[i] = diagonal_[i] * x[i];
    for (std::size_t i = 0; i < n; ++i) {
        if (mesh_.east[i] != 0.) {
            const double weight = half_dt_ * mesh_.east[i];
            result[i] -= weight * x[i + 1];
            result[i + 1] -= weight * x[i];
        }
        if (mesh_.north[i] != 0.) {
            const double weight = half_dt_ * mesh_.north[i];
            result[i] -= weight * x[i + line];
            result[i + line] -= weight * x[i];
        }
    }
}

double Integrator::check_residual() {
    multiply(candidate_, product_);
    for (std::size_t i = 0; i < mesh_.size(); ++i)
        residual_[i] = rhs_[i] - product_[i];
    return norm(residual_);
}

void Integrator::reset_direction() {
    for (std::size_t i = 0; i < mesh_.size(); ++i) {
        scaled_[i] = residual_[i] / diagonal_[i];
        direction_[i] = scaled_[i];
    }
}

void Integrator::solve(HeatStep& audit) {
    const double target = settings_.relative_tolerance * measure_;
    double residual_norm = check_residual();
    if (!std::isfinite(residual_norm) || !std::isfinite(target))
        throw std::runtime_error("nonfinite initial linear residual");
    if (residual_norm <= target) {
        audit.relative_residual = residual_norm / measure_;
        return;
    }
    reset_direction();
    double rho = dot(residual_, scaled_);
    for (std::size_t k = 1; k <= settings_.iterations; ++k) {
        multiply(direction_, product_);
        const double curvature = dot(direction_, product_);
        if (!(std::isfinite(rho) && rho > 0. && std::isfinite(curvature) && curvature > 0.))
            throw std::runtime_error("conjugate gradient lost a positive finite inner product");
        const double alpha = rho / curvature;
        for (std::size_t i = 0; i < mesh_.size(); ++i) {
            candidate_[i] += alpha * direction_[i];
            residual_[i] -= alpha * product_[i];
        }
        residual_norm = norm(residual_);
        if (!std::isfinite(residual_norm)) throw std::runtime_error("nonfinite linear residual");
        if (residual_norm <= target || k == settings_.iterations) {
            residual_norm = check_residual();
            if (std::isfinite(residual_norm) && residual_norm <= target) {
                audit.iterations = k;
                audit.relative_residual = residual_norm / measure_;
                return;
            }
            reset_direction();
            rho = dot(residual_, scaled_);
        } else {
            for (std::size_t i = 0; i < mesh_.size(); ++i)
                scaled_[i] = residual_[i] / diagonal_[i];
            const double updated = dot(residual_, scaled_);
            const double beta = updated / rho;
            for (std::size_t i = 0; i < mesh_.size(); ++i)
                direction_[i] = scaled_[i] + beta * direction_[i];
            rho = updated;
        }
    }
    throw std::runtime_error("linear solve did not converge before iteration limit");
}

HeatStep Integrator::step(const Forcing& phase, double from, double to, Field& state) {
    if (!(std::isfinite(from) && std::isfinite(to) && to > from))
        throw std::invalid_argument("invalid integration interval");
    if (phase.power.size() != mesh_.size())
        throw std::invalid_argument("forcing size mismatch");
    if (state.size() != mesh_.size()) throw std::invalid_argument("state size mismatch");
    all_finite(state, "nonfinite incoming temperature");
    HeatStep audit{};
    audit.started = from;
    audit.ended = to;
    const double dt = to - from;
    half_dt_ = dt * 0.5;
    mesh_.loss(state, phase, product_);
    for (std::size_t i = 0; i < mesh_.size(); ++i) {
        diagonal_[i] = mesh_.mass[i] + half_dt_ * (mesh_.diagonal[i] + phase.loss[i]);
        rhs_[i] = mesh_.mass[i] * state[i] + dt * phase.power[i] - half_dt_ * product_[i];
    }
    all_finite(diagonal_, "nonfinite matrix diagonal");
    all_finite(rhs_, "nonfinite thermal right-hand side");
    measure_ = std::max(norm(rhs_), 1e-100);
    candidate_ = state;
    solve(audit);
    all_finite(candidate_, "nonfinite solved temperature");

    Sum stored;
    for (std::size_t i = 0; i < mesh_.size(); ++i)
        stored.add(mesh_.mass[i] * (candidate_[i] - state[i]));
    const auto before = mesh_.face_power(state, phase);
    const auto after = mesh_.face_power(candidate_, phase);
    audit.stored_joules = stored.get();
    audit.load_joules = dt * phase.injected_watts;
    Sum incoming;
    incoming.add(audit.load_joules);
    for (std::size_t side = 0; side < audit.edge_joules.size(); ++side) {
        audit.edge_joules[side] = half_dt_ * before[side] + half_dt_ * after[side];
        incoming.add(audit.edge_joules[side]);
    }
    audit.balance_error = audit.stored_joules - incoming.get();
    if (!std::isfinite(audit.balance_error)) throw std::runtime_error("nonfinite heat balance");
    state.swap(candidate_);
    return audit;
}

DecayGuard decay_guard(const Mesh& mesh, const Forcing& forcing, double guard_scale) {
    if (!std::isfinite(guard_scale) || guard_scale <= 0.)
        throw std::invalid_argument("stabilization guard scale must be finite and positive");
    if (forcing.loss.size() != mesh.size())
        throw std::invalid_argument("forcing loss size mismatch");
    DecayGuard guard{};
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        const double rate = (mesh.diagonal[i] + forcing.loss[i]) / mesh.mass[i];
        if (!std::isfinite(rate) || rate <= 0.)
            throw std::runtime_error("phase has a nonpositive or nonfinite decay rate");
        if (rate > guard.rate) {
            guard.rate = rate;
            guard.cell = i;
        }
    }
    // In the centered update the coefficients multiplying the old field are
    // m_i - dt/2 * G_i (diagonal) and dt/2 * g_ij (neighbours).  Requiring
    // dt <= 2 / max_i(G_i/m_i) keeps every old-state coefficient
    // non-negative; the CN step then obeys the discrete envelope bound for
    // a source-free phase with constant edge drives.
    guard.step = (2. / guard.rate) * guard_scale;
    if (!std::isfinite(guard.step) || guard.step <= 0.)
        throw std::runtime_error("stabilization guard step is not finite");
    return guard;
}

std::vector<double> substep_ends(const Numerics& settings, const DecayGuard& guard,
                                 double from, double to) {
    if (!(std::isfinite(from) && std::isfinite(to) && to > from))
        throw std::invalid_argument("invalid substep interval");
    std::vector<double> ends;
    const double span = to - from;
    double cap = 0.;
    if (settings.stabilize) {
        cap = guard.step;
        if (settings.max_substep > 0.) cap = std::min(cap, settings.max_substep);
        if (!std::isfinite(cap) || cap <= 0.)
            throw std::runtime_error("stabilization produced an invalid substep cap");
    }
    if (cap <= 0. || span <= cap) {
        ends.push_back(to);
        return ends;
    }
    std::size_t pieces = static_cast<std::size_t>(std::ceil(span / cap));
    if (pieces < 1) pieces = 1;
    // Rounding must never leave an equal piece slightly above the cap.
    while (span / static_cast<double>(pieces) > cap) ++pieces;
    if (pieces > max_steps)
        throw std::runtime_error("stabilization substep count exceeds the step budget");
    const double length = span / static_cast<double>(pieces);
    ends.reserve(pieces);
    for (std::size_t k = 1; k <= pieces; ++k)
        ends.push_back(k == pieces ? to : from + length * static_cast<double>(k));
    return ends;
}

} // namespace thermal
