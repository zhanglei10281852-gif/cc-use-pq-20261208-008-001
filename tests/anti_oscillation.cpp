#include "test_util.hpp"
#include "thermal/run.hpp"
#include "thermal/step.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <string>

using namespace thermal;
using testing::check;
using testing::fails;
using testing::near;

namespace {

namespace fs = std::filesystem;

#ifndef COLDPLATE_EXAMPLES_DIR
#define COLDPLATE_EXAMPLES_DIR "../examples"
#endif

constexpr double kEnvelopeMargin = 1e-7;
constexpr double kClosureBudget = 1e-5;

std::string example_path(const char* name) {
    return std::string(COLDPLATE_EXAMPLES_DIR) + "/" + name;
}

Case read_example(const char* name) {
    std::ifstream in(example_path(name));
    if (!in) throw std::runtime_error("cannot open example " + example_path(name));
    return read_case(in);
}

Case parse_text(const std::string& text) {
    std::istringstream input(text);
    input.imbue(std::locale::classic());
    return read_case(input);
}

void check_envelope(const Field& field, double low, double high, const char* what) {
    for (double value : field) {
        if (!(std::isfinite(value) && value >= low - kEnvelopeMargin &&
              value <= high + kEnvelopeMargin))
            throw std::runtime_error(std::string("envelope violation in ") + what +
                                     ": value " + std::to_string(value) +
                                     " outside [" + std::to_string(low) + "," +
                                     std::to_string(high) + "] +1e-7");
    }
}

std::string csv_row(Run& run) {
    std::ostringstream report;
    write_frame(report, run.frame(), run.state());
    return report.str();
}

class ScratchDir {
public:
    ScratchDir() {
        const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
        location = fs::temp_directory_path() / ("coldplate-anti-osc-" + std::to_string(now));
        if (!fs::create_directory(location)) throw std::runtime_error("cannot create scratch dir");
    }
    ~ScratchDir() {
        std::error_code ignored;
        fs::remove_all(location, ignored);
    }
    fs::path location;
};

// ---------------------------------------------------------------------------
// Grammar and identity of the optional setting.
// ---------------------------------------------------------------------------
void check_grammar() {
    const std::string base =
        "grid 2 2 1 1 1\n"
        "initial 40\n"
        "substrate 2000 200000\n"
        "clock 2 2 8 1e-13 400\n";
    auto tail = parse_text(base + "stabilize\nphase 0\n"
                                   "side west temperature 20\n");
    check(tail.numerics.stabilize, "bare stabilize directive enables the guard");
    check(tail.numerics.guard_scale == 1.0 && tail.numerics.max_substep == 0.0,
          "bare stabilize keeps default guard parameters");

    auto on = parse_text(base + "stabilize on 0.8 0.01\nphase 0\n");
    check(on.numerics.stabilize && on.numerics.guard_scale == 0.8 &&
              on.numerics.max_substep == 0.01,
          "stabilize on scale cap parsed");

    auto off = parse_text(base + "stabilize off\nphase 0\n");
    check(!off.numerics.stabilize, "stabilize off disables");

    auto shorthand = parse_text(base + "stabilize 0.5 0.02\nphase 0\n");
    check(shorthand.numerics.stabilize && shorthand.numerics.guard_scale == 0.5 &&
              shorthand.numerics.max_substep == 0.02,
          "numeric shorthand parsed as scale and cap");

    auto alias = parse_text(base + "anti_oscillation on\nphase 0\n");
    check(alias.numerics.stabilize, "anti_oscillation directive spelling accepted");

    auto clock_tail = parse_text(
        "grid 2 2 1 1 1\ninitial 40\nsubstrate 2000 200000\n"
        "clock 2 2 8 1e-13 400 stabilize 0.75 0.005\nphase 0\n");
    check(clock_tail.numerics.stabilize && clock_tail.numerics.guard_scale == 0.75 &&
              clock_tail.numerics.max_substep == 0.005,
          "clock line stabilization tail parsed");

    // Canonical round trip keeps the setting and the case identity.
    std::ostringstream canonical;
    write_case(canonical, on);
    auto reread = parse_text(canonical.str());
    check(case_key(on) == case_key(reread), "stabilized case round trip changes identity");
    check(reread.numerics.stabilize && reread.numerics.guard_scale == 0.8 &&
              reread.numerics.max_substep == 0.01,
          "stabilization parameters survive canonical write");

    // The default case serialization must not emit the optional setting and
    // must keep its identity across a canonical round trip.
    auto plain = parse_text(
        "grid 2 2 1 1 1\ninitial 40\nsubstrate 2 1\n"
        "clock .05 .2 .9 1e-12 500\nphase 0\n");
    std::ostringstream plain_out;
    write_case(plain_out, plain);
    check(plain_out.str().find("stabilize") == std::string::npos,
          "default clock serialization emits no stabilization line");
    auto plain_reread = parse_text(plain_out.str());
    check(case_key(plain) == case_key(plain_reread) && !plain_reread.numerics.stabilize,
          "default case round trip keeps identity and the setting off");

    fails([&] { parse_text(base + "stabilize maybe\nphase 0\n"); }, "invalid stabilization");
    fails([&] { parse_text(base + "stabilize on 1e-20\nphase 0\n"); }, "guard scale");
    fails([&] { parse_text(base + "stabilize on 1 1e-30\nphase 0\n"); }, "substep cap");
    fails([&] {
        parse_text("grid 2 2 1 1 1\ninitial 40\nsubstrate 2 1\n"
                   "clock .05 .2 .9 1e-12 500\nstabilize on\nstabilize off\nphase 0\n");
    }, "duplicate plate setting");
    std::cout << "stabilization grammar and identity ok\n";
}

// ---------------------------------------------------------------------------
// The exact stiff acceptance: source-free 2x2 plate, edges 20 C, start 40 C.
// The shipped example carries the setting; the same run is checked for the
// envelope at every report, the 1e-5 J closure and the probe dwell.
// ---------------------------------------------------------------------------
void check_stiff_2x2_run() {
    Case config = read_example("stiff-2x2.plate");
    check(config.nx == 2 && config.ny == 2, "2x2 acceptance grid");
    check(config.initial == 40. && config.numerics.stabilize, "2x2 acceptance configuration");
    for (const auto& boundary : config.phases[0].boundaries)
        check(boundary.kind == BoundaryKind::temperature && boundary.value == 20.,
              "2x2 all outer edges fixed at 20 C");
    check(config.phases[0].loads.empty(), "2x2 acceptance has no in-segment load");

    Run run(config);
    check(run.state().ordinal == 0 && run.frame().time == 0., "initial frame");
    check_envelope(run.state().field, 20., 40., "2x2 initial");

    std::size_t frames = 0;
    double worst_closure = 0.;
    while (!run.done()) {
        const Frame frame = run.next();
        ++frames;
        check(frame.stage == 0, "2x2 single phase keeps stage attribution");
        check_envelope(run.state().field, 20., 40., "2x2 report field");
        check(frame.extrema.low >= 20. - kEnvelopeMargin &&
                  frame.extrema.high <= 40. + kEnvelopeMargin,
              "2x2 report extrema inside envelope");
        worst_closure = std::max(worst_closure, std::abs(frame.recomputed_balance));
        check(std::abs(frame.recomputed_balance) <= kClosureBudget, "2x2 field heat closure");
        check(std::abs(run.state().balance.signed_error) <= kClosureBudget,
              "2x2 step ledger closure");
        // No extra report frames: output 2 s over 8 s -> four frames.
        check(frame.time == 2. * double(frames) ||
                  (frames == 4 && frame.time == config.numerics.end),
              "2x2 report lattice preserved");
    }
    check(frames == 4 && run.state().ordinal == 4 && run.state().time == 8.,
          "2x2 exactly the original four report frames");
    // Each 2 s nominal interval is split into six guard pieces of ~1/3 s.
    check(run.state().balance.steps == 24, "2x2 accepted subinterval count");
    check(worst_closure < 1e-7, "2x2 closure is far inside the 1e-5 J budget");

    const auto& probes = run.state().probes;
    check(probes.size() == 2, "2x2 probe count");
    // First guarded substep is 40 -> 24 C with CN amplification 0.2; the
    // 25 C crossing sits at fraction 15/16 of that 1/3 s piece, so the
    // above-ceiling dwell is (1/3)*(15/16) = 0.3125 s.
    near(probes[0].seconds_above, 0.3125, 1e-8, "corner probe dwell from accepted substeps");
    near(probes[1].seconds_above, 0.3125, 1e-8, "whole-plate probe dwell");
    check(probes[0].first_above == 0. && probes[1].first_above == 0.,
          "initial 40 C is already above the 25 C limit");
    check(probes[0].low >= 20. - kEnvelopeMargin && probes[1].low >= 20. - kEnvelopeMargin,
          "probe minima never read below the cooling-side envelope");
    std::cout << "stiff 2x2: frames=" << frames << " substeps=" << run.state().balance.steps
              << " worst_closure_j=" << worst_closure << " corner_above_s="
              << probes[0].seconds_above << '\n';
}

// The same case without the setting must reproduce the reported long-step
// low-temperature anomaly, proving the acceptance test has teeth.
void check_unguarded_2x2_overshoot() {
    Case config = read_example("stiff-2x2.plate");
    config.numerics.stabilize = false;
    Run run(config);
    const Frame first = run.next();
    check(first.time == 2., "unguarded first report at the original time");
    check(first.extrema.low < 20. - 1., "unguarded long CN step crosses the 20 C edge floor");
    check(first.extrema.low < 15., "unguarded 2 s step reports the multi-degree low anomaly");
    std::cout << "unguarded 2x2 first min_c=" << first.extrema.low << " (oscillation reproduced)\n";
}

// The alternative struct spelling `anti_oscillation` must switch the same
// guarded path when callers construct a Case directly.
void check_alias_field() {
    Case config = read_example("stiff-2x2.plate");
    config.numerics.stabilize = false;
    config.numerics.anti_oscillation = true;
    Run run(config);
    check(run.config().numerics.stabilize, "Run normalizes anti_oscillation alias");
    while (!run.done()) run.next();
    check(run.state().balance.steps == 24, "alias field drives the same subdivision");
    check(run.state().field[0] >= 20. - kEnvelopeMargin, "alias path keeps envelope");
}

// Every actually accepted subinterval, not just report endpoints, must stay
// in the envelope.  Drive the same primitives Run uses.
void check_every_substep_2x2() {
    Case config = read_example("stiff-2x2.plate");
    Mesh mesh(config);
    const Forcing forcing = mesh.forcing(config.phases[0]);
    Monitor monitor(mesh, config.probes);
    Field state(mesh.size(), config.initial);
    auto histories = monitor.initial(state);
    Balance balance;
    Integrator solver(mesh, config.numerics);

    const DecayGuard guard = decay_guard(mesh, forcing, config.numerics.guard_scale);
    near(guard.rate, 6., 1e-9, "2x2 controlling decay rate is 6 Hz");
    near(guard.step, 2. / 6., 1e-15, "2x2 guard cap is 2/rate");
    const auto ends = substep_ends(config.numerics, guard, 0., 2.);
    check(ends.size() == 6, "first long interval yields six guarded subintervals");

    double cursor = 0.;
    for (double end : ends) {
        const HeatStep heat = solver.step(forcing, cursor, end, state);
        monitor.accept(heat, state, balance, histories);
        check_envelope(state, 20., 40., "2x2 accepted substep field");
        check(std::abs(heat.balance_error) < 1e-9, "individual 2x2 substep closure");
        cursor = end;
    }
    near(cursor, 2., 0., "subinterval chain reaches the nominal endpoint");
    check(balance.steps == 6, "monitor counted six accepted subintervals");
    check(std::abs(balance.signed_error) < 1e-8, "six-subinterval ledger closure");
    near(histories[0].seconds_above, 0.3125, 1e-10, "substep-level probe dwell");
    std::cout << "2x2 every-substep envelope ok over " << ends.size() << " pieces\n";
}

// ---------------------------------------------------------------------------
// The mixed thin-layer 192x128 stiff acceptance, checked in one run for
// bounds, <=1e-5 J closure and the crossing probe duration, with an
// independent fine fixed-step CN reference for the probe timing.
// ---------------------------------------------------------------------------
void check_layered_192_acceptance() {
    Case config = read_example("stiff-layered-192x128.plate");
    check(config.nx == 192 && config.ny == 128, "192x128 layered grid");
    check(config.numerics.stabilize && config.tiles.size() >= 3, "mixed thin layers present");
    for (const auto& boundary : config.phases[0].boundaries)
        check(boundary.kind == BoundaryKind::temperature && boundary.value == 20.,
              "layered plate constant 20 C cooling edges");
    check(config.phases[0].loads.empty(), "layered acceptance has no load");

    Run run(config);
    std::size_t frames = 0;
    double worst_closure = 0.;
    while (!run.done()) {
        const Frame frame = run.next();
        ++frames;
        check(frame.stage == 0, "layered stage attribution");
        check_envelope(run.state().field, 20., 40., "192x128 report field");
        worst_closure = std::max(worst_closure, std::abs(frame.recomputed_balance));
        check(std::abs(frame.recomputed_balance) <= kClosureBudget, "192x128 heat closure budget");
        check(std::abs(run.state().balance.signed_error) <= kClosureBudget,
              "192x128 ledger closure budget");
    }
    check(frames == 4, "layered run keeps four original report frames");
    check(run.state().balance.steps > 500 && run.state().balance.steps < 700,
          "layered guard subdivides the four 0.5 s intervals into ~580 accepted steps");
    check(worst_closure <= kClosureBudget, "layered worst closure within 1e-5 J");

    const auto& probes = run.state().probes;
    check(probes.size() == 4, "layered probe count");
    // The SW corner cell (probe index 3, ceiling 22) crosses early in the
    // first report interval; the dwell is integrated over the 145 accepted
    // subintervals of that interval.
    const double guarded_dwell = probes[3].seconds_above;
    check(guarded_dwell > 0.1 && guarded_dwell < 0.3, "corner crossing dwell plausible");
    check(probes[3].first_above == 0., "corner starts above its 22 C limit");
    check(probes[3].low >= 20. - kEnvelopeMargin, "corner probe minimum respects edge floor");
    // The slower bulk probes stay above their ceilings for the whole 2 s.
    near(probes[1].seconds_above, 2.0, 1e-9, "core probe dwell covers whole run");
    near(probes[2].seconds_above, 2.0, 1e-9, "west-edge probe dwell covers whole run");

    // Independent reference: plain CN at a fixed 0.002 s step, itself below
    // the 0.00345 s guard cap, so no oscillation and second-order accuracy.
    Case fine = config;
    fine.numerics.stabilize = false;
    fine.numerics.step = 0.002;
    Run reference(fine);
    while (!reference.done()) reference.next();
    const double fine_dwell = reference.state().probes[3].seconds_above;
    near(fine_dwell, 0.1673419042, 1e-7, "fine reference corner dwell");
    check(std::abs(guarded_dwell - fine_dwell) < 5e-5,
          "guarded subinterval probe duration agrees with fine CN reference");
    check(std::abs(reference.frame().recomputed_balance) <= kClosureBudget,
          "fine reference closure also within budget");

    std::cout << "layered 192x128: steps=" << run.state().balance.steps
              << " worst_closure_j=" << worst_closure
              << " corner_dwell_guarded=" << guarded_dwell
              << " corner_dwell_fine=" << fine_dwell << '\n';
}

// Every accepted subinterval of the stiffest first report interval on the
// 192x128 grid must respect the envelope; the first interval carries the
// full 40 -> 20 jump and excites the thin-layer rates.
void check_layered_first_interval_substeps() {
    Case config = read_example("stiff-layered-192x128.plate");
    Mesh mesh(config);
    const Forcing forcing = mesh.forcing(config.phases[0]);
    Monitor monitor(mesh, config.probes);
    Field state(mesh.size(), config.initial);
    auto histories = monitor.initial(state);
    Balance balance;
    Integrator solver(mesh, config.numerics);
    const DecayGuard guard = decay_guard(mesh, forcing, config.numerics.guard_scale);
    check(guard.rate > 500., "layered guard is driven by the thin layers");
    const auto ends = substep_ends(config.numerics, guard, 0., 0.5);
    check(ends.size() >= 140 && ends.size() <= 150, "first layered interval has ~145 pieces");
    double cursor = 0.;
    for (double end : ends) {
        const HeatStep heat = solver.step(forcing, cursor, end, state);
        monitor.accept(heat, state, balance, histories);
        check_envelope(state, 20., 40., "192x128 first-interval substep field");
        cursor = end;
    }
    near(cursor, 0.5, 0., "layered subchain reaches the report boundary");
    check(std::abs(balance.signed_error) < 1e-6, "first layered interval ledger closure");
    std::cout << "192x128 first interval: " << ends.size()
              << " accepted substeps all inside envelope, closure "
              << balance.signed_error << " J\n";
}

// A loose linear tolerance (the repository default 1e-11) must not push the
// accumulated guarded ledger past the 1e-5 J closure budget: the guarded
// path applies its own accuracy floor to the integrator only.
void check_tolerance_floor_closure() {
    Case config = read_example("stiff-layered-192x128.plate");
    config.numerics.relative_tolerance = 1e-11;
    Run run(config);
    check(run.config().numerics.relative_tolerance == 1e-11,
          "the case clock tolerance is not rewritten");
    double worst = 0.;
    while (!run.done()) {
        const Frame frame = run.next();
        check_envelope(run.state().field, 20., 40., "loose-tol 192 field");
        worst = std::max(worst, std::abs(frame.recomputed_balance));
    }
    check(worst <= kClosureBudget, "loose tolerance guarded closure within 1e-5 J");
    check(run.state().balance.worst_residual <= 2e-13,
          "guarded integrator honors the tighter residual floor");
    std::cout << "tolerance floor: loose 1e-11 clock -> worst closure " << worst
              << " J, worst residual " << run.state().balance.worst_residual << '\n';
}

// ---------------------------------------------------------------------------
// Stabilized checkpoint/resume must reproduce an uninterrupted run exactly,
// including the subdivided ledgers and probe dwell.
// ---------------------------------------------------------------------------
void check_stabilized_checkpoint() {
    ScratchDir scratch;
    const fs::path target = scratch.location / "stiff.run";
    Case config = read_example("stiff-2x2.plate");

    Run continuous(config);
    continuous.next();
    continuous.next();  // at the t = 4 report boundary
    save_checkpoint(target, continuous);

    std::ifstream input(target, std::ios::binary);
    Run restored(config);
    restored.resume(read_checkpoint(input, config));
    check(csv_row(continuous) == csv_row(restored),
          "stabilized checkpoint report row differs at save point");

    std::size_t checked = 0;
    while (!continuous.done()) {
        continuous.next();
        restored.next();
        check(csv_row(continuous) == csv_row(restored),
              "resumed stabilized report differs from uninterrupted run");
        check(continuous.state().field == restored.state().field,
              "resumed stabilized field differs");
        ++checked;
    }
    check(checked == 2 && restored.done(), "stabilized resume covers the last two frames");
    std::cout << "stabilized checkpoint replay matched " << checked << " further frames\n";
}

// ---------------------------------------------------------------------------
// Smooth reference (the repository's cosine modal problem) with the optional
// setting enabled: halving the step must keep the second-order error ratio
// at or above 3.7.  The chosen mild diffusivity keeps every nominal step
// below the guard cap, so the enabled path is pure centered CN here.
// ---------------------------------------------------------------------------
double modal_rms(std::size_t nx, std::size_t ny, std::size_t steps, bool stabilize) {
    Case c = testing::basic(nx, ny);
    c.width = 1.6;
    c.height = 1.2;
    c.substrate = {0.5, 25.};
    c.numerics.relative_tolerance = 1e-13;
    c.numerics.stabilize = stabilize;
    const double duration = 0.4;
    const double pi = std::acos(-1.);
    const Mesh mesh(c);
    const Forcing phase = mesh.forcing(c.phases[0]);
    const double dx = c.width / double(nx);
    const double dy = c.height / double(ny);
    const double diffusivity = c.substrate.conductivity / c.substrate.volumetric_capacity;
    const double kx = std::sin(2. * pi / (2. * double(nx))) / dx;
    const double ky = std::sin(1. * pi / (2. * double(ny))) / dy;
    const double eigenvalue = 4. * diffusivity * (kx * kx + ky * ky);
    const double drop = std::exp(-duration * eigenvalue);

    Field expected(mesh.size()), state(mesh.size());
    for (std::size_t j = 0; j < ny; ++j) {
        const double eta = (double(j) + 0.5) / double(ny);
        for (std::size_t i = 0; i < nx; ++i) {
            const double xi = (double(i) + 0.5) / double(nx);
            const double mode = 7. * std::cos(2. * pi * xi) * std::cos(pi * eta);
            state[mesh.cell(i, j)] = 20. + mode;
            expected[mesh.cell(i, j)] = 20. + drop * mode;
        }
    }
    Integrator solver(mesh, c.numerics);
    const DecayGuard guard = decay_guard(mesh, phase, c.numerics.guard_scale);
    for (std::size_t j = 0; j < steps; ++j) {
        const double from = duration * double(j) / double(steps);
        const double to = duration * double(j + 1) / double(steps);
        const auto ends = substep_ends(c.numerics, guard, from, to);
        double cursor = from;
        for (double end : ends) {
            solver.step(phase, cursor, end, state);
            cursor = end;
        }
    }
    long double squared = 0.;
    for (std::size_t i = 0; i < state.size(); ++i) {
        const long double delta = double(state[i] - expected[i]);
        squared += delta * delta;
    }
    return std::sqrt(double(squared / state.size()));
}

void check_smooth_halving_ratio() {
    const double coarse = modal_rms(25, 19, 4, true);
    const double middle = modal_rms(25, 19, 8, true);
    const double fine = modal_rms(25, 19, 16, true);
    const double ratio_a = coarse / middle;
    const double ratio_b = middle / fine;
    check(coarse > 0. && middle > 0. && fine > 0., "smooth modal errors must be positive");
    check(ratio_a >= 3.7 && ratio_b >= 3.7,
          "stabilized smooth reference halving ratio below 3.7");
    // With the guard inactive on these smooth steps the option must be inert.
    const double plain_middle = modal_rms(25, 19, 8, false);
    near(middle, plain_middle, 1e-18, "guard must not alter already-safe CN steps");
    std::cout << std::setprecision(10)
              << "smooth stabilized rms=" << coarse << ',' << middle << ',' << fine
              << " halving ratios=" << ratio_a << ',' << ratio_b << " (required >= 3.7)\n";
}

} // namespace

int main() {
    return testing::suite([] {
        check_grammar();
        check_stiff_2x2_run();
        check_unguarded_2x2_overshoot();
        check_alias_field();
        check_every_substep_2x2();
        check_layered_192_acceptance();
        check_layered_first_interval_substeps();
        check_tolerance_floor_closure();
        check_stabilized_checkpoint();
        check_smooth_halving_ratio();
        std::cout << "anti-oscillation acceptance all checks passed\n";
    });
}
