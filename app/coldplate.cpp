#include "thermal/inspection.hpp"
#include "thermal/run.hpp"
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <locale>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#ifdef __linux__
#include <sys/resource.h>
#endif

namespace {

namespace fs = std::filesystem;

constexpr std::string_view usage =
    "Usage: coldplate inspect CASE\n"
    "       coldplate verify CASE CHECKPOINT\n"
    "       coldplate run CASE [--csv PATH] [--field PATH] [--checkpoint PATH]\n"
    "                           [--resume PATH] [--frames COUNT]\n"
    "                           [--stabilize] [--guard-scale F] [--max-substep S]\n";

struct Outputs {
    fs::path csv, field, checkpoint, resume;
    std::optional<std::size_t> frames;
    bool stabilize = false;
    std::optional<double> guard_scale;
    std::optional<double> max_substep;
};

std::size_t report_count(std::string_view value) {
    std::size_t number = 0;
    const auto read = std::from_chars(value.data(), value.data() + value.size(), number);
    if (read.ec != std::errc{} || read.ptr != value.data() + value.size() || number > thermal::max_steps)
        throw std::invalid_argument("invalid report limit");
    return number;
}

double option_number(std::string_view value, const char* flag) {
    std::string text(value);
    std::istringstream input(text);
    input.imbue(std::locale::classic());
    double number = 0;
    std::string tail;
    if (!(input >> number) || (input >> tail) || !std::isfinite(number))
        throw std::invalid_argument(std::string("invalid numeric value for ") + flag);
    return number;
}

Outputs options(int argc, char** argv) {
    Outputs result;
    for (int i = 3; i < argc; ++i) {
        const std::string_view flag = argv[i];
        if (flag == "--stabilize" || flag == "--anti-oscillation") {
            result.stabilize = true;
            continue;
        }
        if (i + 1 == argc || std::string_view(argv[i + 1]).empty())
            throw std::invalid_argument("missing value for " + std::string(flag));
        const std::string_view value = argv[++i];
        if (flag == "--frames") {
            if (result.frames) throw std::invalid_argument("repeated report limit");
            result.frames = report_count(value);
            continue;
        }
        if (flag == "--guard-scale") {
            if (result.guard_scale) throw std::invalid_argument("repeated guard scale");
            result.guard_scale = option_number(value, "--guard-scale");
            continue;
        }
        if (flag == "--max-substep") {
            if (result.max_substep) throw std::invalid_argument("repeated substep cap");
            result.max_substep = option_number(value, "--max-substep");
            continue;
        }
        fs::path* target = nullptr;
        if (flag == "--csv") target = &result.csv;
        else if (flag == "--field") target = &result.field;
        else if (flag == "--checkpoint") target = &result.checkpoint;
        else if (flag == "--resume") target = &result.resume;
        else throw std::invalid_argument("unknown option " + std::string(flag));
        if (!target->empty()) throw std::invalid_argument("repeated option " + std::string(flag));
        *target = fs::path(std::string(value));
    }
    return result;
}

bool same_file(const fs::path& a, const fs::path& b) {
    if (a.empty() || b.empty()) return false;
    if (fs::weakly_canonical(fs::absolute(a)) == fs::weakly_canonical(fs::absolute(b))) return true;
    return fs::exists(a) && fs::exists(b) && fs::equivalent(a, b);
}

void check_paths(const fs::path& input, const Outputs& out) {
    const fs::path sinks[] = {out.csv, out.field, out.checkpoint};
    for (std::size_t first = 0; first < std::size(sinks); ++first) {
        if (same_file(input, sinks[first])) throw std::invalid_argument("output aliases case file");
        if (first < 2 && same_file(out.resume, sinks[first]))
            throw std::invalid_argument("CSV output aliases resume file");
        for (std::size_t second = first + 1; second < std::size(sinks); ++second)
            if (same_file(sinks[first], sinks[second]))
                throw std::invalid_argument("two outputs refer to the same file");
    }
}

thermal::Case load(const fs::path& path) {
    std::ifstream source(path);
    if (!source) throw std::runtime_error("cannot open case " + path.string());
    return thermal::read_case(source);
}

void restore(thermal::Run& run, const fs::path& path) {
    std::ifstream source(path, std::ios::binary);
    if (!source) throw std::runtime_error("cannot open checkpoint " + path.string());
    run.resume(thermal::read_checkpoint(source, run.config()));
}

void summarize(const thermal::Run& run) {
    const auto f = run.frame();
    std::cerr << "case " << thermal::case_key(run.config()) << " frame " << f.ordinal
              << " second " << f.time << " phase " << f.stage << " hot_c " << f.extrema.high
              << " load_j " << run.state().balance.load << " field_balance_j " << f.recomputed_balance;
#ifdef __linux__
    rusage info{};
    if (getrusage(RUSAGE_SELF, &info) == 0)
        std::cerr << " peak_rss_kib " << info.ru_maxrss;
#endif
    std::cerr << '\n';
}

void check_output(std::ofstream& file, const char* message) {
    file.close();
    if (!file) throw std::runtime_error(message);
}

void run_simulation(const fs::path& input, const Outputs& settings) {
    check_paths(input, settings);
    thermal::Case config = load(input);
    if (settings.stabilize) config.numerics.stabilize = true;
    if (settings.guard_scale) {
        config.numerics.guard_scale = *settings.guard_scale;
        config.numerics.stabilize = true;
    }
    if (settings.max_substep) {
        config.numerics.max_substep = *settings.max_substep;
        config.numerics.stabilize = true;
    }
    thermal::Run run(std::move(config));
    if (!settings.resume.empty()) restore(run, settings.resume);

    std::ofstream output;
    std::ostream* stream = &std::cout;
    if (!settings.csv.empty()) {
        output.open(settings.csv);
        if (!output) throw std::runtime_error("cannot open CSV output");
        stream = &output;
    }
    thermal::write_header(*stream, run.config());
    if (settings.resume.empty())
        thermal::write_frame(*stream, run.frame(), run.state());
    const auto limit = settings.frames.value_or(thermal::max_steps);
    for (std::size_t emitted = 0; emitted < limit && !run.done(); ++emitted) {
        const auto frame = run.next();
        thermal::write_frame(*stream, frame, run.state());
    }
    stream->flush();
    if (!*stream) throw std::runtime_error("cannot complete CSV output");
    if (output.is_open()) check_output(output, "cannot close CSV output");
    if (!settings.field.empty()) {
        std::ofstream field(settings.field);
        if (!field) throw std::runtime_error("cannot open field output");
        thermal::write_field(field, run);
        check_output(field, "cannot close field output");
    }
    if (!settings.checkpoint.empty()) thermal::save_checkpoint(settings.checkpoint, run);
    summarize(run);
}
} // namespace

int main(int argc, char** argv) {
    std::locale::global(std::locale::classic());
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc < 3) {
        std::cerr << usage;
        return 2;
    }
    try {
        const std::string_view action = argv[1];
        const fs::path input = argv[2];
        if (action == "inspect" && argc == 3) {
            const auto scenario = load(input);
            thermal::write_plan(std::cout, scenario, thermal::inspect(scenario));
        } else if (action == "verify" && argc == 4) {
            thermal::Run run(load(input));
            restore(run, argv[3]);
            summarize(run);
        } else if (action == "run") {
            run_simulation(input, options(argc, argv));
        } else {
            throw std::invalid_argument("unrecognized command or argument count");
        }
        return 0;
    } catch (const std::exception& failure) {
        std::cerr << "coldplate: " << failure.what() << '\n';
        return 1;
    }
}
