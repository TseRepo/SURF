#pragma once
#include "io.hpp"
#include <filesystem>
#include <map>
#include <sstream>
#include <type_traits>
#include <unordered_set>

namespace bench {
namespace fs = std::filesystem;
constexpr double distance_relative_tolerance = 1e-6;
constexpr double distance_absolute_tolerance = 1e-9;
inline void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
inline size_t number(const std::string& s) {
    size_t used = 0;
    require(!s.empty() && s.find_first_not_of("0123456789") == std::string::npos,
            "invalid nonnegative integer: " + s);
    auto n = std::stoull(s, &used);
    require(used == s.size() && n <= SIZE_MAX, "integer out of range: " + s);
    return size_t(n);
}
inline std::string quote(const std::string& text) {
    std::ostringstream out; out << '"';
    const char* hex = "0123456789abcdef";
    for (unsigned char c : text) {
        if (c == '"' || c == '\\') out << '\\' << char(c);
        else if (c < 0x20) out << "\\u00" << hex[c >> 4] << hex[c & 15];
        else out << char(c);
    }
    out << '"'; return out.str();
}
struct Report {
    std::map<std::string, std::string> fields;
    void number(const std::string& name, double value) {
        require(std::isfinite(value), "nonfinite report field: " + name);
        std::ostringstream out; out << std::setprecision(15) << value; fields[name] = out.str();
    }
    void integer(const std::string& name, uint64_t value) { fields[name] = std::to_string(value); }
    void boolean(const std::string& name, bool value) { fields[name] = value ? "true" : "false"; }
    void str(const std::string& name, const std::string& value) { fields[name] = quote(value); }
    void raw(const std::string& name, const std::string& value) { fields[name] = value; }
    std::string dump() const {
        std::ostringstream out; out << "{\n"; bool first = true;
        for (const auto& field : fields) {
            if (!first) out << ",\n";
            first = false; out << "  " << quote(field.first) << ": " << field.second;
        }
        out << "\n}\n"; return out.str();
    }
};
inline void write_report(const std::string& path, const Report& report) {
    fs::path output(path);
    require(!fs::is_symlink(output), "report output must not be a symlink: " + path);
    if (!output.parent_path().empty()) fs::create_directories(output.parent_path());
    fs::path temporary = output; temporary += ".writing";
    require(!fs::exists(temporary) && !fs::is_symlink(temporary),
            "temporary report file already exists: " + temporary.string());
    {
        std::ofstream out(temporary);
        require(bool(out), "cannot create report: " + temporary.string());
        out << report.dump(); out.flush();
        require(bool(out), "failed to write report: " + temporary.string());
    }
    fs::rename(temporary, output);
}
struct Dataset { study::Matrix base; std::vector<std::string> strings; };
inline Dataset load_dataset(const std::string& directory) {
    Dataset data;
    data.base = study::read_fvecs((fs::path(directory) / "base.fvecs").string());
    data.strings = study::read_strings((fs::path(directory) / "base.txt").string());
    require(data.base.n > 0 && data.base.n <= UINT32_MAX && data.base.n == data.strings.size(),
            "base vectors/strings must have equal nonzero row counts within uint32 range");
    return data;
}
struct Job {
    std::string query_vectors, patterns, ground_truth, output;
    size_t k = 10, ef = 100, limit = 0, repeats = 1;
};
inline void validate_job(const Job& job) {
    require(job.k > 0 && job.k <= uint64_t(INT32_MAX) && job.ef >= job.k &&
            job.ef <= uint64_t(INT32_MAX) && job.repeats > 0,
            "require 0 < K <= EF <= INT32_MAX and REPEATS > 0");
    require(!job.output.empty(), "empty output path");
}
inline std::vector<Job> read_jobs_tsv(const std::string& path) {
    std::ifstream input(path);
    require(bool(input), "cannot open query job list: " + path);
    std::vector<Job> jobs; std::string line; size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> fields; size_t begin = 0;
        for (;;) {
            size_t end = line.find('\t', begin);
            fields.push_back(line.substr(begin, end == std::string::npos ? end : end - begin));
            if (end == std::string::npos) break;
            begin = end + 1;
        }
        require(fields.size() == 8, "query TSV needs eight columns at line " + std::to_string(line_number));
        Job job{fields[0], fields[1], fields[2], fields[3], number(fields[4]),
                number(fields[5]), number(fields[6]), number(fields[7])};
        validate_job(job); jobs.push_back(std::move(job));
    }
    require(!jobs.empty(), "empty query job list"); return jobs;
}
inline bool within(const fs::path& child, const fs::path& directory) {
    fs::path relative = child.lexically_relative(directory);
    return !relative.empty() && *relative.begin() != "..";
}
inline void protect_outputs(const std::vector<Job>& jobs, std::vector<std::string> protected_paths) {
    for (const Job& job : jobs) {
        protected_paths.push_back(job.query_vectors);
        protected_paths.push_back(job.patterns);
        protected_paths.push_back(job.ground_truth);
    }
    std::unordered_set<std::string> outputs;
    for (const Job& job : jobs) {
        validate_job(job);
        fs::path output = fs::weakly_canonical(job.output);
        require(outputs.insert(output.string()).second, "two jobs have the same output path");
        for (const std::string& input : protected_paths) {
            fs::path source = fs::weakly_canonical(input);
            require(output != source && !(fs::is_directory(source) && within(output, source)),
                    "report output overlaps input/index: " + job.output);
        }
    }
}
inline double exact_distance(const float* a, const float* b, size_t dimension) {
    double sum = 0;
    for (size_t i = 0; i < dimension; ++i) {
        double delta = double(a[i]) - double(b[i]); sum += delta * delta;
    }
    return sum;
}
inline double distance_tolerance(double a, double b) {
    return distance_absolute_tolerance + distance_relative_tolerance * std::max(std::abs(a), std::abs(b));
}
inline bool strictly_less(double a, double b) { return a < b - distance_tolerance(a, b); }
inline bool tied(double a, double b) { return std::abs(a - b) <= distance_tolerance(a, b); }
struct Inputs {
    study::Matrix queries;
    std::vector<std::string> patterns;
    std::vector<std::vector<study::Id>> truth;
    mutable std::vector<std::vector<double>> truth_distances;
    mutable bool truth_checked = false;
};
struct InputCache {
    Inputs inputs;
    std::string vector_path, pattern_path, truth_path;
    size_t loaded_limit = SIZE_MAX;
    const Inputs& get(const Dataset& data, const Job& job) {
        validate_job(job);
        bool vectors_changed = vector_path != job.query_vectors;
        if (vectors_changed) {
            inputs.queries = study::read_fvecs(job.query_vectors);
            require(inputs.queries.d == data.base.d, "query/base vector dimension mismatch");
            vector_path = job.query_vectors;
        }
        if (!vectors_changed && pattern_path == job.patterns && truth_path == job.ground_truth &&
            loaded_limit == job.limit) return inputs;
        auto patterns = study::read_strings(job.patterns);
        require(patterns.size() == inputs.queries.n, "query vectors and patterns must have equal row counts");
        const size_t n = job.limit ? std::min(job.limit, patterns.size()) : patterns.size();
        require(n != 0, "no queries");
        patterns.resize(n); inputs.patterns = std::move(patterns);
        inputs.truth.assign(n, {}); inputs.truth_distances.assign(n, {}); inputs.truth_checked = false;
        std::ifstream source(job.ground_truth);
        require(bool(source), "cannot open ground truth: " + job.ground_truth);
        std::string line;
        for (size_t i = 0; i < n; ++i) {
            const std::string context = "GT row " + std::to_string(i) + " in " + job.ground_truth;
            require(bool(std::getline(source, line)), "too few GT rows: " + context);
            std::istringstream row(line); std::string token;
            require(bool(row >> token), "empty " + context);
            size_t count = number(token);
            require(count <= data.base.n, "GT count exceeds dataset size: " + context);
            auto& ids = inputs.truth[i];
            ids.reserve(count);
            std::unordered_set<study::Id> distinct;
            for (size_t j = 0; j < count; ++j) {
                require(bool(row >> token), "GT row shorter than declared count: " + context);
                size_t id = number(token);
                require(id < data.base.n, "GT ID out of range (IDs must be zero based): " + context);
                require(distinct.insert(study::Id(id)).second, "duplicate GT ID: " + context);
                ids.push_back(study::Id(id));
            }
            require(!(row >> token), "GT row contains extra fields: " + context);
        }
        if (n == inputs.queries.n)
            require(!std::getline(source, line), "GT has extra rows; verify workload alignment: " + job.ground_truth);
        pattern_path = job.patterns; truth_path = job.ground_truth; loaded_limit = job.limit;
        return inputs;
    }
};
inline void validate_reference(const Dataset& data, const Inputs& inputs) {
    if (inputs.truth_checked) return;
    for (size_t i = 0; i < inputs.truth.size(); ++i) {
        auto& distances = inputs.truth_distances[i]; distances.clear();
        distances.reserve(inputs.truth[i].size());
        for (study::Id id : inputs.truth[i]) {
            require(data.strings[id].find(inputs.patterns[i]) != std::string::npos,
                    "GT ID violates literal substring predicate at query " + std::to_string(i));
            double distance = exact_distance(inputs.queries.row(i), data.base.row(id), data.base.d);
            require(distances.empty() || !strictly_less(distance, distances.back()),
                    "GT neighbors are not distance sorted at query " + std::to_string(i));
            distances.push_back(distance);
        }
    }
    inputs.truth_checked = true;
}
struct Noop { void operator()() const {} };
template<class QueryFn, class CountFn, class ResetFn = Noop>
Report measure(const Dataset& data, const Inputs& inputs, const Job& job,
               QueryFn query, const CountFn& candidate_count, ResetFn reset = ResetFn{}) {
    validate_job(job);
    const size_t n = inputs.patterns.size();
    require(n && job.repeats <= SIZE_MAX / n, "invalid query/repeat count");
    std::vector<size_t> candidates(n), targets(n), strict_counts(n, 0);
    std::vector<double> radii(n, 0);
    std::vector<std::vector<study::Id>> target_ids(n);
    uint64_t candidate_sum = 0, denominator = 0, short_truth = 0, empty_truth = 0;
    for (size_t i = 0; i < n; ++i) {
        candidates[i] = candidate_count(inputs.patterns[i]);
        require(candidates[i] <= data.base.n, "index candidate count exceeds dataset size");
        targets[i] = std::min(job.k, candidates[i]);
        require(inputs.truth[i].size() >= targets[i] && inputs.truth[i].size() <= candidates[i],
                "GT length does not cover min(K, candidate_count), or exceeds candidates, at query " +
                std::to_string(i) + "; check GT/data pairing and count-prefixed format");
        short_truth += targets[i] < job.k; empty_truth += targets[i] == 0;
        candidate_sum += candidates[i]; denominator += targets[i];
        target_ids[i].assign(inputs.truth[i].begin(), inputs.truth[i].begin() + targets[i]);
        std::sort(target_ids[i].begin(), target_ids[i].end());
    }
    using NativeResult = decltype(query(inputs.queries.row(0), inputs.patterns[0], job.k, job.ef));
    std::vector<NativeResult> measured_results(n * job.repeats);
    const size_t warmup = n;
    for (size_t i = 0; i < warmup; ++i)
        query(inputs.queries.row(i), inputs.patterns[i], job.k, job.ef);
    reset();
    std::vector<double> seconds(job.repeats, 0), latencies;
    latencies.reserve(n * job.repeats);
    uint64_t hits = 0, tie_hits = 0, returned = 0, empty = 0;
    double macro_hits = 0, macro_tie_hits = 0;
    for (size_t r = 0; r < job.repeats; ++r) {
        for (size_t i = 0; i < n; ++i) {
            double start = study::now();
            auto ids = query(inputs.queries.row(i), inputs.patterns[i], job.k, job.ef);
            double elapsed = study::now() - start;
            seconds[r] += elapsed; latencies.push_back(elapsed);
            measured_results[r * n + i] = std::move(ids);
        }
    }
    double validation_start = study::now();
    validate_reference(data, inputs);
    double gt_validation_seconds = study::now() - validation_start;
    validation_start = study::now();
    for (size_t i = 0; i < n; ++i) if (targets[i]) {
        radii[i] = inputs.truth_distances[i][targets[i] - 1];
        for (size_t j = 0; j < targets[i]; ++j)
            strict_counts[i] += strictly_less(inputs.truth_distances[i][j], radii[i]);
    }
    for (size_t r = 0; r < job.repeats; ++r) {
        for (size_t i = 0; i < n; ++i) {
            const auto& ids = measured_results[r * n + i];
            require(ids.size() <= targets[i], "query returned more than min(K, candidate_count)");
            returned += ids.size(); empty += ids.empty();
            size_t query_hits = 0, strict_hits = 0, boundary_hits = 0;
            std::unordered_set<study::Id> distinct;
            for (auto native_id : ids) {
                if constexpr (std::is_signed_v<decltype(native_id)>)
                    require(native_id >= 0, "negative result ID");
                uint64_t wide_id = uint64_t(native_id);
                require(wide_id < data.base.n, "result ID is out of range");
                study::Id id = study::Id(wide_id);
                require(distinct.insert(id).second, "duplicate result ID");
                require(data.strings[id].find(inputs.patterns[i]) != std::string::npos,
                        "result violates literal substring predicate");
                bool member = std::binary_search(target_ids[i].begin(), target_ids[i].end(), id);
                query_hits += member;
                double distance = exact_distance(inputs.queries.row(i), data.base.row(id), data.base.d);
                if (strictly_less(distance, radii[i])) {
                    require(member, "GT omits a returned ID strictly closer than its kth radius; verify GT/data pairing");
                    ++strict_hits;
                } else boundary_hits += tied(distance, radii[i]);
            }
            require(strict_hits <= strict_counts[i], "GT has an inconsistent kth-distance boundary");
            size_t query_tie_hits = strict_hits + std::min(boundary_hits, targets[i] - strict_counts[i]);
            hits += query_hits; tie_hits += query_tie_hits;
            macro_hits += targets[i] ? double(query_hits) / targets[i] : 1.0;
            macro_tie_hits += targets[i] ? double(query_tie_hits) / targets[i] : 1.0;
        }
    }
    double result_validation_seconds = study::now() - validation_start;
    double total = std::accumulate(seconds.begin(), seconds.end(), 0.0);
    require(total > 0, "nonpositive measured query duration");
    std::sort(latencies.begin(), latencies.end());
    auto percentile = [&](double p) {
        size_t position = std::min(latencies.size() - 1, size_t(std::ceil(p * latencies.size())) - 1);
        return 1000 * latencies[position];
    };
    Report result;
    result.integer("queries", n); result.integer("repeats", job.repeats);
    result.integer("k", job.k); result.integer("ef", job.ef);
    result.integer("warmup_queries", warmup); result.integer("threads", 1);
    result.str("warmup_policy", "one_complete_workload_pass_before_each_K_EF_configuration");
    result.boolean("deferred_result_validation", true);
    result.number("ground_truth_validation_seconds", gt_validation_seconds);
    result.number("result_validation_seconds", result_validation_seconds);
    result.str("timing_scope", "native_query_call_only_excludes_load_warmup_validation_and_output");
    result.str("ground_truth_format", "count_prefixed_zero_based_ids_distance_sorted");
    result.str("recall_normalization", "mean_per_query_hits_over_min_K_candidates_empty_exact_equals_1");
    result.number("query_seconds", total); result.number("qps", double(n * job.repeats) / total);
    result.number("latency_p50_ms", percentile(.50)); result.number("latency_p95_ms", percentile(.95));
    result.number("latency_p99_ms", percentile(.99));
    result.number("recall_at_k", macro_hits / double(n * job.repeats));
    result.number("tie_aware_recall_at_k", macro_tie_hits / double(n * job.repeats));
    result.number("micro_recall_at_k", denominator ? double(hits) / double(denominator) / job.repeats : 1.0);
    result.number("tie_aware_micro_recall_at_k", denominator ? double(tie_hits) / double(denominator) / job.repeats : 1.0);
    result.number("tie_relative_tolerance", distance_relative_tolerance);
    result.number("tie_absolute_tolerance", distance_absolute_tolerance);
    result.integer("returned", returned); result.integer("empty_results", empty);
    result.integer("predicate_violations", 0); result.integer("duplicate_results", 0);
    result.integer("short_ground_truth_queries", short_truth);
    result.integer("empty_ground_truth_queries", empty_truth);
    result.integer("recall_target_neighbors_per_repeat", denominator);
    result.number("mean_candidates", double(candidate_sum) / n);
    std::ostringstream repetitions; repetitions << std::setprecision(15) << '[';
    for (size_t i = 0; i < seconds.size(); ++i) { if (i) repetitions << ','; repetitions << seconds[i]; }
    repetitions << ']'; result.raw("repeat_seconds", repetitions.str());
    return result;
}
}
