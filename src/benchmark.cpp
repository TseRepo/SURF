#include "index.hpp"
#include "benchmark_common.hpp"
#include <omp.h>

using namespace surfopt;
int main(int argc, char** argv) {
    try {
        omp_set_dynamic(0); omp_set_num_threads(1);
        std::string directory, index_path;
        std::vector<bench::Job> jobs;
        std::vector<std::string> protected_paths;
        if (argc > 1 && std::string(argv[1]) == "--batch") {
            bench::require(argc == 5, "Usage: surf_benchmark --batch DATA INDEX JOBS.tsv");
            directory = argv[2]; index_path = argv[3]; jobs = bench::read_jobs_tsv(argv[4]);
            protected_paths.push_back(argv[4]);
        } else {
            bench::require(argc >= 9 && argc <= 11,
                "Usage: surf_benchmark DATA INDEX QVEC PATTERNS GT OUTPUT.json K EF [LIMIT [REPEATS]]");
            directory = argv[1]; index_path = argv[2];
            jobs.push_back({argv[3], argv[4], argv[5], argv[6], bench::number(argv[7]),
                           bench::number(argv[8]), argc > 9 ? bench::number(argv[9]) : 0,
                           argc > 10 ? bench::number(argv[10]) : 1});
        }
        protected_paths.push_back(directory + "/base.fvecs");
        protected_paths.push_back(directory + "/base.txt");
        protected_paths.push_back(index_path);
        bench::protect_outputs(jobs, protected_paths);
        double start = now();
        bench::Dataset data = bench::load_dataset(directory);
        double input_load_seconds = now() - start;
        Index index(data.base, data.strings);
        start = now(); index.load(index_path);
        double index_load_seconds = now() - start;
        bench::InputCache cache;
        for (const bench::Job& job : jobs) {
            start = now(); const bench::Inputs& inputs = cache.get(data, job);
            double workload_load_seconds = now() - start;
            uint64_t routes[4] = {0, 0, 0, 0};
            for (const std::string& pattern : inputs.patterns) {
                int u = index.state(pattern); ++routes[u < 0 ? 3 : index.kind[u]];
            }
            auto query = [&](const float* vector, const std::string& pattern, size_t k, size_t ef) {
                return index.query(vector, pattern, k, ef);
            };
            auto count = [&](const std::string& pattern) -> size_t {
                int u = index.state(pattern); return u < 0 ? 0 : index.count[u];
            };
            auto reset = [&]() { index.retries = index.fallbacks = index.graph_calls = index.scan_distances = 0; };
            bench::Report report = bench::measure(data, inputs, job, query, count, reset);
            report.str("method", "SURF");
            report.number("input_load_seconds", input_load_seconds);
            report.number("index_load_seconds", index_load_seconds);
            report.number("load_seconds", input_load_seconds + index_load_seconds);
            report.number("workload_load_validation_seconds", workload_load_seconds);
            report.str("load_scope", "base_and_index_loaded_once_for_batch_shared_across_jobs");
            report.integer("batch_jobs", jobs.size());
            report.integer("index_file_bytes", std::filesystem::file_size(index_path));
            report.integer("peak_rss_bytes", peak_rss());
            report.integer("graph_calls", index.graph_calls);
            report.integer("scan_distances", index.scan_distances);
            report.integer("filter_retries", index.retries);
            report.integer("filter_fallbacks", index.fallbacks);
            report.raw("route_queries", "{\"scan\":" + std::to_string(routes[0]) +
                ",\"graph\":" + std::to_string(routes[1]) + ",\"filter\":" +
                std::to_string(routes[2]) + ",\"absent\":" + std::to_string(routes[3]) + "}");
            bench::write_report(job.output, report);
            std::cerr << "Benchmark saved: " << job.output << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n'; return 1;
    }
}
