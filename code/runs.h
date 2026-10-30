#pragma once
#ifndef RUNS_H
#define RUNS_H

#include <vector>
#include <cstdint>
#include <string>
#include <random>
#include "config.h"
#include "swapper.h"

// Structure to store GreedyE results
struct Result {
    std::vector<uint64_t> ans;
    boost::multiprecision::cpp_int gc_count = 0;
    double actual_alpha = 0.0;
};

// Run ecogreed in a single thread multiple times
void run_ecogreed(uint32_t W, uint32_t K, Result& best_result, int iterations,
                  std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc, std::vector<uint64_t>& ans,
                  Config& config,
                  std::atomic<uint64_t>& completed_runs,
                  std::atomic<uint64_t>& global_best_gc);

// Run GreedyE in parallel and return the top N orders found (sorted best first)
std::vector<Result> parallel_run_top(Config &config, uint32_t W, uint32_t K, uint32_t top_count, const bool save_results);

// Run GreedyE in parallel and return the best order found
std::vector<uint64_t> parallel_run(Config &config, uint32_t W, uint32_t K, const bool save_results);

struct SwapperBenchmarkComparison {
    std::string winner = "none"; // "swap_dp", "swap_dfs", or "none"
    double winner_rate = 0.0;    // Iterations per second of winner
    SwapperResult dfs_result;
    SwapperResult dp_result;
    bool dfs_valid = false;
    bool dp_valid = false;
};

// Benchmark both SwapDFS and SwapDP for 1.0 second each (after initial processing), count throughput, and select faster
SwapperBenchmarkComparison benchmark_both_swappers(const std::vector<uint64_t>& order, uint32_t w, uint32_t k, bool verbose = true, const std::string& forced_algo = "");

// Unified Swapper:
// 1. Benchmarks SwapDFS vs SwapDP for 1.0s each (initial calibration)
// 2. Selects the faster algorithm
// 3. Runs multi-threaded optimization with batching (0 timer checks inside inner loop)
// 4. Periodically updates live lowest binary density on console via \r
SwapperResult run_swapper_auto(const std::vector<uint64_t>& order, uint32_t w, uint32_t k,
                              double max_time_seconds, uint32_t n_cores,
                              double report_interval_seconds = 5.0, bool verbose = true,
                              const std::string& forced_algo = "");

struct CandidateOrder {
    size_t id = 0;
    std::vector<uint64_t> order;
    boost::multiprecision::cpp_int gc_count = 0;
    double binary_density = 0.0;
    double binary_factor = 0.0;
    double rev_factor = 0.0;
    double dna_upper_bound = 0.0;
    double dna_factor = 0.0;
};

// Shuffled multi-candidate multi-attempt swapper optimization:
// 1. Distributes attempts_per_candidate for each of the top-K candidates
// 2. If total attempts is not divisible by num_threads, rounds up by giving extra attempts to best candidates
// 3. Shuffles all attempts across a unified thread pool so candidates interleave
// 4. Live reporting tracks X/Y attempts done and global lowest binary density
void run_swapper_multi_candidates(std::vector<CandidateOrder>& candidates,
                                  uint32_t attempts_per_candidate,
                                  double duration_minutes_per_attempt,
                                  uint32_t w, uint32_t k,
                                  uint32_t n_cores,
                                  double report_interval_seconds);

void single_run_swapper_v2(Config& config);
void single_run_swapper(uint32_t W, uint32_t K, double min_alpha, double max_alpha, const double max_time_seconds);

#endif // RUNS_H
