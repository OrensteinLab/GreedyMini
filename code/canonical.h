#ifndef CANONICAL_H
#define CANONICAL_H

#include <vector>
#include <cstdint>
#include <string>
#include <boost/multiprecision/cpp_int.hpp>
#include "config.h"
#include "swapper.h"
#include "runs.h"

// Returns bit-reversed k-mer (reverse complement representation in binary)
uint64_t reverse_kmer(uint64_t kmer, uint32_t k);

// Checks if an order is canonical: order[x] == order[reverse_kmer(x, k)] for all x
bool is_canonical_order(const std::vector<uint64_t>& order, uint32_t k);

// Converts an arbitrary order into a canonical order with compact ranks:
// For each k-mer, its canonical rank is based on min(order[x], order[reverse_kmer(x, k)])
std::vector<uint64_t> make_canonical_order(const std::vector<uint64_t>& order, uint32_t k);

// Generates a random canonical order for a given k
std::vector<uint64_t> get_random_canonical_order(uint32_t k);

// Fast count of charged (w+k)-windows for a canonical order of 2-ary k-mers
// Matches prob_gc_can from GMcan.py with high-precision boost::multiprecision::cpp_int
boost::multiprecision::cpp_int prob_gc_can(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>* stop_flag = nullptr);

// Greedy canonical minimizer construction algorithm (GreedyCan)
// Matches greedycan from GMcan.py
std::pair<std::vector<uint64_t>, boost::multiprecision::cpp_int> greedycan(
    uint32_t w, uint32_t k, double err,
    std::vector<uint64_t> gc, std::vector<uint64_t> nongc, std::vector<uint64_t> ans);

// 1-Second Calibration Benchmarks
SwapperResult benchmark_swap_can_dfs_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order);
SwapperResult benchmark_swap_can_dp_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order);

// Auto-calibrating Swapper for Canonical Orders (1s benchmark + fastest algorithm)
SwapperResult run_swapper_can_auto(const std::vector<uint64_t>& order, uint32_t w, uint32_t k,
                                   double max_time_seconds, uint32_t n_cores,
                                   double report_interval_seconds = 5.0, bool verbose = true,
                                   const std::string& forced_algo = "");

// Explicit canonical order extension from k to k+2
// rank(a u b) inherits rank(u) for all bits a, b in {0, 1}
std::vector<uint64_t> get_explicitly_extended_canonical_order(const std::vector<uint64_t>& order, uint32_t k);

// Parallel GreedyCan execution returning top results
std::vector<Result> parallel_run_top_canonical(Config& config, uint32_t W, uint32_t K, uint32_t top_count);

// Shuffled multi-candidate multi-attempt canonical swapper
void run_swapper_can_multi_candidates(std::vector<CandidateOrder>& candidates,
                                     uint32_t attempts_per_candidate,
                                     double duration_minutes_per_attempt,
                                     uint32_t w, uint32_t k,
                                     uint32_t n_cores,
                                     double report_interval_seconds);

#endif // CANONICAL_H
