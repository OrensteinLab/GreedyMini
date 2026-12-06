#pragma once
#ifndef DENSITY_AND_GC_H
#define DENSITY_AND_GC_H

#include <boost/multiprecision/cpp_int.hpp>
#include <vector>
#include <cstdint>
#include <unordered_map>
#include <string>
#include <atomic>

struct DensityRaceResult {
    boost::multiprecision::cpp_int gc_count = 0;
    std::string winner; // "DFS", "DP", "DP (wide_gc)", or "none"
    double elapsed_seconds = 0.0;
    bool timed_out = false;
};

struct LFSRDensityResult {
    uint64_t total_windows = 0;
    uint64_t minimizer_spots = 0;
    double density = 0.0;
    double density_factor = 0.0;
    double elapsed_seconds = 0.0;
};

// Simulates a random bitstream using a fast 63-bit LFSR, computing minimizer spots on the fly
LFSRDensityResult simulate_lfsr_density(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>& stop_flag, uint64_t seed = 0x123456789ABCDEF1ULL, bool canonical = false, std::atomic<uint64_t>* progress_windows = nullptr);

struct FullDensityMeasurementResult {
    bool exact_won = false;
    // Primary
    bool primary_is_exact = false;
    std::string primary_winner; // "DFS", "DP", "LFSR", etc.
    boost::multiprecision::cpp_int primary_gc = 0;
    double primary_density = 0.0;
    double primary_factor = 0.0;
    double primary_time = 0.0;
    uint64_t primary_lfsr_windows = 0;

    // Reversed (mirror)
    bool reversed_is_exact = false;
    std::string reversed_winner;
    boost::multiprecision::cpp_int reversed_gc = 0;
    double reversed_density = 0.0;
    double reversed_factor = 0.0;
    double reversed_time = 0.0;
    uint64_t reversed_lfsr_windows = 0;

    // DNA bounds (average of primary & reversed)
    double dna_upper_bound = 0.0;
    double dna_factor_upper_bound = 0.0;
};

// Races exact algorithms (DFS and DP) concurrently against an LFSR streaming simulation
// with 2 threads per exact algorithm (primary + reversed) and 2 threads for LFSR.
// If exact finishes before timeout, reports exact; otherwise reports LFSR on-the-fly estimate.
FullDensityMeasurementResult measure_density_parallel_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double timeout_seconds);

struct CanonicalMeasurementResult {
    bool is_exact = false;
    std::string winner;
    boost::multiprecision::cpp_int gc_count = 0;
    double density = 0.0;
    double density_factor = 0.0;
    double reversed_factor = 0.0;
    double dna_upper_bound = 0.0;
    double dna_factor_upper_bound = 0.0;
    double elapsed_seconds = 0.0;
    uint64_t lfsr_windows = 0;
};
CanonicalMeasurementResult measure_canonical_density_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double timeout_seconds);

// Races DFS and DP density calculations concurrently; stops the slower one and returns the winner's result.
// When w + k > 62, only wide_gc (DP with cpp_int) is used, with max calculation time enforced.
DensityRaceResult prob_gc_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double max_time_seconds = 60.0, const std::atomic<bool>* external_cancel = nullptr);

// Helper to compute GC count: uses prob_gc (DFS) when w+k <= 62, or wide_gc DP (cpp_int) when w+k > 62
boost::multiprecision::cpp_int compute_gc_count(uint32_t w, uint32_t k, const std::vector<uint64_t>& order);

// Single target w DP calculation (stops when reaching target w, without printing/storing intermediate w's)
boost::multiprecision::cpp_int prob_gc_dp(uint32_t target_w, uint32_t k, const std::vector<uint64_t>& order, double max_time_seconds = 0.0, bool* timed_out = nullptr);

uint64_t prob_gc(uint32_t w, uint32_t k, const std::vector<uint64_t>& order);
uint64_t gc_dfs(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev);
uint64_t gc_dfs_prev_could_be_min(uint32_t w, uint64_t n_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev);
uint64_t gc_dfs_pref_is_not_min(uint32_t w, uint64_t n_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev);
double density_expected_binary(uint32_t w, uint32_t k, const std::vector<uint64_t>& order);

std::unordered_map<uint32_t, boost::multiprecision::cpp_int> wide_gc(uint32_t maxw, uint32_t k, const std::vector<uint64_t>& order, bool verbose = false, double max_time_seconds = 0.0, bool* timed_out = nullptr);
std::unordered_map<uint32_t, double> density_expected_binary_wide(uint32_t maxw, uint32_t k, const std::vector<uint64_t>& order, bool verbose = false);

uint64_t get_extended_order(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint32_t extended_k, uint64_t extended_kmer);
uint64_t prob_gc_extend_k(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint32_t extended_k);
uint64_t gc_dfs_extend_k(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev, uint32_t extended_k);
uint64_t gc_dfs_extend_k_prev_could_be_min(uint32_t w, uint32_t k, uint64_t n_extended_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev, uint32_t extended_k);
uint64_t gc_dfs_extend_k_pref_is_not_min(uint32_t w, uint32_t k, uint64_t n_extended_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev, uint32_t extended_k);
double density_expected_binary_extend_k(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint32_t extended_k);

#endif // DENSITY_AND_GC_H
