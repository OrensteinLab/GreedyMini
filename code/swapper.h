#pragma once
#ifndef SWAPPER_H
#define SWAPPER_H

#include <vector>
#include <cstdint>
#include <atomic>
#include <string>
#include <mutex>
#include <limits>
#include <boost/multiprecision/cpp_int.hpp>

struct SwapperResult {
    std::vector<uint64_t> best_order;
    boost::multiprecision::cpp_int best_gc_count = 0;
    uint64_t tries = 0;          // Total iterations evaluated
    uint64_t accepted_swaps = 0; // Number of swaps executed
    double initial_proc_time = 0.0;
    double swap_time = 0.0;
    std::string algorithm = "";  // "swap_dp", "swap_dfs", or "none"
};

struct GlobalBestTracker {
    std::atomic<uint64_t> best_u64{std::numeric_limits<uint64_t>::max()};
    std::mutex mtx;
    boost::multiprecision::cpp_int best_cpp = 0;
    bool is_large = false;

    GlobalBestTracker() = default;
    GlobalBestTracker(const boost::multiprecision::cpp_int& init_val, bool large) {
        init(init_val, large);
    }

    void init(const boost::multiprecision::cpp_int& init_val, bool large) {
        is_large = large;
        if (large) {
            std::lock_guard<std::mutex> lock(mtx);
            best_cpp = init_val;
        } else {
            best_u64.store(static_cast<uint64_t>(init_val), std::memory_order_relaxed);
        }
    }

    void update(const boost::multiprecision::cpp_int& val) {
        if (!is_large) {
            uint64_t v = static_cast<uint64_t>(val);
            uint64_t cur = best_u64.load(std::memory_order_relaxed);
            while (v < cur && !best_u64.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {}
        } else {
            std::lock_guard<std::mutex> lock(mtx);
            if (val < best_cpp) {
                best_cpp = val;
            }
        }
    }

    boost::multiprecision::cpp_int get() {
        if (!is_large) {
            return best_u64.load(std::memory_order_relaxed);
        } else {
            std::lock_guard<std::mutex> lock(mtx);
            return best_cpp;
        }
    }
};

// Pure recursive DFS cost functions (no timer calls, no atomic branches)
uint64_t cost_prefix(uint32_t lev, uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v);
uint64_t cost_suffix(uint32_t lev, uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v);
uint64_t cost_recursive(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y);

// Dynamic Programming cost calculation (templated for uint64_t and cpp_int)
template <typename IntType = uint64_t>
IntType dp_gc_count(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1,
                    std::vector<IntType>& old_vec, std::vector<IntType>& new_vec);

template <typename IntType = uint64_t>
IntType dp_gc_count(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1);

inline uint64_t dp_gc_count(uint32_t w, uint32_t k, uint64_t rank, std::vector<uint64_t>& order, std::vector<uint64_t>& table_0, std::vector<uint64_t>& table_1) {
    return dp_gc_count<uint64_t>(w, k, rank, order, table_0, table_1);
}

// Dedicated 1-second benchmark routines (only place where time is checked during calibration)
SwapperResult benchmark_swap_dfs_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& order);
SwapperResult benchmark_swap_dp_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& order);

// Production swapper worker functions:
SwapperResult swapper_dfs_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      uint64_t batch_size,
                                      const std::atomic<bool>& stop_flag,
                                      std::atomic<uint64_t>& thread_swaps,
                                      GlobalBestTracker& tracker);

SwapperResult swapper_dfs_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      uint64_t batch_size,
                                      const std::atomic<bool>& stop_flag,
                                      std::atomic<uint64_t>& thread_swaps,
                                      std::atomic<uint64_t>& global_best_gc);

SwapperResult swapper_dp_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                     uint64_t batch_size,
                                     const std::atomic<bool>& stop_flag,
                                     std::atomic<uint64_t>& thread_swaps,
                                     GlobalBestTracker& tracker);

SwapperResult swapper_dp_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                     uint64_t batch_size,
                                     const std::atomic<bool>& stop_flag,
                                     std::atomic<uint64_t>& thread_swaps,
                                     std::atomic<uint64_t>& global_best_gc);

// Dedicated timed attempt workers: each runs 1 independent climb for duration_seconds
SwapperResult swapper_dfs_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                       double duration_seconds,
                                       uint64_t batch_size,
                                       std::atomic<uint64_t>& total_swaps,
                                       GlobalBestTracker& tracker);

SwapperResult swapper_dfs_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                       double duration_seconds,
                                       uint64_t batch_size,
                                       std::atomic<uint64_t>& total_swaps,
                                       std::atomic<uint64_t>& global_best_gc);

SwapperResult swapper_dp_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      double duration_seconds,
                                      uint64_t batch_size,
                                      std::atomic<uint64_t>& total_swaps,
                                      GlobalBestTracker& tracker);

SwapperResult swapper_dp_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      double duration_seconds,
                                      uint64_t batch_size,
                                      std::atomic<uint64_t>& total_swaps,
                                      std::atomic<uint64_t>& global_best_gc);

#endif // SWAPPER_H
