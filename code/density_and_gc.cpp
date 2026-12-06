#include <vector>
#include <cstdint>
#include <iostream>
#include <chrono>
#include <bitset>
#include <string>
#include <random>
#include <numeric>
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include "tools.h"
#include "density_and_gc.h"
#include "canonical.h"

#include <thread>
#include <atomic>

using namespace boost::multiprecision;

// ============================================================================
// Binary Expected Density - DFS
// ============================================================================

static uint64_t gc_dfs_pref_is_not_min_cancellable(uint32_t w, uint64_t n_kmers_mask, const std::vector<uint64_t>& order,
                                                   uint64_t kmer, uint64_t minorder, uint32_t lev, const std::atomic<bool>& stop_flag) {
    if ((lev & 7) == 0 && stop_flag.load(std::memory_order_relaxed)) {
        return 0;
    }
    if (lev == w) {
        return order[kmer] < minorder;
    }
    else {
        uint64_t nextkm = (kmer << 1) & n_kmers_mask;
        if (order[kmer] >= minorder) {
            return gc_dfs_pref_is_not_min_cancellable(w, n_kmers_mask, order, nextkm, minorder, lev + 1, stop_flag) +
                gc_dfs_pref_is_not_min_cancellable(w, n_kmers_mask, order, nextkm + 1, minorder, lev + 1, stop_flag);
        }
        else {
            return gc_dfs_pref_is_not_min_cancellable(w, n_kmers_mask, order, nextkm, order[kmer], lev + 1, stop_flag) +
                gc_dfs_pref_is_not_min_cancellable(w, n_kmers_mask, order, nextkm + 1, order[kmer], lev + 1, stop_flag);
        }
    }
}

static uint64_t gc_dfs_prev_could_be_min_cancellable(uint32_t w, uint64_t n_kmers_mask, const std::vector<uint64_t>& order,
                                                    uint64_t kmer, uint64_t minorder, uint32_t lev, const std::atomic<bool>& stop_flag) {
    if ((lev & 7) == 0 && stop_flag.load(std::memory_order_relaxed)) {
        return 0;
    }
    if (lev == w) {
        return 1;
    }
    else {
        uint64_t nextkm = (kmer << 1) & n_kmers_mask;
        if (order[kmer] >= minorder) {
            return gc_dfs_prev_could_be_min_cancellable(w, n_kmers_mask, order, nextkm, minorder, lev + 1, stop_flag) +
                gc_dfs_prev_could_be_min_cancellable(w, n_kmers_mask, order, nextkm + 1, minorder, lev + 1, stop_flag);
        }
        else {
            return gc_dfs_pref_is_not_min_cancellable(w, n_kmers_mask, order, nextkm, order[kmer], lev + 1, stop_flag) +
                gc_dfs_pref_is_not_min_cancellable(w, n_kmers_mask, order, nextkm + 1, order[kmer], lev + 1, stop_flag);
        }
    }
}

static uint64_t prob_gc_dfs_cancellable(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>& stop_flag) {
    uint64_t total = 0;
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;

    for (uint64_t pref = 0; pref < n_kmers; ++pref) {
        if (stop_flag.load(std::memory_order_relaxed)) {
            return 0;
        }
        uint64_t nextkmer = (pref << 1) & n_kmers_mask;
        total += gc_dfs_prev_could_be_min_cancellable(w, n_kmers_mask, order, nextkmer, order[pref], 1, stop_flag) +
                 gc_dfs_prev_could_be_min_cancellable(w, n_kmers_mask, order, nextkmer + 1, order[pref], 1, stop_flag);
    }

    return total;
}

template <typename IntType>
static IntType dp_gc_compute(uint32_t target_w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>& stop_flag,
                             double max_time_seconds = 0.0, bool* timed_out = nullptr);

uint64_t prob_gc(uint32_t w, uint32_t k, const std::vector<uint64_t>& order) {
    if (w + k > 62) {
        std::atomic<bool> dummy{false};
        auto big = dp_gc_compute<boost::multiprecision::cpp_int>(w, k, order, dummy);
        return static_cast<uint64_t>(big);
    }
    uint64_t total = 0;
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;

    for (uint64_t pref = 0; pref < n_kmers; ++pref) {
        uint64_t nextkmer = (pref << 1) & n_kmers_mask;
        total += gc_dfs(w, k, order, nextkmer, order[pref], 1) +
            gc_dfs(w, k, order, nextkmer + 1, order[pref], 1);
    }

    return total;
}

boost::multiprecision::cpp_int compute_gc_count(uint32_t w, uint32_t k, const std::vector<uint64_t>& order) {
    if (w + k > 62) {
        std::atomic<bool> dummy{false};
        return dp_gc_compute<boost::multiprecision::cpp_int>(w, k, order, dummy);
    } else {
        auto race = prob_gc_race(w, k, order);
        return race.gc_count;
    }
}

uint64_t gc_dfs(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;
    return gc_dfs_prev_could_be_min(w, n_kmers_mask, order, kmer, minorder, lev);
}

uint64_t gc_dfs_prev_could_be_min(uint32_t w, uint64_t n_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev) {
    if (lev == w) {
        return 1;
    }
    else {
        uint64_t nextkm = (kmer << 1) & n_kmers_mask;
        if (order[kmer] >= minorder) {
            return gc_dfs_prev_could_be_min(w, n_kmers_mask, order, nextkm, minorder, lev + 1) +
                gc_dfs_prev_could_be_min(w, n_kmers_mask, order, nextkm + 1, minorder, lev + 1);
        }
        else {
            return gc_dfs_pref_is_not_min(w, n_kmers_mask, order, nextkm, order[kmer], lev + 1) +
                gc_dfs_pref_is_not_min(w, n_kmers_mask, order, nextkm + 1, order[kmer], lev + 1);
        }
    }
}

uint64_t gc_dfs_pref_is_not_min(uint32_t w, uint64_t n_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev) {
    if (lev == w) {
        return order[kmer] < minorder;
    }
    else {
        uint64_t nextkm = (kmer << 1) & n_kmers_mask;
        if (order[kmer] >= minorder) {
            return gc_dfs_pref_is_not_min(w, n_kmers_mask, order, nextkm, minorder, lev + 1) +
                gc_dfs_pref_is_not_min(w, n_kmers_mask, order, nextkm + 1, minorder, lev + 1);
        }
        else {
            return gc_dfs_pref_is_not_min(w, n_kmers_mask, order, nextkm, order[kmer], lev + 1) +
                gc_dfs_pref_is_not_min(w, n_kmers_mask, order, nextkm + 1, order[kmer], lev + 1);
        }
    }
}

double density_expected_binary(uint32_t w, uint32_t k, const std::vector<uint64_t>& order) {
    uint64_t total = prob_gc(w, k, order);
    return calc_density(total, k, w);
}

// ============================================================================
// Binary Expected Density - Wide Range Dynamic Programming (w = 1..maxw)
// ============================================================================

std::unordered_map<uint32_t, boost::multiprecision::cpp_int> wide_gc(uint32_t maxw, uint32_t k, const std::vector<uint64_t>& order, bool verbose, double max_time_seconds, bool* timed_out) {
    uint64_t n_kmers = 1ULL << k;
    std::unordered_map<uint32_t, boost::multiprecision::cpp_int> answers_per_w;

    uint64_t size = n_kmers - std::count(order.begin(), order.end(), n_kmers);
    std::vector<uint64_t> adjusted_order(order.size());
    std::transform(order.begin(), order.end(), adjusted_order.begin(), [size](uint64_t i) { return i < size ? i : size; });

    std::vector<std::vector<boost::multiprecision::cpp_int>> prefix_gc_count_0(n_kmers, std::vector<boost::multiprecision::cpp_int>(size + 1, 0));
    std::vector<std::vector<boost::multiprecision::cpp_int>> not_gc_count_0(n_kmers, std::vector<boost::multiprecision::cpp_int>(size + 1, 0));
    std::vector<boost::multiprecision::cpp_int> suffix_gc_count_0(n_kmers, 0);

    for (uint64_t suffix = 0; suffix < n_kmers; ++suffix) {
        prefix_gc_count_0[suffix][adjusted_order[suffix]] = 1;
    }

    std::vector<std::vector<boost::multiprecision::cpp_int>> prefix_gc_count_1(n_kmers, std::vector<boost::multiprecision::cpp_int>(size + 1, 0));
    std::vector<std::vector<boost::multiprecision::cpp_int>> not_gc_count_1(n_kmers, std::vector<boost::multiprecision::cpp_int>(size + 1, 0));
    std::vector<boost::multiprecision::cpp_int> suffix_gc_count_1 = suffix_gc_count_0;

    auto t_start = std::chrono::high_resolution_clock::now();

    for (uint32_t w = 0; w < maxw; ++w) {
        if (max_time_seconds > 0.0 && (w & 7) == 0) {
            auto t_cur = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(t_cur - t_start).count() > max_time_seconds) {
                if (timed_out) *timed_out = true;
                break;
            }
        }
        if (verbose) {
            std::cout << "Calculating for W = " << w + 1 << std::endl;
        }
        for (uint64_t suffix = 0; suffix < n_kmers; ++suffix) {
            suffix_gc_count_1[suffix] = 0;

            uint64_t suff1 = suffix >> 1;
            uint64_t suff2 = suff1 + (1ULL << (k - 1));

            for (uint64_t min_order_in_window = 0; min_order_in_window <= adjusted_order[suffix]; ++min_order_in_window) {
                prefix_gc_count_1[suffix][min_order_in_window] = prefix_gc_count_0[suff1][min_order_in_window] + prefix_gc_count_0[suff2][min_order_in_window];
                not_gc_count_1[suffix][min_order_in_window] = not_gc_count_0[suff1][min_order_in_window] + not_gc_count_0[suff2][min_order_in_window];
            }

            for (uint64_t min_order_in_window = adjusted_order[suffix] + 1; min_order_in_window <= size; ++min_order_in_window) {
                suffix_gc_count_1[suffix] += prefix_gc_count_0[suff1][min_order_in_window] + not_gc_count_0[suff1][min_order_in_window] +
                    prefix_gc_count_0[suff2][min_order_in_window] + not_gc_count_0[suff2][min_order_in_window];
                prefix_gc_count_1[suffix][min_order_in_window] = 0;
                not_gc_count_1[suffix][min_order_in_window] = 0;
            }

            if (adjusted_order[suffix] < adjusted_order[suff1]) {
                suffix_gc_count_1[suffix] += suffix_gc_count_0[suff1];
            }
            else {
                not_gc_count_1[suffix][adjusted_order[suff1]] += suffix_gc_count_0[suff1];
            }

            if (adjusted_order[suffix] < adjusted_order[suff2]) {
                suffix_gc_count_1[suffix] += suffix_gc_count_0[suff2];
            }
            else {
                not_gc_count_1[suffix][adjusted_order[suff2]] += suffix_gc_count_0[suff2];
            }
        }

        boost::multiprecision::cpp_int ans = std::accumulate(suffix_gc_count_1.begin(), suffix_gc_count_1.end(), boost::multiprecision::cpp_int(0)) +
            std::accumulate(prefix_gc_count_1.begin(), prefix_gc_count_1.end(), boost::multiprecision::cpp_int(0),
                [](boost::multiprecision::cpp_int sum, const std::vector<boost::multiprecision::cpp_int>& vec) { return sum + std::accumulate(vec.begin(), vec.end(), boost::multiprecision::cpp_int(0)); });

        answers_per_w[w + 1] = ans;

        std::swap(prefix_gc_count_0, prefix_gc_count_1);
        std::swap(suffix_gc_count_0, suffix_gc_count_1);
        std::swap(not_gc_count_0, not_gc_count_1);
    }

    return answers_per_w;
}

std::unordered_map<uint32_t, double> density_expected_binary_wide(uint32_t maxw, uint32_t k, const std::vector<uint64_t>& order, bool verbose) {
    std::unordered_map<uint32_t, boost::multiprecision::cpp_int> answers_per_w = wide_gc(maxw, k, order, verbose);
    std::unordered_map<uint32_t, double> densities_per_w;

    for (auto const& x : answers_per_w) {
        double density = calc_density(x.second, k, x.first);
        densities_per_w[x.first] = density;
    }

    return densities_per_w;
}

// ============================================================================
// Single Target W DP & Parallel Race (DFS vs DP)
// ============================================================================

template <typename IntType>
static IntType dp_gc_compute(uint32_t target_w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>& stop_flag,
                             double max_time_seconds, bool* timed_out) {
    if (target_w == 0) return 0;
    uint64_t n_kmers = 1ULL << k;

    uint64_t size = n_kmers - std::count(order.begin(), order.end(), n_kmers);
    std::vector<uint64_t> adjusted_order(order.size());
    std::transform(order.begin(), order.end(), adjusted_order.begin(), [size](uint64_t i) { return i < size ? i : size; });

    std::vector<std::vector<IntType>> prefix_gc_count_0(n_kmers, std::vector<IntType>(size + 1, 0));
    std::vector<std::vector<IntType>> not_gc_count_0(n_kmers, std::vector<IntType>(size + 1, 0));
    std::vector<IntType> suffix_gc_count_0(n_kmers, 0);

    for (uint64_t suffix = 0; suffix < n_kmers; ++suffix) {
        prefix_gc_count_0[suffix][adjusted_order[suffix]] = 1;
    }

    std::vector<std::vector<IntType>> prefix_gc_count_1(n_kmers, std::vector<IntType>(size + 1, 0));
    std::vector<std::vector<IntType>> not_gc_count_1(n_kmers, std::vector<IntType>(size + 1, 0));
    std::vector<IntType> suffix_gc_count_1 = suffix_gc_count_0;

    auto t_start = std::chrono::high_resolution_clock::now();

    for (uint32_t w = 0; w < target_w; ++w) {
        if (stop_flag.load(std::memory_order_relaxed)) {
            return 0;
        }

        if (max_time_seconds > 0.0 && (w & 7) == 0) {
            auto t_cur = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(t_cur - t_start).count() > max_time_seconds) {
                if (timed_out) *timed_out = true;
                return 0;
            }
        }

        for (uint64_t suffix = 0; suffix < n_kmers; ++suffix) {
            suffix_gc_count_1[suffix] = 0;

            uint64_t suff1 = suffix >> 1;
            uint64_t suff2 = suff1 + (1ULL << (k - 1));

            for (uint64_t min_order_in_window = 0; min_order_in_window <= adjusted_order[suffix]; ++min_order_in_window) {
                prefix_gc_count_1[suffix][min_order_in_window] = prefix_gc_count_0[suff1][min_order_in_window] + prefix_gc_count_0[suff2][min_order_in_window];
                not_gc_count_1[suffix][min_order_in_window] = not_gc_count_0[suff1][min_order_in_window] + not_gc_count_0[suff2][min_order_in_window];
            }

            for (uint64_t min_order_in_window = adjusted_order[suffix] + 1; min_order_in_window <= size; ++min_order_in_window) {
                suffix_gc_count_1[suffix] += prefix_gc_count_0[suff1][min_order_in_window] + not_gc_count_0[suff1][min_order_in_window] +
                    prefix_gc_count_0[suff2][min_order_in_window] + not_gc_count_0[suff2][min_order_in_window];
                prefix_gc_count_1[suffix][min_order_in_window] = 0;
                not_gc_count_1[suffix][min_order_in_window] = 0;
            }

            if (adjusted_order[suffix] < adjusted_order[suff1]) {
                suffix_gc_count_1[suffix] += suffix_gc_count_0[suff1];
            }
            else {
                not_gc_count_1[suffix][adjusted_order[suff1]] += suffix_gc_count_0[suff1];
            }

            if (adjusted_order[suffix] < adjusted_order[suff2]) {
                suffix_gc_count_1[suffix] += suffix_gc_count_0[suff2];
            }
            else {
                not_gc_count_1[suffix][adjusted_order[suff2]] += suffix_gc_count_0[suff2];
            }
        }

        if (w == target_w - 1) {
            IntType ans = std::accumulate(suffix_gc_count_1.begin(), suffix_gc_count_1.end(), IntType(0)) +
                std::accumulate(prefix_gc_count_1.begin(), prefix_gc_count_1.end(), IntType(0),
                    [](IntType sum, const std::vector<IntType>& vec) { return sum + std::accumulate(vec.begin(), vec.end(), IntType(0)); });
            return ans;
        }

        std::swap(prefix_gc_count_0, prefix_gc_count_1);
        std::swap(suffix_gc_count_0, suffix_gc_count_1);
        std::swap(not_gc_count_0, not_gc_count_1);
    }

    return 0;
}

boost::multiprecision::cpp_int prob_gc_dp(uint32_t target_w, uint32_t k, const std::vector<uint64_t>& order, double max_time_seconds, bool* timed_out) {
    std::atomic<bool> dummy{false};
    if (k > 13) return 0;
    try {
        if (target_w + k <= 62) {
            return dp_gc_compute<uint64_t>(target_w, k, order, dummy, max_time_seconds, timed_out);
        } else {
            return dp_gc_compute<boost::multiprecision::cpp_int>(target_w, k, order, dummy, max_time_seconds, timed_out);
        }
    }
    catch (const std::bad_alloc&) {
        return 0;
    }
}

DensityRaceResult prob_gc_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double max_time_seconds, const std::atomic<bool>* external_cancel) {
    DensityRaceResult result;
    if (w == 0 || order.empty()) {
        result.winner = "none";
        return result;
    }

    if (w + k > 62) {
        // DFS tree depth is w, which requires 2^w work and overflows 64-bit integer.
        // As requested: Only use wide_gc (DP with cpp_int) when w + k > 62, with max calculation time.
        bool timed_out = false;
        auto t_start = std::chrono::high_resolution_clock::now();
        std::atomic<bool> dummy{false};
        const std::atomic<bool>& cancel_ref = external_cancel ? *external_cancel : dummy;
        auto big_val = dp_gc_compute<boost::multiprecision::cpp_int>(w, k, order, cancel_ref, max_time_seconds, &timed_out);
        auto t_now = std::chrono::high_resolution_clock::now();
        result.elapsed_seconds = std::chrono::duration<double>(t_now - t_start).count();
        if (timed_out || (external_cancel && external_cancel->load(std::memory_order_relaxed))) {
            result.winner = "Timeout";
            result.timed_out = true;
            result.gc_count = 0;
        } else {
            result.winner = "DP (wide_gc)";
            result.gc_count = big_val;
        }
        return result;
    }

    std::atomic<bool> stop_flag{false};
    std::atomic<bool> winner_claimed{false};
    auto t_start = std::chrono::high_resolution_clock::now();

    std::thread dfs_thread([&]() {
        uint64_t val = prob_gc_dfs_cancellable(w, k, order, stop_flag);
        if (!stop_flag.load(std::memory_order_relaxed) && val > 0) {
            bool expected = false;
            if (winner_claimed.compare_exchange_strong(expected, true)) {
                stop_flag.store(true, std::memory_order_relaxed);
                auto t_now = std::chrono::high_resolution_clock::now();
                result.gc_count = val;
                result.winner = "DFS";
                result.elapsed_seconds = std::chrono::duration<double>(t_now - t_start).count();
            }
        }
    });

    std::thread dp_thread([&]() {
        uint64_t val = 0;
        try {
            if (k <= 13) {
                val = dp_gc_compute<uint64_t>(w, k, order, stop_flag);
            }
        }
        catch (const std::bad_alloc&) {
            val = 0;
        }

        if (!stop_flag.load(std::memory_order_relaxed) && val > 0) {
            bool expected = false;
            if (winner_claimed.compare_exchange_strong(expected, true)) {
                stop_flag.store(true, std::memory_order_relaxed);
                auto t_now = std::chrono::high_resolution_clock::now();
                result.gc_count = val;
                result.winner = "DP";
                result.elapsed_seconds = std::chrono::duration<double>(t_now - t_start).count();
            }
        }
    });

    while (!winner_claimed.load(std::memory_order_acquire)) {
        if (external_cancel && external_cancel->load(std::memory_order_relaxed)) {
            stop_flag.store(true, std::memory_order_relaxed);
            result.timed_out = true;
            result.winner = "Timeout";
            break;
        }
        if (max_time_seconds > 0.0) {
            auto now = std::chrono::high_resolution_clock::now();
            double el = std::chrono::duration<double>(now - t_start).count();
            if (el >= max_time_seconds) {
                stop_flag.store(true, std::memory_order_relaxed);
                result.timed_out = true;
                result.winner = "Timeout";
                break;
            }
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    stop_flag.store(true, std::memory_order_relaxed);
    dfs_thread.join();
    dp_thread.join();

    if (result.winner.empty() && !result.timed_out) {
        result.winner = "DFS";
        result.gc_count = prob_gc(w, k, order);
        auto t_now = std::chrono::high_resolution_clock::now();
        result.elapsed_seconds = std::chrono::duration<double>(t_now - t_start).count();
    }

    return result;
}

// ============================================================================
// Extended K-mer Order Density
// ============================================================================

uint64_t get_extended_order(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint32_t extended_k, uint64_t extended_kmer) {
    uint64_t first_k_bits = extended_kmer & ((1ULL << k) - 1);
    uint64_t last_bits = extended_kmer >> k;
    uint64_t order_of_first_k_bits = order[first_k_bits];
    uint64_t order_of_first_k_bits_shifted = order_of_first_k_bits << k;
    uint64_t new_order = order_of_first_k_bits_shifted + last_bits;
    return new_order;
}

uint64_t prob_gc_extend_k(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint32_t extended_k) {
    uint64_t total = 0;
    uint64_t n_extended_kmers = 1ULL << extended_k;
    uint64_t n_extended_kmers_mask = n_extended_kmers - 1;

    for (uint64_t pref = 0; pref < n_extended_kmers; ++pref) {
        uint64_t nextkmer = (pref << 1) & n_extended_kmers_mask;
        uint64_t order_pref = get_extended_order(w, k, order, extended_k, pref);
        total += gc_dfs_extend_k(w, k, order, nextkmer, order_pref, 1, extended_k) +
            gc_dfs_extend_k(w, k, order, nextkmer + 1, order_pref, 1, extended_k);
    }

    return total;
}

uint64_t gc_dfs_extend_k(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev, uint32_t extended_k) {
    uint64_t n_extended_kmers = 1ULL << extended_k;
    uint64_t n_extended_kmers_mask = n_extended_kmers - 1;
    return gc_dfs_extend_k_prev_could_be_min(w, k, n_extended_kmers_mask, order, kmer, minorder, lev, extended_k);
}

uint64_t gc_dfs_extend_k_prev_could_be_min(uint32_t w, uint32_t k, uint64_t n_extended_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev, uint32_t extended_k) {
    if (lev == w) {
        return 1;
    }
    else {
        uint64_t order_kmer = get_extended_order(w, k, order, extended_k, kmer);
        uint64_t nextkm = (kmer << 1) & n_extended_kmers_mask;

        if (order_kmer >= minorder) {
            return gc_dfs_extend_k_prev_could_be_min(w, k, n_extended_kmers_mask, order, nextkm, minorder, lev + 1, extended_k) +
                gc_dfs_extend_k_prev_could_be_min(w, k, n_extended_kmers_mask, order, nextkm + 1, minorder, lev + 1, extended_k);
        }
        else {
            return gc_dfs_extend_k_pref_is_not_min(w, k, n_extended_kmers_mask, order, nextkm, order_kmer, lev + 1, extended_k) +
                gc_dfs_extend_k_pref_is_not_min(w, k, n_extended_kmers_mask, order, nextkm + 1, order_kmer, lev + 1, extended_k);
        }
    }
}

uint64_t gc_dfs_extend_k_pref_is_not_min(uint32_t w, uint32_t k, uint64_t n_extended_kmers_mask, const std::vector<uint64_t>& order, uint64_t kmer, uint64_t minorder, uint32_t lev, uint32_t extended_k) {
    if (lev == w) {
        uint64_t order_kmer = get_extended_order(w, k, order, extended_k, kmer);
        return order_kmer < minorder;
    }
    else {
        uint64_t order_kmer = get_extended_order(w, k, order, extended_k, kmer);
        uint64_t nextkm = (kmer << 1) & n_extended_kmers_mask;

        if (order_kmer >= minorder) {
            return gc_dfs_extend_k_pref_is_not_min(w, k, n_extended_kmers_mask, order, nextkm, minorder, lev + 1, extended_k) +
                gc_dfs_extend_k_pref_is_not_min(w, k, n_extended_kmers_mask, order, nextkm + 1, minorder, lev + 1, extended_k);
        }
        else {
            return gc_dfs_extend_k_pref_is_not_min(w, k, n_extended_kmers_mask, order, nextkm, order_kmer, lev + 1, extended_k) +
                gc_dfs_extend_k_pref_is_not_min(w, k, n_extended_kmers_mask, order, nextkm + 1, order_kmer, lev + 1, extended_k);
        }
    }
}

double density_expected_binary_extend_k(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint32_t extended_k) {
    uint64_t total = prob_gc_extend_k(w, k, order, extended_k);
    return calc_density(total, extended_k, w);
}

// ============================================================================
// LFSR Streaming Minimizer Simulation & Parallel Race
// ============================================================================

struct DequeNode {
    uint64_t rank;
    uint64_t pos;
};

LFSRDensityResult simulate_lfsr_density(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>& stop_flag, uint64_t seed, bool canonical, std::atomic<uint64_t>* progress_windows) {
    LFSRDensityResult result;
    if (w == 0 || order.empty() || k == 0) return result;

    auto t_start = std::chrono::high_resolution_clock::now();
    uint64_t lfsr_state = (seed == 0 ? 0x123456789ABCDEF1ULL : seed) & 0x7FFFFFFFFFFFFFFFULL;
    if (lfsr_state == 0) lfsr_state = 0x123456789ABCDEF1ULL;

    uint64_t mask_k = (1ULL << k) - 1;
    uint64_t kmer = 0;

    // Fill k - 1 initial bits into k-mer
    for (uint32_t i = 0; i < k - 1; ++i) {
        uint64_t bit = ((lfsr_state >> 62) ^ (lfsr_state >> 61)) & 1ULL;
        lfsr_state = ((lfsr_state << 1) & 0x7FFFFFFFFFFFFFFFULL) | bit;
        kmer = ((kmer << 1) & mask_k) | bit;
    }

    uint32_t cap = w + 8;
    std::vector<DequeNode> q(cap);
    uint32_t head = 0, tail = 0, count = 0;

    auto push_back = [&](uint64_t r, uint64_t pos) {
        while (count > 0) {
            uint32_t last = (tail + cap - 1) % cap;
            if (q[last].rank > r) {
                tail = last;
                count--;
            } else {
                break;
            }
        }
        q[tail] = { r, pos };
        tail = (tail + 1) % cap;
        count++;
    };

    auto pop_expired = [&](uint64_t min_valid_pos) {
        while (count > 0 && q[head].pos < min_valid_pos) {
            head = (head + 1) % cap;
            count--;
        }
    };

    uint64_t cur_pos = 0;
    // Prime the sliding window with first w - 1 k-mers
    for (uint32_t i = 0; i < w - 1; ++i) {
        uint64_t bit = ((lfsr_state >> 62) ^ (lfsr_state >> 61)) & 1ULL;
        lfsr_state = ((lfsr_state << 1) & 0x7FFFFFFFFFFFFFFFULL) | bit;
        kmer = ((kmer << 1) & mask_k) | bit;
        uint64_t r = order[kmer];
        push_back(r, cur_pos++);
    }

    uint64_t total_windows = 0;
    uint64_t minimizer_spots = 0;
    uint64_t prev_min_pos = UINT64_MAX;

    // Fast streaming loop - execute at least one full batch so total_windows is never 0
    do {
        // Chunk of 65536 iterations between atomic flag checks for maximum throughput
        for (uint32_t step = 0; step < 65536; ++step) {
            uint64_t bit = ((lfsr_state >> 62) ^ (lfsr_state >> 61)) & 1ULL;
            lfsr_state = ((lfsr_state << 1) & 0x7FFFFFFFFFFFFFFFULL) | bit;
            kmer = ((kmer << 1) & mask_k) | bit;
            uint64_t r = order[kmer];

            push_back(r, cur_pos);
            pop_expired(cur_pos - w + 1);

            uint64_t min_pos = q[head].pos;
            if (prev_min_pos != UINT64_MAX && min_pos != prev_min_pos) {
                minimizer_spots++;
            }
            prev_min_pos = min_pos;
            total_windows++;
            cur_pos++;
        }
        if (progress_windows) {
            progress_windows->store(total_windows, std::memory_order_relaxed);
        }
    } while (!stop_flag.load(std::memory_order_relaxed));

    auto t_end = std::chrono::high_resolution_clock::now();
    result.elapsed_seconds = std::chrono::duration<double>(t_end - t_start).count();
    result.total_windows = total_windows;
    result.minimizer_spots = minimizer_spots;
    if (total_windows > 0) {
        result.density = static_cast<double>(minimizer_spots) / total_windows;
        result.density_factor = (w + 1) * result.density;
    }
    return result;
}

FullDensityMeasurementResult measure_density_parallel_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double timeout_seconds) {
    FullDensityMeasurementResult full_res;
    if (w == 0 || order.empty() || k == 0) return full_res;

    auto rev_order = get_reversed_order(order);

    std::atomic<bool> pri_exact_done{false};
    std::atomic<bool> rev_exact_done{false};

    std::atomic<bool> cancel_exact{false};
    std::atomic<bool> pri_lfsr_stop{false};
    std::atomic<bool> rev_lfsr_stop{false};
    std::atomic<uint64_t> pri_lfsr_windows{0};
    std::atomic<uint64_t> rev_lfsr_windows{0};

    DensityRaceResult pri_race;
    DensityRaceResult rev_race;
    LFSRDensityResult pri_lfsr;
    LFSRDensityResult rev_lfsr;

    auto t_start = std::chrono::high_resolution_clock::now();

    // 1 & 2. Primary Exact Threads (DFS + DP)
    std::thread pri_exact_thread([&]() {
        pri_race = prob_gc_race(w, k, order, timeout_seconds, &cancel_exact);
        pri_exact_done.store(!pri_race.timed_out && pri_race.gc_count > 0, std::memory_order_release);
    });

    // 3 & 4. Reversed Exact Threads (DFS + DP)
    std::thread rev_exact_thread([&]() {
        rev_race = prob_gc_race(w, k, rev_order, timeout_seconds, &cancel_exact);
        rev_exact_done.store(!rev_race.timed_out && rev_race.gc_count > 0, std::memory_order_release);
    });

    // 5. Primary LFSR thread (63-bit LFSR stream)
    std::thread pri_lfsr_thread([&]() {
        pri_lfsr = simulate_lfsr_density(w, k, order, pri_lfsr_stop, 0x123456789ABCDEF1ULL, false, &pri_lfsr_windows);
    });

    // 6. Reversed LFSR thread (63-bit LFSR stream)
    std::thread rev_lfsr_thread([&]() {
        rev_lfsr = simulate_lfsr_density(w, k, rev_order, rev_lfsr_stop, 0xFEDCBA9876543210ULL, false, &rev_lfsr_windows);
    });

    // Wait loop: checks every 2ms if exact finished or timeout reached
    bool timed_out = false;
    while (true) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();

        bool both_exact_done = pri_exact_done.load(std::memory_order_acquire) &&
                               rev_exact_done.load(std::memory_order_acquire);
        if (both_exact_done) {
            break;
        }
        if (elapsed >= timeout_seconds) {
            timed_out = true;
            cancel_exact.store(true, std::memory_order_relaxed);
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }

    // If exact timed out, allow LFSR streaming to collect sufficient samples (at least ~500,000 windows)
    // so that the empirical density estimate is statistically robust and non-zero
    if (timed_out) {
        auto wait_lfsr_start = std::chrono::high_resolution_clock::now();
        while (pri_lfsr_windows.load(std::memory_order_relaxed) < 500000 ||
               rev_lfsr_windows.load(std::memory_order_relaxed) < 500000) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - wait_lfsr_start).count() > 0.5) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }

    // Stop LFSR threads and cancel any remaining exact work
    pri_lfsr_stop.store(true, std::memory_order_relaxed);
    rev_lfsr_stop.store(true, std::memory_order_relaxed);
    cancel_exact.store(true, std::memory_order_relaxed);

    pri_exact_thread.join();
    rev_exact_thread.join();
    pri_lfsr_thread.join();
    rev_lfsr_thread.join();

    bool both_exact = !timed_out && (!pri_race.timed_out && pri_race.gc_count > 0 && pri_race.elapsed_seconds <= timeout_seconds) &&
                      (!rev_race.timed_out && rev_race.gc_count > 0 && rev_race.elapsed_seconds <= timeout_seconds);

    if (both_exact) {
        full_res.exact_won = true;

        full_res.primary_is_exact = true;
        full_res.primary_winner = pri_race.winner;
        full_res.primary_gc = pri_race.gc_count;
        full_res.primary_density = calc_density(pri_race.gc_count, k, w);
        full_res.primary_factor = (w + 1) * full_res.primary_density;
        full_res.primary_time = pri_race.elapsed_seconds;

        full_res.reversed_is_exact = true;
        full_res.reversed_winner = rev_race.winner;
        full_res.reversed_gc = rev_race.gc_count;
        full_res.reversed_density = calc_density(rev_race.gc_count, k, w);
        full_res.reversed_factor = (w + 1) * full_res.reversed_density;
        full_res.reversed_time = rev_race.elapsed_seconds;
    } else {
        full_res.exact_won = false;

        // Primary
        if (!pri_race.timed_out && pri_race.gc_count > 0) {
            full_res.primary_is_exact = true;
            full_res.primary_winner = pri_race.winner;
            full_res.primary_gc = pri_race.gc_count;
            full_res.primary_density = calc_density(pri_race.gc_count, k, w);
            full_res.primary_factor = (w + 1) * full_res.primary_density;
            full_res.primary_time = pri_race.elapsed_seconds;
        } else {
            full_res.primary_is_exact = false;
            full_res.primary_winner = "LFSR Simulation (63-bit)";
            full_res.primary_gc = 0;
            full_res.primary_density = pri_lfsr.density;
            full_res.primary_factor = pri_lfsr.density_factor;
            full_res.primary_time = pri_lfsr.elapsed_seconds;
            full_res.primary_lfsr_windows = pri_lfsr.total_windows;
        }

        // Reversed
        if (!rev_race.timed_out && rev_race.gc_count > 0) {
            full_res.reversed_is_exact = true;
            full_res.reversed_winner = rev_race.winner;
            full_res.reversed_gc = rev_race.gc_count;
            full_res.reversed_density = calc_density(rev_race.gc_count, k, w);
            full_res.reversed_factor = (w + 1) * full_res.reversed_density;
            full_res.reversed_time = rev_race.elapsed_seconds;
        } else {
            full_res.reversed_is_exact = false;
            full_res.reversed_winner = "LFSR Simulation (63-bit)";
            full_res.reversed_gc = 0;
            full_res.reversed_density = rev_lfsr.density;
            full_res.reversed_factor = rev_lfsr.density_factor;
            full_res.reversed_time = rev_lfsr.elapsed_seconds;
            full_res.reversed_lfsr_windows = rev_lfsr.total_windows;
        }
    }

    full_res.dna_upper_bound = (full_res.primary_density + full_res.reversed_density) / 2.0;
    full_res.dna_factor_upper_bound = (w + 1) * full_res.dna_upper_bound;

    return full_res;
}

CanonicalMeasurementResult measure_canonical_density_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double timeout_seconds) {
    CanonicalMeasurementResult res;
    if (w == 0 || order.empty() || k == 0) return res;

    std::atomic<bool> exact_done{false};
    std::atomic<bool> exact_stop{false};
    std::atomic<bool> lfsr_stop{false};
    std::atomic<uint64_t> can_lfsr_windows{0};
    DensityRaceResult exact_race;
    LFSRDensityResult lfsr_res;

    auto t_start = std::chrono::high_resolution_clock::now();

    std::thread exact_thread([&]() {
        exact_race = prob_gc_can_race(w, k, order, timeout_seconds, &exact_stop);
        if (!exact_race.timed_out && exact_race.gc_count > 0) {
            exact_done.store(true, std::memory_order_release);
        }
    });

    std::thread lfsr_thread([&]() {
        lfsr_res = simulate_lfsr_density(w, k, order, lfsr_stop, 0x123456789ABCDEF1ULL, true, &can_lfsr_windows);
    });

    bool timed_out = false;
    while (true) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();
        if (exact_done.load(std::memory_order_acquire)) {
            break;
        }
        if (elapsed >= timeout_seconds) {
            timed_out = true;
            exact_stop.store(true, std::memory_order_relaxed);
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }

    // If exact timed out, allow LFSR streaming to collect sufficient samples (at least ~500,000 windows)
    // so that the empirical density estimate is statistically robust and non-zero
    if (timed_out) {
        auto wait_lfsr_start = std::chrono::high_resolution_clock::now();
        while (can_lfsr_windows.load(std::memory_order_relaxed) < 500000) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - wait_lfsr_start).count() > 0.5) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }

    exact_stop.store(true, std::memory_order_relaxed);
    lfsr_stop.store(true, std::memory_order_relaxed);
    exact_thread.join();
    lfsr_thread.join();

    if (!timed_out && exact_done.load(std::memory_order_acquire) && exact_race.elapsed_seconds <= timeout_seconds) {
        res.is_exact = true;
        res.winner = exact_race.winner;
        res.gc_count = exact_race.gc_count;
        res.density = calc_density(exact_race.gc_count, k, w);
        res.density_factor = (w + 1) * res.density;
        res.reversed_factor = res.density_factor;
        res.dna_upper_bound = res.density;
        res.dna_factor_upper_bound = res.density_factor;
        res.elapsed_seconds = exact_race.elapsed_seconds;
    } else {
        res.is_exact = false;
        res.winner = "LFSR Simulation (63-bit)";
        res.gc_count = 0;
        res.density = lfsr_res.density;
        res.density_factor = lfsr_res.density_factor;
        res.reversed_factor = res.density_factor;
        res.dna_upper_bound = res.density;
        res.dna_factor_upper_bound = res.density_factor;
        res.elapsed_seconds = lfsr_res.elapsed_seconds;
        res.lfsr_windows = lfsr_res.total_windows;
    }

    return res;
}

