#include <algorithm>
#include <numeric>
#include <random>
#include <iostream>
#include <chrono>
#include <vector>
#include <thread>
#include <atomic>
#include "swapper.h"
#include "functions.h"
#include "density_and_gc.h"
#include "tools.h"

// Shortest forward distance from x to v in binary de Bruijn graph
inline uint32_t min_dist_fwd(uint64_t x, uint64_t v, uint32_t k) {
    for (uint32_t d = 1; d < k; ++d) {
        uint32_t L = k - d;
        uint64_t mask = (1ULL << L) - 1;
        if ((x & mask) == (v >> d)) return d;
    }
    return k;
}

// Shortest backward distance from x to v in binary de Bruijn graph
inline uint32_t min_dist_bwd(uint64_t x, uint64_t v, uint32_t k) {
    for (uint32_t d = 1; d < k; ++d) {
        uint32_t L = k - d;
        uint64_t mask = (1ULL << L) - 1;
        if ((x >> d) == (v & mask)) return d;
    }
    return k;
}

// Pure recursive DFS cost functions with reachability pruning
uint64_t cost_prefix(uint32_t lev, uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v) {
    if (lev == w) {
        if (order[cur_kmer] < y) {
            return 0;
        }
        return (has_v ? 1 : 0);
    }

    bool next_has_v = has_v || (cur_kmer == v);

    // If has_v is false and remaining window steps < k, check if v can still be reached
    if (!next_has_v) {
        uint32_t rem = w - lev;
        if (rem < k) {
            uint32_t d = min_dist_fwd(cur_kmer, v, k);
            if (d > rem) return 0; // Prune unreachable subtree
        }
    }

    uint64_t next_kmer = (cur_kmer << 1) & ((1ULL << k) - 1);

    uint64_t result = 0;
    if (order[cur_kmer] >= y) {
        result += cost_prefix(lev + 1, w, k, order, u, v, y, next_kmer, next_has_v);
        result += cost_prefix(lev + 1, w, k, order, u, v, y, next_kmer + 1, next_has_v);
    }
    return result;
}

uint64_t cost_suffix(uint32_t lev, uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v) {
    if (lev == w) {
        if (order[cur_kmer] < y || cur_kmer == u) {
            return 0;
        }
        return ((has_v) && (cur_kmer != v)) ? 1 : 0;
    }

    bool next_has_v = has_v || (cur_kmer == v);

    // If has_v is false and remaining window steps < k, check if v can still be reached backward
    if (!next_has_v) {
        uint32_t rem = w - lev;
        if (rem < k) {
            uint32_t d = min_dist_bwd(cur_kmer, v, k);
            if (d > rem) return 0; // Prune unreachable subtree
        }
    }

    uint64_t next_kmer1 = cur_kmer >> 1;
    uint64_t next_kmer2 = next_kmer1 + (1ULL << (k - 1));

    uint64_t result = 0;
    if (lev == 0) {
        result += cost_suffix(lev + 1, w, k, order, u, v, y, next_kmer1, next_has_v);
        result += cost_suffix(lev + 1, w, k, order, u, v, y, next_kmer2, next_has_v);
    }
    else if ((order[cur_kmer] >= y) && (cur_kmer != u)) {
        result += cost_suffix(lev + 1, w, k, order, u, v, y, next_kmer1, next_has_v);
        result += cost_suffix(lev + 1, w, k, order, u, v, y, next_kmer2, next_has_v);
    }

    return result;
}

// Meet-in-the-Middle (MitM at first occurrence of v) for Prefix Exploration
uint64_t count_prefix_tails(uint32_t len, uint32_t k, const std::vector<uint64_t>& order, uint64_t cur_kmer, uint64_t y) {
    if (order[cur_kmer] < y) return 0;
    if (len == 0) return 1;
    uint64_t next_kmer = (cur_kmer << 1) & ((1ULL << k) - 1);
    return count_prefix_tails(len - 1, k, order, next_kmer, y) +
           count_prefix_tails(len - 1, k, order, next_kmer + 1, y);
}

void dfs_prefix_first_visit(uint32_t lev, uint32_t max_lev, uint32_t k, const std::vector<uint64_t>& order,
                            uint64_t cur_kmer, uint64_t v, uint64_t y, uint64_t* first_visits) {
    if (order[cur_kmer] < y) return;
    if (lev > 0 && cur_kmer == v) {
        first_visits[lev]++;
        return; // MitM: do not branch past first occurrence of v
    }
    if (lev == max_lev) return;

    uint32_t rem = max_lev - lev;
    if (rem < k) {
        uint32_t d = min_dist_fwd(cur_kmer, v, k);
        if (d > rem) return; // Prune unreachable branch
    }

    uint64_t next_kmer = (cur_kmer << 1) & ((1ULL << k) - 1);
    dfs_prefix_first_visit(lev + 1, max_lev, k, order, next_kmer, v, y, first_visits);
    dfs_prefix_first_visit(lev + 1, max_lev, k, order, next_kmer + 1, v, y, first_visits);
}

uint64_t cost_prefix_mitm(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y) {
    if (order[u] < y) return 0;
    if (w >= k && min_dist_fwd(u, v, k) > w) return 0;

    uint64_t first_visits[128] = {0};
    dfs_prefix_first_visit(0, w - 1, k, order, u, v, y, first_visits);

    uint64_t total = 0;
    uint64_t tail_cache[128];
    bool tail_computed[128] = {false};

    for (uint32_t i = 1; i < w; ++i) {
        if (first_visits[i] > 0) {
            uint32_t rem_len = w - i;
            if (!tail_computed[rem_len]) {
                tail_cache[rem_len] = count_prefix_tails(rem_len, k, order, v, y);
                tail_computed[rem_len] = true;
            }
            total += first_visits[i] * tail_cache[rem_len];
        }
    }
    return total;
}

// Meet-in-the-Middle (MitM at first occurrence of v) for Suffix Exploration
uint64_t count_suffix_tails(uint32_t len, uint32_t k, const std::vector<uint64_t>& order, uint64_t cur_kmer, uint64_t u, uint64_t v, uint64_t y) {
    if (order[cur_kmer] < y || cur_kmer == u) return 0;
    if (len == 0) return (cur_kmer != v) ? 1 : 0;
    uint64_t next_kmer1 = cur_kmer >> 1;
    uint64_t next_kmer2 = next_kmer1 + (1ULL << (k - 1));
    return count_suffix_tails(len - 1, k, order, next_kmer1, u, v, y) +
           count_suffix_tails(len - 1, k, order, next_kmer2, u, v, y);
}

void dfs_suffix_first_visit(uint32_t lev, uint32_t max_lev, uint32_t k, const std::vector<uint64_t>& order,
                            uint64_t cur_kmer, uint64_t u, uint64_t v, uint64_t y, uint64_t* first_visits) {
    if (lev > 0) {
        if (order[cur_kmer] < y || cur_kmer == u) return;
        if (cur_kmer == v) {
            first_visits[lev]++;
            return; // MitM: do not branch past first occurrence of v
        }
    }
    if (lev == max_lev) return;

    uint32_t rem = max_lev - lev;
    if (rem < k) {
        uint32_t d = min_dist_bwd(cur_kmer, v, k);
        if (d > rem) return; // Prune unreachable branch
    }

    uint64_t next_kmer1 = cur_kmer >> 1;
    uint64_t next_kmer2 = next_kmer1 + (1ULL << (k - 1));
    dfs_suffix_first_visit(lev + 1, max_lev, k, order, next_kmer1, u, v, y, first_visits);
    dfs_suffix_first_visit(lev + 1, max_lev, k, order, next_kmer2, u, v, y, first_visits);
}

uint64_t cost_suffix_mitm(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y) {
    if (w >= k && min_dist_bwd(u, v, k) > w) return 0;

    uint64_t first_visits[128] = {0};
    dfs_suffix_first_visit(0, w - 1, k, order, u, u, v, y, first_visits);

    uint64_t total = 0;
    uint64_t tail_cache[128];
    bool tail_computed[128] = {false};

    for (uint32_t i = 1; i < w; ++i) {
        if (first_visits[i] > 0) {
            uint32_t rem_len = w - i;
            if (!tail_computed[rem_len]) {
                tail_cache[rem_len] = count_suffix_tails(rem_len, k, order, v, u, v, y);
                tail_computed[rem_len] = true;
            }
            total += first_visits[i] * tail_cache[rem_len];
        }
    }
    return total;
}

uint64_t cost_recursive(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y) {
    if (w <= 1) {
        uint64_t p = cost_prefix(0, w, k, order, u, v, y, u, false);
        uint64_t s = cost_suffix(0, w, k, order, u, v, y, u, false);
        return p + s;
    }
    return cost_prefix_mitm(w, k, order, u, v, y) + cost_suffix_mitm(w, k, order, u, v, y);
}

template <typename IntType>
IntType dp_gc_count(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1,
                    std::vector<IntType>& old_vec, std::vector<IntType>& new_vec) {
    uint64_t max_rank = 1ULL << k;
    std::fill(old_vec.begin(), old_vec.end(), IntType(0));
    std::fill(new_vec.begin(), new_vec.end(), IntType(0));

    // prefix GC count
    old_vec[table_0[rank]] = 1;
    old_vec[table_1[rank]] = 1;

    for (uint64_t iteration = 1; iteration < w; iteration++) {
        for (uint64_t following_rank = rank; following_rank < max_rank; following_rank++) {
            IntType val = old_vec[following_rank];
            if (val > 0) {
                new_vec[table_0[following_rank]] += val;
                new_vec[table_1[following_rank]] += val;
                old_vec[following_rank] = 0;
            }
        }
        std::swap(old_vec, new_vec);
    }
    IntType prefix_gc = 0;
    for (uint64_t r = rank; r < max_rank; ++r) {
        prefix_gc += old_vec[r];
    }

    // suffix GC count
    std::fill(old_vec.begin(), old_vec.begin() + rank + 1, IntType(0));
    std::fill(new_vec.begin(), new_vec.end(), IntType(0));
    std::fill(old_vec.begin() + rank + 1, old_vec.end(), IntType(1));

    for (uint64_t iteration = 0; iteration < w; iteration++) {
        for (uint64_t following_rank = rank + 1; following_rank < max_rank; following_rank++) {
            IntType val = old_vec[following_rank];
            if (val > 0) {
                new_vec[table_0[following_rank]] += val;
                new_vec[table_1[following_rank]] += val;
                old_vec[following_rank] = 0;
            }
        }
        old_vec[rank] = 0;
        std::swap(old_vec, new_vec);
    }
    IntType suffix_gc = old_vec[rank];

    return prefix_gc + suffix_gc;
}

template <typename IntType>
IntType dp_gc_count(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1) {
    uint64_t max_rank = 1ULL << k;
    std::vector<IntType> old_vec(max_rank, 0);
    std::vector<IntType> new_vec(max_rank, 0);
    return dp_gc_count<IntType>(w, k, rank, order, table_0, table_1, old_vec, new_vec);
}

template uint64_t dp_gc_count<uint64_t>(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1, std::vector<uint64_t>& old_vec, std::vector<uint64_t>& new_vec);
template boost::multiprecision::cpp_int dp_gc_count<boost::multiprecision::cpp_int>(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1, std::vector<boost::multiprecision::cpp_int>& old_vec, std::vector<boost::multiprecision::cpp_int>& new_vec);
template uint64_t dp_gc_count<uint64_t>(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1);
template boost::multiprecision::cpp_int dp_gc_count<boost::multiprecision::cpp_int>(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1);

// =========================================================================
// Dedicated 1-Second Calibration Functions (Only place where time is checked)
// =========================================================================

SwapperResult benchmark_swap_dfs_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t size = (1ULL << k) - std::count(initial_order.begin(), initial_order.end(), 1ULL << k);
    uint64_t GCcount = static_cast<uint64_t>(compute_gc_count(w, k, initial_order));
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        perm[i] = std::distance(initial_order.begin(), std::find(initial_order.begin(), initial_order.end(), i));
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    std::vector<uint64_t> o1 = initial_order;
    std::vector<uint64_t> best_order = o1;
    uint64_t best_GCcount = GCcount;

    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    uint64_t n_swaps = 0;
    auto t_swap_start = std::chrono::high_resolution_clock::now();

    while (true) {
        if (tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_swap_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t y = dis(gen);
        int64_t gap = cost_recursive(w, k, o1, perm[y + 1], perm[y], y) - cost_recursive(w, k, o1, perm[y], perm[y + 1], y);

        if (gap < 0) {
            GCcount += gap;
            std::swap(o1[perm[y]], o1[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            best_order = o1;
            best_GCcount = GCcount;
            n_swaps++;
        }
        else if (gap == 0 && (tries & 1)) {
            std::swap(o1[perm[y]], o1[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        }
        tries++;
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = best_GCcount;
    res.tries = tries;
    res.accepted_swaps = n_swaps;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_dfs";
    return res;
}

template <typename IntType>
static SwapperResult benchmark_swap_dp_impl(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    std::vector<uint64_t> order = initial_order;
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t n_kmers = (1ULL << k);
    uint64_t kmer_mask = (1ULL << k) - 1;
    uint64_t left_bit = 1ULL << (k - 1);

    uint64_t temp_rank = size;
    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (order[kmer] == n_kmers) {
            order[kmer] = temp_rank++;
        }
    }

    std::vector<uint64_t> perm(n_kmers);
    for (uint64_t i = 0; i < n_kmers; i++) {
        auto it = std::find(order.begin(), order.end(), i);
        perm[i] = (it == order.end()) ? n_kmers : static_cast<uint64_t>(it - order.begin());
    }

    std::vector<uint64_t> table_0(n_kmers, 0);
    std::vector<uint64_t> table_1(n_kmers, 0);
    for (uint64_t rank = 0; rank < n_kmers; rank++) {
        uint64_t next_kmer = (perm[rank] << 1) & kmer_mask;
        table_0[rank] = order[next_kmer];
        table_1[rank] = order[next_kmer + 1];
    }

    std::vector<IntType> th_old(n_kmers, 0), th_new(n_kmers, 0);
    IntType gc_count = 0;
    for (uint64_t i = 0; i < size; i++) {
        gc_count += dp_gc_count<IntType>(w, k, i, order, table_0, table_1, th_old, th_new);
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::vector<uint64_t> best_order = order;
    IntType best_gc_count = gc_count;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_swap_start = std::chrono::high_resolution_clock::now();

    while (true) {
        if (tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_swap_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t y = dis(gen);
        IntType charged_before_swap = dp_gc_count<IntType>(w, k, y, order, table_0, table_1, th_old, th_new) + dp_gc_count<IntType>(w, k, y + 1, order, table_0, table_1, th_old, th_new);

        uint64_t a = perm[y];
        uint64_t b = perm[y + 1];
        uint64_t c = (a >> 1);
        uint64_t d = (b >> 1);

        if (a & 1) {
            table_1[order[c]] = y + 1;
            table_1[order[c + left_bit]] = y + 1;
        } else {
            table_0[order[c]] = y + 1;
            table_0[order[c + left_bit]] = y + 1;
        }
        if (b & 1) {
            table_1[order[d]] = y;
            table_1[order[d + left_bit]] = y;
        } else {
            table_0[order[d]] = y;
            table_0[order[d + left_bit]] = y;
        }

        std::swap(table_0[y], table_0[y + 1]);
        std::swap(table_1[y], table_1[y + 1]);

        IntType charged_after_swap = dp_gc_count<IntType>(w, k, y, order, table_0, table_1, th_old, th_new) + dp_gc_count<IntType>(w, k, y + 1, order, table_0, table_1, th_old, th_new);

        if (charged_before_swap > charged_after_swap) {
            gc_count -= (charged_before_swap - charged_after_swap);
            std::swap(order[perm[y]], order[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            best_order = order;
            best_gc_count = gc_count;
            n_swaps++;
        }
        else if ((charged_before_swap == charged_after_swap && (tries & 1))) {
            std::swap(order[perm[y]], order[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        }
        else {
            std::swap(table_0[y], table_0[y + 1]);
            std::swap(table_1[y], table_1[y + 1]);

            if (a & 1) {
                table_1[order[c]] = y;
                table_1[order[c + left_bit]] = y;
            } else {
                table_0[order[c]] = y;
                table_0[order[c + left_bit]] = y;
            }

            if (b & 1) {
                table_1[order[d]] = y + 1;
                table_1[order[d + left_bit]] = y + 1;
            } else {
                table_0[order[d]] = y + 1;
                table_0[order[d + left_bit]] = y + 1;
            }
        }
        tries++;
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (best_order[kmer] >= size) {
            best_order[kmer] = 1ULL << k;
        }
    }

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = best_gc_count;
    res.tries = tries;
    res.accepted_swaps = n_swaps;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_dp";
    return res;
}

SwapperResult benchmark_swap_dp_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order) {
    if (w + k > 62) {
        return benchmark_swap_dp_impl<boost::multiprecision::cpp_int>(w, k, initial_order);
    } else {
        return benchmark_swap_dp_impl<uint64_t>(w, k, initial_order);
    }
}

// =========================================================================
// Production Swapper Worker Implementations (Batch Loop, Zero Overhead)
// =========================================================================

SwapperResult swapper_dfs_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      uint64_t batch_size,
                                      const std::atomic<bool>& stop_flag,
                                      std::atomic<uint64_t>& thread_swaps,
                                      GlobalBestTracker& tracker) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t GCcount = static_cast<uint64_t>(compute_gc_count(w, k, order));
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        perm[i] = std::distance(order.begin(), std::find(order.begin(), order.end(), i));
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    std::vector<uint64_t> o1 = order;
    std::vector<uint64_t> best_order = o1;
    uint64_t best_GCcount = GCcount;

    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    uint64_t n_swaps = 0;
    auto t_swap_start = std::chrono::high_resolution_clock::now();

    while (!stop_flag.load(std::memory_order_relaxed)) {
        for (uint64_t step = 0; step < batch_size; ++step) {
            uint64_t y = dis(gen);
            int64_t gap = cost_recursive(w, k, o1, perm[y + 1], perm[y], y) - cost_recursive(w, k, o1, perm[y], perm[y + 1], y);

            if (gap < 0) {
                GCcount += gap;
                std::swap(o1[perm[y]], o1[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
                if (GCcount < best_GCcount) {
                    best_GCcount = GCcount;
                    best_order = o1;
                    tracker.update(GCcount);
                }
            }
            else if (gap == 0 && (tries & 1)) {
                std::swap(o1[perm[y]], o1[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
            }
            tries++;
        }
        thread_swaps.store(n_swaps, std::memory_order_relaxed);
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = best_GCcount;
    res.tries = tries;
    res.accepted_swaps = n_swaps;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_dfs";
    return res;
}

SwapperResult swapper_dfs_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      uint64_t batch_size,
                                      const std::atomic<bool>& stop_flag,
                                      std::atomic<uint64_t>& thread_swaps,
                                      std::atomic<uint64_t>& global_best_gc) {
    GlobalBestTracker tracker;
    tracker.best_u64.store(global_best_gc.load(std::memory_order_relaxed), std::memory_order_relaxed);
    tracker.is_large = false;
    auto res = swapper_dfs_batch_worker(w, k, order, batch_size, stop_flag, thread_swaps, tracker);
    uint64_t cur = global_best_gc.load(std::memory_order_relaxed);
    uint64_t best = static_cast<uint64_t>(tracker.best_u64.load(std::memory_order_relaxed));
    while (best < cur && !global_best_gc.compare_exchange_weak(cur, best, std::memory_order_relaxed)) {}
    return res;
}

template <typename IntType>
static SwapperResult swapper_dp_batch_worker_impl(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                                  uint64_t batch_size,
                                                  const std::atomic<bool>& stop_flag,
                                                  std::atomic<uint64_t>& thread_swaps,
                                                  GlobalBestTracker& tracker) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t n_kmers = (1ULL << k);
    uint64_t kmer_mask = (1ULL << k) - 1;
    uint64_t left_bit = 1ULL << (k - 1);

    uint64_t temp_rank = size;
    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (order[kmer] == n_kmers) {
            order[kmer] = temp_rank++;
        }
    }

    std::vector<uint64_t> perm(n_kmers);
    for (uint64_t i = 0; i < n_kmers; i++) {
        auto it = std::find(order.begin(), order.end(), i);
        perm[i] = (it == order.end()) ? n_kmers : static_cast<uint64_t>(it - order.begin());
    }

    std::vector<uint64_t> table_0(n_kmers, 0);
    std::vector<uint64_t> table_1(n_kmers, 0);
    for (uint64_t rank = 0; rank < n_kmers; rank++) {
        uint64_t next_kmer = (perm[rank] << 1) & kmer_mask;
        table_0[rank] = order[next_kmer];
        table_1[rank] = order[next_kmer + 1];
    }

    std::vector<IntType> th_old(n_kmers, 0), th_new(n_kmers, 0);
    IntType gc_count = 0;
    for (uint64_t i = 0; i < size; i++) {
        gc_count += dp_gc_count<IntType>(w, k, i, order, table_0, table_1, th_old, th_new);
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::vector<uint64_t> best_order = order;
    IntType best_gc_count = gc_count;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_swap_start = std::chrono::high_resolution_clock::now();

    while (!stop_flag.load(std::memory_order_relaxed)) {
        for (uint64_t step = 0; step < batch_size; ++step) {
            uint64_t y = dis(gen);
            IntType charged_before_swap = dp_gc_count<IntType>(w, k, y, order, table_0, table_1, th_old, th_new) + dp_gc_count<IntType>(w, k, y + 1, order, table_0, table_1, th_old, th_new);

            uint64_t a = perm[y];
            uint64_t b = perm[y + 1];
            uint64_t c = (a >> 1);
            uint64_t d = (b >> 1);

            if (a & 1) {
                table_1[order[c]] = y + 1;
                table_1[order[c + left_bit]] = y + 1;
            } else {
                table_0[order[c]] = y + 1;
                table_0[order[c + left_bit]] = y + 1;
            }
            if (b & 1) {
                table_1[order[d]] = y;
                table_1[order[d + left_bit]] = y;
            } else {
                table_0[order[d]] = y;
                table_0[order[d + left_bit]] = y;
            }

            std::swap(table_0[y], table_0[y + 1]);
            std::swap(table_1[y], table_1[y + 1]);

            IntType charged_after_swap = dp_gc_count<IntType>(w, k, y, order, table_0, table_1, th_old, th_new) + dp_gc_count<IntType>(w, k, y + 1, order, table_0, table_1, th_old, th_new);

            if (charged_before_swap > charged_after_swap) {
                gc_count -= (charged_before_swap - charged_after_swap);
                std::swap(order[perm[y]], order[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
                if (gc_count < best_gc_count) {
                    best_gc_count = gc_count;
                    best_order = order;
                    tracker.update(gc_count);
                }
            }
            else if ((charged_before_swap == charged_after_swap && (tries & 1))) {
                std::swap(order[perm[y]], order[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
            }
            else {
                std::swap(table_0[y], table_0[y + 1]);
                std::swap(table_1[y], table_1[y + 1]);

                if (a & 1) {
                    table_1[order[c]] = y;
                    table_1[order[c + left_bit]] = y;
                } else {
                    table_0[order[c]] = y;
                    table_0[order[c + left_bit]] = y;
                }

                if (b & 1) {
                    table_1[order[d]] = y + 1;
                    table_1[order[d + left_bit]] = y + 1;
                } else {
                    table_0[order[d]] = y + 1;
                    table_0[order[d + left_bit]] = y + 1;
                }
            }
            tries++;
        }
        thread_swaps.store(n_swaps, std::memory_order_relaxed);
    }

    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (best_order[kmer] >= size) {
            best_order[kmer] = 1ULL << k;
        }
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = best_gc_count;
    res.tries = tries;
    res.accepted_swaps = n_swaps;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_dp";
    return res;
}

SwapperResult swapper_dp_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                     uint64_t batch_size,
                                     const std::atomic<bool>& stop_flag,
                                     std::atomic<uint64_t>& thread_swaps,
                                     GlobalBestTracker& tracker) {
    if (w + k > 62) {
        return swapper_dp_batch_worker_impl<boost::multiprecision::cpp_int>(w, k, order, batch_size, stop_flag, thread_swaps, tracker);
    } else {
        return swapper_dp_batch_worker_impl<uint64_t>(w, k, order, batch_size, stop_flag, thread_swaps, tracker);
    }
}

SwapperResult swapper_dp_batch_worker(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                     uint64_t batch_size,
                                     const std::atomic<bool>& stop_flag,
                                     std::atomic<uint64_t>& thread_swaps,
                                     std::atomic<uint64_t>& global_best_gc) {
    GlobalBestTracker tracker;
    tracker.best_u64.store(global_best_gc.load(std::memory_order_relaxed), std::memory_order_relaxed);
    tracker.is_large = (w + k > 62);
    auto res = swapper_dp_batch_worker(w, k, order, batch_size, stop_flag, thread_swaps, tracker);
    uint64_t cur = global_best_gc.load(std::memory_order_relaxed);
    uint64_t best = static_cast<uint64_t>(tracker.best_u64.load(std::memory_order_relaxed));
    while (best < cur && !global_best_gc.compare_exchange_weak(cur, best, std::memory_order_relaxed)) {}
    return res;
}

// =========================================================================
// Dedicated Timed Attempt Worker Implementations
// =========================================================================

SwapperResult swapper_dfs_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                       double duration_seconds,
                                       uint64_t batch_size,
                                       std::atomic<uint64_t>& total_swaps,
                                       GlobalBestTracker& tracker) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t GCcount = static_cast<uint64_t>(compute_gc_count(w, k, order));
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        perm[i] = std::distance(order.begin(), std::find(order.begin(), order.end(), i));
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    std::vector<uint64_t> o1 = order;
    std::vector<uint64_t> best_order = o1;
    uint64_t best_GCcount = GCcount;

    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    uint64_t n_swaps = 0;
    auto t_swap_start = std::chrono::high_resolution_clock::now();

    while (true) {
        uint64_t batch_swaps = 0;
        for (uint64_t step = 0; step < batch_size; ++step) {
            uint64_t y = dis(gen);
            int64_t gap = cost_recursive(w, k, o1, perm[y + 1], perm[y], y) - cost_recursive(w, k, o1, perm[y], perm[y + 1], y);

            if (gap < 0) {
                GCcount += gap;
                std::swap(o1[perm[y]], o1[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
                batch_swaps++;
                if (GCcount < best_GCcount) {
                    best_GCcount = GCcount;
                    best_order = o1;
                    tracker.update(GCcount);
                }
            }
            else if (gap == 0 && (tries & 1)) {
                std::swap(o1[perm[y]], o1[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
                batch_swaps++;
            }
            tries++;
        }
        if (batch_swaps > 0) {
            total_swaps.fetch_add(batch_swaps, std::memory_order_relaxed);
        }
        auto t_now = std::chrono::high_resolution_clock::now();
        if (std::chrono::duration<double>(t_now - t_swap_start).count() >= duration_seconds) {
            break;
        }
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = best_GCcount;
    res.tries = tries;
    res.accepted_swaps = n_swaps;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_dfs";
    return res;
}

SwapperResult swapper_dfs_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                       double duration_seconds,
                                       uint64_t batch_size,
                                       std::atomic<uint64_t>& total_swaps,
                                       std::atomic<uint64_t>& global_best_gc) {
    GlobalBestTracker tracker;
    tracker.best_u64.store(global_best_gc.load(std::memory_order_relaxed), std::memory_order_relaxed);
    tracker.is_large = false;
    auto res = swapper_dfs_timed_attempt(w, k, order, duration_seconds, batch_size, total_swaps, tracker);
    uint64_t cur = global_best_gc.load(std::memory_order_relaxed);
    uint64_t best = static_cast<uint64_t>(tracker.best_u64.load(std::memory_order_relaxed));
    while (best < cur && !global_best_gc.compare_exchange_weak(cur, best, std::memory_order_relaxed)) {}
    return res;
}

template <typename IntType>
static SwapperResult swapper_dp_timed_attempt_impl(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                                   double duration_seconds,
                                                   uint64_t batch_size,
                                                   std::atomic<uint64_t>& total_swaps,
                                                   GlobalBestTracker& tracker) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t n_kmers = (1ULL << k);
    uint64_t kmer_mask = (1ULL << k) - 1;
    uint64_t left_bit = 1ULL << (k - 1);

    uint64_t temp_rank = size;
    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (order[kmer] == n_kmers) {
            order[kmer] = temp_rank++;
        }
    }

    std::vector<uint64_t> perm(n_kmers);
    for (uint64_t i = 0; i < n_kmers; i++) {
        auto it = std::find(order.begin(), order.end(), i);
        perm[i] = (it == order.end()) ? n_kmers : static_cast<uint64_t>(it - order.begin());
    }

    std::vector<uint64_t> table_0(n_kmers, 0);
    std::vector<uint64_t> table_1(n_kmers, 0);
    for (uint64_t rank = 0; rank < n_kmers; rank++) {
        uint64_t next_kmer = (perm[rank] << 1) & kmer_mask;
        table_0[rank] = order[next_kmer];
        table_1[rank] = order[next_kmer + 1];
    }

    std::vector<IntType> th_old(n_kmers, 0), th_new(n_kmers, 0);
    IntType gc_count = 0;
    for (uint64_t i = 0; i < size; i++) {
        gc_count += dp_gc_count<IntType>(w, k, i, order, table_0, table_1, th_old, th_new);
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::vector<uint64_t> best_order = order;
    IntType best_gc_count = gc_count;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_swap_start = std::chrono::high_resolution_clock::now();

    while (true) {
        uint64_t batch_swaps = 0;
        for (uint64_t step = 0; step < batch_size; ++step) {
            uint64_t y = dis(gen);
            IntType charged_before_swap = dp_gc_count<IntType>(w, k, y, order, table_0, table_1, th_old, th_new) + dp_gc_count<IntType>(w, k, y + 1, order, table_0, table_1, th_old, th_new);

            uint64_t a = perm[y];
            uint64_t b = perm[y + 1];
            uint64_t c = (a >> 1);
            uint64_t d = (b >> 1);

            if (a & 1) {
                table_1[order[c]] = y + 1;
                table_1[order[c + left_bit]] = y + 1;
            } else {
                table_0[order[c]] = y + 1;
                table_0[order[c + left_bit]] = y + 1;
            }
            if (b & 1) {
                table_1[order[d]] = y;
                table_1[order[d + left_bit]] = y;
            } else {
                table_0[order[d]] = y;
                table_0[order[d + left_bit]] = y;
            }

            std::swap(table_0[y], table_0[y + 1]);
            std::swap(table_1[y], table_1[y + 1]);

            IntType charged_after_swap = dp_gc_count<IntType>(w, k, y, order, table_0, table_1, th_old, th_new) + dp_gc_count<IntType>(w, k, y + 1, order, table_0, table_1, th_old, th_new);

            if (charged_before_swap > charged_after_swap) {
                gc_count -= (charged_before_swap - charged_after_swap);
                std::swap(order[perm[y]], order[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
                batch_swaps++;
                if (gc_count < best_gc_count) {
                    best_gc_count = gc_count;
                    best_order = order;
                    tracker.update(gc_count);
                }
            }
            else if ((charged_before_swap == charged_after_swap && (tries & 1))) {
                std::swap(order[perm[y]], order[perm[y + 1]]);
                std::swap(perm[y], perm[y + 1]);
                n_swaps++;
                batch_swaps++;
            }
            else {
                std::swap(table_0[y], table_0[y + 1]);
                std::swap(table_1[y], table_1[y + 1]);

                if (a & 1) {
                    table_1[order[c]] = y;
                    table_1[order[c + left_bit]] = y;
                } else {
                    table_0[order[c]] = y;
                    table_0[order[c + left_bit]] = y;
                }

                if (b & 1) {
                    table_1[order[d]] = y + 1;
                    table_1[order[d + left_bit]] = y + 1;
                } else {
                    table_0[order[d]] = y + 1;
                    table_0[order[d + left_bit]] = y + 1;
                }
            }
            tries++;
        }
        if (batch_swaps > 0) {
            total_swaps.fetch_add(batch_swaps, std::memory_order_relaxed);
        }
        auto t_now = std::chrono::high_resolution_clock::now();
        if (std::chrono::duration<double>(t_now - t_swap_start).count() >= duration_seconds) {
            break;
        }
    }

    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (best_order[kmer] >= size) {
            best_order[kmer] = 1ULL << k;
        }
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = best_gc_count;
    res.tries = tries;
    res.accepted_swaps = n_swaps;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_dp";
    return res;
}

SwapperResult swapper_dp_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      double duration_seconds,
                                      uint64_t batch_size,
                                      std::atomic<uint64_t>& total_swaps,
                                      GlobalBestTracker& tracker) {
    if (w + k > 62) {
        return swapper_dp_timed_attempt_impl<boost::multiprecision::cpp_int>(w, k, order, duration_seconds, batch_size, total_swaps, tracker);
    } else {
        return swapper_dp_timed_attempt_impl<uint64_t>(w, k, order, duration_seconds, batch_size, total_swaps, tracker);
    }
}

SwapperResult swapper_dp_timed_attempt(uint32_t w, uint32_t k, std::vector<uint64_t> order,
                                      double duration_seconds,
                                      uint64_t batch_size,
                                      std::atomic<uint64_t>& total_swaps,
                                      std::atomic<uint64_t>& global_best_gc) {
    GlobalBestTracker tracker;
    tracker.best_u64.store(global_best_gc.load(std::memory_order_relaxed), std::memory_order_relaxed);
    tracker.is_large = (w + k > 62);
    auto res = swapper_dp_timed_attempt(w, k, order, duration_seconds, batch_size, total_swaps, tracker);
    uint64_t cur = global_best_gc.load(std::memory_order_relaxed);
    uint64_t best = static_cast<uint64_t>(tracker.best_u64.load(std::memory_order_relaxed));
    while (best < cur && !global_best_gc.compare_exchange_weak(cur, best, std::memory_order_relaxed)) {}
    return res;
}
