#include "canonical.h"
#include "functions.h"
#include "tools.h"
#include "density_and_gc.h"

#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
#include <thread>
#include <atomic>
#include <mutex>
#include <iomanip>
#include <unordered_set>

using boost::multiprecision::cpp_int;

// ============================================================================
// Basic Canonical Utilities
// ============================================================================

uint64_t reverse_kmer(uint64_t kmer, uint32_t k) {
    uint64_t y = 0;
    for (uint32_t i = 0; i < k; ++i) {
        y = (y << 1) | ((kmer >> i) & 1ULL);
    }
    return y;
}

bool is_canonical_order(const std::vector<uint64_t>& order, uint32_t k) {
    uint64_t n_kmers = 1ULL << k;
    if (order.size() != n_kmers) return false;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (order[i] != order[reverse_kmer(i, k)]) return false;
    }
    // Verify that ranked UHS elements have distinct compact ranks (no ties among ranks < n_kmers)
    uint64_t max_ranked = 0;
    for (uint64_t x : order) {
        if (x < n_kmers && x + 1 > max_ranked) max_ranked = x + 1;
    }
    if (max_ranked == 0) return true;
    std::vector<bool> seen(max_ranked, false);
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (i <= reverse_kmer(i, k)) {
            if (order[i] < n_kmers) {
                if (order[i] >= max_ranked || seen[order[i]]) return false;
                seen[order[i]] = true;
            }
        }
    }
    return true;
}

std::vector<uint64_t> make_canonical_order(const std::vector<uint64_t>& order, uint32_t k) {
    uint64_t n_kmers = 1ULL << k;
    std::vector<uint64_t> perm(n_kmers);
    for (uint64_t i = 0; i < n_kmers; ++i) perm[i] = i;
    std::stable_sort(perm.begin(), perm.end(), [&](uint64_t a, uint64_t b) {
        return order[a] < order[b];
    });

    std::vector<uint64_t> x(n_kmers, n_kmers);
    uint64_t currank = 0;
    for (uint64_t y : perm) {
        if (order[y] >= n_kmers) break; // Keep 2^k placeholder!
        if (x[y] == n_kmers) {
            x[y] = currank;
            x[reverse_kmer(y, k)] = currank;
            currank++;
        }
    }
    return x;
}

std::vector<uint64_t> get_random_canonical_order(uint32_t k) {
    uint64_t n_kmers = 1ULL << k;
    std::vector<uint64_t> reps;
    reps.reserve(n_kmers);
    for (uint64_t i = 0; i < n_kmers; ++i) {
        uint64_t rev = reverse_kmer(i, k);
        if (i <= rev) reps.push_back(i);
    }
    std::random_device rd;
    std::mt19937_64 rng(rd());
    std::shuffle(reps.begin(), reps.end(), rng);

    std::vector<uint64_t> order(n_kmers, n_kmers);
    for (size_t rank = 0; rank < reps.size(); ++rank) {
        uint64_t u = reps[rank];
        order[u] = rank;
        order[reverse_kmer(u, k)] = rank;
    }
    return order;
}

std::vector<uint64_t> get_explicitly_extended_canonical_order(const std::vector<uint64_t>& order, uint32_t k) {
    uint64_t orig_size = 1ULL << k;
    uint32_t next_k = k + 2;
    uint64_t new_size = 1ULL << next_k;

    // Collect all canonical pairs for next_k
    // Each pair is uniquely identified by its canonical representative x (where x <= rev(x))
    // Its base rank is order[u], where u is the inner k-mer: (x >> 1) & (orig_size - 1)
    std::vector<std::pair<uint64_t, uint64_t>> can_pairs;
    can_pairs.reserve(new_size / 2 + (1ULL << (next_k / 2)));
    for (uint64_t x = 0; x < new_size; ++x) {
        uint64_t rev_x = reverse_kmer(x, next_k);
        if (x <= rev_x) {
            uint64_t u = (x >> 1) & (orig_size - 1);
            uint64_t base_rank = order[u];
            can_pairs.push_back({base_rank, x});
        }
    }

    // Sort by base_rank first (primary key), then x (canonical secondary tie-breaker)
    std::sort(can_pairs.begin(), can_pairs.end());

    std::vector<uint64_t> extended_order(new_size, new_size);
    for (size_t rank = 0; rank < can_pairs.size(); ++rank) {
        if (can_pairs[rank].first >= orig_size) {
            // Keep placeholder 2^(next_k) = new_size!
            continue;
        }
        uint64_t x = can_pairs[rank].second;
        uint64_t rev_x = reverse_kmer(x, next_k);
        extended_order[x] = static_cast<uint64_t>(rank);
        extended_order[rev_x] = static_cast<uint64_t>(rank);
    }

    return extended_order;
}

uint64_t fill_placeholder_ranks(std::vector<uint64_t>& order, uint32_t k, bool is_canonical) {
    if (order.empty()) return 0;
    uint64_t n_kmers = 1ULL << k;
    uint64_t unranked_count = 0;
    uint64_t max_rank = 0;
    bool has_ranked = false;

    for (uint64_t r : order) {
        if (r < n_kmers) {
            if (!has_ranked || r > max_rank) {
                max_rank = r;
                has_ranked = true;
            }
        } else {
            unranked_count++;
        }
    }

    if (unranked_count == 0) return 0;

    uint64_t next_rank = has_ranked ? (max_rank + 1) : 0;

    if (is_canonical) {
        for (uint64_t x = 0; x < n_kmers && x < order.size(); ++x) {
            if (order[x] >= n_kmers) {
                uint64_t rev_x = reverse_kmer(x, k);
                order[x] = next_rank;
                if (rev_x < order.size()) {
                    order[rev_x] = next_rank;
                }
                next_rank++;
            }
        }
    } else {
        for (uint64_t x = 0; x < n_kmers && x < order.size(); ++x) {
            if (order[x] >= n_kmers) {
                order[x] = next_rank++;
            }
        }
    }

    return unranked_count;
}

static std::vector<uint64_t> inverted_can(uint32_t k, const std::vector<uint64_t>& perm, uint64_t limit_size = 0) {
    uint64_t n_kmers = 1ULL << k;
    std::vector<uint64_t> x(n_kmers, n_kmers);
    size_t sz = (limit_size > 0 && limit_size <= perm.size()) ? static_cast<size_t>(limit_size) : perm.size();
    for (size_t i = 0; i < sz; ++i) {
        uint64_t y = perm[i];
        if (y < n_kmers) {
            x[y] = i;
            x[reverse_kmer(y, k)] = i;
        }
    }
    return x;
}

// ============================================================================
// Canonical DFS & DP Primitives (with Meet-in-the-Middle Acceleration)
// ============================================================================

thread_local std::vector<uint32_t> can_mitm_counts;
thread_local std::vector<uint64_t> can_mitm_visited;
thread_local std::vector<uint64_t> can_mitm_tail_cache;
thread_local std::vector<uint8_t>  can_mitm_tail_computed;

static uint64_t prefprep_dfs_base(uint64_t kmer, uint32_t lev, uint32_t w, uint64_t mask11, uint64_t rank, const std::vector<uint64_t>& order1) {
    if (order1[kmer] < rank) return 0;
    if (lev == w) return 1;
    uint64_t nextkmer = (kmer << 1) & mask11;
    return prefprep_dfs_base(nextkmer, lev + 1, w, mask11, rank, order1) +
           prefprep_dfs_base(nextkmer | 1, lev + 1, w, mask11, rank, order1);
}

static void fwd_endpoints_mitm(uint64_t kmer, uint32_t lev, uint32_t target_m, uint64_t mask11, uint64_t rank, const std::vector<uint64_t>& order1) {
    if (order1[kmer] < rank) return;
    if (lev == target_m) {
        if (can_mitm_counts[kmer] == 0) can_mitm_visited.push_back(kmer);
        can_mitm_counts[kmer]++;
        return;
    }
    uint64_t nextkmer = (kmer << 1) & mask11;
    fwd_endpoints_mitm(nextkmer, lev + 1, target_m, mask11, rank, order1);
    fwd_endpoints_mitm(nextkmer | 1, lev + 1, target_m, mask11, rank, order1);
}

static uint64_t prefprep_dfs(uint64_t kmer, uint32_t lev, uint32_t w, uint64_t mask11, uint64_t rank, const std::vector<uint64_t>& order1) {
    if (order1[kmer] < rank) return 0;
    if (w - lev <= 6) {
        return prefprep_dfs_base(kmer, lev, w, mask11, rank, order1);
    }

    uint32_t span = w - lev;
    uint32_t m = span / 2;
    uint32_t rem = span - m;

    uint64_t n_kmers = order1.size();
    if (can_mitm_counts.size() < n_kmers) {
        can_mitm_counts.resize(n_kmers, 0);
        can_mitm_tail_cache.resize(n_kmers, 0);
        can_mitm_tail_computed.resize(n_kmers, 0);
    }

    can_mitm_visited.clear();
    fwd_endpoints_mitm(kmer, 0, m, mask11, rank, order1);

    uint64_t total = 0;
    for (uint64_t node : can_mitm_visited) {
        uint32_t fwd_cnt = can_mitm_counts[node];
        can_mitm_counts[node] = 0;

        if (!can_mitm_tail_computed[node]) {
            can_mitm_tail_cache[node] = prefprep_dfs_base(node, 0, rem, mask11, rank, order1);
            can_mitm_tail_computed[node] = 1;
        }
        total += static_cast<uint64_t>(fwd_cnt) * can_mitm_tail_cache[node];
    }

    for (uint64_t node : can_mitm_visited) {
        can_mitm_tail_computed[node] = 0;
    }

    return total;
}

static uint64_t prefcnt_dfs(uint64_t rank, uint32_t w, uint64_t mask11, const std::vector<uint64_t>& perm, const std::vector<uint64_t>& revkmer, const std::vector<uint64_t>& order1) {
    uint64_t kmer = perm[rank];
    uint64_t rev = revkmer[kmer];
    uint64_t summ = prefprep_dfs(kmer, 0, w, mask11, rank, order1);
    if (rev != kmer) {
        summ += prefprep_dfs(rev, 0, w, mask11, rank, order1);
    }
    return summ;
}

static uint64_t sufprep_dfs_base(uint64_t kmer, uint32_t lev, uint32_t w, uint64_t mask10, uint64_t rank, const std::vector<uint64_t>& order1) {
    if (order1[kmer] < rank) return 0;
    if (lev == w) return 1;
    uint64_t prevkmer = kmer >> 1;
    return sufprep_dfs_base(prevkmer, lev + 1, w, mask10, rank, order1) +
           sufprep_dfs_base(prevkmer | mask10, lev + 1, w, mask10, rank, order1);
}

static void bwd_endpoints_mitm(uint64_t kmer, uint32_t lev, uint32_t target_m, uint64_t mask10, uint64_t rank, const std::vector<uint64_t>& order1) {
    if (order1[kmer] < rank) return;
    if (lev == target_m) {
        if (can_mitm_counts[kmer] == 0) can_mitm_visited.push_back(kmer);
        can_mitm_counts[kmer]++;
        return;
    }
    uint64_t prevkmer = kmer >> 1;
    bwd_endpoints_mitm(prevkmer, lev + 1, target_m, mask10, rank, order1);
    bwd_endpoints_mitm(prevkmer | mask10, lev + 1, target_m, mask10, rank, order1);
}

static uint64_t sufprep_dfs(uint64_t kmer, uint32_t lev, uint32_t w, uint64_t mask10, uint64_t rank, const std::vector<uint64_t>& order1) {
    if (order1[kmer] < rank) return 0;
    if (w - lev <= 6) {
        return sufprep_dfs_base(kmer, lev, w, mask10, rank, order1);
    }

    uint32_t span = w - lev;
    uint32_t m = span / 2;
    uint32_t rem = span - m;

    uint64_t n_kmers = order1.size();
    if (can_mitm_counts.size() < n_kmers) {
        can_mitm_counts.resize(n_kmers, 0);
        can_mitm_tail_cache.resize(n_kmers, 0);
        can_mitm_tail_computed.resize(n_kmers, 0);
    }

    can_mitm_visited.clear();
    bwd_endpoints_mitm(kmer, 0, m, mask10, rank, order1);

    uint64_t total = 0;
    for (uint64_t node : can_mitm_visited) {
        uint32_t bwd_cnt = can_mitm_counts[node];
        can_mitm_counts[node] = 0;

        if (!can_mitm_tail_computed[node]) {
            can_mitm_tail_cache[node] = sufprep_dfs_base(node, 0, rem, mask10, rank, order1);
            can_mitm_tail_computed[node] = 1;
        }
        total += static_cast<uint64_t>(bwd_cnt) * can_mitm_tail_cache[node];
    }

    for (uint64_t node : can_mitm_visited) {
        can_mitm_tail_computed[node] = 0;
    }

    return total;
}

static uint64_t sufcnt_dfs(uint64_t rank, uint32_t w, uint64_t mask10, const std::vector<uint64_t>& perm, const std::vector<uint64_t>& revkmer, const std::vector<uint64_t>& order1) {
    uint64_t kmer = perm[rank - 1];
    uint64_t rev = revkmer[kmer];
    uint64_t prevkmer = kmer >> 1;
    uint64_t summ = sufprep_dfs(prevkmer, 1, w, mask10, rank, order1) +
                    sufprep_dfs(prevkmer | mask10, 1, w, mask10, rank, order1);
    if (rev != kmer) {
        prevkmer = rev >> 1;
        summ += sufprep_dfs(prevkmer, 1, w, mask10, rank, order1) +
                sufprep_dfs(prevkmer | mask10, 1, w, mask10, rank, order1);
    }
    return summ;
}

static void prefprep_dp(uint64_t kmer, uint32_t lev, uint32_t k, uint64_t mask11, uint64_t rank, const std::vector<uint64_t>& order1, std::vector<uint64_t>& old_vec) {
    if (order1[kmer] < rank) return;
    if (lev == k) {
        old_vec[kmer] += 1;
        return;
    }
    uint64_t nextkmer = (kmer << 1) & mask11;
    prefprep_dp(nextkmer, lev + 1, k, mask11, rank, order1, old_vec);
    prefprep_dp(nextkmer | 1, lev + 1, k, mask11, rank, order1, old_vec);
}

static uint64_t prefcnt_dp(uint64_t rank, uint32_t w, uint32_t k, uint64_t mask11, const std::vector<uint64_t>& perm, const std::vector<uint64_t>& revkmer, const std::vector<uint64_t>& order1, std::vector<uint64_t>& old_vec, std::vector<uint64_t>& new_vec) {
    std::fill(old_vec.begin(), old_vec.end(), 0ULL);
    uint64_t kmer = perm[rank];
    uint64_t rev = revkmer[kmer];
    prefprep_dp(kmer, 0, k, mask11, rank, order1, old_vec);
    if (rev != kmer) {
        prefprep_dp(rev, 0, k, mask11, rank, order1, old_vec);
    }
    bool any_old = false;
    for (uint64_t val : old_vec) {
        if (val) { any_old = true; break; }
    }
    if (!any_old) return 0;

    for (uint32_t step = 0; step < w - k; ++step) {
        std::fill(new_vec.begin(), new_vec.end(), 0ULL);
        for (size_t idx = rank; idx < perm.size(); ++idx) {
            uint64_t km = perm[idx];
            uint64_t howmuch = old_vec[km];
            if (howmuch) {
                uint64_t nxt = (km << 1) & mask11;
                new_vec[nxt] += howmuch;
                new_vec[nxt | 1] += howmuch;
            }
            uint64_t rkm = revkmer[km];
            if (rkm != km) {
                howmuch = old_vec[rkm];
                if (howmuch) {
                    uint64_t nxt = (rkm << 1) & mask11;
                    new_vec[nxt] += howmuch;
                    new_vec[nxt | 1] += howmuch;
                }
            }
        }
        std::swap(old_vec, new_vec);
    }

    uint64_t summ = 0;
    for (size_t idx = rank; idx < perm.size(); ++idx) {
        uint64_t km = perm[idx];
        summ += old_vec[km];
        uint64_t rkm = revkmer[km];
        if (rkm != km) summ += old_vec[rkm];
    }
    return summ;
}

static void sufprep_dp(uint64_t kmer, uint32_t lev, uint32_t k, uint64_t mask10, uint64_t rank, const std::vector<uint64_t>& order1, std::vector<uint64_t>& fin) {
    if (order1[kmer] < rank) return;
    if (lev == k) {
        fin.push_back(kmer);
        return;
    }
    uint64_t prevkmer = kmer >> 1;
    sufprep_dp(prevkmer, lev + 1, k, mask10, rank, order1, fin);
    sufprep_dp(prevkmer | mask10, lev + 1, k, mask10, rank, order1, fin);
}

static uint64_t sufcnt_dp(uint64_t rank, uint32_t w, uint32_t k, uint64_t mask10, uint64_t mask11, const std::vector<uint64_t>& perm, const std::vector<uint64_t>& revkmer, const std::vector<uint64_t>& order1, std::vector<uint64_t>& old_vec, std::vector<uint64_t>& new_vec, std::vector<uint64_t>& fin) {
    fin.clear();
    uint64_t kmer = perm[rank - 1];
    uint64_t rev = revkmer[kmer];
    uint64_t prevkmer = kmer >> 1;
    sufprep_dp(prevkmer, 1, k, mask10, rank, order1, fin);
    sufprep_dp(prevkmer | mask10, 1, k, mask10, rank, order1, fin);
    if (rev != kmer) {
        prevkmer = rev >> 1;
        sufprep_dp(prevkmer, 1, k, mask10, rank, order1, fin);
        sufprep_dp(prevkmer | mask10, 1, k, mask10, rank, order1, fin);
    }
    if (fin.empty()) return 0;

    std::fill(old_vec.begin(), old_vec.end(), 1ULL);
    for (uint32_t step = 0; step < w - k; ++step) {
        std::fill(new_vec.begin(), new_vec.end(), 0ULL);
        for (size_t idx = rank; idx < perm.size(); ++idx) {
            uint64_t km = perm[idx];
            uint64_t howmuch = old_vec[km];
            if (howmuch) {
                uint64_t nxt = (km << 1) & mask11;
                new_vec[nxt] += howmuch;
                new_vec[nxt | 1] += howmuch;
            }
            uint64_t rkm = revkmer[km];
            if (rkm != km) {
                howmuch = old_vec[rkm];
                if (howmuch) {
                    uint64_t nxt = (rkm << 1) & mask11;
                    new_vec[nxt] += howmuch;
                    new_vec[nxt | 1] += howmuch;
                }
            }
        }
        std::swap(old_vec, new_vec);
    }

    uint64_t summ = 0;
    for (uint64_t f_km : fin) {
        summ += old_vec[f_km];
    }
    fin.clear();
    return summ;
}

// ============================================================================
// Exact Canonical Density (DFS, DP, and Race)
// ============================================================================

boost::multiprecision::cpp_int prob_gc_can_dfs(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>* stop_flag) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t size = 0;
    for (uint64_t x : order) {
        if (x < n_kmers && x + 1 > size) size = x + 1;
    }
    if (size == 0) return 0;

    uint64_t mask11 = (1ULL << k) - 1;
    uint64_t mask10 = 1ULL << (k - 1);
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) revkmer[x] = reverse_kmer(x, k);

    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        auto it = std::find(order.begin(), order.end(), i);
        if (it != order.end()) {
            perm[i] = std::distance(order.begin(), it);
        } else {
            perm[i] = 0;
        }
    }

    cpp_int GCcount = 0;
    uint64_t rank = 0;
    while (rank < size) {
        if (stop_flag && stop_flag->load(std::memory_order_relaxed)) return 0;
        GCcount += prefcnt_dfs(rank, w, mask11, perm, revkmer, order);
        rank++;
        if (stop_flag && stop_flag->load(std::memory_order_relaxed)) return 0;
        GCcount += sufcnt_dfs(rank, w, mask10, perm, revkmer, order);
    }
    return GCcount;
}

boost::multiprecision::cpp_int prob_gc_can_dp(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>* stop_flag) {
    if (w <= k) return prob_gc_can_dfs(w, k, order, stop_flag);
    uint64_t n_kmers = 1ULL << k;
    uint64_t size = 0;
    for (uint64_t x : order) {
        if (x < n_kmers && x + 1 > size) size = x + 1;
    }
    if (size == 0) return 0;

    uint64_t mask11 = (1ULL << k) - 1;
    uint64_t mask10 = 1ULL << (k - 1);
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) revkmer[x] = reverse_kmer(x, k);

    // Assign non-assigned ranks in lex order up to temp to populate the full DP transition space
    std::vector<uint64_t> order1 = order;
    uint64_t temp = size;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (order1[i] >= n_kmers) {
            order1[i] = temp;
            order1[revkmer[i]] = temp;
            temp++;
        }
    }

    std::vector<uint64_t> perm(temp);
    for (uint64_t i = 0; i < temp; ++i) {
        auto it = std::find(order1.begin(), order1.end(), i);
        if (it != order1.end()) {
            perm[i] = std::distance(order1.begin(), it);
        } else {
            perm[i] = 0;
        }
    }

    cpp_int GCcount = 0;
    std::vector<uint64_t> old_vec(n_kmers, 0);
    std::vector<uint64_t> new_vec(n_kmers, 0);
    std::vector<uint64_t> fin;
    uint64_t rank = 0;
    while (rank < size) {
        if (stop_flag && stop_flag->load(std::memory_order_relaxed)) return 0;
        GCcount += prefcnt_dp(rank, w, k, mask11, perm, revkmer, order1, old_vec, new_vec);
        rank++;
        if (stop_flag && stop_flag->load(std::memory_order_relaxed)) return 0;
        GCcount += sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, order1, old_vec, new_vec, fin);
    }
    return GCcount;
}

DensityRaceResult prob_gc_can_race(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, double max_time_seconds, const std::atomic<bool>* external_cancel) {
    DensityRaceResult res;
    if (w == 0 || order.empty() || k == 0) return res;

    if (w <= k) {
        auto t0 = std::chrono::high_resolution_clock::now();
        res.gc_count = prob_gc_can_dfs(w, k, order, external_cancel);
        auto t1 = std::chrono::high_resolution_clock::now();
        res.elapsed_seconds = std::chrono::duration<double>(t1 - t0).count();
        res.winner = "prob_gc_can_dfs (Exact Canonical DFS Windows Counting)";
        res.timed_out = (external_cancel && external_cancel->load(std::memory_order_relaxed));
        return res;
    }

    std::atomic<bool> stop_flag{false};
    std::atomic<bool> dfs_done{false};
    std::atomic<bool> dp_done{false};

    cpp_int dfs_res = 0;
    cpp_int dp_res = 0;
    double dfs_time = 0.0;
    double dp_time = 0.0;

    auto t_start = std::chrono::high_resolution_clock::now();

    std::thread dfs_thread([&]() {
        auto t0 = std::chrono::high_resolution_clock::now();
        cpp_int val = prob_gc_can_dfs(w, k, order, &stop_flag);
        auto t1 = std::chrono::high_resolution_clock::now();
        if (!stop_flag.load(std::memory_order_relaxed) && val > 0) {
            dfs_res = val;
            dfs_time = std::chrono::duration<double>(t1 - t0).count();
            dfs_done.store(true, std::memory_order_release);
        }
    });

    std::thread dp_thread([&]() {
        auto t0 = std::chrono::high_resolution_clock::now();
        cpp_int val = prob_gc_can_dp(w, k, order, &stop_flag);
        auto t1 = std::chrono::high_resolution_clock::now();
        if (!stop_flag.load(std::memory_order_relaxed) && val > 0) {
            dp_res = val;
            dp_time = std::chrono::duration<double>(t1 - t0).count();
            dp_done.store(true, std::memory_order_release);
        }
    });

    while (true) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();

        if (external_cancel && external_cancel->load(std::memory_order_relaxed)) {
            stop_flag.store(true, std::memory_order_relaxed);
            res.timed_out = true;
            break;
        }

        if (dfs_done.load(std::memory_order_acquire)) {
            stop_flag.store(true, std::memory_order_relaxed);
            res.gc_count = dfs_res;
            res.winner = "prob_gc_can_dfs (Exact Canonical DFS Windows Counting)";
            res.elapsed_seconds = dfs_time;
            res.timed_out = false;
            break;
        }

        if (dp_done.load(std::memory_order_acquire)) {
            stop_flag.store(true, std::memory_order_relaxed);
            res.gc_count = dp_res;
            res.winner = "prob_gc_can_dp (Exact Canonical DP Windows Counting)";
            res.elapsed_seconds = dp_time;
            res.timed_out = false;
            break;
        }

        if (elapsed >= max_time_seconds) {
            stop_flag.store(true, std::memory_order_relaxed);
            res.timed_out = true;
            break;
        }

        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }

    stop_flag.store(true, std::memory_order_relaxed);
    dfs_thread.join();
    dp_thread.join();

    return res;
}

boost::multiprecision::cpp_int prob_gc_can(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, const std::atomic<bool>* stop_flag) {
    if (w <= k) return prob_gc_can_dfs(w, k, order, stop_flag);
    return prob_gc_can_dp(w, k, order, stop_flag);
}

// ============================================================================
// GreedyCan Algorithm (Greedy canonical minimizer builder)
// ============================================================================

thread_local std::vector<std::pair<uint64_t, double>> tl_can_candidates;
thread_local std::vector<uint64_t> tl_can_filtered;
thread_local std::mt19937_64 tl_can_rng([]() {
    std::random_device rd;
    return static_cast<uint64_t>(rd()) ^ (static_cast<uint64_t>(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
}());

static uint64_t randcand_can(uint32_t k, double err,
                             const std::vector<uint64_t>& gc,
                             const std::vector<uint64_t>& nongc,
                             const std::vector<uint64_t>& revkmer) {
    uint64_t n_kmers = 1ULL << k;
    double best_ratio = -1.0;
    tl_can_candidates.clear();

    for (uint64_t i = 0; i < n_kmers; ++i) {
        uint64_t rev = revkmer[i];
        if (i <= rev) {
            uint64_t curgc = gc[i] + gc[rev];
            uint64_t curnongc = nongc[i] + nongc[rev];
            if (curgc == 0) {
                if (curnongc > 0) return i;
            } else {
                double curscore = static_cast<double>(curnongc) / curgc;
                if (curscore >= best_ratio * err) {
                    tl_can_candidates.push_back({i, curscore});
                    if (curscore > best_ratio) best_ratio = curscore;
                }
            }
        }
    }
    if (best_ratio >= 0.0) {
        tl_can_filtered.clear();
        for (const auto& c : tl_can_candidates) {
            if (c.second >= best_ratio * err) tl_can_filtered.push_back(c.first);
        }
        if (!tl_can_filtered.empty()) {
            std::uniform_int_distribution<size_t> dist(0, tl_can_filtered.size() - 1);
            return tl_can_filtered[dist(tl_can_rng)];
        }
    }
    return n_kmers;
}

std::pair<std::vector<uint64_t>, boost::multiprecision::cpp_int> greedycan(
    uint32_t w, uint32_t k, double err,
    std::vector<uint64_t> gc, std::vector<uint64_t> nongc, std::vector<uint64_t> ans) {

    uint64_t n_kmers = 1ULL << k;
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) {
        revkmer[x] = reverse_kmer(x, k);
    }

    uint64_t nextbest = randcand_can(k, err, gc, nongc, revkmer);
    uint64_t rank = 0;

    while (nextbest < n_kmers) {
        ans[nextbest] = rank;
        update_counters(w, k, nextbest, gc, nongc, ans, rank);

        uint64_t rev = revkmer[nextbest];
        if (nextbest < rev) {
            nextbest = rev;
            rank += 1;
        } else if (nextbest == rev) {
            nextbest = randcand_can(k, err, gc, nongc, revkmer);
            rank += 1;
        } else {
            ans[nextbest] -= 1;
            nextbest = randcand_can(k, err, gc, nongc, revkmer);
        }
    }

    // Complete into exact Canonical Universal Hitting Set (UHS) for all (w+k-1)-bit windows
    complete_uhs_dfs(w, k, ans, rank, true);

    cpp_int gc_count = prob_gc_can(w, k, ans);
    return { ans, gc_count };
}

static inline double calc_swapper_rate(const SwapperResult& r) {
    return r.swap_time > 0.0 ? (static_cast<double>(r.tries) / r.swap_time) : 0.0;
}

// ============================================================================
// Calibration Benchmarks (1 second each)
// ============================================================================

SwapperResult benchmark_swap_can_dfs_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order) {
    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t n_kmers = 1ULL << k;
    uint64_t size = 0;
    for (uint64_t x : initial_order) {
        if (x < n_kmers && x + 1 > size) size = x + 1;
    }
    if (size < 2) {
        SwapperResult res;
        res.best_order = initial_order;
        res.algorithm = "swap_can_dfs";
        return res;
    }

    uint64_t mask11 = (1ULL << k) - 1;
    uint64_t mask10 = 1ULL << (k - 1);
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) revkmer[x] = reverse_kmer(x, k);

    std::vector<uint64_t> o1 = initial_order;
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        auto it = std::find(o1.begin(), o1.end(), i);
        if (it != o1.end()) {
            perm[i] = std::distance(o1.begin(), it);
        } else {
            perm[i] = 0;
        }
    }

    cpp_int GCcount = prob_gc_can(w, k, o1);
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::vector<uint64_t> best_order = o1;
    cpp_int best_GCcount = GCcount;

    std::random_device rd;
    std::mt19937_64 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_swap_start = std::chrono::high_resolution_clock::now();
    while (true) {
        if ((tries & 255) == 0 && tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_swap_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t rank = dis(gen);
        uint64_t u = perm[rank];
        uint64_t v = perm[rank + 1];
        uint64_t revu = revkmer[u];
        uint64_t revv = revkmer[v];

        int64_t gap = -static_cast<int64_t>(prefcnt_dfs(rank, w, mask11, perm, revkmer, o1));
        rank++;
        gap -= static_cast<int64_t>(sufcnt_dfs(rank, w, mask10, perm, revkmer, o1) +
                                    prefcnt_dfs(rank, w, mask11, perm, revkmer, o1));
        rank++;
        gap -= static_cast<int64_t>(sufcnt_dfs(rank, w, mask10, perm, revkmer, o1));

        o1[u] += 1;
        if (revu != u) o1[revu] += 1;
        o1[v] -= 1;
        if (revv != v) o1[revv] -= 1;

        std::swap(perm[rank - 2], perm[rank - 1]);

        gap += static_cast<int64_t>(sufcnt_dfs(rank, w, mask10, perm, revkmer, o1));
        rank--;
        gap += static_cast<int64_t>(prefcnt_dfs(rank, w, mask11, perm, revkmer, o1) +
                                    sufcnt_dfs(rank, w, mask10, perm, revkmer, o1));
        rank--;
        gap += static_cast<int64_t>(prefcnt_dfs(rank, w, mask11, perm, revkmer, o1));

        if (gap < 0) {
            if (GCcount + gap < 0) GCcount = 0;
            else GCcount += gap;
            n_swaps++;
            if (GCcount < best_GCcount) {
                best_GCcount = GCcount;
                best_order = inverted_can(k, perm, size);
            }
        } else if (gap > 0 || (gap == 0 && (tries & 1))) {
            o1[u] -= 1;
            if (revu != u) o1[revu] -= 1;
            o1[v] += 1;
            if (revv != v) o1[revv] += 1;
            std::swap(perm[rank], perm[rank + 1]);
        }
        tries++;
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = prob_gc_can(w, k, best_order);
    res.accepted_swaps = n_swaps;
    res.tries = tries;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_can_dfs";
    return res;
}

SwapperResult benchmark_swap_can_dp_1s(uint32_t w, uint32_t k, const std::vector<uint64_t>& initial_order) {
    if (w <= k) {
        SwapperResult fallback;
        fallback.algorithm = "swap_can_dp";
        return fallback;
    }

    auto t_init_start = std::chrono::high_resolution_clock::now();
    uint64_t n_kmers = 1ULL << k;
    uint64_t size = 0;
    for (uint64_t x : initial_order) {
        if (x < n_kmers && x + 1 > size) size = x + 1;
    }
    if (size < 2) {
        SwapperResult res;
        res.best_order = initial_order;
        res.algorithm = "swap_can_dp";
        return res;
    }

    uint64_t mask11 = (1ULL << k) - 1;
    uint64_t mask10 = 1ULL << (k - 1);
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) revkmer[x] = reverse_kmer(x, k);

    std::vector<uint64_t> o1 = initial_order;
    uint64_t temp = size;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (o1[i] >= n_kmers) {
            o1[i] = temp;
            o1[revkmer[i]] = temp;
            temp++;
        }
    }

    std::vector<uint64_t> perm(temp);
    for (uint64_t i = 0; i < temp; ++i) {
        auto it = std::find(o1.begin(), o1.end(), i);
        if (it != o1.end()) {
            perm[i] = std::distance(o1.begin(), it);
        } else {
            perm[i] = 0;
        }
    }

    std::vector<uint64_t> old_vec(n_kmers, 0);
    std::vector<uint64_t> new_vec(n_kmers, 0);
    std::vector<uint64_t> fin;

    cpp_int GCcount = prob_gc_can(w, k, initial_order);
    auto t_init_end = std::chrono::high_resolution_clock::now();
    double init_proc_time = std::chrono::duration<double>(t_init_end - t_init_start).count();

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::vector<uint64_t> best_order = o1;
    cpp_int best_GCcount = GCcount;

    std::random_device rd;
    std::mt19937_64 gen(rd());
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_swap_start = std::chrono::high_resolution_clock::now();
    while (true) {
        if ((tries & 255) == 0 && tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_swap_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t rank = dis(gen);
        uint64_t u = perm[rank];
        uint64_t v = perm[rank + 1];
        uint64_t revu = revkmer[u];
        uint64_t revv = revkmer[v];

        int64_t gap = -static_cast<int64_t>(prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec));
        rank++;
        gap -= static_cast<int64_t>(sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin) +
                                    prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec));
        rank++;
        gap -= static_cast<int64_t>(sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin));

        o1[u] += 1;
        if (revu != u) o1[revu] += 1;
        o1[v] -= 1;
        if (revv != v) o1[revv] -= 1;

        std::swap(perm[rank - 2], perm[rank - 1]);

        gap += static_cast<int64_t>(sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin));
        rank--;
        gap += static_cast<int64_t>(prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec) +
                                    sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin));
        rank--;
        gap += static_cast<int64_t>(prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec));

        if (gap < 0) {
            GCcount += gap;
            n_swaps++;
            if (GCcount < best_GCcount) {
                best_GCcount = GCcount;
                best_order = inverted_can(k, perm, size);
            }
        } else if (gap > 0 || (gap == 0 && (tries & 1))) {
            o1[u] -= 1;
            if (revu != u) o1[revu] -= 1;
            o1[v] += 1;
            if (revv != v) o1[revv] += 1;
            std::swap(perm[rank], perm[rank + 1]);
        }
        tries++;
    }

    auto t_swap_end = std::chrono::high_resolution_clock::now();
    double swap_time = std::chrono::duration<double>(t_swap_end - t_swap_start).count();

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = prob_gc_can(w, k, best_order);
    res.accepted_swaps = n_swaps;
    res.tries = tries;
    res.initial_proc_time = init_proc_time;
    res.swap_time = swap_time;
    res.algorithm = "swap_can_dp";
    return res;
}

// ============================================================================
// Timed Swapper Batch Workers
// ============================================================================

static SwapperResult timed_attempt_swap_can_dfs(uint32_t w, uint32_t k,
                                                const std::vector<uint64_t>& initial_order,
                                                double duration_seconds,
                                                double calibrated_rate,
                                                uint64_t seed,
                                                std::atomic<uint64_t>& total_swaps_counter,
                                                GlobalBestTracker* global_tracker) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t size = 0;
    for (uint64_t x : initial_order) {
        if (x < n_kmers && x + 1 > size) size = x + 1;
    }
    if (size < 2) {
        SwapperResult res;
        res.best_order = initial_order;
        res.best_gc_count = prob_gc_can(w, k, initial_order);
        res.algorithm = "swap_can_dfs";
        return res;
    }

    uint64_t mask11 = (1ULL << k) - 1;
    uint64_t mask10 = 1ULL << (k - 1);
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) revkmer[x] = reverse_kmer(x, k);

    std::vector<uint64_t> o1 = initial_order;
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        auto it = std::find(o1.begin(), o1.end(), i);
        if (it != o1.end()) {
            perm[i] = std::distance(o1.begin(), it);
        } else {
            perm[i] = 0;
        }
    }

    cpp_int GCcount = prob_gc_can(w, k, o1);
    std::vector<uint64_t> best_order = inverted_can(k, perm, size);
    cpp_int best_GCcount = GCcount;
    if (global_tracker) global_tracker->update(best_GCcount);

    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    uint64_t batch_size = static_cast<uint64_t>(calibrated_rate * 0.1);
    if (batch_size < 128) batch_size = 128;
    if (batch_size > 100000) batch_size = 100000;

    auto t_start = std::chrono::high_resolution_clock::now();
    uint64_t total_tries = 0;
    uint64_t total_swaps = 0;

    while (true) {
        auto t_cur = std::chrono::high_resolution_clock::now();
        if (std::chrono::duration<double>(t_cur - t_start).count() >= duration_seconds) {
            break;
        }

        uint64_t batch_swaps = 0;
        for (uint64_t step = 0; step < batch_size; ++step) {
            uint64_t rank = dis(rng);
            uint64_t u = perm[rank];
            uint64_t v = perm[rank + 1];
            uint64_t revu = revkmer[u];
            uint64_t revv = revkmer[v];

            int64_t gap = -static_cast<int64_t>(prefcnt_dfs(rank, w, mask11, perm, revkmer, o1));
            rank++;
            gap -= static_cast<int64_t>(sufcnt_dfs(rank, w, mask10, perm, revkmer, o1) +
                                        prefcnt_dfs(rank, w, mask11, perm, revkmer, o1));
            rank++;
            gap -= static_cast<int64_t>(sufcnt_dfs(rank, w, mask10, perm, revkmer, o1));

            o1[u] += 1;
            if (revu != u) o1[revu] += 1;
            o1[v] -= 1;
            if (revv != v) o1[revv] -= 1;

            std::swap(perm[rank - 2], perm[rank - 1]);

            gap += static_cast<int64_t>(sufcnt_dfs(rank, w, mask10, perm, revkmer, o1));
            rank--;
            gap += static_cast<int64_t>(prefcnt_dfs(rank, w, mask11, perm, revkmer, o1) +
                                        sufcnt_dfs(rank, w, mask10, perm, revkmer, o1));
            rank--;
            gap += static_cast<int64_t>(prefcnt_dfs(rank, w, mask11, perm, revkmer, o1));

            if (gap < 0) {
                GCcount += gap;
                batch_swaps++;
                if (GCcount < best_GCcount) {
                    best_GCcount = GCcount;
                    best_order = inverted_can(k, perm, size);
                    if (global_tracker) global_tracker->update(best_GCcount);
                }
            } else if (gap > 0 || (gap == 0 && (step & 1))) {
                o1[u] -= 1;
                if (revu != u) o1[revu] -= 1;
                o1[v] += 1;
                if (revv != v) o1[revv] += 1;
                std::swap(perm[rank], perm[rank + 1]);
            }
        }
        total_tries += batch_size;
        total_swaps += batch_swaps;
        total_swaps_counter.fetch_add(batch_swaps, std::memory_order_relaxed);
    }

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = prob_gc_can(w, k, best_order);
    res.accepted_swaps = total_swaps;
    res.tries = total_tries;
    res.algorithm = "swap_can_dfs";
    return res;
}

static SwapperResult timed_attempt_swap_can_dp(uint32_t w, uint32_t k,
                                               const std::vector<uint64_t>& initial_order,
                                               double duration_seconds,
                                               double calibrated_rate,
                                               uint64_t seed,
                                               std::atomic<uint64_t>& total_swaps_counter,
                                               GlobalBestTracker* global_tracker) {
    if (w <= k) {
        return timed_attempt_swap_can_dfs(w, k, initial_order, duration_seconds, calibrated_rate, seed, total_swaps_counter, global_tracker);
    }

    uint64_t n_kmers = 1ULL << k;
    uint64_t size = 0;
    for (uint64_t x : initial_order) {
        if (x < n_kmers && x + 1 > size) size = x + 1;
    }
    if (size < 2) {
        SwapperResult res;
        res.best_order = initial_order;
        res.best_gc_count = prob_gc_can(w, k, initial_order);
        res.algorithm = "swap_can_dp";
        return res;
    }

    uint64_t mask11 = (1ULL << k) - 1;
    uint64_t mask10 = 1ULL << (k - 1);
    std::vector<uint64_t> revkmer(n_kmers);
    for (uint64_t x = 0; x < n_kmers; ++x) revkmer[x] = reverse_kmer(x, k);

    std::vector<uint64_t> o1 = initial_order;
    uint64_t temp = size;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (o1[i] >= n_kmers) {
            o1[i] = temp;
            o1[revkmer[i]] = temp;
            temp++;
        }
    }

    std::vector<uint64_t> perm(temp);
    for (uint64_t i = 0; i < temp; ++i) {
        auto it = std::find(o1.begin(), o1.end(), i);
        if (it != o1.end()) {
            perm[i] = std::distance(o1.begin(), it);
        } else {
            perm[i] = 0;
        }
    }

    std::vector<uint64_t> old_vec(n_kmers, 0);
    std::vector<uint64_t> new_vec(n_kmers, 0);
    std::vector<uint64_t> fin;

    cpp_int GCcount = prob_gc_can(w, k, initial_order);
    std::vector<uint64_t> best_order = inverted_can(k, perm, size);
    cpp_int best_GCcount = GCcount;
    if (global_tracker) global_tracker->update(best_GCcount);

    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    uint64_t batch_size = static_cast<uint64_t>(calibrated_rate * 0.1);
    if (batch_size < 128) batch_size = 128;
    if (batch_size > 100000) batch_size = 100000;

    auto t_start = std::chrono::high_resolution_clock::now();
    uint64_t total_tries = 0;
    uint64_t total_swaps = 0;

    while (true) {
        auto t_cur = std::chrono::high_resolution_clock::now();
        if (std::chrono::duration<double>(t_cur - t_start).count() >= duration_seconds) {
            break;
        }

        uint64_t batch_swaps = 0;
        for (uint64_t step = 0; step < batch_size; ++step) {
            uint64_t rank = dis(rng);
            uint64_t u = perm[rank];
            uint64_t v = perm[rank + 1];
            uint64_t revu = revkmer[u];
            uint64_t revv = revkmer[v];

            int64_t gap = -static_cast<int64_t>(prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec));
            rank++;
            gap -= static_cast<int64_t>(sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin) +
                                        prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec));
            rank++;
            gap -= static_cast<int64_t>(sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin));

            o1[u] += 1;
            if (revu != u) o1[revu] += 1;
            o1[v] -= 1;
            if (revv != v) o1[revv] -= 1;

            std::swap(perm[rank - 2], perm[rank - 1]);

            gap += static_cast<int64_t>(sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin));
            rank--;
            gap += static_cast<int64_t>(prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec) +
                                        sufcnt_dp(rank, w, k, mask10, mask11, perm, revkmer, o1, old_vec, new_vec, fin));
            rank--;
            gap += static_cast<int64_t>(prefcnt_dp(rank, w, k, mask11, perm, revkmer, o1, old_vec, new_vec));

            if (gap < 0) {
                GCcount += gap;
                batch_swaps++;
                if (GCcount < best_GCcount) {
                    best_GCcount = GCcount;
                    best_order = inverted_can(k, perm, size);
                    if (global_tracker) global_tracker->update(best_GCcount);
                }
            } else if (gap > 0 || (gap == 0 && (step & 1))) {
                o1[u] -= 1;
                if (revu != u) o1[revu] -= 1;
                o1[v] += 1;
                if (revv != v) o1[revv] += 1;
                std::swap(perm[rank], perm[rank + 1]);
            }
        }
        total_tries += batch_size;
        total_swaps += batch_swaps;
        total_swaps_counter.fetch_add(batch_swaps, std::memory_order_relaxed);
    }

    SwapperResult res;
    res.best_order = best_order;
    res.best_gc_count = prob_gc_can(w, k, best_order);
    res.accepted_swaps = total_swaps;
    res.tries = total_tries;
    res.algorithm = "swap_can_dp";
    return res;
}

// ============================================================================
// Auto-Calibrated Swapper for Canonical Orders (1s Race)
// ============================================================================

SwapperBenchmarkComparison benchmark_both_canonical_swappers(const std::vector<uint64_t>& order, uint32_t w, uint32_t k, bool verbose, const std::string& forced_algo) {
    SwapperBenchmarkComparison comp;

    if (forced_algo == "swap_can_dfs" || forced_algo == "dfs") {
        if (verbose) {
            std::cout << "\n======================================================\n";
            std::cout << " [Canonical Swapper Calibration] SwapCanDFS forced/re-selected.\n";
            std::cout << " Calibrating SwapCanDFS rate (1.0s)...\n";
            std::cout << "======================================================\n";
        }
        comp.dfs_result = benchmark_swap_can_dfs_1s(w, k, order);
        comp.dfs_valid = (comp.dfs_result.tries >= 1);
        double rate_dfs = 0.0;
        if (comp.dfs_valid) {
            rate_dfs = static_cast<double>(comp.dfs_result.tries) / std::max(0.001, comp.dfs_result.swap_time);
            comp.winner = "swap_can_dfs";
            comp.winner_rate = rate_dfs;
        } else {
            comp.winner = "none";
            comp.winner_rate = 0.0;
        }
        if (verbose && comp.dfs_valid) {
            std::cout << "  SwapCanDFS: initial setup: " << std::fixed << std::setprecision(4)
                      << comp.dfs_result.initial_proc_time << " s | "
                      << comp.dfs_result.tries << " iterations, "
                      << comp.dfs_result.accepted_swaps << " accepted swaps ("
                      << std::fixed << std::setprecision(0) << rate_dfs << " iter/s)\n";
            std::cout << "------------------------------------------------------\n";
            std::cout << "  Selected: SwapCanDFS\n";
            std::cout << "------------------------------------------------------\n";
        }
        return comp;
    }

    if (forced_algo == "swap_can_dp" || forced_algo == "dp") {
        if (w > k) {
            if (verbose) {
                std::cout << "\n======================================================\n";
                std::cout << " [Canonical Swapper Calibration] SwapCanDP forced/re-selected.\n";
                std::cout << " Calibrating SwapCanDP rate (1.0s)...\n";
                std::cout << "======================================================\n";
            }
            comp.dp_result = benchmark_swap_can_dp_1s(w, k, order);
            comp.dp_valid = (comp.dp_result.tries >= 1);
            double rate_dp = 0.0;
            if (comp.dp_valid) {
                rate_dp = static_cast<double>(comp.dp_result.tries) / std::max(0.001, comp.dp_result.swap_time);
                comp.winner = "swap_can_dp";
                comp.winner_rate = rate_dp;
            } else {
                comp.winner = "none";
                comp.winner_rate = 0.0;
            }
            if (verbose && comp.dp_valid) {
                std::cout << "  SwapCanDP: initial setup: " << std::fixed << std::setprecision(4)
                          << comp.dp_result.initial_proc_time << " s | "
                          << comp.dp_result.tries << " iterations, "
                          << comp.dp_result.accepted_swaps << " accepted swaps ("
                          << std::fixed << std::setprecision(0) << rate_dp << " iter/s)\n";
                std::cout << "------------------------------------------------------\n";
                std::cout << "  Selected: SwapCanDP\n";
                std::cout << "------------------------------------------------------\n";
            }
            return comp;
        }
    }

    if (verbose) {
        std::cout << "\n======================================================\n";
        std::cout << " [Canonical Swapper Calibration] Testing SwapCanDFS vs SwapCanDP (1s)\n";
        std::cout << " Measuring swap throughput after initial setup...\n";
        std::cout << "======================================================\n";
    }

    // 1. Benchmark SwapCanDFS (1.0s)
    comp.dfs_result = benchmark_swap_can_dfs_1s(w, k, order);
    comp.dfs_valid = (comp.dfs_result.tries >= 1);
    double rate_dfs = 0.0;
    if (comp.dfs_valid) {
        rate_dfs = static_cast<double>(comp.dfs_result.tries) / std::max(0.001, comp.dfs_result.swap_time);
    }
    if (verbose) {
        std::cout << "  [1/2] SwapCanDFS: initial setup: " << std::fixed << std::setprecision(4) 
                  << comp.dfs_result.initial_proc_time << " s | ";
        if (comp.dfs_valid) {
            std::cout << comp.dfs_result.tries << " iterations, " 
                      << comp.dfs_result.accepted_swaps << " accepted swaps ("
                      << std::fixed << std::setprecision(0) << rate_dfs << " iter/s)\n";
        } else {
            std::cout << comp.dfs_result.tries << " iterations (< 1 iteration completed in test window!)\n";
        }
    }

    // 2. Benchmark SwapCanDP (1.0s, only if w > k)
    double rate_dp = 0.0;
    if (w > k) {
        comp.dp_result = benchmark_swap_can_dp_1s(w, k, order);
        comp.dp_valid = (comp.dp_result.tries >= 1);
        if (comp.dp_valid) {
            rate_dp = static_cast<double>(comp.dp_result.tries) / std::max(0.001, comp.dp_result.swap_time);
        }
        if (verbose) {
            std::cout << "  [2/2] SwapCanDP:  initial setup: " << std::fixed << std::setprecision(4) 
                      << comp.dp_result.initial_proc_time << " s | ";
            if (comp.dp_valid) {
                std::cout << comp.dp_result.tries << " iterations, " 
                          << comp.dp_result.accepted_swaps << " accepted swaps ("
                          << std::fixed << std::setprecision(0) << rate_dp << " iter/s)\n";
            } else {
                std::cout << comp.dp_result.tries << " iterations (< 1 iteration completed in test window!)\n";
            }
        }
    } else {
        comp.dp_valid = false;
        if (verbose) {
            std::cout << "  [2/2] SwapCanDP:  N/A (DP requires w > k; current w=" << w << ", k=" << k << ")\n";
        }
    }

    // 3. Select faster based on empirical throughput rate (no ranges!)
    if (!comp.dfs_valid && !comp.dp_valid) {
        comp.winner = "none";
        comp.winner_rate = 0.0;
        if (verbose) {
            std::cout << "------------------------------------------------------\n";
            std::cout << "  WARNING: Neither canonical algorithm completed >= 1 iteration in 1.0s!\n";
            std::cout << "------------------------------------------------------\n";
        }
    } else if (comp.dp_valid && (!comp.dfs_valid || rate_dp > rate_dfs)) {
        comp.winner = "swap_can_dp";
        comp.winner_rate = rate_dp;
        if (verbose) {
            std::cout << "------------------------------------------------------\n";
            std::cout << "  Selected: SwapCanDP (" << std::fixed << std::setprecision(0) << rate_dp << " iter/s > " 
                      << rate_dfs << " iter/s)\n";
            std::cout << "------------------------------------------------------\n";
        }
    } else {
        comp.winner = "swap_can_dfs";
        comp.winner_rate = rate_dfs;
        if (verbose) {
            std::cout << "------------------------------------------------------\n";
            std::cout << "  Selected: SwapCanDFS (" << std::fixed << std::setprecision(0) << rate_dfs << " iter/s"
                      << (comp.dp_valid ? (" >= " + std::to_string(static_cast<uint64_t>(rate_dp)) + " iter/s)") : ")") << "\n";
            std::cout << "------------------------------------------------------\n";
        }
    }

    return comp;
}

SwapperResult run_swapper_can_auto(const std::vector<uint64_t>& order, uint32_t w, uint32_t k,
                                   double max_time_seconds, uint32_t n_cores,
                                   double report_interval_seconds, bool verbose,
                                   const std::string& forced_algo) {
    SwapperBenchmarkComparison comp = benchmark_both_canonical_swappers(order, w, k, verbose, forced_algo);
    std::string winner = comp.winner;
    if (winner == "none") winner = "swap_can_dfs";
    double winner_rate = comp.winner_rate;

    SwapperResult dfs_bench = comp.dfs_result;
    SwapperResult dp_bench = comp.dp_result;

    if (max_time_seconds <= (w > k ? 2.0 : 1.0)) {
        return (winner == "swap_can_dp") ? dp_bench : dfs_bench;
    }

    double remaining_time = max_time_seconds - (w > k ? 2.0 : 1.0);
    uint32_t threads = (n_cores > 0) ? n_cores : std::thread::hardware_concurrency();
    if (threads < 1) threads = 1;

    std::vector<uint64_t> current_best_order = (winner == "swap_can_dp") ? dp_bench.best_order : dfs_bench.best_order;
    cpp_int current_best_gc = (winner == "swap_can_dp") ? dp_bench.best_gc_count : dfs_bench.best_gc_count;
    uint64_t total_swaps_count = dfs_bench.accepted_swaps + dp_bench.accepted_swaps;

    GlobalBestTracker global_tracker(current_best_gc, (w + k > 62));
    std::atomic<uint64_t> atomic_swaps(total_swaps_count);

    std::vector<SwapperResult> thread_results(threads);
    std::vector<std::thread> workers;

    auto t_start = std::chrono::high_resolution_clock::now();

    for (uint32_t t = 0; t < threads; ++t) {
        workers.emplace_back([&, t]() {
            uint64_t thread_seed = 10007ULL * (t + 1) + 42ULL;
            if (winner == "swap_can_dp") {
                thread_results[t] = timed_attempt_swap_can_dp(w, k, current_best_order, remaining_time, winner_rate, thread_seed, atomic_swaps, &global_tracker);
            } else {
                thread_results[t] = timed_attempt_swap_can_dfs(w, k, current_best_order, remaining_time, winner_rate, thread_seed, atomic_swaps, &global_tracker);
            }
        });
    }

    while (true) {
        std::this_thread::sleep_for(std::chrono::milliseconds(static_cast<int>(report_interval_seconds * 1000)));
        auto t_cur = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(t_cur - t_start).count();
        if (elapsed >= remaining_time) break;

        cpp_int cur_best = global_tracker.get();
        double cur_d = calc_density(cur_best, k, w);
        double cur_fac = (w + 1) * cur_d;
        uint64_t swaps_now = atomic_swaps.load(std::memory_order_relaxed);

        std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << elapsed << "s / "
                  << std::setprecision(1) << remaining_time << "s] "
                  << "Current lowest canonical binary density: " << std::setprecision(6) << cur_d
                  << " (factor: " << std::setprecision(4) << cur_fac << ") | Swaps: " << swaps_now
                  << "    " << std::flush;
    }

    for (auto& worker : workers) {
        worker.join();
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

    for (const auto& r : thread_results) {
        if (r.best_gc_count < current_best_gc) {
            current_best_gc = r.best_gc_count;
            current_best_order = r.best_order;
        }
    }

    double final_d = calc_density(current_best_gc, k, w);
    double final_fac = (w + 1) * final_d;
    uint64_t final_swaps = atomic_swaps.load(std::memory_order_relaxed);

    std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << total_elapsed << "s / "
              << std::setprecision(1) << remaining_time << "s] "
              << "Lowest canonical binary density: " << std::setprecision(6) << final_d
              << " (factor: " << std::setprecision(4) << final_fac << ") | Swaps: " << final_swaps
              << "        \n";

    SwapperResult final_res;
    final_res.best_order = current_best_order;
    final_res.best_gc_count = current_best_gc;
    final_res.accepted_swaps = final_swaps;
    final_res.swap_time = total_elapsed;
    final_res.algorithm = winner;
    return final_res;
}

// ============================================================================
// Parallel GreedyCan Execution (Top Orders Tracker)
// ============================================================================

std::vector<Result> parallel_run_top_canonical(Config& config, uint32_t W, uint32_t K, uint32_t top_count) {
    ensure_init_lists(W, K);
    auto [gc_init, nongc_init, ans_init] = load_init_lists(W, K);

    uint32_t threads = config.n_cores > 0 ? config.n_cores : std::thread::hardware_concurrency();
    if (threads < 1) threads = 1;

    uint32_t total_runs = config.greedyE_runs;
    uint32_t runs_per_thread = total_runs / threads;
    uint32_t remaining = total_runs % threads;

    std::mutex mtx;
    std::vector<Result> top_results;
    std::atomic<uint64_t> completed_runs{ 0 };
    std::atomic<uint64_t> global_best_gc{ UINT64_MAX };

    auto add_result = [&](const std::vector<uint64_t>& ans, cpp_int gc_count, double alpha) {
        std::lock_guard<std::mutex> guard(mtx);
        for (const auto& item : top_results) {
            if (item.gc_count == gc_count && item.ans == ans) return;
        }
        if (top_results.size() < top_count) {
            top_results.push_back({ ans, gc_count, alpha });
            std::sort(top_results.begin(), top_results.end(), [](const Result& a, const Result& b) {
                return a.gc_count < b.gc_count;
            });
            global_best_gc.store(static_cast<uint64_t>(top_results.front().gc_count), std::memory_order_relaxed);
        } else if (gc_count < top_results.back().gc_count) {
            top_results.back() = { ans, gc_count, alpha };
            std::sort(top_results.begin(), top_results.end(), [](const Result& a, const Result& b) {
                return a.gc_count < b.gc_count;
            });
            global_best_gc.store(static_cast<uint64_t>(top_results.front().gc_count), std::memory_order_relaxed);
        }
    };

    auto t_start = std::chrono::high_resolution_clock::now();
    std::vector<std::thread> workers;

    for (uint32_t t = 0; t < threads; ++t) {
        uint32_t iters = runs_per_thread + (t < remaining ? 1 : 0);
        workers.emplace_back([&, iters]() {
            for (uint32_t i = 0; i < iters; ++i) {
                double alpha = sample_alpha(config);
                auto [can_ans, can_gc] = greedycan(W, K, alpha, gc_init, nongc_init, ans_init);
                add_result(can_ans, can_gc, alpha);
                completed_runs.fetch_add(1, std::memory_order_relaxed);
            }
        });
    }

    double report_interval = config.report_interval_seconds;
    while (true) {
        std::this_thread::sleep_for(std::chrono::milliseconds(static_cast<int>(report_interval * 1000)));
        uint64_t done = completed_runs.load(std::memory_order_relaxed);
        auto t_cur = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(t_cur - t_start).count();
        double pct = (total_runs > 0) ? (100.0 * done / total_runs) : 100.0;

        uint64_t best_raw = global_best_gc.load(std::memory_order_relaxed);
        if (best_raw != UINT64_MAX) {
            double cur_d = calc_density(best_raw, K, W);
            double cur_fac = (W + 1) * cur_d;
            std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << elapsed << "s] "
                      << "GreedyCan Runs: " << done << " / " << total_runs 
                      << " (" << std::setprecision(1) << pct << "%) | "
                      << "Current lowest canonical binary density: " << std::setprecision(6) << cur_d 
                      << " (factor: " << std::setprecision(4) << cur_fac << ")    " << std::flush;
        }
        if (done >= total_runs) break;
    }

    for (auto& w : workers) {
        w.join();
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

    uint64_t best_raw = global_best_gc.load(std::memory_order_relaxed);
    double final_d = (best_raw != UINT64_MAX) ? calc_density(best_raw, K, W) : 0.0;
    double final_fac = (W + 1) * final_d;

    std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << total_elapsed << "s] "
              << "GreedyCan Runs: " << total_runs << " / " << total_runs 
              << " (100.0%) | Lowest canonical binary density: " << std::setprecision(6) << final_d 
              << " (factor: " << std::setprecision(4) << final_fac << ")        \n";

    return top_results;
}

// ============================================================================
// Multi-Candidate Multi-Attempt Canonical Swapper
// ============================================================================

void run_swapper_can_multi_candidates(std::vector<CandidateOrder>& candidates,
                                     uint32_t attempts_per_candidate,
                                     double duration_minutes_per_attempt,
                                     uint32_t w, uint32_t k,
                                     uint32_t n_cores,
                                     double report_interval_seconds) {
    if (candidates.empty() || attempts_per_candidate == 0 || duration_minutes_per_attempt <= 0.0) return;

    uint32_t threads = n_cores > 0 ? n_cores : std::thread::hardware_concurrency();
    if (threads < 1) threads = 1;

    struct SwapperJob {
        size_t candidate_idx;
        uint32_t attempt_id;
    };

    std::vector<SwapperJob> jobs;
    for (size_t c = 0; c < candidates.size(); ++c) {
        for (uint32_t a = 0; a < attempts_per_candidate; ++a) {
            jobs.push_back({ c, a });
        }
    }

    if (jobs.size() % threads != 0) {
        size_t remainder = threads - (jobs.size() % threads);
        for (size_t i = 0; i < remainder; ++i) {
            size_t c_idx = i % candidates.size();
            jobs.push_back({ c_idx, static_cast<uint32_t>(attempts_per_candidate + (i / candidates.size())) });
        }
    }

    std::random_device rd;
    std::mt19937 g(rd());
    std::shuffle(jobs.begin(), jobs.end(), g);

    std::cout << "\n======================================================\n";
    std::cout << " Canonical Swapper Multi-Candidate Optimization\n";
    std::cout << " Candidates:         " << candidates.size() << "\n";
    std::cout << " Total Swapper Runs: " << jobs.size() << " (distributed across " << threads << " threads)\n";
    std::cout << " Time per Attempt:   " << duration_minutes_per_attempt << " minutes\n";
    std::cout << "======================================================\n";

    double duration_seconds = duration_minutes_per_attempt * 60.0;

    // Calibrate on candidate 0
    std::cout << "Calibrating 1s on Candidate 0 to select optimal canonical algorithm...\n";
    SwapperBenchmarkComparison comp = benchmark_both_canonical_swappers(candidates[0].order, w, k, true);
    std::string winner_algo = comp.winner;
    if (winner_algo == "none") winner_algo = "swap_can_dfs";
    double winner_rate = comp.winner_rate;

    GlobalBestTracker tracker(candidates[0].gc_count, (w + k > 62));
    for (const auto& c : candidates) tracker.update(c.gc_count);

    std::atomic<uint64_t> completed_jobs{ 0 };
    std::atomic<uint64_t> total_swaps{ 0 };
    std::atomic<size_t> next_job_idx{ 0 };

    struct BestPerCandidate {
        std::mutex mtx;
        std::vector<uint64_t> best_order;
        cpp_int best_gc_count = 0;
    };

    std::vector<BestPerCandidate> best_per_candidate(candidates.size());
    for (size_t c = 0; c < candidates.size(); ++c) {
        best_per_candidate[c].best_order = candidates[c].order;
        best_per_candidate[c].best_gc_count = candidates[c].gc_count;
    }

    auto t_start = std::chrono::high_resolution_clock::now();
    std::vector<std::thread> workers;

    for (uint32_t t = 0; t < threads; ++t) {
        workers.emplace_back([&, t]() {
            while (true) {
                size_t job_idx = next_job_idx.fetch_add(1, std::memory_order_relaxed);
                if (job_idx >= jobs.size()) break;

                const auto& job = jobs[job_idx];
                std::vector<uint64_t> start_order;
                {
                    std::lock_guard<std::mutex> guard(best_per_candidate[job.candidate_idx].mtx);
                    start_order = best_per_candidate[job.candidate_idx].best_order;
                }

                uint64_t seed = 20011ULL * (t + 1) + 5003ULL * (job_idx + 1);
                SwapperResult res;
                if (winner_algo == "swap_can_dp") {
                    res = timed_attempt_swap_can_dp(w, k, start_order, duration_seconds, winner_rate, seed, total_swaps, &tracker);
                } else {
                    res = timed_attempt_swap_can_dfs(w, k, start_order, duration_seconds, winner_rate, seed, total_swaps, &tracker);
                }

                {
                    std::lock_guard<std::mutex> guard(best_per_candidate[job.candidate_idx].mtx);
                    if (res.best_gc_count < best_per_candidate[job.candidate_idx].best_gc_count) {
                        best_per_candidate[job.candidate_idx].best_gc_count = res.best_gc_count;
                        best_per_candidate[job.candidate_idx].best_order = res.best_order;
                    }
                }

                tracker.update(res.best_gc_count);
                completed_jobs.fetch_add(1, std::memory_order_relaxed);
            }
        });
    }

    while (true) {
        std::this_thread::sleep_for(std::chrono::milliseconds(static_cast<int>(report_interval_seconds * 1000)));
        uint64_t done = completed_jobs.load(std::memory_order_relaxed);
        if (done >= jobs.size()) break;

        auto t_cur = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(t_cur - t_start).count();
        double pct = (100.0 * done) / jobs.size();

        cpp_int cur_best = tracker.get();
        double cur_d = calc_density(cur_best, k, w);
        double cur_fac = (w + 1) * cur_d;
        uint64_t cur_swaps = total_swaps.load(std::memory_order_relaxed);

        std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << elapsed << "s] "
                  << "Swapper Runs: " << done << " / " << jobs.size() 
                  << " (" << std::setprecision(1) << pct << "%) | "
                  << "Current lowest canonical binary density: " << std::setprecision(6) << cur_d 
                  << " (factor: " << std::setprecision(4) << cur_fac << ") | Swaps: " << cur_swaps
                  << "    " << std::flush;
    }

    for (auto& worker : workers) {
        worker.join();
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

    cpp_int final_best_gc = tracker.get();
    double final_d = calc_density(final_best_gc, k, w);
    double final_fac = (w + 1) * final_d;
    uint64_t total_swaps_count = total_swaps.load(std::memory_order_relaxed);

    std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << total_elapsed << "s] "
              << "Swapper Runs: " << jobs.size() << " / " << jobs.size() 
              << " (100.0%) | Lowest canonical binary density: " << std::setprecision(6) << final_d 
              << " (factor: " << std::setprecision(4) << final_fac << ") | Swaps: " << total_swaps_count
              << "        \n";

    for (size_t c = 0; c < candidates.size(); ++c) {
        candidates[c].order = best_per_candidate[c].best_order;
        candidates[c].gc_count = best_per_candidate[c].best_gc_count;
        candidates[c].binary_density = calc_density(candidates[c].gc_count, k, w);
        candidates[c].binary_factor = (w + 1) * candidates[c].binary_density;
        candidates[c].rev_factor = candidates[c].binary_factor;
        candidates[c].dna_upper_bound = candidates[c].binary_density;
        candidates[c].dna_factor = candidates[c].binary_factor;
    }

    std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
        return a.gc_count < b.gc_count;
    });
}
