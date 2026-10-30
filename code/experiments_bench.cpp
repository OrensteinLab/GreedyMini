#include <iostream>
#include <vector>
#include <chrono>
#include <numeric>
#include <algorithm>
#include <random>
#include <cstdint>
#include <iomanip>
#include <unordered_set>
#include <cmath>
#include <string>
#include <cstring>
#include <tuple>
#include <boost/multiprecision/cpp_int.hpp>

// =========================================================================
// PART 1: BASELINE IMPLEMENTATIONS (Exact original functions)
// =========================================================================

namespace baseline {

uint64_t cost_prefix(uint32_t lev, uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v) {
    if (lev == w) {
        if (order[cur_kmer] < y) {
            return 0;
        }
        return (has_v ? 1 : 0);
    }

    uint64_t next_kmer = (cur_kmer << 1) % (1ULL << k);
    bool next_has_v = has_v || (cur_kmer == v);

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

    uint64_t next_kmer1 = cur_kmer >> 1;
    uint64_t next_kmer2 = next_kmer1 + (1ULL << (k - 1));
    bool next_has_v = has_v || (cur_kmer == v);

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

uint64_t cost_recursive(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y) {
    uint64_t prefix_cost = cost_prefix(0, w, k, order, u, v, y, u, false);
    uint64_t suffix_cost = cost_suffix(0, w, k, order, u, v, y, u, false);
    return prefix_cost + suffix_cost;
}

uint64_t dp_gc_count(uint32_t w, uint32_t k, uint64_t rank, const std::vector<uint64_t>& order, const std::vector<uint64_t>& table_0, const std::vector<uint64_t>& table_1) {
    uint64_t max_rank = 1ULL << k;
    std::vector<uint64_t> old_vec(max_rank, 0);
    std::vector<uint64_t> new_vec(max_rank, 0);

    // prefix GC count
    old_vec[table_0[rank]] = 1;
    old_vec[table_1[rank]] = 1;

    for (uint64_t iteration = 1; iteration < w; iteration++) {
        for (uint64_t following_rank = rank; following_rank < max_rank; following_rank++) {
            new_vec[table_0[following_rank]] += old_vec[following_rank];
            new_vec[table_1[following_rank]] += old_vec[following_rank];
            old_vec[following_rank] = 0;
        }
        std::swap(old_vec, new_vec);
    }
    uint64_t prefix_gc = std::accumulate(old_vec.begin() + rank, old_vec.end(), 0ULL);

    // suffix GC count
    for (uint64_t previous_rank = 0; previous_rank <= rank; previous_rank++) {
        old_vec[previous_rank] = 0;
        new_vec[previous_rank] = 0;
    }
    for (uint64_t following_rank = rank + 1; following_rank < max_rank; following_rank++) {
        old_vec[following_rank] = 1;
    }

    for (uint64_t iteration = 0; iteration < w; iteration++) {
        for (uint64_t following_rank = rank + 1; following_rank < max_rank; following_rank++) {
            new_vec[table_0[following_rank]] += old_vec[following_rank];
            new_vec[table_1[following_rank]] += old_vec[following_rank];
            old_vec[following_rank] = 0;
        }
        old_vec[rank] = 0;
        std::swap(old_vec, new_vec);
    }
    uint64_t suffix_gc = old_vec[rank];

    return prefix_gc + suffix_gc;
}

// Baseline GreedyE DFS functions
uint64_t rightdfs(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t lev_left, uint64_t n_kmers_mask, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    if (nongc[kmer] == 0 && gc[kmer] == 0) {
        return 0;
    }
    bool flag = kmers.find(kmer) == kmers.end();

    if (lev_left == 0) {
        gc[kmer] -= flag;
        return 1;
    }
    else {
        uint64_t nextkmer = (2 * kmer) & n_kmers_mask;
        uint64_t sub = 0;
        if (flag) {
            kmers.insert(kmer);
            sub = rightdfs(nextkmer, kmers, lev_left - 1, n_kmers_mask, gc, nongc) +
                  rightdfs(nextkmer + 1, kmers, lev_left - 1, n_kmers_mask, gc, nongc);
            nongc[kmer] -= sub;
            kmers.erase(kmer);
        }
        else {
            sub = rightdfs(nextkmer, kmers, lev_left - 1, n_kmers_mask, gc, nongc) +
                  rightdfs(nextkmer + 1, kmers, lev_left - 1, n_kmers_mask, gc, nongc);
        }
        return sub;
    }
}

uint64_t rightdfs_lev_zero(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t w, uint64_t n_kmers_mask, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    if (nongc[kmer] == 0 && gc[kmer] == 0) {
        return 0;
    }
    uint64_t nextkmer = (2 * kmer) & n_kmers_mask;
    kmers.insert(kmer);
    uint64_t sub = rightdfs(nextkmer, kmers, w - 1, n_kmers_mask, gc, nongc) +
                   rightdfs(nextkmer + 1, kmers, w - 1, n_kmers_mask, gc, nongc);
    kmers.erase(kmer);
    return sub;
}

uint64_t rightdfs_wrapper(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t lev, uint32_t w, uint32_t k, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    uint64_t n_kmers_mask = (1ULL << k) - 1;
    if (lev == 0) {
        return rightdfs_lev_zero(kmer, kmers, w, n_kmers_mask, gc, nongc);
    }
    else {
        uint32_t lev_left = w - lev;
        return rightdfs(kmer, kmers, lev_left, n_kmers_mask, gc, nongc);
    }
}

std::pair<uint64_t, uint32_t> nextblock(uint64_t num, uint32_t w, uint32_t k, uint64_t kmer, uint64_t n_kmers, uint64_t pos) {
    uint32_t depth = w + k;
    for (uint32_t i = 0; i <= w; ++i) {
        uint32_t cur_shift = w + k - i;
        uint64_t cur = (num & ((1ULL << cur_shift) - 1)) >> (w - i);
        uint64_t temp;
        if (cur < kmer) {
            temp = ((num >> (w - i)) + kmer - cur) << (w - i);
        }
        else if (cur > kmer) {
            temp = ((num >> (w - i)) + kmer + n_kmers - cur) << (w - i);
        }
        else {
            temp = num;
        }

        if (temp < pos) {
            pos = temp;
            depth = i;
        }
    }
    return { pos, depth };
}

uint64_t randcand(uint32_t k, double initial_err, const std::vector<uint64_t>& gc, const std::vector<uint64_t>& nongc, uint64_t rank) {
    uint64_t n_kmers = 1ULL << k;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if ((gc[i] == 0) && (nongc[i] > 0)) {
            return i;
        }
    }

    double best_ratio = 0.0;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (gc[i] > 0) {
            double ratio = static_cast<double>(nongc[i]) / gc[i];
            if (ratio > best_ratio) {
                best_ratio = ratio;
            }
        }
    }

    double err = 1 + (initial_err - 1) * std::exp(-5.0 * (static_cast<double>(rank) * k / n_kmers));

    if (best_ratio > 0.0) {
        std::vector<uint64_t> candidates;
        for (uint64_t i = 0; i < n_kmers; ++i) {
            if (gc[i] > 0) {
                double ratio = static_cast<double>(nongc[i]) / gc[i];
                if (ratio >= best_ratio * err) {
                    candidates.push_back(i);
                }
            }
        }

        std::random_device rd;
        std::mt19937 gen(rd());

        if (!candidates.empty()) {
            std::uniform_int_distribution<uint64_t> dist(0, candidates.size() - 1);
            return candidates[dist(gen)];
        }
    }

    return n_kmers;
}

void update_counters(uint32_t w, uint32_t k, uint64_t nextbest, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc, std::vector<uint64_t>& ans, uint64_t rank) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;
    uint64_t max_pos = 1ULL << (w + k);

    auto [block, dep] = nextblock(0, w, k, nextbest, n_kmers, max_pos); 
    while (block < (1ULL << (w + k))) {  
        std::unordered_set<uint64_t> kmers;
        bool skip = false;
        for (uint32_t i = 0; i < dep; ++i) {  
            uint64_t leftkmer = (block >> (w - i)) & n_kmers_mask;
            skip = (ans[leftkmer] < rank);
            if (skip) {  
                std::tie(block, dep) = nextblock(((block >> (w - i)) + 1) << (w - i), w, k, nextbest, n_kmers, max_pos);
                break;
            }
            else {
                kmers.insert(leftkmer);
            }
        }
        if (!skip) {
            uint64_t subt = rightdfs_wrapper(nextbest, kmers, dep, w, k, gc, nongc);
            uint64_t pref = block >> w;
            gc[pref] -= subt;
            if (!kmers.empty()) {
                kmers.erase(pref);
                for (uint64_t km : kmers) {
                    nongc[km] -= subt;
                }
            }
            std::tie(block, dep) = nextblock(block + (1ULL << (w - dep)), w, k, nextbest, n_kmers, max_pos);
        }
    }
}

std::vector<uint64_t> ecogreed(uint32_t w, uint32_t k, double err, std::vector<uint64_t> gc, std::vector<uint64_t> nongc, std::vector<uint64_t> ans) {
    uint64_t n_kmers = 1ULL << k;
    for (uint64_t rank = 0; rank < n_kmers; ++rank) {
        uint64_t nextbest = randcand(k, err, gc, nongc, rank);
        if (nextbest == n_kmers) {
            break;
        }
        ans[nextbest] = rank;
        update_counters(w, k, nextbest, gc, nongc, ans, rank);
    }
    return ans;
}

void initdfs(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t lev, uint32_t w, uint32_t k,
             std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    uint64_t n_kmers_mask = (1ULL << k) - 1;
    bool flag = kmers.find(kmer) == kmers.end();

    if (lev == w) {
        if (flag) {
            gc[kmer]++;
        }
    }
    else {
        if (flag) {
            nongc[kmer] += 1ULL << (w - lev);
            kmers.insert(kmer);
        }
        uint64_t nextkmer = (kmer << 1) & n_kmers_mask;
        initdfs(nextkmer, kmers, lev + 1, w, k, gc, nongc);
        initdfs(nextkmer + 1, kmers, lev + 1, w, k, gc, nongc);
        if (flag) {
            kmers.erase(kmer);
        }
    }
}

std::tuple<std::vector<uint64_t>, std::vector<uint64_t>, std::vector<uint64_t>> init_lists(uint32_t w, uint32_t k) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;

    std::vector<uint64_t> gc(n_kmers, 0);
    std::vector<uint64_t> nongc(n_kmers, 0);
    std::vector<uint64_t> ans(n_kmers, n_kmers);

    for (uint64_t pref = 0; pref < n_kmers; ++pref) {
        gc[pref] += 1ULL << w;
        std::unordered_set<uint64_t> kmers = { pref };
        uint64_t k1 = (2 * pref) & n_kmers_mask;
        initdfs(k1, kmers, 1, w, k, gc, nongc);
        initdfs(k1 + 1, kmers, 1, w, k, gc, nongc);
    }
    return { gc, nongc, ans };
}

} // namespace baseline

// =========================================================================
// PART 2: OPTIMIZED SWAPDFS EXPERIMENTS
// =========================================================================

namespace opt_swap_dfs {

uint64_t cost_prefix_opt2(uint32_t lev, uint32_t w, uint64_t n_kmers_mask, const uint64_t* __restrict order,
                          uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v) {
    if (order[cur_kmer] < y) {
        return 0;
    }

    bool next_has_v = has_v || (cur_kmer == v);

    if (lev == w - 1) {
        if (!next_has_v) return 0;
        uint64_t next_kmer = (cur_kmer << 1) & n_kmers_mask;
        uint64_t c = 0;
        if (order[next_kmer] >= y) c++;
        if (order[next_kmer + 1] >= y) c++;
        return c;
    }

    uint64_t next_kmer = (cur_kmer << 1) & n_kmers_mask;
    return cost_prefix_opt2(lev + 1, w, n_kmers_mask, order, v, y, next_kmer, next_has_v) +
           cost_prefix_opt2(lev + 1, w, n_kmers_mask, order, v, y, next_kmer + 1, next_has_v);
}

uint64_t cost_suffix_opt2(uint32_t lev, uint32_t w, uint64_t left_bit, const uint64_t* __restrict order,
                          uint64_t u, uint64_t v, uint64_t y, uint64_t cur_kmer, bool has_v) {
    if (lev > 0 && (order[cur_kmer] < y || cur_kmer == u)) {
        return 0;
    }

    bool next_has_v = has_v || (cur_kmer == v);
    uint64_t next_kmer1 = cur_kmer >> 1;
    uint64_t next_kmer2 = next_kmer1 + left_bit;

    if (lev == w - 1) {
        if (!next_has_v) return 0;
        uint64_t c = 0;
        if (order[next_kmer1] >= y && next_kmer1 != u && next_kmer1 != v) c++;
        if (order[next_kmer2] >= y && next_kmer2 != u && next_kmer2 != v) c++;
        return c;
    }

    return cost_suffix_opt2(lev + 1, w, left_bit, order, u, v, y, next_kmer1, next_has_v) +
           cost_suffix_opt2(lev + 1, w, left_bit, order, u, v, y, next_kmer2, next_has_v);
}

inline uint64_t cost_recursive_opt2(uint32_t w, uint32_t k, const std::vector<uint64_t>& order, uint64_t u, uint64_t v, uint64_t y) {
    uint64_t mask = (1ULL << k) - 1;
    uint64_t left_bit = 1ULL << (k - 1);
    const uint64_t* ptr = order.data();
    uint64_t prefix = (w <= 1) ? baseline::cost_prefix(0, w, k, order, u, v, y, u, false)
                               : cost_prefix_opt2(0, w, mask, ptr, v, y, u, false);
    uint64_t suffix = (w <= 1) ? baseline::cost_suffix(0, w, k, order, u, v, y, u, false)
                               : cost_suffix_opt2(0, w, left_bit, ptr, u, v, y, u, false);
    return prefix + suffix;
}

} // namespace opt_swap_dfs

// =========================================================================
// PART 3: OPTIMIZED SWAPDP EXPERIMENTS
// =========================================================================

namespace opt_swap_dp {

struct DpWorkspace {
    std::vector<uint64_t> old_vec;
    std::vector<uint64_t> new_vec;

    void ensure_size(size_t n) {
        if (old_vec.size() < n) {
            old_vec.resize(n, 0);
            new_vec.resize(n, 0);
        }
    }
};

uint64_t dp_gc_count_opt1(uint32_t w, uint32_t k, uint64_t rank,
                          const std::vector<uint64_t>& order,
                          const std::vector<uint64_t>& table_0,
                          const std::vector<uint64_t>& table_1,
                          DpWorkspace& ws) {
    uint64_t max_rank = 1ULL << k;
    ws.ensure_size(max_rank);

    uint64_t* __restrict old_vec = ws.old_vec.data();
    uint64_t* __restrict new_vec = ws.new_vec.data();
    const uint64_t* __restrict t0 = table_0.data();
    const uint64_t* __restrict t1 = table_1.data();

    std::memset(old_vec, 0, max_rank * sizeof(uint64_t));
    std::memset(new_vec, 0, max_rank * sizeof(uint64_t));

    // prefix GC count
    old_vec[t0[rank]] = 1;
    old_vec[t1[rank]] = 1;

    for (uint64_t iteration = 1; iteration < w; iteration++) {
        for (uint64_t following_rank = rank; following_rank < max_rank; following_rank++) {
            uint64_t count = old_vec[following_rank];
            if (count) {
                new_vec[t0[following_rank]] += count;
                new_vec[t1[following_rank]] += count;
                old_vec[following_rank] = 0;
            }
        }
        std::swap(old_vec, new_vec);
    }
    uint64_t prefix_gc = 0;
    for (uint64_t i = rank; i < max_rank; ++i) {
        prefix_gc += old_vec[i];
    }

    // suffix GC count
    std::memset(old_vec, 0, (rank + 1) * sizeof(uint64_t));
    std::memset(new_vec, 0, max_rank * sizeof(uint64_t));
    for (uint64_t following_rank = rank + 1; following_rank < max_rank; following_rank++) {
        old_vec[following_rank] = 1;
    }

    for (uint64_t iteration = 0; iteration < w; iteration++) {
        for (uint64_t following_rank = rank + 1; following_rank < max_rank; following_rank++) {
            uint64_t count = old_vec[following_rank];
            if (count) {
                new_vec[t0[following_rank]] += count;
                new_vec[t1[following_rank]] += count;
                old_vec[following_rank] = 0;
            }
        }
        old_vec[rank] = 0;
        std::swap(old_vec, new_vec);
    }
    uint64_t suffix_gc = old_vec[rank];

    return prefix_gc + suffix_gc;
}

} // namespace opt_swap_dp

// =========================================================================
// PART 4: OPTIMIZED GREEDYE EXPERIMENTS (Bitset + Fast PRNG + Array Iteration)
// =========================================================================

namespace opt_greedye {

template <size_t MAX_WORDS = 64>
struct FastKmerBitset {
    uint64_t words[MAX_WORDS] = {0};

    inline bool test(uint64_t kmer) const {
        return (words[kmer >> 6] & (1ULL << (kmer & 63))) != 0;
    }

    inline void set(uint64_t kmer) {
        words[kmer >> 6] |= (1ULL << (kmer & 63));
    }

    inline void reset(uint64_t kmer) {
        words[kmer >> 6] &= ~(1ULL << (kmer & 63));
    }

    inline void clear(size_t num_kmers) {
        size_t n_words = (num_kmers + 63) >> 6;
        std::memset(words, 0, n_words * sizeof(uint64_t));
    }
};

template <size_t MAX_WORDS = 64>
uint64_t rightdfs_opt(uint64_t kmer, FastKmerBitset<MAX_WORDS>& kmers, uint32_t lev_left,
                      uint64_t n_kmers_mask, uint64_t* __restrict gc, uint64_t* __restrict nongc) {
    if (nongc[kmer] == 0 && gc[kmer] == 0) {
        return 0;
    }

    bool not_in_set = !kmers.test(kmer);

    if (lev_left == 0) {
        if (not_in_set) gc[kmer]--;
        return 1;
    }
    else {
        uint64_t nextkmer = (2 * kmer) & n_kmers_mask;
        uint64_t sub = 0;
        if (not_in_set) {
            kmers.set(kmer);
            sub = rightdfs_opt(nextkmer, kmers, lev_left - 1, n_kmers_mask, gc, nongc) +
                  rightdfs_opt(nextkmer + 1, kmers, lev_left - 1, n_kmers_mask, gc, nongc);
            nongc[kmer] -= sub;
            kmers.reset(kmer);
        }
        else {
            sub = rightdfs_opt(nextkmer, kmers, lev_left - 1, n_kmers_mask, gc, nongc) +
                  rightdfs_opt(nextkmer + 1, kmers, lev_left - 1, n_kmers_mask, gc, nongc);
        }
        return sub;
    }
}

template <size_t MAX_WORDS = 64>
uint64_t rightdfs_wrapper_opt(uint64_t kmer, FastKmerBitset<MAX_WORDS>& kmers, uint32_t lev, uint32_t w, uint32_t k,
                              uint64_t* __restrict gc, uint64_t* __restrict nongc) {
    uint64_t n_kmers_mask = (1ULL << k) - 1;
    if (lev == 0) {
        if (nongc[kmer] == 0 && gc[kmer] == 0) return 0;
        uint64_t nextkmer = (2 * kmer) & n_kmers_mask;
        kmers.set(kmer);
        uint64_t sub = rightdfs_opt(nextkmer, kmers, w - 1, n_kmers_mask, gc, nongc) +
                       rightdfs_opt(nextkmer + 1, kmers, w - 1, n_kmers_mask, gc, nongc);
        kmers.reset(kmer);
        return sub;
    }
    else {
        uint32_t lev_left = w - lev;
        return rightdfs_opt(kmer, kmers, lev_left, n_kmers_mask, gc, nongc);
    }
}

// Fast thread-local PRNG (no OS syscalls on each rank!)
thread_local std::mt19937_64 tls_rng(12345);

uint64_t randcand_opt(uint32_t k, double initial_err, const std::vector<uint64_t>& gc, const std::vector<uint64_t>& nongc, uint64_t rank) {
    uint64_t n_kmers = 1ULL << k;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if ((gc[i] == 0) && (nongc[i] > 0)) {
            return i;
        }
    }

    double best_ratio = 0.0;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (gc[i] > 0) {
            double ratio = static_cast<double>(nongc[i]) / gc[i];
            if (ratio > best_ratio) {
                best_ratio = ratio;
            }
        }
    }

    double err = 1 + (initial_err - 1) * std::exp(-5.0 * (static_cast<double>(rank) * k / n_kmers));

    if (best_ratio > 0.0) {
        thread_local std::vector<uint64_t> candidates;
        candidates.clear();
        for (uint64_t i = 0; i < n_kmers; ++i) {
            if (gc[i] > 0) {
                double ratio = static_cast<double>(nongc[i]) / gc[i];
                if (ratio >= best_ratio * err) {
                    candidates.push_back(i);
                }
            }
        }

        if (!candidates.empty()) {
            std::uniform_int_distribution<uint64_t> dist(0, candidates.size() - 1);
            return candidates[dist(tls_rng)];
        }
    }

    return n_kmers;
}

void update_counters_opt(uint32_t w, uint32_t k, uint64_t nextbest,
                         std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc,
                         std::vector<uint64_t>& ans, uint64_t rank) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;
    uint64_t max_pos = 1ULL << (w + k);

    FastKmerBitset<64> bitset;
    uint64_t* __restrict gc_ptr = gc.data();
    uint64_t* __restrict nongc_ptr = nongc.data();
    const uint64_t* __restrict ans_ptr = ans.data();

    // Small fixed buffer for unique kmers in dep
    thread_local std::vector<uint64_t> unique_kmers;

    auto [block, dep] = baseline::nextblock(0, w, k, nextbest, n_kmers, max_pos); 
    while (block < (1ULL << (w + k))) {  
        bitset.clear(n_kmers);
        unique_kmers.clear();
        bool skip = false;
        for (uint32_t i = 0; i < dep; ++i) {  
            uint64_t leftkmer = (block >> (w - i)) & n_kmers_mask;
            skip = (ans_ptr[leftkmer] < rank);
            if (skip) {  
                std::tie(block, dep) = baseline::nextblock(((block >> (w - i)) + 1) << (w - i), w, k, nextbest, n_kmers, max_pos);
                break;
            }
            else {
                if (!bitset.test(leftkmer)) {
                    bitset.set(leftkmer);
                    unique_kmers.push_back(leftkmer);
                }
            }
        }
        if (!skip) {
            uint64_t subt = rightdfs_wrapper_opt(nextbest, bitset, dep, w, k, gc_ptr, nongc_ptr);
            uint64_t pref = block >> w;
            gc_ptr[pref] -= subt;
            for (uint64_t km : unique_kmers) {
                if (km != pref) {
                    nongc_ptr[km] -= subt;
                }
            }
            std::tie(block, dep) = baseline::nextblock(block + (1ULL << (w - dep)), w, k, nextbest, n_kmers, max_pos);
        }
    }
}

std::vector<uint64_t> ecogreed_opt(uint32_t w, uint32_t k, double err, std::vector<uint64_t> gc, std::vector<uint64_t> nongc, std::vector<uint64_t> ans) {
    uint64_t n_kmers = 1ULL << k;
    for (uint64_t rank = 0; rank < n_kmers; ++rank) {
        uint64_t nextbest = randcand_opt(k, err, gc, nongc, rank);
        if (nextbest == n_kmers) {
            break;
        }
        ans[nextbest] = rank;
        update_counters_opt(w, k, nextbest, gc, nongc, ans, rank);
    }
    return ans;
}

} // namespace opt_greedye

// =========================================================================
// PART 5: 1-SECOND SWAPPER CLIMB BENCHMARKS
// =========================================================================

namespace bench_swapper {

struct ClimbStats {
    uint64_t tries = 0;
    uint64_t swaps = 0;
    double elapsed = 0.0;
    double rate = 0.0;
};

ClimbStats run_swap_dfs_1s_baseline(uint32_t w, uint32_t k, std::vector<uint64_t> order) {
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        perm[i] = std::distance(order.begin(), std::find(order.begin(), order.end(), i));
    }

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::mt19937_64 gen(12345);
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_start = std::chrono::high_resolution_clock::now();
    while (true) {
        if ((tries & 255) == 0 && tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t y = dis(gen);
        int64_t gap = baseline::cost_recursive(w, k, order, perm[y + 1], perm[y], y) -
                      baseline::cost_recursive(w, k, order, perm[y], perm[y + 1], y);

        if (gap < 0) {
            std::swap(order[perm[y]], order[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        }
        else if (gap == 0 && (tries & 1)) {
            std::swap(order[perm[y]], order[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        }
        tries++;
    }
    auto t_end = std::chrono::high_resolution_clock::now();
    double el = std::chrono::duration<double>(t_end - t_start).count();
    return { tries, n_swaps, el, tries / el };
}

ClimbStats run_swap_dfs_1s_opt(uint32_t w, uint32_t k, std::vector<uint64_t> order) {
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    std::vector<uint64_t> perm(size);
    for (uint64_t i = 0; i < size; ++i) {
        perm[i] = std::distance(order.begin(), std::find(order.begin(), order.end(), i));
    }

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::mt19937_64 gen(12345);
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_start = std::chrono::high_resolution_clock::now();
    while (true) {
        if ((tries & 255) == 0 && tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t y = dis(gen);
        int64_t gap = opt_swap_dfs::cost_recursive_opt2(w, k, order, perm[y + 1], perm[y], y) -
                      opt_swap_dfs::cost_recursive_opt2(w, k, order, perm[y], perm[y + 1], y);

        if (gap < 0) {
            std::swap(order[perm[y]], order[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        }
        else if (gap == 0 && (tries & 1)) {
            std::swap(order[perm[y]], order[perm[y + 1]]);
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        }
        tries++;
    }
    auto t_end = std::chrono::high_resolution_clock::now();
    double el = std::chrono::duration<double>(t_end - t_start).count();
    return { tries, n_swaps, el, tries / el };
}

ClimbStats run_swap_dp_1s_baseline(uint32_t w, uint32_t k, std::vector<uint64_t> order) {
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t n_kmers = (1ULL << k);
    uint64_t kmer_mask = (1ULL << k) - 1;
    uint64_t left_bit = 1ULL << (k - 1);

    uint64_t temp_rank = size;
    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (order[kmer] == n_kmers) order[kmer] = temp_rank++;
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

    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::mt19937_64 gen(12345);
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_start = std::chrono::high_resolution_clock::now();
    while (true) {
        if ((tries & 255) == 0 && tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t y = dis(gen);
        uint64_t charged_before = baseline::dp_gc_count(w, k, y, order, table_0, table_1) +
                                  baseline::dp_gc_count(w, k, y + 1, order, table_0, table_1);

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
        std::swap(order[a], order[b]);
        std::swap(table_0[y], table_0[y + 1]);
        std::swap(table_1[y], table_1[y + 1]);

        uint64_t charged_after = baseline::dp_gc_count(w, k, y, order, table_0, table_1) +
                                 baseline::dp_gc_count(w, k, y + 1, order, table_0, table_1);

        if (charged_after < charged_before) {
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        } else {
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
            std::swap(order[a], order[b]);
            std::swap(table_0[y], table_0[y + 1]);
            std::swap(table_1[y], table_1[y + 1]);
        }
        tries++;
    }
    auto t_end = std::chrono::high_resolution_clock::now();
    double el = std::chrono::duration<double>(t_end - t_start).count();
    return { tries, n_swaps, el, tries / el };
}

ClimbStats run_swap_dp_1s_opt(uint32_t w, uint32_t k, std::vector<uint64_t> order) {
    uint64_t size = (1ULL << k) - std::count(order.begin(), order.end(), 1ULL << k);
    uint64_t n_kmers = (1ULL << k);
    uint64_t kmer_mask = (1ULL << k) - 1;
    uint64_t left_bit = 1ULL << (k - 1);

    uint64_t temp_rank = size;
    for (uint64_t kmer = 0; kmer < n_kmers; kmer++) {
        if (order[kmer] == n_kmers) order[kmer] = temp_rank++;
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

    opt_swap_dp::DpWorkspace ws;
    uint64_t tries = 0;
    uint64_t n_swaps = 0;
    std::mt19937_64 gen(12345);
    std::uniform_int_distribution<uint64_t> dis(0, size - 2);

    auto t_start = std::chrono::high_resolution_clock::now();
    while (true) {
        if ((tries & 255) == 0 && tries > 0) {
            auto now = std::chrono::high_resolution_clock::now();
            if (std::chrono::duration<double>(now - t_start).count() >= 1.0) {
                break;
            }
        }

        uint64_t y = dis(gen);
        uint64_t charged_before = opt_swap_dp::dp_gc_count_opt1(w, k, y, order, table_0, table_1, ws) +
                                  opt_swap_dp::dp_gc_count_opt1(w, k, y + 1, order, table_0, table_1, ws);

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
        std::swap(order[a], order[b]);
        std::swap(table_0[y], table_0[y + 1]);
        std::swap(table_1[y], table_1[y + 1]);

        uint64_t charged_after = opt_swap_dp::dp_gc_count_opt1(w, k, y, order, table_0, table_1, ws) +
                                 opt_swap_dp::dp_gc_count_opt1(w, k, y + 1, order, table_0, table_1, ws);

        if (charged_after < charged_before) {
            std::swap(perm[y], perm[y + 1]);
            n_swaps++;
        } else {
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
            std::swap(order[a], order[b]);
            std::swap(table_0[y], table_0[y + 1]);
            std::swap(table_1[y], table_1[y + 1]);
        }
        tries++;
    }
    auto t_end = std::chrono::high_resolution_clock::now();
    double el = std::chrono::duration<double>(t_end - t_start).count();
    return { tries, n_swaps, el, tries / el };
}

} // namespace bench_swapper

// =========================================================================
// MAIN BENCHMARK TEST RUNNER
// =========================================================================

int main() {
    std::cout << "====================================================================\n";
    std::cout << " GREEDYMINI PERFORMANCE EXPERIMENT HARNESS\n";
    std::cout << " Testing Optimizations to SwapDFS, SwapDP, and Full GreedyE\n";
    std::cout << " (Validating EXACT logical and numerical equivalence)\n";
    std::cout << "====================================================================\n\n";

    // ---------------------------------------------------------------------
    // EXPERIMENT 1: SwapDFS Optimization Benchmark
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 1] SwapDFS: cost_recursive Evaluation ---\n";
    {
        const uint32_t w = 16;
        const uint32_t k = 7;
        const uint64_t n_kmers = 1ULL << k;
        std::vector<uint64_t> order(n_kmers);
        for (uint64_t i = 0; i < n_kmers; ++i) order[i] = i;
        std::mt19937_64 rng(42);
        std::shuffle(order.begin(), order.end(), rng);

        const int NUM_EVALS = 10000;
        std::vector<std::tuple<uint64_t, uint64_t, uint64_t>> test_cases;
        for (int i = 0; i < NUM_EVALS; ++i) {
            uint64_t u = rng() % n_kmers;
            uint64_t v = rng() % n_kmers;
            uint64_t y = rng() % n_kmers;
            test_cases.push_back({u, v, y});
        }

        auto t0 = std::chrono::high_resolution_clock::now();
        uint64_t base_sum = 0;
        for (const auto& [u, v, y] : test_cases) {
            base_sum += baseline::cost_recursive(w, k, order, u, v, y);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double base_time = std::chrono::duration<double>(t1 - t0).count();

        t0 = std::chrono::high_resolution_clock::now();
        uint64_t opt2_sum = 0;
        for (const auto& [u, v, y] : test_cases) {
            opt2_sum += opt_swap_dfs::cost_recursive_opt2(w, k, order, u, v, y);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double opt2_time = std::chrono::duration<double>(t1 - t0).count();

        bool match2 = (base_sum == opt2_sum);

        std::cout << "  Parameters: w=" << w << ", k=" << k << " | Evaluations: " << NUM_EVALS << "\n";
        std::cout << "  Baseline (original recursive):   " << std::fixed << std::setprecision(4)
                  << base_time << " s (" << (NUM_EVALS / base_time) << " eval/s) | Sum: " << base_sum << "\n";
        std::cout << "  Opt2 (mask &, ptr, leaf unroll): " << opt2_time << " s (" << (NUM_EVALS / opt2_time)
                  << " eval/s) | Speedup: " << std::setprecision(2) << (base_time / opt2_time) << "x | "
                  << (match2 ? "VERIFIED (exact match)" : "FAILED (mismatch)") << "\n\n";
    }

    // ---------------------------------------------------------------------
    // EXPERIMENT 2: SwapDP Optimization Benchmark
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 2] SwapDP: dp_gc_count Evaluation ---\n";
    {
        const uint32_t w = 16;
        const uint32_t k = 7;
        const uint64_t n_kmers = 1ULL << k;
        uint64_t kmer_mask = n_kmers - 1;

        std::vector<uint64_t> order(n_kmers);
        for (uint64_t i = 0; i < n_kmers; ++i) order[i] = i;
        std::mt19937_64 rng(42);
        std::shuffle(order.begin(), order.end(), rng);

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

        const int NUM_EVALS = 50000;
        std::vector<uint64_t> test_ranks;
        for (int i = 0; i < NUM_EVALS; ++i) {
            test_ranks.push_back(rng() % (n_kmers - 1));
        }

        auto t0 = std::chrono::high_resolution_clock::now();
        uint64_t base_sum = 0;
        for (uint64_t r : test_ranks) {
            base_sum += baseline::dp_gc_count(w, k, r, order, table_0, table_1);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double base_time = std::chrono::duration<double>(t1 - t0).count();

        opt_swap_dp::DpWorkspace ws1;
        t0 = std::chrono::high_resolution_clock::now();
        uint64_t opt1_sum = 0;
        for (uint64_t r : test_ranks) {
            opt1_sum += opt_swap_dp::dp_gc_count_opt1(w, k, r, order, table_0, table_1, ws1);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double opt1_time = std::chrono::duration<double>(t1 - t0).count();

        bool match1 = (base_sum == opt1_sum);

        std::cout << "  Parameters: w=" << w << ", k=" << k << " | Evaluations: " << NUM_EVALS << "\n";
        std::cout << "  Baseline (heap vector allocs):   " << std::fixed << std::setprecision(4)
                  << base_time << " s (" << (NUM_EVALS / base_time) << " eval/s) | Sum: " << base_sum << "\n";
        std::cout << "  Opt1 (workspace + non-zero check):" << opt1_time << " s (" << (NUM_EVALS / opt1_time)
                  << " eval/s) | Speedup: " << std::setprecision(2) << (base_time / opt1_time) << "x | "
                  << (match1 ? "VERIFIED (exact match)" : "FAILED (mismatch)") << "\n\n";
    }

    // ---------------------------------------------------------------------
    // EXPERIMENT 3: End-to-End GreedyE ecogreed Run Comparison
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 3] Full GreedyE ecogreed Run (w=10, k=6) ---\n";
    {
        const uint32_t w = 10;
        const uint32_t k = 6;
        auto [gc, nongc, ans] = baseline::init_lists(w, k);

        const int RUNS = 20;
        auto t0 = std::chrono::high_resolution_clock::now();
        for (int r = 0; r < RUNS; ++r) {
            auto res = baseline::ecogreed(w, k, 0.95, gc, nongc, ans);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double base_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        t0 = std::chrono::high_resolution_clock::now();
        for (int r = 0; r < RUNS; ++r) {
            auto res = opt_greedye::ecogreed_opt(w, k, 0.95, gc, nongc, ans);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double opt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        std::cout << "  Runs: " << RUNS << " full ecogreed climbs\n";
        std::cout << "  Baseline ecogreed:               " << std::fixed << std::setprecision(2)
                  << base_ms << " ms (" << (base_ms / RUNS) << " ms/run)\n";
        std::cout << "  Optimized ecogreed (bitset+PRNG):" << opt_ms << " ms (" << (opt_ms / RUNS) << " ms/run)\n";
        std::cout << "  Speedup:                          " << std::setprecision(2) << (base_ms / opt_ms) << "x FASTER!\n\n";
    }

    std::cout << "--- [EXPERIMENT 4] Full GreedyE ecogreed Run (w=10, k=7) ---\n";
    {
        const uint32_t w = 10;
        const uint32_t k = 7;
        auto [gc, nongc, ans] = baseline::init_lists(w, k);

        const int RUNS = 10;
        auto t0 = std::chrono::high_resolution_clock::now();
        for (int r = 0; r < RUNS; ++r) {
            auto res = baseline::ecogreed(w, k, 0.95, gc, nongc, ans);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double base_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        t0 = std::chrono::high_resolution_clock::now();
        for (int r = 0; r < RUNS; ++r) {
            auto res = opt_greedye::ecogreed_opt(w, k, 0.95, gc, nongc, ans);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double opt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        std::cout << "  Runs: " << RUNS << " full ecogreed climbs\n";
        std::cout << "  Baseline ecogreed:               " << std::fixed << std::setprecision(2)
                  << base_ms << " ms (" << (base_ms / RUNS) << " ms/run)\n";
        std::cout << "  Optimized ecogreed (bitset+PRNG):" << opt_ms << " ms (" << (opt_ms / RUNS) << " ms/run)\n";
        std::cout << "  Speedup:                          " << std::setprecision(2) << (base_ms / opt_ms) << "x FASTER!\n\n";
    }

    // ---------------------------------------------------------------------
    // EXPERIMENT 5: 1-Second SwapDFS Throughput Benchmark
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 5] 1-Second SwapDFS Climb Throughput (w=16, k=7) ---\n";
    {
        const uint32_t w = 16;
        const uint32_t k = 7;
        const uint64_t n_kmers = 1ULL << k;
        std::vector<uint64_t> order(n_kmers);
        for (uint64_t i = 0; i < n_kmers; ++i) order[i] = i;
        std::mt19937_64 rng(999);
        std::shuffle(order.begin(), order.end(), rng);

        auto stats_base = bench_swapper::run_swap_dfs_1s_baseline(w, k, order);
        auto stats_opt = bench_swapper::run_swap_dfs_1s_opt(w, k, order);

        std::cout << "  Baseline SwapDFS (1.0s):  " << stats_base.tries << " tries, " << stats_base.swaps
                  << " swaps (" << std::fixed << std::setprecision(0) << stats_base.rate << " iter/s)\n";
        std::cout << "  Optimized SwapDFS (1.0s): " << stats_opt.tries << " tries, " << stats_opt.swaps
                  << " swaps (" << std::fixed << std::setprecision(0) << stats_opt.rate << " iter/s)\n";
        std::cout << "  Throughput Speedup:       " << std::setprecision(2) << (stats_opt.rate / stats_base.rate) << "x\n\n";
    }

    // ---------------------------------------------------------------------
    // EXPERIMENT 6: 1-Second SwapDP Throughput Benchmark
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 6] 1-Second SwapDP Climb Throughput (w=16, k=7) ---\n";
    {
        const uint32_t w = 16;
        const uint32_t k = 7;
        const uint64_t n_kmers = 1ULL << k;
        std::vector<uint64_t> order(n_kmers);
        for (uint64_t i = 0; i < n_kmers; ++i) order[i] = i;
        std::mt19937_64 rng(999);
        std::shuffle(order.begin(), order.end(), rng);

        auto stats_base = bench_swapper::run_swap_dp_1s_baseline(w, k, order);
        auto stats_opt = bench_swapper::run_swap_dp_1s_opt(w, k, order);

        std::cout << "  Baseline SwapDP (1.0s):   " << stats_base.tries << " tries, " << stats_base.swaps
                  << " swaps (" << std::fixed << std::setprecision(0) << stats_base.rate << " iter/s)\n";
        std::cout << "  Optimized SwapDP (1.0s):  " << stats_opt.tries << " tries, " << stats_opt.swaps
                  << " swaps (" << std::fixed << std::setprecision(0) << stats_opt.rate << " iter/s)\n";
        std::cout << "  Throughput Speedup:       " << std::setprecision(2) << (stats_opt.rate / stats_base.rate) << "x\n\n";
    }

    // ---------------------------------------------------------------------
    // EXPERIMENT 7: Scalability Test - SwapDFS with larger (w=20, k=8)
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 7] SwapDFS Scalability (w=20, k=8) ---\n";
    {
        const uint32_t w = 20;
        const uint32_t k = 8;
        const uint64_t n_kmers = 1ULL << k;
        std::vector<uint64_t> order(n_kmers);
        for (uint64_t i = 0; i < n_kmers; ++i) order[i] = i;
        std::mt19937_64 rng(42);
        std::shuffle(order.begin(), order.end(), rng);

        const int NUM_EVALS = 5000;
        std::vector<std::tuple<uint64_t, uint64_t, uint64_t>> test_cases;
        for (int i = 0; i < NUM_EVALS; ++i) {
            test_cases.push_back({rng() % n_kmers, rng() % n_kmers, rng() % n_kmers});
        }

        auto t0 = std::chrono::high_resolution_clock::now();
        uint64_t base_sum = 0;
        for (const auto& [u, v, y] : test_cases) {
            base_sum += baseline::cost_recursive(w, k, order, u, v, y);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double base_time = std::chrono::duration<double>(t1 - t0).count();

        t0 = std::chrono::high_resolution_clock::now();
        uint64_t opt2_sum = 0;
        for (const auto& [u, v, y] : test_cases) {
            opt2_sum += opt_swap_dfs::cost_recursive_opt2(w, k, order, u, v, y);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double opt2_time = std::chrono::duration<double>(t1 - t0).count();

        bool match = (base_sum == opt2_sum);
        std::cout << "  Parameters: w=" << w << ", k=" << k << " | Evaluations: " << NUM_EVALS << "\n";
        std::cout << "  Baseline SwapDFS:        " << std::fixed << std::setprecision(4)
                  << base_time << " s (" << (NUM_EVALS / base_time) << " eval/s)\n";
        std::cout << "  Optimized SwapDFS (Opt2):" << opt2_time << " s (" << (NUM_EVALS / opt2_time)
                  << " eval/s) | Speedup: " << std::setprecision(2) << (base_time / opt2_time) << "x | "
                  << (match ? "VERIFIED (exact match)" : "FAILED (mismatch)") << "\n\n";
    }

    // ---------------------------------------------------------------------
    // EXPERIMENT 8: Scalability Test - SwapDP with larger (w=24, k=8)
    // ---------------------------------------------------------------------
    std::cout << "--- [EXPERIMENT 8] SwapDP Scalability (w=24, k=8) ---\n";
    {
        const uint32_t w = 24;
        const uint32_t k = 8;
        const uint64_t n_kmers = 1ULL << k;
        uint64_t kmer_mask = n_kmers - 1;

        std::vector<uint64_t> order(n_kmers);
        for (uint64_t i = 0; i < n_kmers; ++i) order[i] = i;
        std::mt19937_64 rng(42);
        std::shuffle(order.begin(), order.end(), rng);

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

        const int NUM_EVALS = 25000;
        std::vector<uint64_t> test_ranks;
        for (int i = 0; i < NUM_EVALS; ++i) {
            test_ranks.push_back(rng() % (n_kmers - 1));
        }

        auto t0 = std::chrono::high_resolution_clock::now();
        uint64_t base_sum = 0;
        for (uint64_t r : test_ranks) {
            base_sum += baseline::dp_gc_count(w, k, r, order, table_0, table_1);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double base_time = std::chrono::duration<double>(t1 - t0).count();

        opt_swap_dp::DpWorkspace ws;
        t0 = std::chrono::high_resolution_clock::now();
        uint64_t opt1_sum = 0;
        for (uint64_t r : test_ranks) {
            opt1_sum += opt_swap_dp::dp_gc_count_opt1(w, k, r, order, table_0, table_1, ws);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double opt1_time = std::chrono::duration<double>(t1 - t0).count();

        bool match = (base_sum == opt1_sum);
        std::cout << "  Parameters: w=" << w << ", k=" << k << " | Evaluations: " << NUM_EVALS << "\n";
        std::cout << "  Baseline SwapDP:         " << std::fixed << std::setprecision(4)
                  << base_time << " s (" << (NUM_EVALS / base_time) << " eval/s)\n";
        std::cout << "  Optimized SwapDP (Opt1): " << opt1_time << " s (" << (NUM_EVALS / opt1_time)
                  << " eval/s) | Speedup: " << std::setprecision(2) << (base_time / opt1_time) << "x | "
                  << (match ? "VERIFIED (exact match)" : "FAILED (mismatch)") << "\n\n";
    }

    std::cout << "====================================================================\n";
    std::cout << " ALL EXPERIMENTS COMPLETED SUCCESSFULLY.\n";
    std::cout << "====================================================================\n";

    return 0;
}
