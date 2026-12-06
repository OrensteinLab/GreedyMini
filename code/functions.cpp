#include <unordered_set>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <limits>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <unordered_map>
#include <tuple>
#include <numeric> 
#include <chrono>
#include "functions.h" 
#include "tools.h"
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include "density_and_gc.h"
#include <bitset>
#include <random>  

std::mutex load_mutex;

uint64_t rightdfs_fast(uint64_t kmer, uint8_t* in_window, uint32_t lev_left, uint64_t n_kmers_mask, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    if (nongc[kmer] == 0 && gc[kmer] == 0) return 0;
    bool is_new = (in_window[kmer] == 0);
    if (lev_left == 0) {
        gc[kmer] -= is_new;
        return 1;
    }
    uint64_t nextkmer = (2 * kmer) & n_kmers_mask;
    uint64_t sub = 0;
    if (is_new) {
        in_window[kmer] = 1;
        sub = rightdfs_fast(nextkmer, in_window, lev_left - 1, n_kmers_mask, gc, nongc) +
              rightdfs_fast(nextkmer + 1, in_window, lev_left - 1, n_kmers_mask, gc, nongc);
        nongc[kmer] -= sub;
        in_window[kmer] = 0;
    } else {
        sub = rightdfs_fast(nextkmer, in_window, lev_left - 1, n_kmers_mask, gc, nongc) +
              rightdfs_fast(nextkmer + 1, in_window, lev_left - 1, n_kmers_mask, gc, nongc);
    }
    return sub;
}

void update_counters(uint32_t w, uint32_t k, uint64_t nextbest, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc, std::vector<uint64_t>& ans, uint64_t rank) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;
    uint64_t max_pos = 1ULL << (w + k);

    thread_local std::vector<uint8_t> in_window;
    thread_local std::vector<uint64_t> left_unique;

    if (in_window.size() < n_kmers) {
        in_window.assign(n_kmers, 0);
    }

    auto [block, dep] = nextblock(0, w, k, nextbest, n_kmers, max_pos); 
    while (block < max_pos) {  
        bool skip = false;
        left_unique.clear();
        for (uint32_t i = 0; i < dep; ++i) {  
            uint64_t leftkmer = (block >> (w - i)) & n_kmers_mask;
            if (ans[leftkmer] < rank) {  
                for (uint64_t km : left_unique) in_window[km] = 0;
                left_unique.clear();
                std::tie(block, dep) = nextblock(((block >> (w - i)) + 1) << (w - i), w, k, nextbest, n_kmers, max_pos);
                skip = true;
                break;
            }
            else {
                if (in_window[leftkmer] == 0) {
                    in_window[leftkmer] = 1;
                    left_unique.push_back(leftkmer);
                }
            }
        }
        if (!skip) {
            uint64_t subt;
            if (dep == 0) {
                if (nongc[nextbest] == 0 && gc[nextbest] == 0) {
                    subt = 0;
                } else {
                    in_window[nextbest] = 1;
                    uint64_t nextkmer = (2 * nextbest) & n_kmers_mask;
                    subt = rightdfs_fast(nextkmer, in_window.data(), w - 1, n_kmers_mask, gc, nongc) +
                           rightdfs_fast(nextkmer + 1, in_window.data(), w - 1, n_kmers_mask, gc, nongc);
                    in_window[nextbest] = 0;
                }
            } else {
                subt = rightdfs_fast(nextbest, in_window.data(), w - dep, n_kmers_mask, gc, nongc);
            }

            uint64_t pref = block >> w;
            gc[pref] -= subt;
            for (uint64_t km : left_unique) {
                if (km != pref) {
                    nongc[km] -= subt;
                }
                in_window[km] = 0;
            }
            std::tie(block, dep) = nextblock(block + (1ULL << (w - dep)), w, k, nextbest, n_kmers, max_pos);
        }
    }
}

static inline uint64_t rev_kmer_helper(uint64_t kmer, uint32_t k) {
    uint64_t y = 0;
    for (uint32_t i = 0; i < k; ++i) {
        y = (y << 1) | ((kmer >> i) & 1ULL);
    }
    return y;
}

static void find_missing_windows_dfs(
    uint64_t current_kmer,
    uint32_t depth,
    uint32_t w,
    uint64_t mask_k,
    const std::vector<uint64_t>& ans,
    uint64_t n_kmers,
    std::vector<uint64_t>& current_path,
    std::vector<uint64_t>& kmer_freq,
    uint64_t& missing_window_count
) {
    current_path[depth - 1] = current_kmer;
    if (depth == w) {
        missing_window_count++;
        for (uint32_t i = 0; i < w; ++i) {
            kmer_freq[current_path[i]]++;
        }
        return;
    }

    uint64_t next_0 = (current_kmer << 1) & mask_k;
    if (ans[next_0] >= n_kmers) {
        find_missing_windows_dfs(next_0, depth + 1, w, mask_k, ans, n_kmers, current_path, kmer_freq, missing_window_count);
    }

    uint64_t next_1 = ((current_kmer << 1) | 1ULL) & mask_k;
    if (ans[next_1] >= n_kmers) {
        find_missing_windows_dfs(next_1, depth + 1, w, mask_k, ans, n_kmers, current_path, kmer_freq, missing_window_count);
    }
}

uint64_t scan_missing_windows_dfs(uint32_t w, uint32_t k, const std::vector<uint64_t>& ans, std::vector<uint64_t>& kmer_freq) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t mask_k = n_kmers - 1;
    std::fill(kmer_freq.begin(), kmer_freq.end(), 0ULL);
    uint64_t missing_window_count = 0;
    std::vector<uint64_t> current_path(w > 0 ? w : 1);

    for (uint64_t start_kmer = 0; start_kmer < n_kmers; ++start_kmer) {
        if (ans[start_kmer] >= n_kmers) {
            find_missing_windows_dfs(start_kmer, 1, w, mask_k, ans, n_kmers, current_path, kmer_freq, missing_window_count);
        }
    }
    return missing_window_count;
}

void complete_uhs_dfs(uint32_t w, uint32_t k, std::vector<uint64_t>& ans, uint64_t& current_rank, bool is_canonical) {
    uint64_t n_kmers = 1ULL << k;
    std::vector<uint64_t> kmer_freq(n_kmers, 0);

    while (true) {
        uint64_t missing = scan_missing_windows_dfs(w, k, ans, kmer_freq);
        if (missing == 0) {
            break;
        }

        uint64_t best_kmer = n_kmers;
        uint64_t max_freq = 0;

        if (is_canonical) {
            for (uint64_t i = 0; i < n_kmers; ++i) {
                if (ans[i] >= n_kmers) {
                    uint64_t rev = rev_kmer_helper(i, k);
                    uint64_t combined_freq = kmer_freq[i] + (rev != i ? kmer_freq[rev] : 0);
                    if (combined_freq > max_freq) {
                        max_freq = combined_freq;
                        best_kmer = i;
                    }
                }
            }
            if (best_kmer < n_kmers) {
                uint64_t rev = rev_kmer_helper(best_kmer, k);
                ans[best_kmer] = current_rank;
                ans[rev] = current_rank;
                current_rank++;
            } else {
                break;
            }
        } else {
            for (uint64_t i = 0; i < n_kmers; ++i) {
                if (ans[i] >= n_kmers) {
                    if (kmer_freq[i] > max_freq) {
                        max_freq = kmer_freq[i];
                        best_kmer = i;
                    }
                }
            }
            if (best_kmer < n_kmers) {
                ans[best_kmer] = current_rank++;
            } else {
                break;
            }
        }
    }
}

std::pair<std::vector<uint64_t>, uint64_t> ecogreed(uint32_t w, uint32_t k, double err, std::vector<uint64_t> gc, std::vector<uint64_t> nongc, std::vector<uint64_t> ans) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t rank = 0;

    for (rank = 0; rank < n_kmers; ++rank) {
        uint64_t nextbest = randcand(k, err, gc, nongc, rank);

        if (nextbest == n_kmers) {
            break;
        }
        ans[nextbest] = rank;
        update_counters(w, k, nextbest, gc, nongc, ans, rank);
    }

    // Complete into exact Universal Hitting Set (UHS) for all (w+k-1)-bit windows
    complete_uhs_dfs(w, k, ans, rank, false);

    uint64_t gc_count = prob_gc(w, k, ans);
    return { ans, gc_count };
}

void make_init_lists(uint32_t w, uint32_t k) {
    auto start = std::chrono::high_resolution_clock::now();

    auto [gc, nongc, ans] = init_lists(w, k);

    save_vector_to_file(gc, "temp/gc_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");
    save_vector_to_file(nongc, "temp/nongc_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");
    save_vector_to_file(ans, "temp/ans_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> total_duration = end - start;

    std::cout << "Preprocessing time for W: " << w << " and K: " << k << " is " << total_duration.count() << " seconds" << std::endl;

    std::ofstream log_file("logs/preprocessing_time" + std::to_string(w) + "_" + std::to_string(k) + ".txt");
    log_file << total_duration.count();
    log_file.close();
}

std::tuple<std::vector<uint64_t>, std::vector<uint64_t>, std::vector<uint64_t>> load_init_lists(uint32_t w, uint32_t k) {
    std::lock_guard<std::mutex> guard(load_mutex);
    std::vector<uint64_t> gc = load_vector_from_file("temp/gc_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");
    std::vector<uint64_t> nongc = load_vector_from_file("temp/nongc_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");
    std::vector<uint64_t> ans = load_vector_from_file("temp/ans_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");

    return { gc, nongc, ans };
}

bool check_init_lists(uint32_t w, uint32_t k) {
    return file_exists("temp/gc_" + std::to_string(w) + "_" + std::to_string(k) + ".bin") &&
        file_exists("temp/nongc_" + std::to_string(w) + "_" + std::to_string(k) + ".bin") &&
        file_exists("temp/ans_" + std::to_string(w) + "_" + std::to_string(k) + ".bin");
}

void ensure_init_lists(uint32_t w, uint32_t k) {
    if (!check_init_lists(w, k)) {
        make_init_lists(w, k);
    }
}

void initdfs(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t lev, uint32_t w, uint32_t k,
    std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;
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

void initdfs_fast(uint64_t kmer, uint8_t* in_window, uint32_t lev, uint32_t w, uint64_t n_kmers_mask,
    std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    bool flag = (in_window[kmer] == 0);
    if (lev == w) {
        if (flag) {
            gc[kmer]++;
        }
    } else {
        if (flag) {
            nongc[kmer] += 1ULL << (w - lev);
            in_window[kmer] = 1;
        }
        uint64_t nextkmer = (kmer << 1) & n_kmers_mask;
        initdfs_fast(nextkmer, in_window, lev + 1, w, n_kmers_mask, gc, nongc);
        initdfs_fast(nextkmer + 1, in_window, lev + 1, w, n_kmers_mask, gc, nongc);
        if (flag) {
            in_window[kmer] = 0;
        }
    }
}

std::tuple<std::vector<uint64_t>, std::vector<uint64_t>, std::vector<uint64_t>> init_lists(uint32_t w, uint32_t k) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;

    std::vector<uint64_t> gc(n_kmers, 0);
    std::vector<uint64_t> nongc(n_kmers, 0);
    std::vector<uint64_t> ans(n_kmers, n_kmers);

    std::vector<uint8_t> in_window(n_kmers, 0);
    for (uint64_t pref = 0; pref < n_kmers; ++pref) {
        gc[pref] += 1ULL << w;
        in_window[pref] = 1;
        uint64_t k1 = (2 * pref) & n_kmers_mask;
        initdfs_fast(k1, in_window.data(), 1, w, n_kmers_mask, gc, nongc);
        initdfs_fast(k1 + 1, in_window.data(), 1, w, n_kmers_mask, gc, nongc);
        in_window[pref] = 0;
    }

    return { gc, nongc, ans };
}

uint64_t randcand(uint32_t k, double initial_err, const std::vector<uint64_t>& gc, const std::vector<uint64_t>& nongc, uint64_t rank) {
    uint64_t n_kmers = 1ULL << k;

    // Check for freeride case
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if ((gc[i] == 0) && (nongc[i] > 0)) {
            return i;
        }
    }

    // Find the best nongc/gc ratio
    double best_ratio = 0.0;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (gc[i] > 0) {
            double ratio = static_cast<double>(nongc[i]) / gc[i];
            if (ratio > best_ratio) {
                best_ratio = ratio;
            }
        }
    }

    double err = 1.0 + (initial_err - 1.0) * std::exp(-5.0 * (static_cast<double>(rank) * k / n_kmers));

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

        thread_local std::mt19937 gen([]() {
            std::random_device rd;
            return rd();
        }());

        if (!candidates.empty()) {
            std::uniform_int_distribution<size_t> dist(0, candidates.size() - 1);
            return candidates[dist(gen)];
        }
    }

    return n_kmers;
}

uint64_t randcand_v2(uint32_t k, const std::vector<uint64_t>& gc, const std::vector<uint64_t>& nongc) {
    uint64_t n_kmers = 1ULL << k;

    for (uint64_t i = 0; i < n_kmers; ++i) {
        if ((gc[i] == 0) && (nongc[i] > 0)) {
            return i;
        }
    }

    double best_ratio = 0.0;
    double second_best_ratio = 0.0;
    uint64_t best_candidate = n_kmers;
    uint64_t second_best_candidate = n_kmers;

    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (gc[i] > 0) {
            double ratio = static_cast<double>(nongc[i]) / gc[i];
            if (ratio > best_ratio) {
                second_best_ratio = best_ratio;
                second_best_candidate = best_candidate;
                best_ratio = ratio;
                best_candidate = i;
            }
            else if (ratio > second_best_ratio) {
                second_best_ratio = ratio;
                second_best_candidate = i;
            }
        }
    }

    if (best_candidate < n_kmers && second_best_candidate < n_kmers) {
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<uint64_t> dist(0, 1);
        return dist(gen) == 0 ? best_candidate : second_best_candidate;
    }

    return n_kmers;
}

uint64_t randcand_v3(uint32_t k, const std::vector<uint64_t>& gc, const std::vector<uint64_t>& nongc) {
    uint64_t n_kmers = 1ULL << k;

    for (uint64_t i = 0; i < n_kmers; ++i) {
        if ((gc[i] == 0) && (nongc[i] > 0)) {
            return i;
        }
    }

    bool has_zero_gc = false;
    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (gc[i] == 0) {
            has_zero_gc = true;
            break;
        }
    }

    if (!has_zero_gc) {
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<uint64_t> dist(0, n_kmers - 1);
        return dist(gen);
    }

    double best_ratio = 0.0;
    double second_best_ratio = 0.0;
    uint64_t best_candidate = n_kmers;
    uint64_t second_best_candidate = n_kmers;

    for (uint64_t i = 0; i < n_kmers; ++i) {
        if (gc[i] > 0) {
            double ratio = static_cast<double>(nongc[i]) / gc[i];
            if (ratio > best_ratio) {
                second_best_ratio = best_ratio;
                second_best_candidate = best_candidate;
                best_ratio = ratio;
                best_candidate = i;
            }
            else if (ratio > second_best_ratio) {
                second_best_ratio = ratio;
                second_best_candidate = i;
            }
        }
    }

    if (best_candidate < n_kmers && second_best_candidate < n_kmers) {
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<uint64_t> dist(0, 1);
        return dist(gen) == 0 ? best_candidate : second_best_candidate;
    }

    return n_kmers;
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

uint64_t rightdfs_wrapper(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t lev, uint32_t w, uint32_t k, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    uint64_t n_kmers = 1ULL << k;
    uint64_t n_kmers_mask = n_kmers - 1;

    if (lev == 0) {
        return rightdfs_lev_zero(kmer, kmers, w, n_kmers_mask, gc, nongc);
    }
    else {
        uint32_t lev_left = w - lev;
        return rightdfs(kmer, kmers, lev_left, n_kmers_mask, gc, nongc);
    }
}

uint64_t rightdfs_lev_zero(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t w, uint64_t n_kmers_mask, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    if (nongc[kmer] == 0 && gc[kmer] == 0) {
        return 0;
    }
    else {
        uint64_t nextkmer = (2 * kmer) & n_kmers_mask;
        uint64_t sub = 0;
        kmers.insert(kmer);
        sub = rightdfs(nextkmer, kmers, w - 1, n_kmers_mask, gc, nongc) +
            rightdfs(nextkmer + 1, kmers, w - 1, n_kmers_mask, gc, nongc);
        kmers.erase(kmer);
        return sub;
    }
}

uint64_t rightdfs(uint64_t kmer, std::unordered_set<uint64_t>& kmers, uint32_t lev_left, uint64_t n_kmers_mask, std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc) {
    if (nongc[kmer] == 0 && gc[kmer] == 0) {
        return 0;
    }
    else {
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
}

std::vector<uint64_t> get_random_order(uint32_t k) {
    std::vector<uint64_t> order;
    uint64_t n_kmers = 1ULL << k;
    for (uint64_t i = 0; i < n_kmers; i++) {
        order.push_back(i);
    }
    std::random_device rd;
    std::mt19937 g(rd());
    std::shuffle(order.begin(), order.end(), g);
    return order;
}
