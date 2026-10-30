#include "particular.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cstdint>
#include <cctype>
#include <chrono>

// ============================================================================
// Empirical Sliding-Window Minimizer Density Measurement on FASTA Sequence
// ============================================================================
// Computes exact ground-truth empirical density by sliding a window of w k-mers
// using a monotonic circular queue over arbitrary FASTA sequences.
// ============================================================================

EmpiricalFASTADensityResult measure_fasta_empirical_density(
    uint32_t w, uint32_t k,
    const std::vector<uint64_t>& order,
    const std::string& fasta_path) {

    EmpiricalFASTADensityResult res;
    auto t_start = std::chrono::high_resolution_clock::now();

    std::ifstream file(fasta_path);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open FASTA file: " << fasta_path << "\n";
        return res;
    }

    uint64_t mask_k = (1ULL << k) - 1;

    struct Elem {
        uint64_t rank;
        uint64_t pos;
    };

    uint32_t cap = w + 2;
    std::vector<Elem> q(cap);
    uint32_t head = 0;
    uint32_t tail = 0;
    uint32_t count = 0;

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

    uint64_t rolling_kmer = 0;
    uint32_t kmer_len = 0;
    uint64_t cur_pos = 0;
    uint64_t segment_kmer_count = 0;
    uint64_t prev_min_pos = UINT64_MAX;

    std::string line;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            head = 0; tail = 0; count = 0;
            kmer_len = 0; rolling_kmer = 0;
            segment_kmer_count = 0;
            prev_min_pos = UINT64_MAX;
            continue;
        }

        for (char c : line) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            std::vector<uint64_t> bits;
            if (c == '0' || c == '1') {
                bits.push_back(static_cast<uint64_t>(c - '0'));
            } else if (c == 'A') {
                bits.push_back(0); bits.push_back(0);
            } else if (c == 'C') {
                bits.push_back(0); bits.push_back(1);
            } else if (c == 'G') {
                bits.push_back(1); bits.push_back(0);
            } else if (c == 'T') {
                bits.push_back(1); bits.push_back(1);
            } else {
                // Ambiguous base (N, etc.) resets window
                head = 0; tail = 0; count = 0;
                kmer_len = 0; rolling_kmer = 0;
                segment_kmer_count = 0;
                prev_min_pos = UINT64_MAX;
                continue;
            }

            for (uint64_t bit : bits) {
                rolling_kmer = ((rolling_kmer << 1) & mask_k) | bit;
                kmer_len++;
                if (kmer_len >= k) {
                    uint64_t r = order[rolling_kmer];
                    push_back(r, cur_pos);

                    if (segment_kmer_count >= w - 1) {
                        pop_expired(cur_pos - w + 1);
                        uint64_t min_pos = q[head].pos;
                        if (prev_min_pos != UINT64_MAX && min_pos != prev_min_pos) {
                            res.minimizer_spots++;
                        }
                        prev_min_pos = min_pos;
                        res.total_windows++;
                    }
                    segment_kmer_count++;
                    cur_pos++;
                }
            }
        }
    }
    file.close();

    auto t_end = std::chrono::high_resolution_clock::now();
    res.elapsed_seconds = std::chrono::duration<double>(t_end - t_start).count();
    if (res.total_windows > 0) {
        res.density = static_cast<double>(res.minimizer_spots) / static_cast<double>(res.total_windows);
        res.density_factor = (w + 1) * res.density;
    }
    return res;
}
