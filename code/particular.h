#pragma once
#ifndef PARTICULAR_H
#define PARTICULAR_H

#include <vector>
#include <string>
#include <cstdint>

// Empirical streaming density calculation on FASTA file
// Uses an optimal monotonic deque sliding window to count true minimizer spots
// along any arbitrary FASTA sequence (e.g. Chromosome X or synthetic sequence)
struct EmpiricalFASTADensityResult {
    uint64_t total_windows = 0;
    uint64_t minimizer_spots = 0;
    double density = 0.0;
    double density_factor = 0.0;
    double elapsed_seconds = 0.0;
};

EmpiricalFASTADensityResult measure_fasta_empirical_density(
    uint32_t w, uint32_t k,
    const std::vector<uint64_t>& order,
    const std::string& fasta_path);

#endif // PARTICULAR_H
