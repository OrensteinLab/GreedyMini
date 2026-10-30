#ifndef TOOLS_H
#define TOOLS_H

#include <vector>
#include <string>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint> 
#include <iostream>
#include <fstream>
#include <map>

class Config;

using namespace boost::multiprecision;

void save_vector_to_file(const std::vector<uint64_t>& vec, const std::string& filename);
std::vector<uint64_t> load_vector_from_file(const std::string& filename);
bool file_exists(const std::string& filename);

template <typename GCType>
double calc_density(GCType GC_count, uint64_t k, uint64_t w) {
    using boost::multiprecision::cpp_dec_float_100;

    // Calculate 2^(w + k)
    cpp_dec_float_100 denominator = boost::multiprecision::pow(cpp_dec_float_100(2), w + k);

    // Calculate the density as GC_count / (2^(w + k))
    cpp_dec_float_100 density = cpp_dec_float_100(GC_count) / denominator;

    return density.convert_to<double>();
}

std::vector<uint64_t> get_reversed_order(const std::vector<uint64_t>& order);
std::vector<std::string> split(const std::string& str, char delimiter);
std::vector<uint64_t> get_explicitly_extended_order(const std::vector<uint64_t>& order);

void save_vector_of_vectors_to_file(const std::vector<std::vector<uint64_t>>& vec_of_vecs, const std::string& filename);
std::vector<std::vector<uint64_t>> load_vector_of_vectors_from_file(const std::string& filename);

void save_order(uint32_t W, uint32_t K, double min_alpha, double max_alpha, const std::vector<uint64_t>& order, bool swapped);
void save_order_simple_name(uint32_t W, uint32_t K, const std::vector<uint64_t>& order);
bool does_order_exist(uint32_t W, uint32_t K, double min_alpha, double max_alpha, bool swapped);
bool does_order_exist_path(const std::string& path);
std::vector<uint64_t> load_order_path(const std::string& path);
void save_order_path(const std::string& path, const std::vector<uint64_t>& order);
std::vector<uint64_t> load_order(uint32_t W, uint32_t K, double min_alpha, double max_alpha, bool swapped);
void delete_order(uint32_t W, uint32_t K, double min_alpha, double max_alpha, bool swapped);
void ensure_directories_exist();

double sample_alpha(Config& config);
double sample_alpha_range(double min_alpha, double max_alpha);

void save_2d_to_csv(const std::map<uint32_t, std::map<uint32_t, double>>& data, const std::string& file_name, const std::string& row_name, const std::string& col_name, Config& config);
void save_1d_to_csv(const std::map<uint32_t, double>& data, const std::string file_name, Config& config);
void print_to_both(Config& config, const std::string& message);

#endif // TOOLS_H
