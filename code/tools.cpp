#include <iostream>
#include <fstream>
#include <vector>
#include <filesystem>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cmath>
#include <sstream>
#include <string>
#include <map>
#include <set>
#include <random>
#include "tools.h"
#include "config.h"

void save_2d_to_csv(const std::map<uint32_t, std::map<uint32_t, double>>& data, const std::string& file_name, const std::string& row_name, const std::string& col_name, Config& config) {
    std::string dir_path = "output/v_" + config.version_id + "/csv";
    std::filesystem::create_directories(dir_path);

    std::string file_path = dir_path + "/" + file_name + ".csv";
    std::ofstream file(file_path, std::ios::trunc);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open the file: " + file_path);
    }

    std::set<uint32_t> column_keys;
    for (const auto& outer_pair : data) {
        for (const auto& inner_pair : outer_pair.second) {
            column_keys.insert(inner_pair.first);
        }
    }

    file << row_name << "/" << col_name;
    for (const auto& col_key : column_keys) {
        file << "," << col_key;
    }
    file << std::endl;

    for (const auto& outer_pair : data) {
        uint32_t row_key = outer_pair.first;
        const auto& inner_map = outer_pair.second;

        file << row_key;

        for (const auto& col_key : column_keys) {
            auto it = inner_map.find(col_key);
            if (it != inner_map.end()) {
                file << "," << it->second;
            }
            else {
                file << ",";
            }
        }
        file << std::endl;
    }

    file.close();
}

void save_1d_to_csv(const std::map<uint32_t, double>& data, const std::string file_name, Config& config) {
    std::string dir_path = "output/v_" + config.version_id + "/csv";
    std::filesystem::create_directories(dir_path);

    std::string file_path = dir_path + "/" + file_name + ".csv";
    std::ofstream file(file_path, std::ios::trunc);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open the file: " + file_path);
    }

    for (auto const& x : data) {
        file << x.first << ",";
    }
    file << std::endl;

    for (auto const& x : data) {
        file << x.second << ",";
    }
    file << std::endl;

    file.close();
}

void print_to_both(Config& config, const std::string& message) {
    std::cout << message << std::flush;
    if (config.log_file && config.log_file->is_open()) {
        *config.log_file << message << std::flush;
    }
}

void save_vector_to_file(const std::vector<uint64_t>& vec, const std::string& filename) {
    std::filesystem::path p(filename);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }
    std::ofstream file(filename, std::ios::binary);
    if (file.is_open()) {
        size_t size = vec.size();
        file.write(reinterpret_cast<const char*>(&size), sizeof(size));
        file.write(reinterpret_cast<const char*>(vec.data()), size * sizeof(uint64_t));
        file.close();
    }
    else {
        std::cerr << "Unable to open file for writing: " << filename << std::endl;
    }
}

std::vector<uint64_t> load_vector_from_file(const std::string& filename) {
    std::vector<uint64_t> vec;
    std::ifstream file(filename, std::ios::binary);
    if (file.is_open()) {
        size_t size = 0;
        file.read(reinterpret_cast<char*>(&size), sizeof(size));
        if (size > 0 && size <= (1ULL << 30)) {
            vec.resize(size);
            file.read(reinterpret_cast<char*>(vec.data()), size * sizeof(uint64_t));
        }
        file.close();
    }
    else {
        std::cerr << "Unable to open file for reading: " << filename << std::endl;
    }
    return vec;
}

void save_vector_of_vectors_to_file(const std::vector<std::vector<uint64_t>>& vec_of_vecs, const std::string& filename) {
    std::filesystem::path p(filename);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }
    std::ofstream file(filename, std::ios::binary);
    if (file.is_open()) {
        size_t outer_size = vec_of_vecs.size();
        file.write(reinterpret_cast<const char*>(&outer_size), sizeof(outer_size));

        for (const auto& inner_vec : vec_of_vecs) {
            size_t inner_size = inner_vec.size();
            file.write(reinterpret_cast<const char*>(&inner_size), sizeof(inner_size));
            file.write(reinterpret_cast<const char*>(inner_vec.data()), inner_size * sizeof(uint64_t));
        }
        file.close();
    }
    else {
        std::cerr << "Unable to open file for writing: " << filename << std::endl;
    }
}

std::vector<std::vector<uint64_t>> load_vector_of_vectors_from_file(const std::string& filename) {
    std::vector<std::vector<uint64_t>> vec_of_vecs;
    std::ifstream file(filename, std::ios::binary);
    if (file.is_open()) {
        size_t outer_size = 0;
        file.read(reinterpret_cast<char*>(&outer_size), sizeof(outer_size));
        if (outer_size > 0 && outer_size <= (1ULL << 24)) {
            vec_of_vecs.resize(outer_size);
            for (auto& inner_vec : vec_of_vecs) {
                size_t inner_size = 0;
                file.read(reinterpret_cast<char*>(&inner_size), sizeof(inner_size));
                if (inner_size > 0 && inner_size <= (1ULL << 24)) {
                    inner_vec.resize(inner_size);
                    file.read(reinterpret_cast<char*>(inner_vec.data()), inner_size * sizeof(uint64_t));
                }
            }
        }
        file.close();
    }
    else {
        std::cerr << "Unable to open file for reading: " << filename << std::endl;
    }
    return vec_of_vecs;
}

bool file_exists(const std::string& filename) {
    return std::filesystem::exists(filename);
}

void save_order(uint32_t W, uint32_t K, double min_alpha, double max_alpha, const std::vector<uint64_t>& order, bool swapped) {
    std::string filePath = "output/minimizers/" + std::to_string(W) + "_" + std::to_string(K) + "_" + std::to_string(min_alpha) + "_" + std::to_string(max_alpha);
    if (swapped) {
        filePath += "_swapped";
    }
    filePath += ".gm";
    save_vector_to_file(order, filePath);
}

void save_order_simple_name(uint32_t W, uint32_t K, const std::vector<uint64_t>& order) {
    std::string filePath = "output/minimizers/w" + std::to_string(W) + "_k" + std::to_string(K) + ".gm";
    save_vector_to_file(order, filePath);
}

bool does_order_exist(uint32_t W, uint32_t K, double min_alpha, double max_alpha, bool swapped) {
    std::string filePath = "output/minimizers/" + std::to_string(W) + "_" + std::to_string(K) + "_" + std::to_string(min_alpha) + "_" + std::to_string(max_alpha);
    if (swapped) {
        filePath += "_swapped";
    }
    filePath += ".gm";
    return file_exists(filePath);
}

bool does_order_exist_path(const std::string& path) {
    return file_exists(path);
}

static std::vector<uint64_t> load_order_text(const std::string& path) {
    std::vector<uint64_t> result;
    std::ifstream in(path);
    if (!in.is_open()) return result;

    std::string token;
    while (in >> token) {
        std::stringstream ss(token);
        std::string sub;
        while (std::getline(ss, sub, ',')) {
            if (!sub.empty()) {
                try {
                    result.push_back(std::stoull(sub));
                }
                catch (...) {}
            }
        }
    }
    return result;
}

std::vector<uint64_t> load_order_path(const std::string& path) {
    if (!file_exists(path)) {
        throw std::runtime_error("File does not exist: " + path);
    }

    std::string ext = std::filesystem::path(path).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

    if (ext == ".txt" || ext == ".csv") {
        return load_order_text(path);
    }

    // Try binary vector load first
    std::vector<uint64_t> order = load_vector_from_file(path);
    if (!order.empty()) {
        return order;
    }

    // Fallback: try text parsing
    return load_order_text(path);
}

void save_order_path(const std::string& path, const std::vector<uint64_t>& order) {
    std::filesystem::path p(path);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }

    std::string ext = p.extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

    if (ext == ".txt") {
        std::ofstream out(path);
        for (auto val : order) {
            out << val << "\n";
        }
    }
    else if (ext == ".csv") {
        std::ofstream out(path);
        for (size_t i = 0; i < order.size(); ++i) {
            out << order[i] << (i + 1 < order.size() ? "," : "\n");
        }
    }
    else {
        save_vector_to_file(order, path);
    }
}

std::vector<uint64_t> load_order(uint32_t W, uint32_t K, double min_alpha, double max_alpha, bool swapped) {
    std::string filePath = "output/minimizers/" + std::to_string(W) + "_" + std::to_string(K) + "_" + std::to_string(min_alpha) + "_" + std::to_string(max_alpha);
    if (swapped) {
        filePath += "_swapped";
    }
    filePath += ".gm";

    if (!file_exists(filePath)) {
        throw std::runtime_error("File does not exist: " + filePath);
    }

    return load_vector_from_file(filePath);
}

void delete_order(uint32_t W, uint32_t K, double min_alpha, double max_alpha, bool swapped) {
    std::string filePath = "output/minimizers/" + std::to_string(W) + "_" + std::to_string(K) + "_" + std::to_string(min_alpha) + "_" + std::to_string(max_alpha);
    if (swapped) {
        filePath += "_swapped";
    }
    filePath += ".gm";

    if (file_exists(filePath)) {
        std::filesystem::remove(filePath);
    }
}

void ensure_directories_exist() {
    std::filesystem::create_directories("temp");
    std::filesystem::create_directories("logs");
    std::filesystem::create_directories("output/minimizers");
}

double sample_alpha_range(double min_alpha, double max_alpha) {
    double min_rescaled = std::log(1.0 - max_alpha);
    double max_rescaled = std::log(1.0 - min_alpha);
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<double> distribution(min_rescaled, max_rescaled);
    double x = distribution(gen);
    return 1.0 - std::exp(x);
}

double sample_alpha(Config& config) {
    return sample_alpha_range(config.min_alpha, config.max_alpha);
}

std::vector<uint64_t> get_reversed_order(const std::vector<uint64_t>& order) {
    std::vector<uint64_t> reversed_order(order.size());
    uint64_t length = static_cast<uint64_t>(std::round(std::log2(order.size())));

    for (uint64_t i = 0; i < order.size(); ++i) {
        uint64_t reversed = 0;
        for (uint64_t j = 0; j < length; ++j) {
            reversed |= ((i >> j) & 1ULL) << (length - 1 - j);
        }
        reversed_order[reversed] = order[i];
    }
    return reversed_order;
}

std::vector<std::string> split(const std::string& str, char delimiter) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenStream(str);
    while (std::getline(tokenStream, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

std::vector<uint64_t> get_explicitly_extended_order(const std::vector<uint64_t>& order) {
    uint64_t original_size = static_cast<uint64_t>(order.size());
    uint64_t new_size = 2 * original_size;
    std::vector<uint64_t> extended_order(new_size);

    for (uint64_t i = 0; i < new_size; ++i) {
        uint64_t first_k_bits = i >> 1;
        uint64_t last_bit = i & 1;
        uint64_t new_value = 2 * order[first_k_bits] + last_bit;
        new_value = std::min(new_value, new_size);
        extended_order[i] = new_value;
    }
    return extended_order;
}
