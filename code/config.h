#pragma once

#include <iostream>
#include <fstream>
#include <string>
#include <filesystem>
#include <cstdint>
#include <thread>
#include <algorithm>
#include <memory>

class Config {
public:
    std::string mode;
    std::string path;
    std::string output_path;
    uint32_t w = 0;
    uint32_t k = 0;
    uint32_t w_max = 0;
    uint32_t greedyE_runs = 4096;
    double min_alpha = 0.939088;
    double max_alpha = 0.999590;
    double max_swapper_time_minutes = 5.0;
    double create_swapper_time_minutes = 0.0;
    uint32_t top_orders = 1;
    uint32_t swapper_attempts = 1;
    uint32_t n_cores = 0;
    std::string method = "default";
    std::string save_format = "gm";
    std::string csv_path;
    uint32_t k_extended = 0;
    std::string version_id = "default";
    double report_interval_seconds = 5.0;
    bool canonical = false;
    std::string fasta_path;
    double measure_timeout = 10.0;
    std::shared_ptr<std::ofstream> log_file;

    Config() = default;

    void init_log() {
        if (!version_id.empty() && version_id != "none") {
            std::string output_dir = "output/v_" + version_id;
            std::filesystem::create_directories(output_dir);
            std::string log_file_path = output_dir + "/log.txt";
            log_file = std::make_shared<std::ofstream>(log_file_path, std::ios::app);
        }
    }

    ~Config() {
        if (log_file && log_file->is_open()) {
            log_file->close();
        }
    }
};
