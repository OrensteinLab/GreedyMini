#include <iostream>
#include <chrono>
#include <vector>
#include <thread>
#include <limits>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <filesystem>
#include <cmath>
#include <random>
#include <algorithm>
#include <unordered_set>

#include "Minimizers.h"
#include "functions.h"
#include "runs.h"
#include "tools.h"
#include "density_and_gc.h"
#include "swapper.h"
#include "config.h"
#include "canonical.h"
#include "particular.h"

void print_usage(const char* prog_name) {
    std::cout << "========================================================================\n"
              << "            GreedyMini - Low-Density Minimizers Toolkit          \n"
              << "========================================================================\n"
              << "Usage: " << prog_name << " <command> [options]\n\n"
              << "Commands:\n"
              << "  create     Generate a new minimizer order (GreedyE or GreedyCan)\n"
              << "  improve    Improve an existing minimizer order via Swapper (auto 1s calibration)\n"
              << "  measure    Measure binary density and DNA upper bound (parallel race: DFS vs DP vs LFSR)\n"
              << "  extend_k   Extend an existing order step-by-step from k to k_extended (with Swapper)\n"
              << "  export     Convert an order between formats (.gm, .bin, .csv)\n"
              << "  menu       Launch the interactive configuration and execution menu\n"
              << "  help       Display this help message\n\n"
              << "Options:\n"
              << "  -w, --w <int>                  Window size w\n"
              << "  -k, --k <int>                  K-mer size k\n"
              << "  --canonical, -can              Enable canonical minimizer mode (rank(x) = min(rank(x), rank(rev(x))))\n"
              << "  --fasta, -fasta <file>         FASTA sequence file to empirically measure minimizer density on sequence\n"
              << "  -T, --timeout <secs>           Time limit for exact density measurement race before LFSR fallback (default: 10.0)\n"
              << "  --k_extended, -k_extended <int> Target extended k-mer size for extend_k\n"
              << "  --w_max, -w_max <int>          Max window size for wide range measurement (1..w_max)\n"
              << "  -i, --input, --path <file>     Input order file path\n"
              << "  -o, --output <file>            Output order file path\n"
              << "  --top_orders, --top_k <int>    Number of top orders to keep/save (default: 1)\n"
              << "  --attempts, --swapper_attempts <int> Swapper attempts/climbs per candidate order (default: 1)\n"
              << "  --swapper_time, --time <mins>  Swapper time in minutes (default: 0 for create, 5.0 for improve)\n"
              << "  -r, --runs, --greedyE_runs <int> Number of GreedyE / GreedyCan runs (default: 4096)\n"
              << "  -j, -c, --threads, --n_cores   Number of CPU worker threads (default: auto)\n"
              << "  --method <name>                Creation method: 'greedyE' (default), 'random'\n"
              << "  --min_alpha <float>            Minimum alpha for GreedyE (default: 0.939088)\n"
              << "  --max_alpha <float>            Maximum alpha for GreedyE (default: 0.999590)\n"
              << "  --format, -output_format <fmt> Format: 'gm', 'bin', 'csv' (default: gm)\n"
              << "  --report_interval <secs>       Interval in seconds for live lowest density progress (default: 5.0)\n"
              << "  --csv <file>                   Output CSV file path for wide density measurements\n"
              << "  -h, --help                     Display this help message\n\n"
              << "Notes:\n"
              << "  - Universal Hitting Set (UHS): GreedyE and GreedyCan guarantee 100% hitting set coverage\n"
              << "    over all (w+k-1)-bit windows via a concluding DFS completion pass. Unranked k-mers outside\n"
              << "    the UHS receive placeholder rank 2^k and are frozen. Swapping optimizes only UHS k-mers.\n"
              << "    Swapper transfers effectively from smaller w to larger W (since smaller w requires a larger UHS).\n"
              << "  - Swapper automatically calibrates both algorithms (SwapDP & SwapDFS) for 1 second,\n"
              << "    selects the faster algorithm, and executes with 0 timer checks per iteration in workers.\n"
              << "  - Density measurement runs exact algorithms in parallel concurrently with a fast\n"
              << "    63-bit on-the-fly streaming LFSR simulation (or empirical sequence sliding window via --fasta).\n"
              << "    If exact finishes within the timeout, exact density is reported; otherwise LFSR estimate is reported.\n"
              << "  - Reverse symmetry check is always on, ensuring the lowest density orientation is saved.\n\n"
              << "Interactive Mode:\n"
              << "  Run without arguments (or with 'menu') to enter interactive menu:\n"
              << "  " << prog_name << "\n\n"
              << "Examples:\n"
              << "  # 1. Create a (w=16, k=6) minimizer with GreedyE:\n"
              << "  " << prog_name << " create -w 16 -k 6 --runs 4096 -o order_w16_k6.gm\n\n"
              << "  # 2. Improve an existing order with Swapper (2.0 minutes):\n"
              << "  " << prog_name << " improve -i order_w16_k6.gm -w 16 --time 2.0 -o order_w16_k6_improved.gm\n\n"
              << "  # 3. Measure single (w=16, k=6) density with 10s parallel race limit:\n"
              << "  " << prog_name << " measure -i order_w16_k6.gm -w 16 -k 6 -T 10\n\n"
              << "  # 4. Measure empirical density directly on FASTA sequence:\n"
              << "  " << prog_name << " measure -i order_w16_k6.gm -w 16 -k 6 --fasta chrX.fasta\n"
              << "========================================================================\n";
}

bool parse_arguments(int argc, char* argv[], Config& config) {
    if (argc < 2) {
        print_usage(argv[0]);
        return false;
    }

    int i = 1;
    std::string first_arg = argv[1];

    if (first_arg == "-h" || first_arg == "--help" || first_arg == "help") {
        print_usage(argv[0]);
        config.mode = "help";
        return true;
    }

    // Check if first arg is a subcommand
    if (first_arg[0] != '-') {
        config.mode = first_arg;
        i = 2;
    }

    for (; i < argc; ++i) {
        std::string arg = argv[i];

        if (arg == "-h" || arg == "--help" || arg == "help") {
            print_usage(argv[0]);
            config.mode = "help";
            return true;
        }
        else if (arg == "--mode" || arg == "-mode") {
            if (i + 1 < argc) config.mode = argv[++i];
        }
        else if (arg == "-w" || arg == "--w") {
            if (i + 1 < argc) config.w = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "-k" || arg == "--k") {
            if (i + 1 < argc) config.k = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "--w_max" || arg == "-w_max" || arg == "-W") {
            if (i + 1 < argc) config.w_max = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "-i" || arg == "--input" || arg == "--path" || arg == "-path" || arg == "-p") {
            if (i + 1 < argc) config.path = argv[++i];
        }
        else if (arg == "-o" || arg == "--output" || arg == "--output_path" || arg == "-output_path") {
            if (i + 1 < argc) config.output_path = argv[++i];
        }
        else if (arg == "--time" || arg == "--max_swapper_time_minutes" || arg == "-max_swapper_time_minutes") {
            if (i + 1 < argc) {
                double t_val = std::stod(argv[++i]);
                config.max_swapper_time_minutes = t_val;
                config.create_swapper_time_minutes = t_val;
            }
        }
        else if (arg == "-t") {
            if (i + 1 < argc) {
                double t_val = std::stod(argv[++i]);
                config.max_swapper_time_minutes = t_val;
                config.create_swapper_time_minutes = t_val;
            }
        }
        else if (arg == "--top_orders" || arg == "-top_orders" || arg == "--top_k" || arg == "-top_k" || arg == "--top") {
            if (i + 1 < argc) config.top_orders = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "--attempts" || arg == "-attempts" || arg == "--swapper_attempts" || arg == "-swapper_attempts") {
            if (i + 1 < argc) config.swapper_attempts = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "--canonical" || arg == "-can" || arg == "--can") {
            config.canonical = true;
        }
        else if (arg == "--fasta" || arg == "-fasta" || arg == "--fasta_path" || arg == "-fasta_path") {
            if (i + 1 < argc) config.fasta_path = argv[++i];
        }
        else if (arg == "-T" || arg == "--timeout" || arg == "-timeout" || arg == "--measure_timeout") {
            if (i + 1 < argc) config.measure_timeout = std::stod(argv[++i]);
        }
        else if (arg == "-r" || arg == "--runs" || arg == "--greedyE_runs" || arg == "-greedyE_runs") {
            if (i + 1 < argc) config.greedyE_runs = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "-j" || arg == "-c" || arg == "--threads" || arg == "--n_cores" || arg == "-n_cores") {
            if (i + 1 < argc) config.n_cores = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "--method" || arg == "-method") {
            if (i + 1 < argc) config.method = argv[++i];
        }
        else if (arg == "--min_alpha" || arg == "-min_alpha") {
            if (i + 1 < argc) config.min_alpha = std::stod(argv[++i]);
        }
        else if (arg == "--max_alpha" || arg == "-max_alpha") {
            if (i + 1 < argc) config.max_alpha = std::stod(argv[++i]);
        }
        else if (arg == "--format" || arg == "--save_format" || arg == "-output_format" || arg == "--output_format") {
            if (i + 1 < argc) {
                config.save_format = argv[++i];
                if (config.save_format == "txt" || config.save_format == ".txt") {
                    std::cerr << "Notice: '.txt' format is deprecated. Defaulting to sole supported minimizer format '.gm'.\n";
                    config.save_format = "gm";
                }
            }
        }
        else if (arg == "--csv" || arg == "--csv_path" || arg == "-csv") {
            if (i + 1 < argc) config.csv_path = argv[++i];
        }
        else if (arg == "--report_interval" || arg == "-report_interval") {
            if (i + 1 < argc) config.report_interval_seconds = std::stod(argv[++i]);
        }
        else if (arg == "--k_extended" || arg == "-k_extended") {
            if (i + 1 < argc) config.k_extended = static_cast<uint32_t>(std::stoul(argv[++i]));
        }
        else if (arg == "--version_id" || arg == "-version_id" || arg == "--name" || arg == "-name") {
            if (i + 1 < argc) config.version_id = argv[++i];
        }
        else {
            std::cerr << "Warning: Unknown option '" << arg << "' ignored.\n";
        }
    }

    if (config.mode.empty()) {
        std::cerr << "Error: Mode must be specified (create, improve, measure, extend_k, export).\n";
        print_usage(argv[0]);
        return false;
    }

    return true;
}

void run_create(Config& config) {
    if (config.w == 0 || config.k == 0) {
        std::cerr << "Error: Both -w and -k must be specified and > 0 for 'create' mode.\n";
        return;
    }
    if (config.w + config.k >= 64) {
        std::cerr << "Error: (w + k) must be < 64.\n";
        return;
    }

    ensure_directories_exist();

    if (config.output_path.empty()) {
        config.output_path = "output/minimizers/w" + std::to_string(config.w) + "_k" + std::to_string(config.k) + "." + config.save_format;
    }

    uint32_t top_count = std::max(1u, config.top_orders);
    double swapper_time = config.create_swapper_time_minutes;
    uint32_t attempts = std::max(1u, config.swapper_attempts);

    std::cout << "\n======================================================\n";
    if (config.canonical) {
        std::cout << " Creating Canonical Minimizer Order(s) (w=" << config.w << ", k=" << config.k << ")\n";
        std::cout << " Method:          " << (config.method == "random" ? "Random Canonical" : "GreedyCan") << "\n";
    } else {
        std::cout << " Creating Minimizer Order(s) (w=" << config.w << ", k=" << config.k << ")\n";
        std::cout << " Method:          " << (config.method == "random" ? "Random" : "GreedyE") << "\n";
    }
    if (config.method != "random") {
        std::cout << " Runs:            " << config.greedyE_runs 
                  << " | Alpha range: [" << config.min_alpha << ", " << config.max_alpha << "]\n";
    }
    std::cout << " Top Orders:      " << top_count << "\n";
    if (swapper_time > 0.0) {
        std::cout << " Swapper Phase:   " << attempts << " attempt(s)/order, " 
                  << swapper_time << " min/attempt\n";
    } else {
        std::cout << " Swapper Phase:   Disabled (0 min)\n";
    }
    std::cout << " Worker Threads:  " << (config.n_cores > 0 ? config.n_cores : std::thread::hardware_concurrency()) << "\n";
    std::cout << "======================================================\n";

    std::vector<CandidateOrder> candidates;
    auto t_start = std::chrono::high_resolution_clock::now();

    if (config.canonical) {
        if (config.method == "random") {
            for (uint64_t t = 0; t < top_count; ++t) {
                std::vector<uint64_t> ord = get_random_canonical_order(config.k);
                boost::multiprecision::cpp_int gc = prob_gc_can(config.w, config.k, ord);
                candidates.push_back({ static_cast<size_t>(t), ord, gc, 0, 0, 0, 0, 0 });
            }
            std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
                return a.gc_count < b.gc_count;
            });
        }
        else {
            auto top_results = parallel_run_top_canonical(config, config.w, config.k, static_cast<uint32_t>(top_count));
            for (size_t i = 0; i < top_results.size(); ++i) {
                candidates.push_back({ i, top_results[i].ans, top_results[i].gc_count, 0, 0, 0, 0, 0 });
            }
        }

        if (candidates.empty()) {
            std::cerr << "Error: No candidates generated.\n";
            return;
        }

        if (swapper_time > 0.0) {
            run_swapper_can_multi_candidates(candidates, attempts, swapper_time, config.w, config.k, config.n_cores, config.report_interval_seconds);
        }

        auto t_end = std::chrono::high_resolution_clock::now();
        double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

        for (auto& cand : candidates) {
            cand.binary_density = calc_density(cand.gc_count, config.k, config.w);
            cand.binary_factor = (config.w + 1) * cand.binary_density;
            cand.rev_factor = cand.binary_factor;
            cand.dna_upper_bound = cand.binary_density;
            cand.dna_factor = cand.binary_factor;
        }

        // Save orders to file(s)
        std::string main_path = config.output_path;
        save_order_path(main_path, candidates[0].order);

        std::string stem = main_path;
        std::string ext = "." + config.save_format;
        size_t dot_pos = main_path.rfind('.');
        if (dot_pos != std::string::npos) {
            stem = main_path.substr(0, dot_pos);
            ext = main_path.substr(dot_pos);
        }

        if (candidates.size() > 1) {
            for (size_t i = 0; i < candidates.size(); ++i) {
                std::string sub_path = stem + "_top" + std::to_string(i + 1) + ext;
                save_order_path(sub_path, candidates[i].order);
            }
        }

        std::cout << "\n======================================================\n";
        std::cout << " Canonical Minimizer Creation Completed in " << std::fixed << std::setprecision(2) << total_elapsed << " s\n";
        std::cout << " Total Candidates Generated/Kept: " << candidates.size() << "\n";
        std::cout << " Best Canonical Binary Density:   " << std::fixed << std::setprecision(6) << candidates[0].binary_density << "\n";
        std::cout << " Best Canonical Density Factor:   " << std::setprecision(4) << candidates[0].binary_factor << "\n";
        std::cout << " Reversed Density Factor:         " << std::setprecision(4) << candidates[0].rev_factor << "\n";
        std::cout << " DNA Density Upper Bound:         " << std::setprecision(6) << candidates[0].dna_upper_bound << "\n";
        std::cout << " DNA Density Factor Upper Bound:  " << std::setprecision(4) << candidates[0].dna_factor << "\n";
        std::cout << " Primary Order Saved:             " << main_path << "\n";
        if (candidates.size() > 1) {
            std::cout << " All " << candidates.size() << " Orders Saved: " << stem << "_top1" << ext << " .. _top" << candidates.size() << ext << "\n";
        }
        std::cout << "======================================================\n";
        return;
    }

    if (config.method == "random") {
        uint64_t n_kmers = 1ULL << config.k;
        std::random_device rd;
        std::mt19937_64 g(rd());

        for (uint64_t t = 0; t < top_count; ++t) {
            std::vector<uint64_t> ord(n_kmers);
            for (uint64_t i = 0; i < n_kmers; ++i) ord[i] = i;
            std::shuffle(ord.begin(), ord.end(), g);
            boost::multiprecision::cpp_int gc = compute_gc_count(config.w, config.k, ord);
            candidates.push_back({ static_cast<size_t>(t), ord, gc, 0, 0, 0, 0, 0 });
        }
        std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
            return a.gc_count < b.gc_count;
        });
    }
    else {
        auto top_results = parallel_run_top(config, config.w, config.k, static_cast<uint32_t>(top_count), false);
        for (size_t i = 0; i < top_results.size(); ++i) {
            candidates.push_back({ i, top_results[i].ans, top_results[i].gc_count, 0, 0, 0, 0, 0 });
        }
    }

    if (candidates.empty()) {
        std::cerr << "Error: No candidates generated.\n";
        return;
    }

    // Always enforce reverse symmetry on each initial candidate
    for (auto& cand : candidates) {
        auto rev = get_reversed_order(cand.order);
        boost::multiprecision::cpp_int rev_gc = compute_gc_count(config.w, config.k, rev);
        if (rev_gc < cand.gc_count) {
            cand.order = rev;
            cand.gc_count = rev_gc;
        }
    }
    std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
        return a.gc_count < b.gc_count;
    });

    // Run Swapper on top candidates if swapper_time > 0
    if (swapper_time > 0.0) {
        run_swapper_multi_candidates(candidates, attempts, swapper_time, config.w, config.k, config.n_cores, config.report_interval_seconds);
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

    // Compute metrics for all candidates
    for (auto& cand : candidates) {
        cand.binary_density = calc_density(cand.gc_count, config.k, config.w);
        cand.binary_factor = (config.w + 1) * cand.binary_density;
        auto rev = get_reversed_order(cand.order);
        boost::multiprecision::cpp_int rev_gc = compute_gc_count(config.w, config.k, rev);
        double rev_d = calc_density(rev_gc, config.k, config.w);
        cand.rev_factor = (config.w + 1) * rev_d;
        cand.dna_upper_bound = (cand.binary_density + rev_d) / 2.0;
        cand.dna_factor = (config.w + 1) * cand.dna_upper_bound;
    }

    // Save orders to file(s)
    std::string main_path = config.output_path;
    save_order_path(main_path, candidates[0].order);

    std::string stem = main_path;
    std::string ext = "." + config.save_format;
    size_t dot_pos = main_path.rfind('.');
    if (dot_pos != std::string::npos) {
        stem = main_path.substr(0, dot_pos);
        ext = main_path.substr(dot_pos);
    }

    if (candidates.size() > 1) {
        for (size_t i = 0; i < candidates.size(); ++i) {
            std::string sub_path = stem + "_top" + std::to_string(i + 1) + ext;
            save_order_path(sub_path, candidates[i].order);
        }
    }

    std::cout << "\n======================================================\n";
    std::cout << " Generation & Optimization Complete in " << std::fixed << std::setprecision(2) << total_elapsed << " s\n";
    std::cout << "======================================================\n";

    if (candidates.size() > 1) {
        std::cout << "\n--- Top " << candidates.size() << " Candidates Ranking ---\n";
        std::cout << std::left << std::setw(6) << "Rank"
                  << std::setw(20) << "Charged Windows"
                  << std::setw(16) << "Bin Density"
                  << std::setw(14) << "Bin Factor"
                  << std::setw(14) << "Rev Factor"
                  << std::setw(16) << "DNA Bound Fac" << "\n";
        std::cout << std::string(86, '-') << "\n";

        for (size_t i = 0; i < candidates.size(); ++i) {
            std::cout << std::left << std::setw(6) << ("#" + std::to_string(i + 1) + (i == 0 ? "*" : ""))
                      << std::setw(20) << candidates[i].gc_count
                      << std::setw(16) << std::fixed << std::setprecision(6) << candidates[i].binary_density
                      << std::setw(14) << std::setprecision(4) << candidates[i].binary_factor
                      << std::setw(14) << std::setprecision(4) << candidates[i].rev_factor
                      << std::setw(16) << std::setprecision(4) << candidates[i].dna_factor << "\n";
        }
        std::cout << "\nSaved files:\n";
        std::cout << "  Best (#1): " << main_path << "\n";
        std::cout << "  All top candidates: " << stem << "_top1" << ext << " ... " << stem << "_top" << candidates.size() << ext << "\n";
    }
    else {
        std::cout << "Saved best order to: " << main_path << "\n";
    }

    // Detailed metrics for the best order (#1)
    std::cout << "\n--- Best Order Density Metrics (w=" << config.w << ", k=" << config.k << ") ---\n";
    std::cout << "Binary Charged (w+k)-Windows Count: " << candidates[0].gc_count << "\n";
    std::cout << "Binary Density:                     " << std::setprecision(6) << candidates[0].binary_density << "\n";
    std::cout << "Binary Density Factor:              " << std::setprecision(4) << candidates[0].binary_factor << "\n";
    std::cout << "Reversed Density Factor:            " << std::setprecision(4) << candidates[0].rev_factor << "\n";
    std::cout << "DNA Density Upper Bound:            " << std::setprecision(6) << candidates[0].dna_upper_bound << "\n";
    std::cout << "DNA Density Factor Upper Bound:     " << std::setprecision(4) << candidates[0].dna_factor << "\n";
    std::cout << "======================================================\n\n";
}

void run_improve(Config& config) {
    if (config.path.empty()) {
        std::cerr << "Error: Input order path (-i or --input) is required for 'improve' mode.\n";
        return;
    }
    if (config.w == 0) {
        std::cerr << "Error: Window size -w must be specified and > 0 for 'improve' mode.\n";
        return;
    }

    std::cout << "Loading order from: " << config.path << "\n";
    std::vector<uint64_t> order;
    try {
        order = load_order_path(config.path);
    }
    catch (const std::exception& e) {
        std::cerr << "Error loading order: " << e.what() << "\n";
        return;
    }

    if (order.empty()) {
        std::cerr << "Error: Loaded order is empty.\n";
        return;
    }

    config.k = static_cast<uint32_t>(std::round(std::log2(order.size())));
    std::cout << "Inferred k = " << config.k << " from order size (" << order.size() << ")\n";

    bool is_can = is_canonical_order(order, config.k);
    if (config.canonical || is_can) {
        if (!is_can) {
            std::cout << "[Canonical] Loaded order is not canonical.\n";
            std::cout << "            Converting to canonical order (effective rank = min(rank(x), rank(rev(x))))...\n";
            order = make_canonical_order(order, config.k);
        } else {
            std::cout << "[Canonical] Detected canonical order: order[x] == order[rev(x)] for all k-mers.\n";
        }
        config.canonical = true;

        if (config.output_path.empty()) {
            std::string out = config.path;
            std::string suffix = "_improved_w" + std::to_string(config.w) + "_can";
            size_t dot_pos = out.rfind('.');
            if (dot_pos != std::string::npos) {
                out.insert(dot_pos, suffix);
            }
            else {
                out += suffix + ".gm";
            }
            config.output_path = out;
        }

        std::cout << "\n======================================================\n";
        std::cout << " Improving Canonical Minimizer Order (w=" << config.w << ", k=" << config.k << ")\n";
        std::cout << " Swapper Mode:   Auto Canonical (1s calibration + fastest algorithm)\n";
        std::cout << " Duration:       " << config.max_swapper_time_minutes << " minutes\n";
        std::cout << " Threads:        " << (config.n_cores > 0 ? config.n_cores : std::thread::hardware_concurrency()) << "\n";
        std::cout << "======================================================\n";

        boost::multiprecision::cpp_int init_gc = prob_gc_can(config.w, config.k, order);
        double init_density = calc_density(init_gc, config.k, config.w);
        double init_factor = (config.w + 1) * init_density;

        std::cout << "Initial Canonical Charged (w+k)-Windows Count: " << init_gc << "\n";
        std::cout << "Initial Canonical Binary Density:              " << std::setprecision(6) << init_density << "\n";
        std::cout << "Initial Canonical Density Factor:              " << std::setprecision(4) << init_factor << "\n\n";

        double max_time_seconds = config.max_swapper_time_minutes * 60.0;
        auto t_start = std::chrono::high_resolution_clock::now();

        SwapperResult res = run_swapper_can_auto(order, config.w, config.k, max_time_seconds, config.n_cores, config.report_interval_seconds, true);
        std::vector<uint64_t> improved_order = res.best_order;
        boost::multiprecision::cpp_int final_gc = res.best_gc_count;

        auto t_end = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(t_end - t_start).count();

        double final_density = calc_density(final_gc, config.k, config.w);
        double final_factor = (config.w + 1) * final_density;

        std::cout << "\n======================================================\n";
        std::cout << " Canonical Swapper Completed in " << std::fixed << std::setprecision(2) << elapsed << " s\n";
        std::cout << " Swaps Performed: " << res.accepted_swaps << "\n";
        std::cout << " Algorithm Used:  " << res.algorithm << "\n";
        std::cout << " Initial Canonical Binary Density: " << std::fixed << std::setprecision(6) << init_density
                  << " (factor: " << std::setprecision(4) << init_factor << ")\n";
        std::cout << " Initial DNA Upper Bound:          " << std::setprecision(6) << init_density
                  << " (factor: " << std::setprecision(4) << init_factor << ")\n";
        std::cout << " Final Canonical Binary Density:   " << std::fixed << std::setprecision(6) << final_density
                  << " (factor: " << std::setprecision(4) << final_factor << ")\n";
        std::cout << " Final DNA Upper Bound:            " << std::setprecision(6) << final_density
                  << " (factor: " << std::setprecision(4) << final_factor << ")\n";

        save_order_path(config.output_path, improved_order);
        std::cout << " Improved Canonical Order saved to: " << config.output_path << "\n";
        std::cout << "======================================================\n";
        return;
    }

    if (config.output_path.empty()) {
        std::string out = config.path;
        std::string suffix = "_improved_w" + std::to_string(config.w);
        size_t dot_pos = out.rfind('.');
        if (dot_pos != std::string::npos) {
            out.insert(dot_pos, suffix);
        }
        else {
            out += suffix + ".gm";
        }
        config.output_path = out;
    }

    std::cout << "\n======================================================\n";
    std::cout << " Improving Minimizer Order (w=" << config.w << ", k=" << config.k << ")\n";
    std::cout << " Swapper Mode:   Auto (1s calibration + fastest algorithm)\n";
    std::cout << " Duration:       " << config.max_swapper_time_minutes << " minutes\n";
    std::cout << " Threads:        " << (config.n_cores > 0 ? config.n_cores : std::thread::hardware_concurrency()) << "\n";
    std::cout << "======================================================\n";

    uint64_t w = config.w;
    uint64_t k = config.k;
    boost::multiprecision::cpp_int init_gc = compute_gc_count(config.w, config.k, order);
    double init_density = calc_density(init_gc, config.k, config.w);
    double init_factor = (config.w + 1) * init_density;

    std::cout << "Initial Binary Charged (w+k)-Windows Count: " << init_gc << "\n";
    std::cout << "Initial Binary Density:                     " << std::setprecision(6) << init_density << "\n";
    std::cout << "Initial Binary Density Factor:              " << std::setprecision(4) << init_factor << "\n\n";

    double max_time_seconds = config.max_swapper_time_minutes * 60.0;
    auto t_start = std::chrono::high_resolution_clock::now();

    SwapperResult res = run_swapper_auto(order, config.w, config.k, max_time_seconds, config.n_cores, config.report_interval_seconds, true);
    std::vector<uint64_t> improved_order = res.best_order;
    boost::multiprecision::cpp_int final_gc = res.best_gc_count;

    auto t_end = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(t_end - t_start).count();

    double final_density = calc_density(final_gc, config.k, config.w);

    // Reverse symmetry check - ALWAYS active
    auto final_rev = get_reversed_order(improved_order);
    boost::multiprecision::cpp_int final_rev_gc = compute_gc_count(config.w, config.k, final_rev);
    double final_rev_density = calc_density(final_rev_gc, config.k, config.w);

    if (final_rev_gc < final_gc) {
        std::cout << "\n[Reverse Symmetry] Reversed order achieved lower binary density (" 
                  << std::setprecision(6) << final_rev_density << " < " << final_density 
                  << "). Adopting reversed order as primary.\n";
        improved_order = final_rev;
        final_gc = final_rev_gc;
        final_density = final_rev_density;
        final_rev = get_reversed_order(improved_order);
        final_rev_gc = compute_gc_count(config.w, config.k, final_rev);
        final_rev_density = calc_density(final_rev_gc, config.k, config.w);
    }

    double final_factor = (config.w + 1) * final_density;
    double final_rev_factor = (config.w + 1) * final_rev_density;
    double improvement = init_factor - final_factor;
    double pct_improvement = (init_factor > 0) ? (improvement / init_factor * 100.0) : 0.0;
    double final_dna_upper_bound = (final_density + final_rev_density) / 2.0;
    double final_dna_factor = (config.w + 1) * final_dna_upper_bound;

    save_order_path(config.output_path, improved_order);

    std::cout << "\n======================================================\n";
    std::cout << " Optimization Summary\n";
    std::cout << "======================================================\n";
    std::cout << "Elapsed Time:                               " << std::fixed << std::setprecision(2) << elapsed << " s\n";
    std::cout << "Final Binary Charged (w+k)-Windows Count:   " << final_gc << " (change: " << (final_gc - init_gc) << ")\n";
    std::cout << "Final Binary Density:                       " << std::setprecision(6) << final_density << "\n";
    std::cout << "Final Density Factor:                       " << std::setprecision(4) << final_factor << "\n";
    std::cout << "Factor Improvement:                         " << std::setprecision(4) << improvement << " (" << std::setprecision(2) << pct_improvement << "%)\n";
    std::cout << "Reversed Density Factor:                    " << std::setprecision(4) << final_rev_factor << "\n";
    std::cout << "DNA Density Upper Bound:                    " << std::setprecision(6) << final_dna_upper_bound << "\n";
    std::cout << "DNA Density Factor Upper Bound:             " << std::setprecision(4) << final_dna_factor << "\n";
    std::cout << "Saved improved order to:                    " << config.output_path << "\n";
    std::cout << "======================================================\n\n";
}

void run_measure(Config& config) {
    if (config.path.empty()) {
        std::cerr << "Error: Input order path (-i or --input) is required for 'measure' mode.\n";
        return;
    }

    std::cout << "Loading order from: " << config.path << "\n";
    std::vector<uint64_t> order;
    try {
        order = load_order_path(config.path);
    }
    catch (const std::exception& e) {
        std::cerr << "Error loading order: " << e.what() << "\n";
        return;
    }

    if (order.empty()) {
        std::cerr << "Error: Loaded order is empty.\n";
        return;
    }

    config.k = static_cast<uint32_t>(std::round(std::log2(order.size())));
    std::cout << "Inferred k = " << config.k << " from order size (" << order.size() << ")\n";

    if (config.w == 0) {
        if (config.w_max > 0) {
            config.w = config.w_max;
        } else {
            std::cerr << "Error: Window size -w is required for measurement.\n";
            return;
        }
    }

    bool is_can = is_canonical_order(order, config.k);
    if (config.canonical || is_can) {
        if (!is_can) {
            std::cout << "[Canonical] Loaded order is not canonical.\n";
            std::cout << "            Converting to canonical order (effective rank = min(rank(x), rank(rev(x))))...\n";
            order = make_canonical_order(order, config.k);
            is_can = true;
        } else {
            std::cout << "[Canonical] Detected canonical order: order[x] == order[rev(x)] for all k-mers.\n";
        }
    }

    uint64_t filled = fill_placeholder_ranks(order, config.k, is_can || config.canonical);
    if (filled > 0) {
        std::cout << "[Order Completion] Assigned sequential ranks to " << filled << " unranked placeholder (2^k) k-mers.\n";
    }

    // If FASTA sequence file is provided, measure empirical density on the real sequence
    if (!config.fasta_path.empty()) {
        std::cout << "\n======================================================\n";
        std::cout << " Empirical FASTA Sequence Density Measurement (w=" << config.w << ", k=" << config.k << ")\n";
        std::cout << " Order File:  " << config.path << "\n";
        std::cout << " FASTA File:  " << config.fasta_path << "\n";
        std::cout << "======================================================\n";
        auto emp_res = measure_fasta_empirical_density(config.w, config.k, order, config.fasta_path);
        std::cout << "FASTA Windows Processed:   " << emp_res.total_windows << "\n";
        std::cout << "Minimizer Positions:       " << emp_res.minimizer_spots << "\n";
        std::cout << "Empirical FASTA Density:   " << std::fixed << std::setprecision(6) << emp_res.density << "\n";
        std::cout << "Empirical Density Factor:  " << std::setprecision(4) << emp_res.density_factor << "\n";
        std::cout << "Computation Time:          " << std::setprecision(4) << emp_res.elapsed_seconds << " s\n";
        std::cout << "======================================================\n\n";
    }

    if (config.canonical || is_can) {
        std::cout << "\n======================================================\n";
        std::cout << " Canonical Minimizer Density Measurement (w=" << config.w << ", k=" << config.k << ")\n";
        std::cout << " Order File: " << config.path << "\n";
        std::cout << " Time Limit: " << config.measure_timeout << " s\n";
        std::cout << " Concurrently Racing: Exact Canonical Counting vs 63-bit LFSR On-The-Fly Stream\n";
        std::cout << "======================================================\n";

        CanonicalMeasurementResult can_res = measure_canonical_density_race(config.w, config.k, order, config.measure_timeout);
        if (can_res.is_exact) {
            std::cout << "\n--- Canonical Density Results (Exact Windows Counting) (w=" << config.w << ", k=" << config.k << ") ---\n";
            std::cout << "Algorithm Winner:                      " << can_res.winner << "\n";
            std::cout << "Canonical Charged (w+k)-Windows Count: " << can_res.gc_count << "\n";
            std::cout << "Canonical Binary Density:              " << std::fixed << std::setprecision(6) << can_res.density << "\n";
            std::cout << "Canonical Density Factor:              " << std::setprecision(4) << can_res.density_factor << "\n";
            std::cout << "Reversed Density Factor:               " << std::setprecision(4) << can_res.reversed_factor << "\n";
            std::cout << "DNA Density Upper Bound:               " << std::setprecision(6) << can_res.dna_upper_bound << "\n";
            std::cout << "DNA Density Factor Upper Bound:        " << std::setprecision(4) << can_res.dna_factor_upper_bound << "\n";
            std::cout << "Computation Time:                      " << std::setprecision(4) << can_res.elapsed_seconds << " s\n";
        } else {
            std::cout << "\n--- Canonical Density Results (LFSR 63-bit Stream Simulation) (w=" << config.w << ", k=" << config.k << ") ---\n";
            std::cout << "Notice: Exact calculation exceeded time limit (" << config.measure_timeout << " s).\n";
            std::cout << "Reporting On-The-Fly LFSR Empirical Estimate:\n";
            std::cout << "LFSR Random Windows Processed:         " << can_res.lfsr_windows << "\n";
            std::cout << "Canonical Binary Density:              " << std::fixed << std::setprecision(6) << can_res.density << "\n";
            std::cout << "Canonical Density Factor:              " << std::setprecision(4) << can_res.density_factor << "\n";
            std::cout << "Reversed Density Factor:               " << std::setprecision(4) << can_res.reversed_factor << "\n";
            std::cout << "DNA Density Upper Bound:               " << std::setprecision(6) << can_res.dna_upper_bound << "\n";
            std::cout << "DNA Density Factor Upper Bound:        " << std::setprecision(4) << can_res.dna_factor_upper_bound << "\n";
            std::cout << "Simulation Time:                       " << std::setprecision(4) << can_res.elapsed_seconds << " s\n";
        }
        std::cout << "======================================================\n\n";

        if (config.w_max > 0) {
            std::cout << "Measuring canonical density across range w = 1.." << config.w_max << "...\n";
            std::ofstream csv;
            if (!config.csv_path.empty()) {
                csv.open(config.csv_path);
                csv << "w,k,charged_windows,density,density_factor,reversed_factor,dna_upper_bound,dna_factor_upper_bound\n";
            }
            for (uint32_t cur_w = 1; cur_w <= config.w_max; ++cur_w) {
                boost::multiprecision::cpp_int cur_gc = prob_gc_can(cur_w, config.k, order);
                double d = calc_density(cur_gc, config.k, cur_w);
                double f = (cur_w + 1) * d;
                std::cout << "w=" << std::setw(3) << cur_w << " | Windows: " << cur_gc 
                          << " | Density: " << std::fixed << std::setprecision(6) << d 
                          << " | Factor: " << std::setprecision(4) << f 
                          << " | DNA Upper Bound: " << std::setprecision(6) << d 
                          << " (Factor: " << std::setprecision(4) << f << ")\n";
                if (csv.is_open()) {
                    csv << cur_w << "," << config.k << "," << cur_gc << "," << std::fixed << std::setprecision(6) << d << "," << std::setprecision(4) << f << "," << f << "," << d << "," << f << "\n";
                }
            }
            if (csv.is_open()) {
                std::cout << "Saved canonical range measurements to: " << config.csv_path << "\n";
            }
        }
        return;
    }

    if (config.w == 0) {
        if (config.w_max > 0) {
            config.w = config.w_max;
        }
        else {
            std::cerr << "Error: Window size -w is required for measurement.\n";
            return;
        }
    }

    std::cout << "\n======================================================\n";
    std::cout << " Minimizer Density Measurement (w=" << config.w << ", k=" << config.k << ")\n";
    std::cout << " Order File: " << config.path << "\n";
    std::cout << " Time Limit: " << config.measure_timeout << " seconds\n";
    std::cout << " Concurrently Racing: DFS, DP, and 63-bit LFSR On-The-Fly Stream\n";
    std::cout << " (2 threads per exact algorithm + 2 threads for LFSR)\n";
    std::cout << "======================================================\n";

    FullDensityMeasurementResult race_res = measure_density_parallel_race(config.w, config.k, order, config.measure_timeout);

    if (race_res.exact_won) {
        std::cout << "Primary Order:   Exact algorithm (" << race_res.primary_winner << ") returned in " 
                  << std::fixed << std::setprecision(4) << race_res.primary_time << " s\n";
        std::cout << "Reversed Order:  Exact algorithm (" << race_res.reversed_winner << ") returned in " 
                  << std::fixed << std::setprecision(4) << race_res.reversed_time << " s\n";

        std::cout << "\n--- Exact Density Results (w=" << config.w << ", k=" << config.k << ") ---\n";
        std::cout << "Binary Charged (w+k)-Windows Count: " << race_res.primary_gc << "\n";
        std::cout << "Binary Density:                     " << std::fixed << std::setprecision(6) << race_res.primary_density << "\n";
        std::cout << "Binary Density Factor:              " << std::setprecision(4) << race_res.primary_factor << "\n";
        std::cout << "Reversed Density Factor:            " << std::setprecision(4) << race_res.reversed_factor << "\n";
        std::cout << "DNA Density Upper Bound:            " << std::setprecision(6) << race_res.dna_upper_bound << "\n";
        std::cout << "DNA Density Factor Upper Bound:     " << std::setprecision(4) << race_res.dna_factor_upper_bound << "\n";
    } else {
        std::cout << "Notice: Exact calculations did not both finish within time limit (" << config.measure_timeout << " s).\n";
        std::cout << "Reporting On-The-Fly 63-bit LFSR Stream Empirical Estimates:\n";
        if (race_res.primary_is_exact) {
            std::cout << "Primary Order:   Exact (" << race_res.primary_winner << ", " << std::fixed << std::setprecision(4) << race_res.primary_time << " s)\n";
        } else {
            std::cout << "Primary Order:   LFSR Simulation (" << race_res.primary_lfsr_windows << " random windows, " 
                      << std::fixed << std::setprecision(4) << race_res.primary_time << " s)\n";
        }
        if (race_res.reversed_is_exact) {
            std::cout << "Reversed Order:  Exact (" << race_res.reversed_winner << ", " << std::fixed << std::setprecision(4) << race_res.reversed_time << " s)\n";
        } else {
            std::cout << "Reversed Order:  LFSR Simulation (" << race_res.reversed_lfsr_windows << " random windows, " 
                      << std::fixed << std::setprecision(4) << race_res.reversed_time << " s)\n";
        }

        std::cout << "\n--- LFSR Density Results (w=" << config.w << ", k=" << config.k << ") ---\n";
        std::cout << "Binary Density:                     " << std::fixed << std::setprecision(6) << race_res.primary_density << "\n";
        std::cout << "Binary Density Factor:              " << std::setprecision(4) << race_res.primary_factor << "\n";
        std::cout << "Reversed Density Factor:            " << std::setprecision(4) << race_res.reversed_factor << "\n";
        std::cout << "DNA Density Upper Bound:            " << std::setprecision(6) << race_res.dna_upper_bound << "\n";
        std::cout << "DNA Density Factor Upper Bound:     " << std::setprecision(4) << race_res.dna_factor_upper_bound << "\n";
    }
    std::cout << "======================================================\n\n";

    if (config.w_max > 0) {
        std::cout << "Measuring density across range w = 1.." << config.w_max << "...\n";
        std::ofstream csv;
        if (!config.csv_path.empty()) {
            csv.open(config.csv_path);
            csv << "w,k,charged_windows,density,density_factor,reversed_factor,dna_upper_bound,dna_factor_upper_bound\n";
        }
        std::vector<uint64_t> rev_order(order.size());
        for (size_t i = 0; i < order.size(); ++i) rev_order[reverse_kmer(i, config.k)] = order[i];

        for (uint32_t cur_w = 1; cur_w <= config.w_max; ++cur_w) {
            boost::multiprecision::cpp_int cur_gc = compute_gc_count(cur_w, config.k, order);
            boost::multiprecision::cpp_int rev_gc = compute_gc_count(cur_w, config.k, rev_order);
            double d = calc_density(cur_gc, config.k, cur_w);
            double rev_d = calc_density(rev_gc, config.k, cur_w);
            double f = (cur_w + 1) * d;
            double rev_f = (cur_w + 1) * rev_d;
            double dna_bound = (d + rev_d) / 2.0;
            double dna_f = (cur_w + 1) * dna_bound;

            std::cout << "w=" << std::setw(3) << cur_w << " | Windows: " << cur_gc 
                      << " | Density: " << std::fixed << std::setprecision(6) << d 
                      << " | Factor: " << std::setprecision(4) << f 
                      << " | DNA Upper Bound: " << std::setprecision(6) << dna_bound 
                      << " (Factor: " << std::setprecision(4) << dna_f << ")\n";
            if (csv.is_open()) {
                csv << cur_w << "," << config.k << "," << cur_gc << "," << std::fixed << std::setprecision(6) << d << "," << std::setprecision(4) << f << "," << rev_f << "," << dna_bound << "," << dna_f << "\n";
            }
        }
        if (csv.is_open()) {
            std::cout << "Saved range measurements to: " << config.csv_path << "\n";
        }
    }
    else if (!config.csv_path.empty()) {
        std::ofstream csv(config.csv_path, std::ios::app);
        if (csv.is_open()) {
            csv << config.w << "," << config.k << "," << race_res.primary_density << "," << race_res.primary_factor << ","
                << race_res.reversed_density << "," << race_res.reversed_factor << ","
                << race_res.dna_upper_bound << "," << race_res.dna_factor_upper_bound << "\n";
            std::cout << "Appended measurement to: " << config.csv_path << "\n\n";
        }
    }
}

void run_extend_k(Config& config) {
    if (config.path.empty()) {
        std::cerr << "Error: Input order path (-i or --input) is required for 'extend_k' mode.\n";
        return;
    }

    std::cout << "Loading order from: " << config.path << "\n";
    std::vector<uint64_t> order;
    try {
        order = load_order_path(config.path);
    }
    catch (const std::exception& e) {
        std::cerr << "Error loading order: " << e.what() << "\n";
        return;
    }

    if (order.empty()) {
        std::cerr << "Error: Loaded order is empty.\n";
        return;
    }

    config.k = static_cast<uint32_t>(std::round(std::log2(order.size())));
    std::cout << "Inferred initial k = " << config.k << " from order size (" << order.size() << ")\n";

    if (config.canonical) {
        if (!is_canonical_order(order, config.k)) {
            std::cout << "[Canonical] Loaded order is not canonical.\n"
                      << "            Converting to canonical order (effective rank = min(rank(x), rank(rev(x))))...\n";
            order = make_canonical_order(order, config.k);
        } else {
            std::cout << "[Canonical] Detected canonical order: order[x] == order[rev(x)] for all k-mers.\n";
        }

        uint32_t target_k = config.k_extended > config.k ? config.k_extended : (config.k + 2);
        if ((target_k - config.k) % 2 != 0) {
            target_k += 1;
            std::cout << "[Canonical] Note: Canonical extension extends both prefix and suffix bits (k -> k+2, k+4...).\n"
                      << "            Adjusting target k to " << target_k << ".\n";
        }

        std::cout << "\n======================================================\n";
        std::cout << " Extending Canonical Minimizer Order: k=" << config.k << " -> " << target_k;
        if (config.w > 0) std::cout << " (w=" << config.w << ")";
        std::cout << "\n";
        std::cout << " Step size:              +2 (symmetric extension on both sides)\n";
        std::cout << " Swapper time per step:  " << config.max_swapper_time_minutes << " minutes\n";
        std::cout << "======================================================\n";

        if (config.w > 0) {
            boost::multiprecision::cpp_int init_gc = prob_gc_can(config.w, config.k, order);
            double init_d = calc_density(init_gc, config.k, config.w);
            std::cout << "Initial Canonical Density (k=" << config.k << "): " << std::fixed << std::setprecision(6) 
                      << init_d << " (factor: " << (config.w + 1) * init_d 
                      << " | DNA Upper Bound: " << init_d << ")\n";
        }

        std::vector<uint64_t> current_order = order;
        bool dfs_already_won = false;
        uint32_t total_steps = (target_k - config.k) / 2;
        for (uint32_t step_k = config.k + 2; step_k <= target_k; step_k += 2) {
            uint32_t step_num = (step_k - config.k) / 2;
            std::cout << "\n>>> [Step " << step_num << "/" << total_steps 
                      << "] Extending canonically from k=" << (step_k - 2) << " to k=" << step_k << "...\n";

            current_order = get_explicitly_extended_canonical_order(current_order, step_k - 2);
            std::cout << "Extended order size: " << current_order.size() << " (2^" << step_k << ")\n";

            if (config.w > 0) {
                boost::multiprecision::cpp_int ext_gc = prob_gc_can(config.w, step_k, current_order);
                double ext_d = calc_density(ext_gc, step_k, config.w);
                std::cout << "Pre-swap Canonical Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                          << ext_d << " (factor: " << (config.w + 1) * ext_d 
                          << " | DNA Upper Bound: " << ext_d << ")\n";

                if (config.max_swapper_time_minutes > 0) {
                    std::cout << "Improving k=" << step_k << " canonical order with Swapper (" 
                              << config.max_swapper_time_minutes << " min)...\n";
                    double max_time_seconds = config.max_swapper_time_minutes * 60.0;
                    std::string forced_algo = dfs_already_won ? "swap_can_dfs" : "";
                    auto res = run_swapper_can_auto(current_order, config.w, step_k, max_time_seconds, config.n_cores, config.report_interval_seconds, true, forced_algo);
                    if (res.algorithm == "swap_can_dfs") {
                        dfs_already_won = true;
                    }
                    current_order = res.best_order;

                    boost::multiprecision::cpp_int post_gc = res.best_gc_count;
                    double post_d = calc_density(post_gc, step_k, config.w);
                    double post_fac = (config.w + 1) * post_d;
                    std::cout << "Post-swap Canonical Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                              << post_d << " (factor: " << std::setprecision(4) << post_fac 
                              << " | DNA Upper Bound: " << post_d << ")\n";
                }
            }
        }

        if (config.output_path.empty()) {
            std::string out = config.path;
            std::string suffix = "_extended_k" + std::to_string(target_k) + "_can";
            size_t dot_pos = out.rfind('.');
            if (dot_pos != std::string::npos) {
                out.insert(dot_pos, suffix);
            }
            else {
                out += suffix + ".gm";
            }
            config.output_path = out;
        }

        if (config.w > 0) {
            boost::multiprecision::cpp_int final_gc = prob_gc_can(config.w, target_k, current_order);
            double final_d = calc_density(final_gc, target_k, config.w);
            double final_fac = (config.w + 1) * final_d;
            std::cout << "\n======================================================\n";
            std::cout << " Canonical Extension Summary\n";
            std::cout << "======================================================\n";
            std::cout << "Final K-mer size:                       k=" << target_k << "\n";
            std::cout << "Final Canonical Charged (w+k)-Windows:  " << final_gc << "\n";
            std::cout << "Final Canonical Density:                " << std::fixed << std::setprecision(6) << final_d << "\n";
            std::cout << "Final Canonical Density Factor:         " << std::setprecision(4) << final_fac << "\n";
            std::cout << "Saved canonical order to:               " << config.output_path << "\n";
            std::cout << "======================================================\n\n";
        }

        save_order_path(config.output_path, current_order);
        return;
    }

    uint32_t target_k = config.k_extended > config.k ? config.k_extended : (config.k + 1);

    std::cout << "\n======================================================\n";
    std::cout << " Extending Minimizer Order: k=" << config.k << " -> " << target_k;
    if (config.w > 0) std::cout << " (w=" << config.w << ")";
    std::cout << "\n";
    std::cout << " Swapper time per step: " << config.max_swapper_time_minutes << " minutes\n";
    std::cout << "======================================================\n";

    if (config.w > 0) {
        boost::multiprecision::cpp_int init_gc = compute_gc_count(config.w, config.k, order);
        double init_d = calc_density(init_gc, config.k, config.w);
        std::cout << "Initial Density (k=" << config.k << "): " << std::fixed << std::setprecision(6) 
                  << init_d << " (factor: " << (config.w + 1) * init_d << ")\n";
    }

    std::vector<uint64_t> current_order = order;
    bool dfs_already_won = false;
    for (uint32_t step_k = config.k + 1; step_k <= target_k; ++step_k) {
        std::cout << "\n>>> [Step " << (step_k - config.k) << "/" << (target_k - config.k) 
                  << "] Extending from k=" << (step_k - 1) << " to k=" << step_k << "...\n";
        
        current_order = get_explicitly_extended_order(current_order);
        std::cout << "Extended order size: " << current_order.size() << " (2^" << step_k << ")\n";

        if (config.w > 0) {
            boost::multiprecision::cpp_int ext_gc = compute_gc_count(config.w, step_k, current_order);
            double ext_d = calc_density(ext_gc, step_k, config.w);
            std::cout << "Pre-swap Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                      << ext_d << " (factor: " << (config.w + 1) * ext_d << ")\n";

            if (config.max_swapper_time_minutes > 0) {
                std::cout << "Improving k=" << step_k << " order with Swapper (" 
                          << config.max_swapper_time_minutes << " min)...\n";
                double max_time_seconds = config.max_swapper_time_minutes * 60.0;
                std::string forced_algo = dfs_already_won ? "swap_dfs" : "";
                auto res = run_swapper_auto(current_order, config.w, step_k, max_time_seconds, config.n_cores, config.report_interval_seconds, true, forced_algo);
                if (res.algorithm == "swap_dfs") {
                    dfs_already_won = true;
                }
                current_order = res.best_order;

                boost::multiprecision::cpp_int post_gc = res.best_gc_count;
                auto step_rev = get_reversed_order(current_order);
                boost::multiprecision::cpp_int step_rev_gc = compute_gc_count(config.w, step_k, step_rev);
                if (step_rev_gc < post_gc) {
                    std::cout << "[Reverse Symmetry] Reversed order achieved lower binary density ("
                              << calc_density(step_rev_gc, step_k, config.w) << " < "
                              << calc_density(post_gc, step_k, config.w) << "). Adopting reversed order.\n";
                    current_order = step_rev;
                    post_gc = step_rev_gc;
                }

                double post_d = calc_density(post_gc, step_k, config.w);
                double post_fac = (config.w + 1) * post_d;
                std::cout << "Post-swap Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                          << post_d << " (factor: " << std::setprecision(4) << post_fac << ")\n";
            }
        }
    }

    if (config.output_path.empty()) {
        std::string out = config.path;
        std::string suffix = "_extended_k" + std::to_string(target_k);
        size_t dot_pos = out.rfind('.');
        if (dot_pos != std::string::npos) {
            out.insert(dot_pos, suffix);
        }
        else {
            out += suffix + ".gm";
        }
        config.output_path = out;
    }

    if (config.w > 0) {
        boost::multiprecision::cpp_int final_gc = compute_gc_count(config.w, target_k, current_order);
        auto final_rev = get_reversed_order(current_order);
        boost::multiprecision::cpp_int rev_gc = compute_gc_count(config.w, target_k, final_rev);
        if (rev_gc < final_gc) {
            std::cout << "\n[Reverse Symmetry] Reversed order achieved lower binary density ("
                      << calc_density(rev_gc, target_k, config.w) << " < "
                      << calc_density(final_gc, target_k, config.w) << "). Adopting reversed order as primary.\n";
            current_order = final_rev;
            final_gc = rev_gc;
            final_rev = get_reversed_order(current_order);
            rev_gc = compute_gc_count(config.w, target_k, final_rev);
        }

        double final_d = calc_density(final_gc, target_k, config.w);
        double final_fac = (config.w + 1) * final_d;
        double rev_d = calc_density(rev_gc, target_k, config.w);
        double rev_fac = (config.w + 1) * rev_d;
        double dna_bound = (final_d + rev_d) / 2.0;
        double dna_fac = (config.w + 1) * dna_bound;

        std::cout << "--- Final Density Metrics (w=" << config.w << ", k=" << target_k << ") ---\n";
        std::cout << "Binary Density Factor:          " << std::setprecision(4) << final_fac << "\n";
        std::cout << "Reversed Density Factor:        " << std::setprecision(4) << rev_fac << "\n";
        std::cout << "DNA Density Upper Bound:        " << std::setprecision(6) << dna_bound << "\n";
        std::cout << "DNA Density Factor Upper Bound: " << std::setprecision(4) << dna_fac << "\n";
    }

    save_order_path(config.output_path, current_order);
    std::cout << "\n======================================================\n";
    std::cout << " Final Extended Order (k=" << target_k << ", size " << current_order.size() << ") saved to:\n";
    std::cout << "   " << config.output_path << "\n";
    std::cout << "======================================================\n\n";
}

void run_create_smaller_w_and_improve(Config& config, uint32_t w_base, uint32_t w_target) {
    if (w_base == 0 || w_target == 0 || config.k == 0) {
        std::cerr << "Error: Base w, Target W, and k must all be specified and > 0.\n";
        return;
    }
    if (w_target + config.k >= 64) {
        std::cerr << "Error: (target_w + k) must be < 64.\n";
        return;
    }

    ensure_directories_exist();

    if (config.output_path.empty()) {
        config.output_path = "output/minimizers/w" + std::to_string(w_target) + "_from_w" + std::to_string(w_base) + "_k" + std::to_string(config.k) + (config.canonical ? "_can." : ".") + config.save_format;
    }

    uint32_t top_count = std::max(1u, config.top_orders);
    double swapper_time = config.max_swapper_time_minutes;
    uint32_t attempts = std::max(1u, config.swapper_attempts);

    std::cout << "\n======================================================\n";
    std::cout << " Create for Smaller w (" << w_base << ") and Improve for Larger W (" << w_target << ")\n";
    std::cout << " Minimizer Type:  " << (config.canonical ? "Canonical" : "Standard") << "\n";
    std::cout << " K-mer size:      k=" << config.k << "\n";
    std::cout << " Base Window:     w=" << w_base << " (fast base generation)\n";
    std::cout << " Target Window:   w=" << w_target << " (evaluation & swapper phase)\n";
    std::cout << " Top Candidates:  " << top_count << "\n";
    if (swapper_time > 0.0) {
        std::cout << " Swapper Phase:   " << attempts << " attempt(s)/candidate, " << swapper_time << " min/attempt\n";
    } else {
        std::cout << " Swapper Phase:   Disabled (0 min)\n";
    }
    std::cout << " Worker Threads:  " << (config.n_cores > 0 ? config.n_cores : std::thread::hardware_concurrency()) << "\n";
    std::cout << "======================================================\n";

    std::vector<CandidateOrder> candidates;
    auto t_start = std::chrono::high_resolution_clock::now();

    if (config.canonical) {
        if (config.method == "random") {
            for (uint64_t t = 0; t < top_count; ++t) {
                std::vector<uint64_t> ord = get_random_canonical_order(config.k);
                boost::multiprecision::cpp_int gc = prob_gc_can(w_target, config.k, ord);
                candidates.push_back({ static_cast<size_t>(t), ord, gc, 0, 0, 0, 0, 0 });
            }
        } else {
            std::cout << ">>> Phase 1: Running GreedyCan on base window w=" << w_base << " to find top-" << top_count << " orders...\n";
            auto top_results = parallel_run_top_canonical(config, w_base, config.k, static_cast<uint32_t>(top_count));
            std::cout << ">>> Phase 2: Evaluating candidate orders on target window w=" << w_target << "...\n";
            for (size_t i = 0; i < top_results.size(); ++i) {
                boost::multiprecision::cpp_int gc_target = prob_gc_can(w_target, config.k, top_results[i].ans);
                candidates.push_back({ i, top_results[i].ans, gc_target, 0, 0, 0, 0, 0 });
            }
        }
        std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
            return a.gc_count < b.gc_count;
        });

        if (candidates.empty()) {
            std::cerr << "Error: No candidates generated.\n";
            return;
        }

        if (swapper_time > 0.0) {
            std::cout << ">>> Phase 3: Optimizing " << candidates.size() << " candidates via Swapper on target w=" << w_target << "...\n";
            run_swapper_can_multi_candidates(candidates, attempts, swapper_time, w_target, config.k, config.n_cores, config.report_interval_seconds);
        }

        auto t_end = std::chrono::high_resolution_clock::now();
        double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

        for (auto& cand : candidates) {
            cand.binary_density = calc_density(cand.gc_count, config.k, w_target);
            cand.binary_factor = (w_target + 1) * cand.binary_density;
            cand.rev_factor = cand.binary_factor;
            cand.dna_upper_bound = cand.binary_density;
            cand.dna_factor = cand.binary_factor;
        }

        std::string main_path = config.output_path;
        save_order_path(main_path, candidates[0].order);

        std::string stem = main_path;
        std::string ext = "." + config.save_format;
        size_t dot_pos = main_path.rfind('.');
        if (dot_pos != std::string::npos) {
            stem = main_path.substr(0, dot_pos);
            ext = main_path.substr(dot_pos);
        }

        if (candidates.size() > 1) {
            for (size_t i = 0; i < candidates.size(); ++i) {
                std::string sub_path = stem + "_top" + std::to_string(i + 1) + ext;
                save_order_path(sub_path, candidates[i].order);
            }
        }

        std::cout << "\n======================================================\n";
        std::cout << " Canonical Optimization Completed in " << std::fixed << std::setprecision(2) << total_elapsed << " s\n";
        std::cout << " Best Canonical Binary Density (w=" << w_target << "): " << std::fixed << std::setprecision(6) << candidates[0].binary_density << "\n";
        std::cout << " Best Canonical Density Factor:             " << std::setprecision(4) << candidates[0].binary_factor << "\n";
        std::cout << " Reversed Density Factor:                   " << std::setprecision(4) << candidates[0].rev_factor << "\n";
        std::cout << " DNA Density Upper Bound:                   " << std::setprecision(6) << candidates[0].dna_upper_bound << "\n";
        std::cout << " DNA Density Factor Upper Bound:            " << std::setprecision(4) << candidates[0].dna_factor << "\n";
        std::cout << " Primary Order Saved:                       " << main_path << "\n";
        if (candidates.size() > 1) {
            std::cout << " All " << candidates.size() << " Orders Saved: " << stem << "_top1" << ext << " .. _top" << candidates.size() << ext << "\n";
        }
        std::cout << "======================================================\n";
        return;
    }

    // Standard mode
    if (config.method == "random") {
        for (uint64_t t = 0; t < top_count; ++t) {
            std::vector<uint64_t> ord = get_random_order(config.k);
            boost::multiprecision::cpp_int gc = compute_gc_count(w_target, config.k, ord);
            candidates.push_back({ static_cast<size_t>(t), ord, gc, 0, 0, 0, 0, 0 });
        }
    } else {
        std::cout << ">>> Phase 1: Running GreedyE on base window w=" << w_base << " to find top-" << top_count << " orders...\n";
        auto top_results = parallel_run_top(config, w_base, config.k, static_cast<uint32_t>(top_count), false);
        std::cout << ">>> Phase 2: Evaluating candidate orders on target window w=" << w_target << "...\n";
        for (size_t i = 0; i < top_results.size(); ++i) {
            boost::multiprecision::cpp_int gc_target = compute_gc_count(w_target, config.k, top_results[i].ans);
            candidates.push_back({ i, top_results[i].ans, gc_target, 0, 0, 0, 0, 0 });
        }
    }

    if (candidates.empty()) {
        std::cerr << "Error: No candidates generated.\n";
        return;
    }

    for (auto& cand : candidates) {
        auto rev = get_reversed_order(cand.order);
        boost::multiprecision::cpp_int rev_gc = compute_gc_count(w_target, config.k, rev);
        if (rev_gc < cand.gc_count) {
            cand.order = rev;
            cand.gc_count = rev_gc;
        }
    }

    std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
        return a.gc_count < b.gc_count;
    });

    if (swapper_time > 0.0) {
        std::cout << ">>> Phase 3: Optimizing " << candidates.size() << " candidates via Swapper on target w=" << w_target << "...\n";
        run_swapper_multi_candidates(candidates, attempts, swapper_time, w_target, config.k, config.n_cores, config.report_interval_seconds);
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

    for (auto& cand : candidates) {
        auto rev = get_reversed_order(cand.order);
        boost::multiprecision::cpp_int rev_gc = compute_gc_count(w_target, config.k, rev);
        if (rev_gc < cand.gc_count) {
            cand.order = rev;
            cand.gc_count = rev_gc;
            rev_gc = compute_gc_count(w_target, config.k, get_reversed_order(cand.order));
        }
        cand.binary_density = calc_density(cand.gc_count, config.k, w_target);
        cand.binary_factor = (w_target + 1) * cand.binary_density;
        double rev_d = calc_density(rev_gc, config.k, w_target);
        cand.rev_factor = (w_target + 1) * rev_d;
        cand.dna_upper_bound = (cand.binary_density + rev_d) / 2.0;
        cand.dna_factor = (cand.binary_factor + cand.rev_factor) / 2.0;
    }

    std::string main_path = config.output_path;
    save_order_path(main_path, candidates[0].order);

    std::string stem = main_path;
    std::string ext = "." + config.save_format;
    size_t dot_pos = main_path.rfind('.');
    if (dot_pos != std::string::npos) {
        stem = main_path.substr(0, dot_pos);
        ext = main_path.substr(dot_pos);
    }

    if (candidates.size() > 1) {
        for (size_t i = 0; i < candidates.size(); ++i) {
            std::string sub_path = stem + "_top" + std::to_string(i + 1) + ext;
            save_order_path(sub_path, candidates[i].order);
        }
    }

    std::cout << "\n======================================================\n";
    std::cout << " Optimization Completed in " << std::fixed << std::setprecision(2) << total_elapsed << " s\n";
    std::cout << " Best Binary Density (w=" << w_target << "):        " << std::fixed << std::setprecision(6) << candidates[0].binary_density << "\n";
    std::cout << " Best Binary Density Factor:        " << std::setprecision(4) << candidates[0].binary_factor << "\n";
    std::cout << " Reversed Density Factor:           " << std::setprecision(4) << candidates[0].rev_factor << "\n";
    std::cout << " DNA Density Upper Bound:           " << std::setprecision(6) << candidates[0].dna_upper_bound << "\n";
    std::cout << " DNA Density Factor Upper Bound:    " << std::setprecision(4) << candidates[0].dna_factor << "\n";
    std::cout << " Primary Order Saved:               " << main_path << "\n";
    if (candidates.size() > 1) {
        std::cout << " All " << candidates.size() << " Orders Saved: " << stem << "_top1" << ext << " .. _top" << candidates.size() << ext << "\n";
    }
    std::cout << "======================================================\n";
}

void run_create_and_extend_k(Config& config, uint32_t initial_k, uint32_t target_k) {
    if (config.w == 0 || initial_k == 0 || target_k <= initial_k) {
        std::cerr << "Error: w, initial_k, and target_k (> initial_k) must be specified.\n";
        return;
    }
    if (config.w + target_k >= 64) {
        std::cerr << "Error: (w + target_k) must be < 64.\n";
        return;
    }

    ensure_directories_exist();

    if (config.output_path.empty()) {
        config.output_path = "output/minimizers/w" + std::to_string(config.w) + "_k" + std::to_string(target_k) + "_from_k" + std::to_string(initial_k) + (config.canonical ? "_can." : ".") + config.save_format;
    }

    std::cout << "\n======================================================\n";
    std::cout << " Create Base Order (k=" << initial_k << ") + Step-by-Step Extension (-> k=" << target_k << ")\n";
    std::cout << " Minimizer Type:  " << (config.canonical ? "Canonical (step +2)" : "Standard (step +1)") << "\n";
    std::cout << " Window size:     w=" << config.w << "\n";
    std::cout << " Initial k:       k=" << initial_k << "\n";
    std::cout << " Target k:        k=" << target_k << "\n";
    std::cout << " Base Runs:       " << config.greedyE_runs << "\n";
    std::cout << " Swapper Time:    " << config.max_swapper_time_minutes << " min per step\n";
    std::cout << "======================================================\n";

    std::vector<uint64_t> current_order;

    if (config.canonical) {
        if ((target_k - initial_k) % 2 != 0) {
            target_k += 1;
            std::cout << "[Canonical] Note: Canonical extension steps by +2. Adjusted target k to " << target_k << ".\n";
        }
        std::cout << "\n>>> Phase 1: Generating base canonical order at k=" << initial_k << "...\n";
        auto top_res = parallel_run_top_canonical(config, config.w, initial_k, 1);
        current_order = top_res[0].ans;

        if (config.max_swapper_time_minutes > 0.0) {
            std::cout << ">>> Running swapper on initial base order (k=" << initial_k << ")...\n";
            double max_secs = config.max_swapper_time_minutes * 60.0;
            auto swap_res = run_swapper_can_auto(current_order, config.w, initial_k, max_secs, config.n_cores, config.report_interval_seconds, true);
            current_order = swap_res.best_order;
        }

        uint32_t total_steps = (target_k - initial_k) / 2;
        bool dfs_already_won = false;
        for (uint32_t step_k = initial_k + 2; step_k <= target_k; step_k += 2) {
            uint32_t step_num = (step_k - initial_k) / 2;
            std::cout << "\n>>> [Step " << step_num << "/" << total_steps 
                      << "] Extending canonically from k=" << (step_k - 2) << " to k=" << step_k << "...\n";
            current_order = get_explicitly_extended_canonical_order(current_order, step_k - 2);

            boost::multiprecision::cpp_int ext_gc = prob_gc_can(config.w, step_k, current_order);
            double ext_d = calc_density(ext_gc, step_k, config.w);
            std::cout << "Pre-swap Canonical Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                      << ext_d << " (factor: " << (config.w + 1) * ext_d << ")\n";

            if (config.max_swapper_time_minutes > 0.0) {
                std::cout << "Improving k=" << step_k << " order with Swapper (" << config.max_swapper_time_minutes << " min)...\n";
                double max_secs = config.max_swapper_time_minutes * 60.0;
                std::string forced_algo = dfs_already_won ? "swap_can_dfs" : "";
                auto res = run_swapper_can_auto(current_order, config.w, step_k, max_secs, config.n_cores, config.report_interval_seconds, true, forced_algo);
                if (res.algorithm == "swap_can_dfs") dfs_already_won = true;
                current_order = res.best_order;

                boost::multiprecision::cpp_int post_gc = res.best_gc_count;
                double post_d = calc_density(post_gc, step_k, config.w);
                std::cout << "Post-swap Canonical Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                          << post_d << " (factor: " << (config.w + 1) * post_d << ")\n";
            }
        }
    } else {
        std::cout << "\n>>> Phase 1: Generating base order at k=" << initial_k << "...\n";
        auto top_res = parallel_run_top(config, config.w, initial_k, 1, false);
        current_order = top_res[0].ans;

        auto rev = get_reversed_order(current_order);
        if (compute_gc_count(config.w, initial_k, rev) < compute_gc_count(config.w, initial_k, current_order)) {
            current_order = rev;
        }

        if (config.max_swapper_time_minutes > 0.0) {
            std::cout << ">>> Running swapper on initial base order (k=" << initial_k << ")...\n";
            double max_secs = config.max_swapper_time_minutes * 60.0;
            auto swap_res = run_swapper_auto(current_order, config.w, initial_k, max_secs, config.n_cores, config.report_interval_seconds, true);
            current_order = swap_res.best_order;
        }

        uint32_t total_steps = target_k - initial_k;
        bool dfs_already_won = false;
        for (uint32_t step_k = initial_k + 1; step_k <= target_k; ++step_k) {
            uint32_t step_num = step_k - initial_k;
            std::cout << "\n>>> [Step " << step_num << "/" << total_steps 
                      << "] Extending from k=" << (step_k - 1) << " to k=" << step_k << "...\n";
            current_order = get_explicitly_extended_order(current_order);

            boost::multiprecision::cpp_int ext_gc = compute_gc_count(config.w, step_k, current_order);
            double ext_d = calc_density(ext_gc, step_k, config.w);
            std::cout << "Pre-swap Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                      << ext_d << " (factor: " << (config.w + 1) * ext_d << ")\n";

            if (config.max_swapper_time_minutes > 0.0) {
                std::cout << "Improving k=" << step_k << " order with Swapper (" << config.max_swapper_time_minutes << " min)...\n";
                double max_secs = config.max_swapper_time_minutes * 60.0;
                std::string forced_algo = dfs_already_won ? "swap_dfs" : "";
                auto res = run_swapper_auto(current_order, config.w, step_k, max_secs, config.n_cores, config.report_interval_seconds, true, forced_algo);
                if (res.algorithm == "swap_dfs") dfs_already_won = true;
                current_order = res.best_order;

                boost::multiprecision::cpp_int post_gc = res.best_gc_count;
                double post_d = calc_density(post_gc, step_k, config.w);
                std::cout << "Post-swap Density (k=" << step_k << "): " << std::fixed << std::setprecision(6) 
                          << post_d << " (factor: " << (config.w + 1) * post_d << ")\n";
            }
        }
    }

    save_order_path(config.output_path, current_order);
    std::cout << "\n>>> Saved final extended order to: " << config.output_path << "\n\n";
}

void run_export(Config& config) {
    if (config.path.empty()) {
        std::cerr << "Error: Input order path (-i or --input) is required for 'export' mode.\n";
        return;
    }
    if (config.output_path.empty()) {
        std::string out = config.path;
        size_t dot_pos = out.rfind('.');
        if (dot_pos != std::string::npos) {
            out = out.substr(0, dot_pos);
        }
        out += "." + config.save_format;
        config.output_path = out;
    }

    std::cout << "Exporting order from: " << config.path << " -> " << config.output_path << "\n";
    std::vector<uint64_t> order = load_order_path(config.path);
    save_order_path(config.output_path, order);
    std::cout << "Exported " << order.size() << " elements successfully.\n";
}

static std::string read_input(const std::string& prompt_msg, const std::string& default_val = "") {
    std::cout << prompt_msg;
    if (!default_val.empty()) {
        std::cout << " [" << default_val << "]";
    }
    std::cout << ": ";
    std::string val;
    if (!std::getline(std::cin, val)) {
        return default_val;
    }
    size_t start = val.find_first_not_of(" \t\r\n");
    if (start == std::string::npos) {
        return default_val;
    }
    size_t end = val.find_last_not_of(" \t\r\n");
    return val.substr(start, end - start + 1);
}

static void pause_menu() {
    std::cout << "\nPress Enter to return to main menu...";
    std::string dummy;
    std::getline(std::cin, dummy);
}

struct OrderFileInfo {
    std::string path;
    std::filesystem::file_time_type last_write;
};

static std::vector<OrderFileInfo> get_saved_orders(const std::vector<std::string>& dirs = { "output/minimizers", "output" }) {
    std::vector<OrderFileInfo> files;
    std::unordered_set<std::string> seen;

    for (const auto& d : dirs) {
        std::error_code ec;
        if (!std::filesystem::exists(d, ec) || !std::filesystem::is_directory(d, ec)) {
            continue;
        }

        for (const auto& entry : std::filesystem::directory_iterator(d, ec)) {
            if (ec) break;
            if (!entry.is_regular_file(ec)) continue;

            std::string ext = entry.path().extension().string();
            std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (ext == ".gm" || ext == ".bin" || ext == ".csv") {
                std::string fname = entry.path().filename().string();
                if (fname == "log_file.txt" || fname.find("log") != std::string::npos) {
                    continue;
                }
                std::string norm_path = entry.path().generic_string();
                if (seen.insert(norm_path).second) {
                    files.push_back({ norm_path, entry.last_write_time(ec) });
                }
            }
        }
    }

    std::sort(files.begin(), files.end(), [](const OrderFileInfo& a, const OrderFileInfo& b) {
        return a.last_write > b.last_write;
    });

    return files;
}

static std::string select_or_input_order(const std::string& default_prompt = "Input minimizer path (.gm / .bin / .csv)") {
    auto saved_orders = get_saved_orders();

    if (!saved_orders.empty()) {
        std::cout << "\nAvailable minimizers in default folders:\n";
        for (size_t i = 0; i < saved_orders.size(); ++i) {
            std::cout << "  [" << (i + 1) << "] " << saved_orders[i].path << "\n";
        }
        std::string prompt = "Select order number [1-" + std::to_string(saved_orders.size()) + "], type custom path, or press Enter for [1]";
        std::string choice = read_input(prompt, "1");
        if (choice == "b" || choice == "back" || choice == "0" || choice == "q") {
            return "";
        }
        try {
            size_t idx = std::stoul(choice);
            if (idx >= 1 && idx <= saved_orders.size()) {
                return saved_orders[idx - 1].path;
            }
        }
        catch (...) {
            // User typed a path string
        }
        return choice;
    }

    return read_input(default_prompt);
}

void run_interactive_menu(Config& config) {
    while (true) {
        std::cout << "\n======================================================\n"
                  << "            GreedyMini Minimizers Toolkit             \n"
                  << "                   Interactive Menu                   \n"
                  << "======================================================\n"
                  << "Current Configuration:\n"
                  << "  - Swapper Time:      " << config.max_swapper_time_minutes << " min (per step/attempt)\n"
                  << "  - Top Orders to Keep:" << config.top_orders << "\n"
                  << "  - Swapper Attempts:  " << config.swapper_attempts << " attempt(s)/order\n"
                  << "  - Worker Threads:    " << (config.n_cores == 0 ? "Auto (" + std::to_string(std::thread::hardware_concurrency()) + ")" : std::to_string(config.n_cores)) << "\n"
                  << "  - GreedyE Runs:      " << config.greedyE_runs << "\n"
                  << "  - Live Report Rate:  Every " << config.report_interval_seconds << " s\n"
                  << "  - Default Format:    " << config.save_format << "\n"
                  << "  - Swapper Mode:      Auto Calibration (1s benchmark -> fastest algorithm)\n"
                  << "  - Reverse Symmetry:  Always Enabled (best binary orientation selected)\n"
                  << "  - Alpha Range:       [" << config.min_alpha << ", " << config.max_alpha << "]\n"
                  << "------------------------------------------------------\n"
                  << "Actions:\n"
                  << "  1. Create a new minimizer order (GreedyE / GreedyCan / Random)\n"
                  << "  2. Improve an existing minimizer order (Swapper)\n"
                  << "  3. Create for smaller w and improve for larger W (top-X Greedy base -> Swapper on target W)\n"
                  << "  4. Extend K step-by-step (k -> k_extended with Swapper)\n"
                  << "  5. Create + Extend K (Generate base order and extend step-by-step)\n"
                  << "  6. Measure density (Exact DFS vs DP vs LFSR race, or empirical on FASTA)\n"
                  << "  7. Export minimizer format (.gm, .bin, .csv)\n"
                  << "  8. Configure Settings\n"
                  << "  0. Exit\n"
                  << "======================================================\n";

        std::string choice = read_input("Select an option [0-8]", "0");
        if (choice == "0" || choice == "exit" || choice == "q") {
            std::cout << "Exiting GreedyMini. Goodbye!\n";
            break;
        }

        if (choice == "1") {
            std::cout << "\n--- 1. Create Minimizer ---\n";
            std::string type_choice = read_input("Minimizer Type (1: Standard, 2: Canonical)", "1");

            std::string w_str = read_input("Window size w", config.w > 0 ? std::to_string(config.w) : "16");
            std::string k_str = read_input("K-mer size k", config.k > 0 ? std::to_string(config.k) : "6");
            std::string meth_choice = read_input(type_choice == "2" ? "Method (1: GreedyCan, 2: Random Canonical)" : "Method (1: GreedyE, 2: Random)", "1");

            uint32_t parsed_w = 16, parsed_k = 6;
            try {
                parsed_w = std::stoul(w_str);
                parsed_k = std::stoul(k_str);
            } catch (...) {}

            std::string runs_str = (meth_choice == "2") ? "" : read_input(type_choice == "2" ? "GreedyCan runs" : "GreedyE runs", std::to_string(config.greedyE_runs));
            std::string min_alpha_str = (meth_choice == "2") ? "" : read_input("Min alpha", std::to_string(config.min_alpha));
            std::string max_alpha_str = (meth_choice == "2") ? "" : read_input("Max alpha", std::to_string(config.max_alpha));
            std::string top_str = read_input("Number of top orders to keep/save", std::to_string(config.top_orders));
            std::string swap_str = read_input("Run Swapper on orders? Enter minutes per attempt (0 to skip)", "0");
            std::string att_str = "1";
            if (!swap_str.empty() && std::stod(swap_str) > 0.0) {
                att_str = read_input("Number of swapper attempts/climbs per order", std::to_string(config.swapper_attempts));
            }

            Config op = config;
            try {
                op.canonical = (type_choice == "2");
                op.w = parsed_w;
                op.k = parsed_k;
                op.method = (meth_choice == "2" ? "random" : "greedyE");
                if (!runs_str.empty()) op.greedyE_runs = std::stoul(runs_str);
                if (!min_alpha_str.empty()) op.min_alpha = std::stod(min_alpha_str);
                if (!max_alpha_str.empty()) op.max_alpha = std::stod(max_alpha_str);
                op.top_orders = std::max(1u, static_cast<uint32_t>(std::stoul(top_str)));
                op.create_swapper_time_minutes = std::max(0.0, std::stod(swap_str));
                op.swapper_attempts = std::max(1u, static_cast<uint32_t>(std::stoul(att_str)));

                std::string def_out = "output/minimizers/w" + std::to_string(op.w) + "_k" + std::to_string(op.k) + (op.canonical ? "_can." : ".") + op.save_format;
                op.output_path = read_input("Output path", def_out);

                run_create(op);
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "2") {
            std::cout << "\n--- 2. Improve Minimizer ---\n";
            std::string in_path = select_or_input_order();
            if (in_path.empty()) {
                pause_menu();
                continue;
            }
            std::string mode_choice = read_input("Improvement Mode (1: Auto-Detect/Standard, 2: Canonical)", "1");

            std::string w_str = read_input("Window size w", config.w > 0 ? std::to_string(config.w) : "16");
            std::string time_str = read_input("Swapper time (minutes)", std::to_string(config.max_swapper_time_minutes));

            Config op = config;
            try {
                op.canonical = (mode_choice == "2");
                op.path = in_path;
                op.w = std::stoul(w_str);
                op.k = 0; // Inferred from file
                op.max_swapper_time_minutes = std::stod(time_str);
                op.method = "auto";

                std::string def_out = in_path;
                size_t dot_pos = def_out.rfind('.');
                std::string suffix = "_improved_w" + std::to_string(op.w) + (op.canonical ? "_can" : "");
                if (dot_pos != std::string::npos) def_out.insert(dot_pos, suffix);
                else def_out += suffix + ".gm";

                op.output_path = read_input("Output path", def_out);
                run_improve(op);
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "3") {
            std::cout << "\n--- 3. Create for Smaller w and Improve for Larger W ---\n";
            std::string type_choice = read_input("Minimizer Type (1: Standard, 2: Canonical)", "1");
            std::string w_base_str = read_input("Base window size w (fast Greedy base generation)", "10");
            std::string w_target_str = read_input("Target window size W (evaluation & swapper phase)", "30");
            std::string k_str = read_input("K-mer size k", "10");
            std::string meth_choice = read_input(type_choice == "2" ? "Method (1: GreedyCan, 2: Random Canonical)" : "Method (1: GreedyE, 2: Random)", "1");
            std::string runs_str = (meth_choice == "2") ? "" : read_input(type_choice == "2" ? "GreedyCan runs" : "GreedyE runs", std::to_string(config.greedyE_runs));
            std::string min_alpha_str = (meth_choice == "2") ? "" : read_input("Min alpha", std::to_string(config.min_alpha));
            std::string max_alpha_str = (meth_choice == "2") ? "" : read_input("Max alpha", std::to_string(config.max_alpha));
            std::string top_str = read_input("Number of top orders from base generation to optimize", "10");
            std::string swap_str = read_input("Swapper time in minutes per candidate attempt", "2.0");
            std::string att_str = read_input("Swapper attempts/climbs per candidate order", std::to_string(config.swapper_attempts));

            Config op = config;
            try {
                uint32_t w_base = std::stoul(w_base_str);
                uint32_t w_target = std::stoul(w_target_str);
                op.canonical = (type_choice == "2");
                op.w = w_target;
                op.k = std::stoul(k_str);
                op.method = (meth_choice == "2" ? "random" : "greedyE");
                if (!runs_str.empty()) op.greedyE_runs = std::stoul(runs_str);
                if (!min_alpha_str.empty()) op.min_alpha = std::stod(min_alpha_str);
                if (!max_alpha_str.empty()) op.max_alpha = std::stod(max_alpha_str);
                op.top_orders = std::max(1u, static_cast<uint32_t>(std::stoul(top_str)));
                op.max_swapper_time_minutes = std::max(0.0, std::stod(swap_str));
                op.swapper_attempts = std::max(1u, static_cast<uint32_t>(std::stoul(att_str)));

                std::string def_out = "output/minimizers/w" + std::to_string(w_target) + "_from_w" + std::to_string(w_base) + "_k" + std::to_string(op.k) + (op.canonical ? "_can." : ".") + op.save_format;
                op.output_path = read_input("Output path", def_out);

                run_create_smaller_w_and_improve(op, w_base, w_target);
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "4") {
            std::cout << "\n--- 4. Extend K Step-by-Step ---\n";
            std::string in_path = select_or_input_order();
            if (in_path.empty()) {
                pause_menu();
                continue;
            }
            std::string ext_choice = read_input("Extension Mode (1: Standard (+1), 2: Canonical (+2))", "1");

            bool is_can = (ext_choice == "2");
            std::string w_str = read_input("Window size w", config.w > 0 ? std::to_string(config.w) : "16");
            std::string target_k_str = read_input(is_can ? "Target k_extended (step size +2)" : "Target k_extended");
            if (target_k_str.empty()) {
                std::cout << "Error: Target k_extended must be provided.\n";
                pause_menu();
                continue;
            }
            std::string time_str = read_input("Swapper time per increase in k (minutes)", std::to_string(config.max_swapper_time_minutes));

            Config op = config;
            try {
                op.canonical = is_can;
                op.path = in_path;
                op.w = std::stoul(w_str);
                op.k = 0; // Inferred from file
                op.k_extended = std::stoul(target_k_str);
                op.max_swapper_time_minutes = std::stod(time_str);
                op.output_path = read_input("Output path (leave empty for default)", "");

                run_extend_k(op);
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "5") {
            std::cout << "\n--- 5. Create + Extend K ---\n";
            std::string type_choice = read_input("Minimizer Type (1: Standard (+1), 2: Canonical (+2))", "1");
            std::string w_str = read_input("Window size w", config.w > 0 ? std::to_string(config.w) : "16");
            std::string init_k_str = read_input("Initial K-mer size k", "4");
            std::string target_k_str = read_input(type_choice == "2" ? "Target extended K-mer size k (step +2)" : "Target extended K-mer size k", "10");
            std::string runs_str = read_input(type_choice == "2" ? "GreedyCan runs for base order" : "GreedyE runs for base order", std::to_string(config.greedyE_runs));
            std::string min_alpha_str = read_input("Min alpha for base order", std::to_string(config.min_alpha));
            std::string max_alpha_str = read_input("Max alpha for base order", std::to_string(config.max_alpha));
            std::string time_str = read_input("Swapper time per step in minutes (0 to skip swapping)", std::to_string(config.max_swapper_time_minutes));

            Config op = config;
            try {
                op.canonical = (type_choice == "2");
                op.w = std::stoul(w_str);
                uint32_t init_k = std::stoul(init_k_str);
                uint32_t target_k = std::stoul(target_k_str);
                op.greedyE_runs = std::stoul(runs_str);
                if (!min_alpha_str.empty()) op.min_alpha = std::stod(min_alpha_str);
                if (!max_alpha_str.empty()) op.max_alpha = std::stod(max_alpha_str);
                op.max_swapper_time_minutes = std::stod(time_str);

                std::string def_out = "output/minimizers/w" + std::to_string(op.w) + "_k" + std::to_string(target_k) + "_from_k" + std::to_string(init_k) + (op.canonical ? "_can." : ".") + op.save_format;
                op.output_path = read_input("Output path", def_out);

                run_create_and_extend_k(op, init_k, target_k);
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "6") {
            std::cout << "\n--- 6. Measure Density ---\n";
            std::string in_path = select_or_input_order();
            if (in_path.empty()) {
                pause_menu();
                continue;
            }
            std::string meas_choice = read_input("Measurement Mode (1: Standard [DFS vs DP vs LFSR race], 2: Canonical [Exact vs LFSR race], 3: Empirical on FASTA sequence)", "1");

            std::string w_str = read_input("Window size w", config.w > 0 ? std::to_string(config.w) : "16");

            Config op = config;
            try {
                op.path = in_path;
                op.w = std::stoul(w_str);
                op.k = 0; // Inferred from file

                if (meas_choice == "3") {
                    op.fasta_path = read_input("FASTA file path (.fa / .fasta)", "sequence_1M.fasta");
                    run_measure(op);
                } else {
                    op.canonical = (meas_choice == "2");
                    std::string timeout_str = read_input("Time limit for exact measurement in seconds (LFSR fallback)", std::to_string(config.measure_timeout));
                    op.measure_timeout = std::stod(timeout_str);
                    std::string fa_check = read_input("Also test on FASTA sequence file? (leave empty to skip)", "");
                    if (!fa_check.empty()) op.fasta_path = fa_check;
                    run_measure(op);
                }
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "7") {
            std::cout << "\n--- 7. Export Minimizer Format ---\n";
            std::string in_path = select_or_input_order();
            if (in_path.empty()) {
                pause_menu();
                continue;
            }
            std::string fmt_str = read_input("Target format (gm, bin, csv)", "csv");

            Config op = config;
            try {
                op.path = in_path;
                op.save_format = fmt_str;
                op.output_path = read_input("Output path (leave empty for default)", "");

                run_export(op);
            }
            catch (const std::exception& e) {
                std::cout << "Error: " << e.what() << "\n";
            }
            pause_menu();
        }
        else if (choice == "8") {
            while (true) {
                std::cout << "\n---------------- Settings Configuration ----------------\n"
                          << "  1. Change Default Swapper Time [Currently: " << config.max_swapper_time_minutes << " min]\n"
                          << "  2. Change Default Top Orders to Keep [Currently: " << config.top_orders << "]\n"
                          << "  3. Change Swapper Attempts per Order [Currently: " << config.swapper_attempts << "]\n"
                          << "  4. Change Number of Worker Threads [Currently: " 
                          << (config.n_cores == 0 ? "Auto (" + std::to_string(std::thread::hardware_concurrency()) + ")" : std::to_string(config.n_cores)) << "]\n"
                          << "  5. Change GreedyE Runs [Currently: " << config.greedyE_runs << "]\n"
                          << "  6. Change Default File Format [Currently: " << config.save_format << "]\n"
                          << "  7. Change Live Reporting Interval [Currently: " << config.report_interval_seconds << " s]\n"
                          << "  8. Change Default Density Race Timeout [Currently: " << config.measure_timeout << " s]\n"
                          << "  9. Change Alpha Range [Currently: " << config.min_alpha << " - " << config.max_alpha << "]\n"
                          << "  0. Back to Main Menu\n"
                          << "  (Note: Reverse symmetry and swapper auto-calibration are always active)\n"
                          << "--------------------------------------------------------\n";
                std::string set_choice = read_input("Select setting to change [0-9]", "0");
                if (set_choice == "0") break;

                try {
                    if (set_choice == "1") {
                        std::string t = read_input("Enter swapper duration in minutes", std::to_string(config.max_swapper_time_minutes));
                        config.max_swapper_time_minutes = std::stod(t);
                        std::cout << "Swapper duration set to: " << config.max_swapper_time_minutes << " min\n";
                    }
                    else if (set_choice == "2") {
                        std::string k_str = read_input("Enter default top orders to keep", std::to_string(config.top_orders));
                        config.top_orders = std::max(1u, static_cast<uint32_t>(std::stoul(k_str)));
                        std::cout << "Top orders to keep set to: " << config.top_orders << "\n";
                    }
                    else if (set_choice == "3") {
                        std::string a_str = read_input("Enter swapper attempts per order", std::to_string(config.swapper_attempts));
                        config.swapper_attempts = std::max(1u, static_cast<uint32_t>(std::stoul(a_str)));
                        std::cout << "Swapper attempts set to: " << config.swapper_attempts << "\n";
                    }
                    else if (set_choice == "4") {
                        std::string th = read_input("Enter thread count (0 for Auto)", std::to_string(config.n_cores));
                        config.n_cores = std::stoul(th);
                        std::cout << "Threads set to: " << (config.n_cores == 0 ? "Auto" : std::to_string(config.n_cores)) << "\n";
                    }
                    else if (set_choice == "5") {
                        std::string r = read_input("Enter GreedyE runs", std::to_string(config.greedyE_runs));
                        config.greedyE_runs = std::stoul(r);
                        std::cout << "GreedyE runs set to: " << config.greedyE_runs << "\n";
                    }
                    else if (set_choice == "6") {
                        std::string f = read_input("Enter default format (gm, bin, csv)", config.save_format);
                        if (f == "txt" || f == ".txt") {
                            std::cout << "Notice: '.txt' format is deprecated. Defaulting to '.gm'.\n";
                            f = "gm";
                        }
                        config.save_format = f;
                        std::cout << "Default format set to: " << config.save_format << "\n";
                    }
                    else if (set_choice == "7") {
                        std::string iv = read_input("Enter live reporting interval in seconds", std::to_string(config.report_interval_seconds));
                        config.report_interval_seconds = std::max(0.5, std::stod(iv));
                        std::cout << "Live reporting interval set to: " << config.report_interval_seconds << " s\n";
                    }
                    else if (set_choice == "8") {
                        std::string tout = read_input("Enter default density race timeout in seconds", std::to_string(config.measure_timeout));
                        config.measure_timeout = std::max(0.1, std::stod(tout));
                        std::cout << "Density race timeout set to: " << config.measure_timeout << " s\n";
                    }
                    else if (set_choice == "9") {
                        std::string a_min = read_input("Enter min alpha", std::to_string(config.min_alpha));
                        std::string a_max = read_input("Enter max alpha", std::to_string(config.max_alpha));
                        config.min_alpha = std::stod(a_min);
                        config.max_alpha = std::stod(a_max);
                        std::cout << "Alpha range set to: [" << config.min_alpha << ", " << config.max_alpha << "]\n";
                    }
                }
                catch (const std::exception& e) {
                    std::cout << "Invalid input: " << e.what() << "\n";
                }
            }
        }
        else {
            std::cout << "Unknown option. Please select 0-8.\n";
        }
    }
}

int main(int argc, char* argv[]) {
    Config config;

    if (argc < 2) {
        run_interactive_menu(config);
        return 0;
    }

    if (!parse_arguments(argc, argv, config)) {
        return 1;
    }

    if (config.mode == "help") {
        return 0;
    }

    if (config.mode == "menu" || config.mode == "interactive") {
        run_interactive_menu(config);
        return 0;
    }

    config.init_log();

    try {
        if (config.mode == "create" || config.mode == "generate" || config.mode == "expected" || config.mode == "greedyE" || config.mode == "greedyCan") {
            run_create(config);
        }
        else if (config.mode == "improve" || config.mode == "swap" || config.mode == "swapper") {
            run_improve(config);
        }
        else if (config.mode == "measure" || config.mode == "density" || config.mode == "density_race" || config.mode == "calc_density") {
            run_measure(config);
        }
        else if (config.mode == "extend_k") {
            run_extend_k(config);
        }
        else if (config.mode == "export") {
            run_export(config);
        }
        else {
            std::cerr << "Error: Unknown mode '" << config.mode << "'.\n";
            print_usage(argv[0]);
            return 1;
        }
    }
    catch (const std::exception& e) {
        std::cerr << "Runtime error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
