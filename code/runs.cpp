#include <iostream>
#include <chrono>
#include <vector>
#include <thread>
#include <mutex>
#include <limits>
#include <fstream>
#include <filesystem>
#include <algorithm>
#include <iomanip>
#include <memory>
#include "functions.h" 
#include "runs.h"
#include "tools.h"
#include "swapper.h"
#include <boost/multiprecision/cpp_dec_float.hpp>
#include "density_and_gc.h"
#include "config.h"
#include "canonical.h"

static std::mutex mtx;

struct TopOrdersTracker {
    std::mutex mtx;
    uint32_t max_keep = 1;
    std::vector<Result> top_results; // kept sorted by gc_count ascending

    void add(const std::vector<uint64_t>& ans, uint64_t gc_count, double alpha, std::atomic<uint64_t>& global_best_gc) {
        std::lock_guard<std::mutex> guard(mtx);
        for (const auto& item : top_results) {
            if (item.gc_count == gc_count && item.ans == ans) {
                return;
            }
        }

        if (top_results.size() < max_keep) {
            top_results.push_back({ ans, gc_count, alpha });
            std::sort(top_results.begin(), top_results.end(), [](const Result& a, const Result& b) {
                return a.gc_count < b.gc_count;
            });
            global_best_gc.store(static_cast<uint64_t>(top_results.front().gc_count), std::memory_order_relaxed);
        }
        else if (gc_count < top_results.back().gc_count) {
            top_results.back() = { ans, gc_count, alpha };
            std::sort(top_results.begin(), top_results.end(), [](const Result& a, const Result& b) {
                return a.gc_count < b.gc_count;
            });
            global_best_gc.store(static_cast<uint64_t>(top_results.front().gc_count), std::memory_order_relaxed);
        }
    }
};

void run_ecogreed(uint32_t W, uint32_t K, Result& best_result, int iterations,
                  std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc, std::vector<uint64_t>& ans,
                  Config& config,
                  std::atomic<uint64_t>& completed_runs,
                  std::atomic<uint64_t>& global_best_gc) {
    for (int i = 0; i < iterations; ++i) {
        double alpha = sample_alpha(config);
        auto [new_ans, gc_count] = ecogreed(W, K, alpha, gc, nongc, ans);

        {
            std::lock_guard<std::mutex> guard(mtx);
            if (gc_count < best_result.gc_count) {
                best_result.ans = new_ans;
                best_result.gc_count = gc_count;
                best_result.actual_alpha = alpha;
                global_best_gc.store(gc_count, std::memory_order_relaxed);
            }
        }
        completed_runs.fetch_add(1, std::memory_order_relaxed);
    }
}

static void run_ecogreed_tracker(uint32_t W, uint32_t K, TopOrdersTracker& tracker, int iterations,
                                 std::vector<uint64_t>& gc, std::vector<uint64_t>& nongc, std::vector<uint64_t>& ans,
                                 Config &config,
                                 std::atomic<uint64_t>& completed_runs,
                                 std::atomic<uint64_t>& global_best_gc) {
    for (int i = 0; i < iterations; ++i) {
        double alpha = sample_alpha(config);
        auto [new_ans, gc_count] = ecogreed(W, K, alpha, gc, nongc, ans);

        tracker.add(new_ans, gc_count, alpha, global_best_gc);
        completed_runs.fetch_add(1, std::memory_order_relaxed);
    }
}

std::vector<Result> parallel_run_top(Config &config, uint32_t W, uint32_t K, uint32_t top_count, const bool save_results) {
    ensure_init_lists(W, K);
    auto [gc, nongc, ans] = load_init_lists(W, K);

    unsigned int num_cores = config.n_cores > 0 ? config.n_cores : std::max(1u, std::thread::hardware_concurrency());
    std::vector<std::thread> threads;
    TopOrdersTracker tracker;
    tracker.max_keep = std::max(1u, top_count);

    int total_iterations = config.greedyE_runs + (num_cores - (config.greedyE_runs % num_cores)) % num_cores;
    int iterations_per_thread = total_iterations / num_cores;

    std::atomic<uint64_t> completed_runs{0};
    std::atomic<uint64_t> global_best_gc{std::numeric_limits<uint64_t>::max()};

    auto start = std::chrono::high_resolution_clock::now();

    for (unsigned int i = 0; i < num_cores; ++i) {
        threads.emplace_back([&, iterations_per_thread]() {
            run_ecogreed_tracker(W, K, tracker, iterations_per_thread, gc, nongc, ans, config, completed_runs, global_best_gc);
        });
    }

    // Live progress monitoring based on config.report_interval_seconds
    double interval = std::max(0.2, config.report_interval_seconds);
    while (completed_runs.load(std::memory_order_relaxed) < static_cast<uint64_t>(total_iterations)) {
        auto loop_start = std::chrono::high_resolution_clock::now();
        while (std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - loop_start).count() < interval) {
            if (completed_runs.load(std::memory_order_relaxed) >= static_cast<uint64_t>(total_iterations)) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(50));
        }

        uint64_t done = completed_runs.load(std::memory_order_relaxed);
        uint64_t best_gc = global_best_gc.load(std::memory_order_relaxed);
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - start).count();

        double pct = (total_iterations > 0) ? (100.0 * done / total_iterations) : 100.0;
        std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << elapsed << "s] "
                  << "Runs: " << done << " / " << total_iterations 
                  << " (" << std::setprecision(1) << pct << "%) | ";

        if (best_gc < std::numeric_limits<uint64_t>::max()) {
            double cur_d = calc_density(best_gc, K, W);
            double cur_fac = (W + 1) * cur_d;
            std::cout << "Current lowest binary density: " << std::setprecision(6) << cur_d 
                      << " (factor: " << std::setprecision(4) << cur_fac << ")    " << std::flush;
        } else {
            std::cout << "Starting initial runs...    " << std::flush;
        }
    }

    for (auto& t : threads) {
        t.join();
    }

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> total_duration = end - start;

    if (!tracker.top_results.empty()) {
        double final_d = calc_density(tracker.top_results[0].gc_count, K, W);
        double final_fac = (W + 1) * final_d;
        std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << total_duration.count() << "s] "
                  << "Runs: " << total_iterations << " / " << total_iterations 
                  << " (100.0%) | Lowest binary density: " << std::setprecision(6) << final_d 
                  << " (factor: " << std::setprecision(4) << final_fac << ")        \n";
    }

    if (save_results && !tracker.top_results.empty()) {
        save_order(W, K, config.min_alpha, config.max_alpha, tracker.top_results[0].ans, false);
    }

    std::cout << "GreedyE time: " << total_duration.count() << " seconds, using " << num_cores 
              << " threads to run " << total_iterations << " iterations ("
              << tracker.top_results.size() << " top candidates kept)\n";

    return tracker.top_results;
}

std::vector<uint64_t> parallel_run(Config &config, uint32_t W, uint32_t K, const bool save_results) {
    auto top = parallel_run_top(config, W, K, 1, save_results);
    return top.empty() ? std::vector<uint64_t>{} : top[0].ans;
}

SwapperBenchmarkComparison benchmark_both_swappers(const std::vector<uint64_t>& order, uint32_t w, uint32_t k, bool verbose, const std::string& forced_algo) {
    SwapperBenchmarkComparison comp;
    if (w + k > 62) {
        if (verbose) {
            std::cout << "\n======================================================\n";
            std::cout << " [Swapper Calibration] Window size w + k = " << (w + k) << " > 62.\n";
            std::cout << " SwapDFS unsupported for large windows (exponential search & integer overflow).\n";
            std::cout << " Directly selecting SwapDP (high-precision cpp_int arithmetic)...\n";
            std::cout << " Calibrating SwapDP rate (1.0s)...\n";
            std::cout << "======================================================\n";
        }
        comp.dp_result = benchmark_swap_dp_1s(w, k, order);
        comp.dp_valid = (comp.dp_result.tries >= 1);
        double rate_dp = 0.0;
        if (comp.dp_valid) {
            rate_dp = static_cast<double>(comp.dp_result.tries) / std::max(0.001, comp.dp_result.swap_time);
            comp.winner = "swap_dp";
            comp.winner_rate = rate_dp;
        } else {
            comp.winner = "none";
            comp.winner_rate = 0.0;
        }
        if (verbose) {
            std::cout << "  SwapDP (cpp_int): initial setup: " << std::fixed << std::setprecision(4) 
                      << comp.dp_result.initial_proc_time << " s | ";
            if (comp.dp_valid) {
                std::cout << comp.dp_result.tries << " iterations, " 
                          << comp.dp_result.accepted_swaps << " accepted swaps ("
                          << std::fixed << std::setprecision(0) << rate_dp << " iter/s)\n";
                std::cout << "------------------------------------------------------\n";
                std::cout << "  Selected: SwapDP (high precision cpp_int for w+k > 62)\n";
                std::cout << "------------------------------------------------------\n";
            } else {
                std::cout << comp.dp_result.tries << " iterations (< 1 iteration completed in test window!)\n";
            }
        }
        return comp;
    }

    if (forced_algo == "swap_dfs") {
        if (verbose) {
            std::cout << "\n======================================================\n";
            std::cout << " [Swapper Calibration] SwapDFS previously won at smaller k.\n";
            std::cout << " Directly selecting SwapDFS (skipping SwapDP benchmark)...\n";
            std::cout << " Calibrating SwapDFS rate (1.0s)...\n";
            std::cout << "======================================================\n";
        }
        comp.dfs_result = benchmark_swap_dfs_1s(w, k, order);
        comp.dfs_valid = (comp.dfs_result.tries >= 1);
        double rate_dfs = 0.0;
        if (comp.dfs_valid) {
            rate_dfs = static_cast<double>(comp.dfs_result.tries) / std::max(0.001, comp.dfs_result.swap_time);
            comp.winner = "swap_dfs";
            comp.winner_rate = rate_dfs;
        }
        else {
            comp.winner = "none";
            comp.winner_rate = 0.0;
        }
        if (verbose) {
            std::cout << "  SwapDFS: initial setup: " << std::fixed << std::setprecision(4) 
                      << comp.dfs_result.initial_proc_time << " s | ";
            if (comp.dfs_valid) {
                std::cout << comp.dfs_result.tries << " iterations, " 
                          << comp.dfs_result.accepted_swaps << " accepted swaps ("
                          << std::fixed << std::setprecision(0) << rate_dfs << " iter/s)\n";
                std::cout << "------------------------------------------------------\n";
                std::cout << "  Selected: SwapDFS (monotonically faster as k increases)\n";
                std::cout << "------------------------------------------------------\n";
            }
            else {
                std::cout << comp.dfs_result.tries << " iterations (< 1 iteration completed in test window!)\n";
            }
        }
        return comp;
    }

    if (verbose) {
        std::cout << "\n======================================================\n";
        std::cout << " [Swapper Calibration] Testing SwapDFS vs SwapDP (1s)\n";
        std::cout << " Measuring swap throughput after initial setup...\n";
        std::cout << "======================================================\n";
    }

    double rate_dfs = 0.0;
    // 1. Benchmark SwapDFS on a single core for 1.0 second
    comp.dfs_result = benchmark_swap_dfs_1s(w, k, order);
    comp.dfs_valid = (comp.dfs_result.tries >= 1);
    if (comp.dfs_valid) {
        rate_dfs = static_cast<double>(comp.dfs_result.tries) / std::max(0.001, comp.dfs_result.swap_time);
    }
    if (verbose) {
        std::cout << "  [1/2] SwapDFS: initial setup: " << std::fixed << std::setprecision(4) 
                  << comp.dfs_result.initial_proc_time << " s | ";
        if (comp.dfs_valid) {
            std::cout << comp.dfs_result.tries << " iterations, " 
                      << comp.dfs_result.accepted_swaps << " accepted swaps ("
                      << std::fixed << std::setprecision(0) << rate_dfs << " iter/s)\n";
        }
        else {
            std::cout << comp.dfs_result.tries << " iterations (< 1 iteration completed in test window!)\n";
        }
    }

    // 2. Benchmark SwapDP on a single core for 1.0 second
    comp.dp_result = benchmark_swap_dp_1s(w, k, order);
    comp.dp_valid = (comp.dp_result.tries >= 1);
    double rate_dp = 0.0;
    if (comp.dp_valid) {
        rate_dp = static_cast<double>(comp.dp_result.tries) / std::max(0.001, comp.dp_result.swap_time);
    }
    if (verbose) {
        std::cout << "  [2/2] SwapDP:  initial setup: " << std::fixed << std::setprecision(4) 
                  << comp.dp_result.initial_proc_time << " s | ";
        if (comp.dp_valid) {
            std::cout << comp.dp_result.tries << " iterations, " 
                      << comp.dp_result.accepted_swaps << " accepted swaps ("
                      << std::fixed << std::setprecision(0) << rate_dp << " iter/s)\n";
        }
        else {
            std::cout << comp.dp_result.tries << " iterations (< 1 iteration completed in test window!)\n";
        }
    }

    // 3. Selection decision based on throughput rate
    if (!comp.dfs_valid && !comp.dp_valid) {
        comp.winner = "none";
        comp.winner_rate = 0.0;
        if (verbose) {
            std::cout << "------------------------------------------------------\n";
            std::cout << "  WARNING: Both algorithms completed < 1 iteration in 1.0s!\n";
            std::cout << "  The problem parameters (w=" << w << ", k=" << k << ") are too large for swapping.\n";
            std::cout << "------------------------------------------------------\n";
        }
    }
    else if (comp.dp_valid && !comp.dfs_valid) {
        comp.winner = "swap_dp";
        comp.winner_rate = rate_dp;
        if (verbose) {
            std::cout << "------------------------------------------------------\n";
            std::cout << "  SwapDFS completed < 1 iteration. Selected: SwapDP\n";
            std::cout << "------------------------------------------------------\n";
        }
    }
    else if (comp.dfs_valid && !comp.dp_valid) {
        comp.winner = "swap_dfs";
        comp.winner_rate = rate_dfs;
        if (verbose) {
            std::cout << "------------------------------------------------------\n";
            std::cout << "  SwapDP completed < 1 iteration. Selected: SwapDFS\n";
            std::cout << "------------------------------------------------------\n";
        }
    }
    else {
        if (rate_dp >= rate_dfs) {
            comp.winner = "swap_dp";
            comp.winner_rate = rate_dp;
            double speedup = rate_dp / std::max(1.0, rate_dfs);
            if (verbose) {
                std::cout << "------------------------------------------------------\n";
                std::cout << "  SwapDP is faster (" << std::fixed << std::setprecision(2) 
                          << speedup << "x throughput). Selected: SwapDP\n";
                std::cout << "------------------------------------------------------\n";
            }
        }
        else {
            comp.winner = "swap_dfs";
            comp.winner_rate = rate_dfs;
            double speedup = rate_dfs / std::max(1.0, rate_dp);
            if (verbose) {
                std::cout << "------------------------------------------------------\n";
                std::cout << "  SwapDFS is faster (" << std::fixed << std::setprecision(2) 
                          << speedup << "x throughput). Selected: SwapDFS\n";
                std::cout << "------------------------------------------------------\n";
            }
        }
    }

    return comp;
}

SwapperResult run_swapper_auto(const std::vector<uint64_t>& order, uint32_t w, uint32_t k,
                              double max_time_seconds, uint32_t n_cores,
                              double report_interval_seconds, bool verbose,
                              const std::string& forced_algo) {
    boost::multiprecision::cpp_int init_gc = compute_gc_count(w, k, order);

    // Phase 1: Benchmark both swappers for 1.0 second each (or skip DP if SwapDFS previously won)
    auto comp = benchmark_both_swappers(order, w, k, verbose, forced_algo);
    if (comp.winner == "none") {
        std::cerr << "\n[!] Swapping completed less than 1 iteration during the benchmark window.\n";
        std::cerr << "    Reported: Less than 1 iteration. Stopping swapper optimization.\n\n";
        SwapperResult fallback;
        fallback.best_order = order;
        fallback.best_gc_count = init_gc;
        fallback.algorithm = "none";
        return fallback;
    }

    // Determine starting order: if a 1-second benchmark improved GC count, adopt it
    std::vector<uint64_t> start_order = order;
    boost::multiprecision::cpp_int start_gc = init_gc;
    if (comp.winner == "swap_dp" && comp.dp_result.best_gc_count < init_gc) {
        start_order = comp.dp_result.best_order;
        start_gc = comp.dp_result.best_gc_count;
    }
    else if (comp.winner == "swap_dfs" && comp.dfs_result.best_gc_count < init_gc) {
        start_order = comp.dfs_result.best_order;
        start_gc = comp.dfs_result.best_gc_count;
    }

    double remaining_time = std::max(0.0, max_time_seconds - 1.0);
    if (remaining_time <= 0.0) {
        SwapperResult res;
        res.best_order = start_order;
        res.best_gc_count = start_gc;
        res.algorithm = comp.winner;
        return res;
    }

    size_t num_threads = n_cores > 0 ? n_cores : std::max(1u, std::thread::hardware_concurrency());
    if (verbose) {
        std::cout << "\nProceeding with full optimization using " << (comp.winner == "swap_dp" ? "SwapDP" : "SwapDFS")
                  << " across " << num_threads << " threads for " << std::fixed << std::setprecision(2)
                  << (remaining_time / 60.0) << " minutes...\n";
    }

    // Calculate batch size from measured 1-second rate:
    // Workers will loop through batch_size iterations with ZERO clock calls!
    double interval = std::max(0.2, report_interval_seconds);
    uint64_t batch_size = std::max<uint64_t>(100ULL, static_cast<uint64_t>(comp.winner_rate * interval));

    std::vector<SwapperResult> results(num_threads);
    std::vector<std::unique_ptr<std::atomic<uint64_t>>> thread_swaps(num_threads);
    for (size_t i = 0; i < num_threads; ++i) {
        thread_swaps[i] = std::make_unique<std::atomic<uint64_t>>(0);
    }

    GlobalBestTracker tracker(start_gc, w + k > 62);
    std::atomic<bool> stop_flag{false};

    std::vector<std::thread> workers;
    for (size_t i = 0; i < num_threads; ++i) {
        workers.emplace_back([&, i]() {
            if (comp.winner == "swap_dp") {
                results[i] = swapper_dp_batch_worker(w, k, start_order, batch_size, stop_flag, *thread_swaps[i], tracker);
            }
            else {
                results[i] = swapper_dfs_batch_worker(w, k, start_order, batch_size, stop_flag, *thread_swaps[i], tracker);
            }
        });
    }

    // Lightweight monitor loop on caller thread (sleeps between intervals)
    auto t_start = std::chrono::high_resolution_clock::now();
    while (true) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();
        if (elapsed >= remaining_time) {
            stop_flag.store(true, std::memory_order_relaxed);
            break;
        }

        double sleep_dur = std::min(interval, remaining_time - elapsed);
        std::this_thread::sleep_for(std::chrono::duration<double>(sleep_dur));

        now = std::chrono::high_resolution_clock::now();
        elapsed = std::chrono::duration<double>(now - t_start).count();
        if (elapsed >= remaining_time) {
            stop_flag.store(true, std::memory_order_relaxed);
        }

        if (verbose) {
            uint64_t cur_swaps = 0;
            for (size_t i = 0; i < num_threads; ++i) {
                cur_swaps += thread_swaps[i]->load(std::memory_order_relaxed);
            }
            boost::multiprecision::cpp_int cur_best_gc = tracker.get();
            double cur_density = calc_density(cur_best_gc, k, w);
            double cur_factor = (w + 1) * cur_density;

            std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << elapsed << "s / "
                      << std::setprecision(1) << remaining_time << "s] "
                      << "Current lowest binary density: " << std::setprecision(6) << cur_density
                      << " (factor: " << std::setprecision(4) << cur_factor << ") | Swaps: " << cur_swaps
                      << "    " << std::flush;
        }
    }

    for (auto& t : workers) {
        t.join();
    }

    if (verbose) {
        std::cout << "\n";
    }

    auto best_it = std::min_element(results.begin(), results.end(),
        [](const auto& a, const auto& b) {
            return a.best_gc_count < b.best_gc_count;
        });

    SwapperResult res = *best_it;
    res.algorithm = comp.winner;
    return res;
}

void run_swapper_multi_candidates(std::vector<CandidateOrder>& candidates,
                                  uint32_t attempts_per_candidate,
                                  double duration_minutes_per_attempt,
                                  uint32_t w, uint32_t k,
                                  uint32_t n_cores,
                                  double report_interval_seconds) {
    if (candidates.empty() || attempts_per_candidate == 0 || duration_minutes_per_attempt <= 0.0) {
        return;
    }

    size_t num_threads = n_cores > 0 ? n_cores : std::max(1u, std::thread::hardware_concurrency());

    struct SwapperJob {
        size_t job_id;
        size_t candidate_id;
        std::vector<uint64_t> initial_order;
    };

    std::vector<SwapperJob> jobs;
    for (size_t c = 0; c < candidates.size(); ++c) {
        for (uint32_t a = 0; a < attempts_per_candidate; ++a) {
            jobs.push_back({ jobs.size(), c, candidates[c].order });
        }
    }

    size_t base_jobs = jobs.size();
    size_t remainder = base_jobs % num_threads;
    size_t extra_runs = 0;
    if (remainder != 0) {
        extra_runs = num_threads - remainder;
        for (size_t i = 0; i < extra_runs; ++i) {
            size_t c_idx = i % candidates.size(); // Give extra runs to best candidates first (#0, #1, ...)
            jobs.push_back({ jobs.size(), c_idx, candidates[c_idx].order });
        }
    }

    std::cout << "\n======================================================\n";
    std::cout << " [Swapper Phase] Multi-Candidate Optimization\n";
    std::cout << " Top Candidates:    " << candidates.size() << "\n";
    std::cout << " Attempts / Cand:   " << attempts_per_candidate << "\n";
    std::cout << " Total Swapper Runs:" << jobs.size() << " (" << base_jobs 
              << " base + " << extra_runs << " rounded up for " << num_threads << " threads)\n";
    std::cout << " Time per Attempt:  " << duration_minutes_per_attempt << " min (" 
              << (duration_minutes_per_attempt * 60.0) << " s)\n";
    std::cout << " Worker Threads:    " << num_threads << "\n";
    std::cout << " Execution Style:   Fully shuffled across all candidates\n";
    std::cout << "======================================================\n";

    // 1-second benchmark calibration to pick faster algorithm (using candidate #0)
    auto comp = benchmark_both_swappers(candidates[0].order, w, k, true);
    if (comp.winner == "none") {
        std::cerr << "\n[!] Swapping completed less than 1 iteration during the benchmark window.\n";
        std::cerr << "    Reported: Less than 1 iteration. Skipping swapper optimization.\n\n";
        return;
    }

    double interval = std::max(0.2, report_interval_seconds);
    uint64_t batch_size = std::max<uint64_t>(100ULL, static_cast<uint64_t>(comp.winner_rate * interval));
    double duration_seconds = duration_minutes_per_attempt * 60.0;

    // Shuffle jobs so candidates are interleaved across threads
    std::random_device rd;
    std::mt19937 g(rd());
    std::shuffle(jobs.begin(), jobs.end(), g);

    boost::multiprecision::cpp_int initial_best_gc_big = candidates[0].gc_count;
    for (const auto& c : candidates) {
        if (c.gc_count < initial_best_gc_big) initial_best_gc_big = c.gc_count;
    }

    std::atomic<size_t> next_job_idx{0};
    std::atomic<size_t> completed_jobs{0};
    GlobalBestTracker tracker(initial_best_gc_big, w + k > 62);
    std::atomic<uint64_t> total_swaps{0};

    std::mutex candidate_res_mtx;
    std::vector<SwapperResult> best_per_candidate(candidates.size());
    for (size_t c = 0; c < candidates.size(); ++c) {
        best_per_candidate[c].best_order = candidates[c].order;
        best_per_candidate[c].best_gc_count = candidates[c].gc_count;
    }

    auto t_start = std::chrono::high_resolution_clock::now();

    std::vector<std::thread> workers;
    for (size_t t = 0; t < num_threads; ++t) {
        workers.emplace_back([&]() {
            while (true) {
                size_t job_idx = next_job_idx.fetch_add(1, std::memory_order_relaxed);
                if (job_idx >= jobs.size()) break;
                const auto& job = jobs[job_idx];

                SwapperResult res;
                if (comp.winner == "swap_dp") {
                    res = swapper_dp_timed_attempt(w, k, job.initial_order, duration_seconds,
                                                   batch_size, total_swaps, tracker);
                } else {
                    res = swapper_dfs_timed_attempt(w, k, job.initial_order, duration_seconds,
                                                    batch_size, total_swaps, tracker);
                }

                // Check reverse symmetry on attempt result
                auto rev = get_reversed_order(res.best_order);
                boost::multiprecision::cpp_int rev_gc = compute_gc_count(w, k, rev);
                if (rev_gc < res.best_gc_count) {
                    res.best_order = rev;
                    res.best_gc_count = rev_gc;
                    tracker.update(rev_gc);
                }

                // Update best for this candidate
                {
                    std::lock_guard<std::mutex> guard(candidate_res_mtx);
                    if (res.best_gc_count < best_per_candidate[job.candidate_id].best_gc_count) {
                        best_per_candidate[job.candidate_id] = res;
                    }
                }

                completed_jobs.fetch_add(1, std::memory_order_relaxed);
            }
        });
    }

    // Monitor loop
    double total_jobs_count = static_cast<double>(jobs.size());
    while (completed_jobs.load(std::memory_order_relaxed) < jobs.size()) {
        auto loop_start = std::chrono::high_resolution_clock::now();
        while (std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - loop_start).count() < interval) {
            if (completed_jobs.load(std::memory_order_relaxed) >= jobs.size()) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(50));
        }

        size_t done = completed_jobs.load(std::memory_order_relaxed);
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();
        double pct = (total_jobs_count > 0) ? ((done * 100.0) / total_jobs_count) : 100.0;
        boost::multiprecision::cpp_int best_gc = tracker.get();
        double cur_d = calc_density(best_gc, k, w);
        double cur_fac = (w + 1) * cur_d;
        uint64_t cur_swaps = total_swaps.load(std::memory_order_relaxed);

        std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << elapsed << "s] "
                  << "Swapper Runs: " << done << " / " << jobs.size() 
                  << " (" << std::setprecision(1) << pct << "%) | "
                  << "Current lowest binary density: " << std::setprecision(6) << cur_d 
                  << " (factor: " << std::setprecision(4) << cur_fac << ") | Swaps: " << cur_swaps
                  << "    " << std::flush;
    }

    for (auto& t : workers) {
        t.join();
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total_elapsed = std::chrono::duration<double>(t_end - t_start).count();

    boost::multiprecision::cpp_int final_best_gc = tracker.get();
    double final_d = calc_density(final_best_gc, k, w);
    double final_fac = (w + 1) * final_d;
    uint64_t total_swaps_count = total_swaps.load(std::memory_order_relaxed);

    std::cout << "\r[Elapsed: " << std::setw(5) << std::fixed << std::setprecision(1) << total_elapsed << "s] "
              << "Swapper Runs: " << jobs.size() << " / " << jobs.size() 
              << " (100.0%) | Lowest binary density: " << std::setprecision(6) << final_d 
              << " (factor: " << std::setprecision(4) << final_fac << ") | Swaps: " << total_swaps_count
              << "        \n";

    // Write improved orders back into candidates
    for (size_t c = 0; c < candidates.size(); ++c) {
        candidates[c].order = best_per_candidate[c].best_order;
        candidates[c].gc_count = best_per_candidate[c].best_gc_count;
    }

    std::sort(candidates.begin(), candidates.end(), [](const CandidateOrder& a, const CandidateOrder& b) {
        return a.gc_count < b.gc_count;
    });
}

void single_run_swapper_v2(Config& config) {
    std::vector<uint64_t> order = load_order_path(config.path);
    config.k = static_cast<uint32_t>(std::round(std::log2(order.size())));
    double max_time_seconds = config.max_swapper_time_minutes * 60.0;
    auto res = run_swapper_auto(order, config.w, config.k, max_time_seconds, config.n_cores, config.report_interval_seconds, true);

    std::string output_path = config.output_path;
    if (output_path.empty()) {
        output_path = config.path;
        std::string suffix = "_improved_w" + std::to_string(config.w);
        size_t pos = output_path.rfind('.');
        if (pos != std::string::npos) {
            output_path.insert(pos, suffix);
        }
        else {
            output_path += suffix + ".gm";
        }
    }

    save_order_path(output_path, res.best_order);
    std::cout << "Order saved in " << output_path << "\n";
}

void single_run_swapper(uint32_t W, uint32_t K, double min_alpha, double max_alpha, const double max_time_seconds) {
    std::vector<uint64_t> order = load_order(W, K, min_alpha, max_alpha, false);
    uint32_t n_cores = static_cast<uint32_t>(std::thread::hardware_concurrency());
    auto res = run_swapper_auto(order, W, K, max_time_seconds, n_cores, 5.0, true);
    save_order(W, K, min_alpha, max_alpha, res.best_order, true);
}
