# GreedyMini

A toolkit to create low-density DNA minimizer orders using a greedy approach, first proposed in the paper *GreedyMini: Generating low-density DNA minimizers*.

> For the original codebase and experimental scripts used in the original paper, please refer to the [paper release (commit a67eb90)](https://github.com/OrensteinLab/GreedyMini/tree/a67eb90dc278ea78111a76d5813cf2ac7662b0ae).

## Table of Contents

- [Introduction](#introduction)
- [Precalculated Minimizers](#precalculated-minimizers)
- [Prerequisites](#prerequisites)
- [Installation](#installation)
- [Interactive Menu Mode](#interactive-menu-mode)
- [Usage (CLI Commands)](#usage-cli-commands)
  - [GM-create: Generating Minimizers (GreedyE / GreedyCan)](#gm-create-generating-minimizers-greedye--greedycan)
  - [GM-improve: Improving Minimizers via Swapper](#gm-improve-improving-minimizers-via-swapper)
  - [GM-measure: Measuring Density](#gm-measure-measuring-density)
  - [GM-k: Generating Minimizers for Large K (k-Extension)](#gm-k-generating-minimizers-for-large-k-k-extension)
- [Accessing the Minimizers](#accessing-the-minimizers)
  - [Exporting the Minimizers](#exporting-the-minimizers)
  - [Loading the Minimizers to Memory](#loading-the-minimizers-to-memory)
- [Changelog](CHANGELOG.md)
- [Citation](#citation)
- [Contact](#contact)

## Introduction

All methods described here generate a *binary* minimizer order. In order to transform the binary minimizer to a DNA minimizer, we first encode the DNA sequence into binary, apply the GreedyMini order on the odd bits, apply a lexicographical order on the even bits (or any other order), and then concatenate the results to get the final rank. The upper bounds for DNA density shown in this toolkit are for the lowest density order between: (1) extending a binary minimizer to DNA using odd bits for GreedyMini and even for lexicographical (2) extending a binary minimizer to DNA using even bits for GreedyMini and odd bits for lexicographical. Note that in both cases the most significant bits come from GreedyMini when calculating the final rank.

<img src="github%20figures/example_binary_to_dna.png" alt="Extending to DNA" width="1200">

To generate minimizers for various $w$ and $k$ values, we recommend first running `create` to generate a minimizer for the set of required $w$ and $k$ values. In case `create` takes too much time (i.e., $w+k$ is large), one can generate a minimizer for smaller values of $w$ or $k$, and then extend them using `improve` or `extend_k`, respectively. Usually it's better to run for smaller $w$ and run `improve`.

Another option is to generate a minimizer for $k' < k$, and then rank the first $k'$ bits using GreedyMini and rank the rest lexicographically (before extending to DNA), very similarly to how we concatenate the ranks in the figure. One can also generate a minimizer for $w' < w$ (as it would still rank all $k$-mers) and use that. If time allows it is always better to generate a minimizer directly or run the Swapper optimizer.

## Precalculated Minimizers

Precalculated lowest-density minimizer orders (both standard and canonical) for various combinations of window size $w$ and $k$-mer size $k$ are available in the dedicated [Minimizers repository](https://github.com/OrensteinLab/Minimizers).

For testing and demonstration, an example order (`example_order_w10_k11.gm`) alongside standalone loader scripts (Python, C++, C, Rust) is provided in [`minimizer loading example`](minimizer%20loading%20example).

## Prerequisites

Before you begin, ensure you have a **64-bit system** (Linux x86_64 / ARM64, macOS Apple Silicon / Intel, or Windows x64).

## Installation

Precompiled standalone binaries are available for **Linux**, **macOS**, and **Windows**. You can download them from the [GitHub Releases page](https://github.com/OrensteinLab/GreedyMini/releases).

If you are using **Linux** or **macOS**, ensure that the executable has execution permissions:
```bash
chmod +x ./GreedyMini
```

On **Windows**, because the precompiled binaries are unsigned, Windows SmartScreen may display a warning (*"Windows protected your PC"*). Click **"More info"** and select **"Run anyway"**.

---

## Interactive Menu Mode

If you launch `GreedyMini` with no arguments (or pass `menu`), it opens a guided, interactive terminal menu:

```bash
./GreedyMini
# or
./GreedyMini menu
```

The interactive menu lets you easily configure settings, browse available orders, create minimizers, run Swapper with multiple candidates, extend $k$, measure densities, and export files without remembering CLI flags.

---

## Usage (CLI Commands)

GreedyMini supports both modern subcommand syntax (`create`, `improve`, `measure`, `extend_k`, `export`) and legacy flag syntax (`-mode expected`, `-mode improve`, etc.).

### GM-create: Generating Minimizers (GreedyE / GreedyCan)

To generate a minimizer with low expected density, run:

```bash
./GreedyMini create -w {w} -k {k} [options]
# Or legacy:
./GreedyMini -mode expected -w {w} -k {k}
```

Where:
- `-w, --w`: The window size $w$.
- `-k, --k`: The $k$-mer size $k$.

#### Key Parameters

- `--canonical, -can`: Enable **canonical minimizer mode** ($rank(x) = \min(rank(x), rank(revcomp(x)))$).
- `-r, --runs, --greedyE_runs`: Number of GreedyE / GreedyCan randomized runs (default: `4096`).
- `-o, --output`: Destination path for the generated order (default: `output/minimizers/w{w}_k{k}.gm`).
- `--top_orders, --top_k`: Number of top candidate orders to save (default: `1`).
- `--time, --swapper_time`: Swapper optimization time in minutes to immediately polish the generated order (default: `0`).
- `--attempts`: Swapper restarts/climbs per candidate order (default: `1`).
- `-j, --threads, --n_cores`: Number of CPU worker threads (default: all available hardware threads).
- `--min_alpha`: Minimum $\alpha$ value (default: `0.939088`).
- `--max_alpha`: Maximum $\alpha$ value (default: `0.999590`).
- `--report_interval`: Interval in seconds for reporting the best density found so far (default: `5.0`).

Example:
```bash
./GreedyMini create -w 16 -k 6 --runs 4096 --canonical -o output/minimizers/w16_k6_can.gm
```

---

### GM-improve: Improving Minimizers via Swapper

To optimize an existing minimizer order (or adapt an order created for a smaller $w$ to a larger target $W$):

```bash
./GreedyMini improve -i {path} -w {w} --time {minutes} [options]
# Or legacy:
./GreedyMini -mode improve -path {path} -w {w} -max_swapper_time_minutes {minutes}
```

Where:
- `-i, --input, -path`: Path to an existing minimizer (`*.gm`, `*.bin`). $k$ is automatically inferred from the file.
- `-w, --w`: Target window size $W$ for swapping.
- `--time, --swapper_time, -max_swapper_time_minutes`: Total Swapper time in minutes.
- `-o, --output`: Path to save the improved order.
- `--canonical, -can`: Enable canonical swapping mode.
- `-j, --threads`: Worker threads for parallel ascent walks.

Swapper automatically benchmarks both SwapDP and SwapDFS for 1 second, selects the faster algorithm for the specified parameters, and executes with batched iterations.

Example:
```bash
./GreedyMini improve -i output/minimizers/w10_k8.gm -w 15 --time 2.0 -o output/minimizers/w10_k8_improved_w15.gm
```

---

### GM-measure: Measuring Density

To measure the expected binary density and DNA upper bound of a minimizer order:

```bash
./GreedyMini measure -i {path} -w {w} [options]
```

Where:
- `-i, --input`: Path to the minimizer file. ($k$ is inferred from file size).
- `-w, --w`: Window size $w$ to evaluate (or `--w_max` to evaluate all $w \in [1, w_{max}]$).
- `-T, --timeout`: Time limit in seconds for exact calculation (default: `10.0` s).
- `--fasta <file>`: (Optional) Measure empirical density directly across a FASTA sequence using a sliding window.

When measuring density without a FASTA sequence, GreedyMini runs exact calculation (DFS and DP) concurrently with an LFSR sequence simulation. If exact calculation finishes within the timeout, the exact density is reported; otherwise, the LFSR simulation estimate is returned.

Example:
```bash
./GreedyMini measure -i output/minimizers/w16_k6.gm -w 16 -T 10
```

---

### GM-k: Generating Minimizers for Large K (k-Extension)

To extend an existing minimizer order step-by-step from $k$ to $k_{extended}$:

```bash
./GreedyMini extend_k -i {path} -w {w} --k_extended {k_extended} --time {minutes_per_step} [options]
# Or legacy:
./GreedyMini -mode extend_k -path {path} -w {w} -k_extended {k_extended} -max_swapper_time_minutes {minutes}
```

Where:
- `-i, --input, -path`: Path to an existing minimizer order.
- `-w, --w`: Window size $w$.
- `--k_extended`: Target $k$-mer size (e.g. extending from $k=4$ to $k=8$).
- `--time`: Swapper time allocated for each intermediate extension step.
- `--canonical, -can`: Canonical extension (extends by $+2$ steps: $k \to k+2 \to \dots$).

Example:
```bash
./GreedyMini extend_k -i output/minimizers/w5_k4.gm -w 5 --k_extended 8 --time 1.0 -o output/minimizers/w5_k8.gm
```

---

## Accessing the Minimizers

Generated minimizers are stored by default in `output/minimizers/`.

### Exporting the Minimizers

To convert a minimizer order between formats:

```bash
./GreedyMini export -i {path} --format {format} [options]
```

Where:
- `-i, --input, -path`: Path to an existing minimizer (`*.gm`, `*.bin`, `*.txt`, `*.csv`).
- `--format, -output_format`: Target format: `gm`, `bin`, `txt`, or `csv`.
- `-o, --output`: (Optional) Output filename.

Example:
```bash
./GreedyMini export -i output/minimizers/w10_k8.gm --format csv -o output/minimizers/w10_k8.csv
```

---

### Loading and Ranking Minimizers

Binary minimizer files (`.gm` / `.bin`) store a 64-bit unsigned integer count ($N = 4^k$) followed by $N$ 64-bit unsigned integer ranks in little-endian order.

Complete runnable scripts tested on a 1M bp pre-encoded DNA sequence (`random_1m.seq`, where $A=0, C=1, G=2, T=3$) are provided in [`minimizer loading example`](minimizer%20loading%20example):

- **Standard Minimizers**:
  Each $k$-mer's rank is calculated using the GreedyMini order on the high bits (`bit0 = base >> 1`) and a lexicographical tie-breaker on the low bits (`bit1 = base & 1`):
  ```
  rank = (order[odd_bits] << k) | even_bits
  ```
  - Python: [`minimizer_standard.py`](minimizer%20loading%20example/minimizer_standard.py)
  - C++: [`minimizer_standard.cpp`](minimizer%20loading%20example/minimizer_standard.cpp)
  - C: [`minimizer_standard.c`](minimizer%20loading%20example/minimizer_standard.c)
  - Rust: [`minimizer_standard.rs`](minimizer%20loading%20example/minimizer_standard.rs)

- **Canonical Minimizers**:
  Because canonical GreedyMini orders are already strand-symmetric on the high bits, only forward high bits (`odd_bits`) are tracked. For low bits, the minimum between forward and reverse complement is taken:
  ```
  rank = (order[odd_bits] << k) | min(even_fwd, even_rc)
  ```
  - Python: [`minimizer_canonical.py`](minimizer%20loading%20example/minimizer_canonical.py)
  - C++: [`minimizer_canonical.cpp`](minimizer%20loading%20example/minimizer_canonical.cpp)
  - C: [`minimizer_canonical.c`](minimizer%20loading%20example/minimizer_canonical.c)
  - Rust: [`minimizer_canonical.rs`](minimizer%20loading%20example/minimizer_canonical.rs)

For precalculated orders of other $(w, k)$ pairs, see the [Minimizers repository](https://github.com/OrensteinLab/Minimizers).

---

## Changelog
See [CHANGELOG.md](CHANGELOG.md) for detailed release notes, performance benchmarks, feature additions (including canonical minimizer support), and architectural changes.

## Citation

If you use GreedyMini in your research, please cite:
```bibtex
@article{golan2025greedymini,
    author = {Golan, Shay and Tziony, Ido and Kraus, Matan and Orenstein, Yaron and Shur, Arseny M.},
    title = "{GreedyMini: generating low-density DNA minimizers}",
    journal = {Bioinformatics},
    volume = {41},
    number = {Supplement_1},
    pages = {i275--i284},
    year = {2025},
    month = {07},
    doi = {10.1093/bioinformatics/btaf251},
    url = {https://doi.org/10.1093/bioinformatics/btaf251}
}
```

---

## Contact
In case of questions or issues with GreedyMini, you may contact us at `tziony.i@gmail.com`.
