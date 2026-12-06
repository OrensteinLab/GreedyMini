# Changelog

All notable changes to the GreedyMini toolkit are documented in this file.

---

## Release 1.5_beta - 2026-12-06

### Bug Fixes
- **Canonical Swapper Rollback Symmetry**:
  - Corrected reverse-complement rank rollback in `benchmark_swap_can_dfs_1s` when rejecting candidate swaps between non-palindromic $k$-mers (`o1[revv] += 1;`), preventing bilateral rank drift and computed density collapse.
- **Canonical Dynamic Programming Swapper Setup**:
  - Fixed unranked placeholder rank assignment in `timed_attempt_swap_can_dp` to pair reverse complements symmetrically and properly construct inverse permutation indices; added fallback to DFS swapper when $w \le k$.
- **Canonical DP Window State Transition Sizing**:
  - Sized permutation vector `perm` up to $2^k$ in `prob_gc_can_dp` and assigned placeholder ranks to prevent window state transitions from dropping unassigned $k$-mers outside the initial UHS.
- **LFSR Stream Guarantee on Exact Timeout**:
  - Ensured streaming LFSR simulation processes a minimum chunk of random windows when exact calculation times out, guaranteeing valid non-zero empirical density fallback estimates.
- **Standalone Measurement Placeholder Rank Completion**:
  - Completed unranked $2^k$ placeholder $k$-mers sequentially in lexicographical order while preserving canonical symmetry during standalone measurement sweeps ($w \le w_{max}$).
- **Standard Wide Window Density Sweep (`--w_max`)**:
  - Aligned standard minimizer measurement with canonical mode to correctly evaluate and export all window sizes $w \in [1, w_{max}]$ to CSV.
- **Legacy CLI Option Routing**:
  - Added backward-compatible dispatch for legacy flags (`-mode expected`, `-mode improve`, `-mode density_race`, `-mode calc_density`, `-mode greedyE`, `-mode greedyCan`, `-mode swapper`).
- **Swapper Ground Truth Return & Degenerate Order Guard**:
  - Swapper routines now return exact ground-truth window evaluations (`prob_gc_can`) upon completion and include safety guards for orders with fewer than 2 ranked $k$-mers.

---

## Release 1.5_alpha - 2026-10-30

### Performance Enhancements
- Performance boost across all algorithms

### New Features
- **Canonical minimizer support (`--canonical`, `-can`)**:
  - Reverse-complement canonical minimizer creation, improvement, and density measurement
  - Step-by-step $+2$ canonical extension (`extend_k`)
- **Interactive terminal menu**:
  - Interactive CLI prompt when launched without parameters or with `menu`
- **Unified CLI subcommands**:
  - Subcommands: `create`, `improve`, `measure`, `extend_k`, and `export` (with backward compatibility for legacy `-mode` arguments)
- **Automated multi-platform binary releases**:
  - Standalone precompiled binaries for Linux (x86_64, aarch64), macOS (Apple Silicon, Intel), and Windows (x64)

### Removals
- **Removed particular density generation (`-mode particular`, `GreedyP`)**:
  - Removed due to high computational overhead on large genomes; an optimized revision may return in a future release
