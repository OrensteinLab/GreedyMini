# Changelog

All notable changes to the GreedyMini toolkit are documented in this file.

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
