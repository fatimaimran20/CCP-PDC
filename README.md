# SmogCast — Phase 1 Complex Computing Problem (CCP)

**Course:** Parallel and Distributed Computing — V11  
**Institution:** University of Management and Technology (UMT), Lahore  
**Team Members:**
- Fatima Imran — F2023266754
- Malaika Dar — F2023266776
- Mehar Fatima — F20232661109
- Zuha Bajwa — F20232661185

## Overview

SmogCast models 48-hour PM2.5 air pollution dispersion over a 120 km × 120 km region around Lahore using synthetic, Lahore-inspired input data[cite: 3]. Each cell updates via a 5-point stencil combining wind-driven upwind advection, diffusion ($K = 50\text{ m}^2/\text{s}$), decay ($\lambda = 10^{-5}\text{ s}^{-1}$), and local emission sources, with crop-burning inflow across the eastern boundary (150 µg/m³ east, 35 µg/m³ elsewhere)[cite: 2, 3]. The operational target is to complete forecasting, reductions, and outputs within a 60-minute window for district-level advisories and school closure decisions[cite: 3].

## Deliverables & Repository Layout

- `A1.1 Problem Analysis.docx` — Problem scope, stakeholders and conflicts, R1–R7 acceptance criteria, and stated assumptions[cite: 3].
- `A1.2 Decomposition Design.docx` — Dependency analysis, double buffering, halo/ghost cell definitions, Foster's 4 steps, platform hypotheses (OpenMP, MPI, CUDA), and partitioning diagrams[cite: 2].
- `A1.3 Baseline Characterization.docx` — Verification summary, exact build/run commands, laptop benchmarks, runtime breakdown, work/memory model, and Amdahl's Law analysis[cite: 1].
- `04_Contribution_Log.docx` — Task division, AI assistance disclosure, pre-submission checklist, and signatures[cite: 9].
- `03_Serial_Baseline/` — Verified C++17 serial baseline and supporting scripts[cite: 1, 27, 28]:
  - `serial.cpp`
  - `generate_smogcast_dataset.py`
  - `verify.py`
  - `run_baseline.py`
  - `README.md`
  - `results.txt`
  - Sample outputs (`output_dev64_*`, `output_S_*`, `output_M_*`)

## Environment & Toolchain

- **OS:** Windows 11[cite: 1]
- **CPU / Memory / GPU:** Intel Core i7-1255U (10 cores / 12 threads), 15.6 GB RAM, Iris Xe[cite: 1]
- **Compiler & Flags:** `g++ 16.2.0` (MinGW-w64, UCRT), `-O2 -std=c++17`[cite: 1]
- **Timing:** `std::chrono::steady_clock` wall-clock regions (`input`, `stencil`, `reduce`, `output`, `total`)[cite: 1]

## Build, Dataset & Verification Commands

```bash
# Generate synthetic dataset (repeat for 64, 120, 480 as needed)
python generate_smogcast_dataset.py 120 data_S

# Compile serial baseline
g++ -O2 -std=c++17 serial.cpp -o serial

# Run independent Python cross-check / benchmark scripts (from 03_Serial_Baseline/)
python verify.py
python run_baseline.py
```[cite: 1, 9, 27]

## Baseline Summary

- **Verification (64×64):** Internal unit checks passed; independent Python cross-check max absolute difference = `7.1e-15 µg/m³`[cite: 1].
- **Fastest Wall-Clock Timings:**
  - `64×64` (672 steps): `0.876 s` total (`0.831 s` input, `0.016 s` stencil, `0.941 s` avg)
  - `120×120` (1,200 steps): `3.380 s` total (`3.210 s` input, `0.097 s` stencil, `3.471 s` avg)
  - `480×480` (5,232 steps): `20.855 s` total (`18.316 s` input, `2.232 s` stencil, `30.013 s` avg)[cite: 1]
- **Key Bottleneck & Amdahl Bound (480×480):** CSV input accounts for 88%–95% of runtime[cite: 1]. Whole-program theoretical speedup caps near `1.12x` ($f = 0.889$), whereas excluding CSV input yields `3.15x` at $p = 4$ and an `11.0x` limit ($f = 0.090$)[cite: 1].

## Notes for Submission

- Exclude compiled binaries (`.exe`) and large generated datasets (such as `data_M/`) from Git commits if keeping the repository lightweight; regenerate them locally with the commands above[cite: 1, 27].
- For hard-copy submission, include the signed `04_Contribution_Log.docx` alongside the reports and `03_Serial_Baseline/`[cite: 9, 27, 28].
