# SmogCast - Phase 1 serial baseline

## Requirements
Python 3, g++ with C++17 (Windows: MinGW-w64 / MSYS2; Linux: build-essential).

## One command (build, self-test, generate data, time, cross-check)
    python run_baseline.py
Results are written to results.txt. Plug in the charger and close other programs first.

## Manual steps
    python generate_smogcast_dataset.py 120 data_S
    g++ -O2 -std=c++17 serial.cpp -o serial
    ./serial --test
    ./serial --data data_S --out output_S          (Windows: serial.exe ...)
Options: --hours 48 --lambda 1e-5 --bc-east 150

## Outputs
*_final.csv (final field, 17 significant digits: the Phase 2 reference),
*_district_stats.csv (hourly mean, max, population-weighted, domain threshold counts),
*_hotspots.csv (hourly top 20).

## Verification
`serial --test`: exact decay/source recurrences, mass conservation, symmetry, upwind direction,
step counts of the CCP table.
`verify.py`: independent Python implementation on the 64x64 case (tolerance 1e-8 ug/m3).

## Model assumptions (not given by the client)
lambda = 1e-5 1/s; boundary value 35 (W, S, N) and 150 (E) ug/m3; 9 districts as 3x3 blocks;
synthetic population; emission divided by 3600; forcing held constant within each hour;
temperature and humidity unused; row = north direction, col = east direction.

## Dataset
Instructor's generator; the only change is that grid size and output folder are command-line arguments.
Its hotspot positions are fixed in cell numbers, so different grid sizes are different physical cases.

## AI assistance
An AI assistant (Claude) was used to draft the code and documents. Describe here what you asked
and what you checked or changed. Every member must be able to explain every line.
