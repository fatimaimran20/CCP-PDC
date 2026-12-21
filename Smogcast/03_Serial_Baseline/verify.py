"""Independent pure-Python implementation of the same model, compared with serial.cpp output.
Run after:  ./serial --data SmogCast_Dataset --out output     (use the 64 x 64 dataset)"""
import csv, math, sys
data = sys.argv[1] if len(sys.argv) > 1 else "SmogCast_Dataset"
out = sys.argv[2] if len(sys.argv) > 2 else "output"
K, LAM, BG, EAST = 50.0, 1e-5, 35.0, 150.0
init = {(int(r['row']), int(r['col'])): float(r['pm25_ug_m3'])
        for r in csv.DictReader(open(data + "/initial_conditions.csv"))}
n = max(i for i, _ in init) + 1
F = {(int(r['hour']), int(r['row']), int(r['col'])):
     (float(r['emission_ug_m3_h']) / 3600, float(r['wind_u_m_s']), float(r['wind_v_m_s']))
     for r in csv.DictReader(open(data + "/hourly_forcing.csv"))}
dx = 120000 / n
nsub = math.ceil(3600 / (0.9 / (6 / dx + 4 * K / dx ** 2)))
dt = 3600 / nsub
C = dict(init)

def get(i, j):
    if j < 0: return BG
    if j >= n: return EAST
    if i < 0 or i >= n: return BG
    return C[i, j]

for h in range(48):
    for _ in range(nsub):
        new = {}
        for (i, j), c in C.items():
            S, u, v = F[h, i, j]
            w, e, s, no = get(i, j - 1), get(i, j + 1), get(i - 1, j), get(i + 1, j)
            diff = K * (w + e + s + no - 4 * c) / dx ** 2
            adv = (u * (c - w) if u > 0 else u * (e - c)) / dx + (v * (c - s) if v > 0 else v * (no - c)) / dx
            new[i, j] = c + dt * (diff - adv - LAM * c + S)
        C = new

worst = max(abs(float(r['pm25']) - C[int(r['row']), int(r['col'])])
            for r in csv.DictReader(open(out + "_final.csv")))
print(f"grid {n}x{n}: max |C++ - Python| = {worst:.3e} ug/m3")
print("PASS" if worst < 1e-8 else "FAIL")
