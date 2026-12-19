# Recheck one cell in under a minute

Made by SLIME · 14 December 2026

The claim: plain OSD order 2 beats CAL-ECC's tabulated FER (tau=1e-3) on POLAR(128,64) at 2 dB. Tabulated 0.28 (paper Table 10); plain OSD-2 here 0.058 (replay-20261212/SCORE.md).

Needs g++ (C++20). From `certified-osd/`:

    g++ -std=c++20 -O3 -march=native replay.cpp -o replay
    ./replay matrices/POLAR_N128_K64.hex 2 32768 1212052713 0 0

Output is one CSV row; column order is in `reference-audit/full-grid/grid.sh` (header line). The 9th field (`fe`, after n,k,db,frames,seed,cap,oracle,visited) is the frame-error count; FER = fe / frames. Expected: fe 1895 of 32768 (FER 0.0578), about 4 s, the identical grid.csv row in `replay-20261212/` (checked by `RESULTS.sha256`). Change the matrix name and dB (2 or 3) to try any other row of `paper.csv`.

If your number differs, that is the finding; send it to prior-audit@iftodo.ai.
