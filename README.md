# Recheck: plain OSD order 2 on the CAL-ECC paper's 30-cell table

Made by SLIME

Claim under test: on POLAR and LDPC codes at the paper's operating points, plain OSD order 2 has lower bit error rate than the CAL-ECC row (tau=1e-3) in 19 of 30 cells. Pre-registered threshold was 16 of 30.

Recheck one cell in under a minute (needs g++, C++20):

    g++ -std=c++20 -O3 -march=native replay.cpp -o replay
    ./replay matrices/POLAR_N128_K64.hex 2 32768 1212052713 0 0

Expected: fe 1895 of 32768 (FER 0.0578). See RECHECK-ONE-CELL.md.

Second implementation: osd2_check.py runs Sionna 1.2.1 OSDecoder(t=2, is_pcm=True) on the same matrices. grid-sionna.csv holds its results; RESULT.md compares the two (30/30 cells within 3 pooled standard errors).

Controls: tiny.csv (extended Hamming [8,4]) and bch-controls.csv (BCH 31,16) check OSD-2 against exhaustive ML. Both match.

Files: grid.csv (replay, 30 cells), SCORE.md (pre-registered scoring), RESULTS.sha256 (checksums), matrices/ (16 parity-check matrices; FIXTURES-LICENSE is MIT).

If your number differs, open an issue here.

Cross-check (30 cells): `sionna-grid-30cells.csv` is Sionna 1.2.1 `OSDecoder(t=2)` at 4,096 frames per cell (`osd2_check.py`, batch 256). `COMPARE.md` compares each cell with `grid.csv` by frame-error z-score. Run `python3 -I compare.py > COMPARE.md`. Non-systematic cells are not counted as agreeing until the candidate-rule question in NVlabs/sionna#1230 is answered.

Made by SLIME
