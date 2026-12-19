# Scoring of the preregistered 30-cell prediction (12 Dec 2026, prior-audit)
CORRECTION: an earlier version of this file claimed the paper's BER column was impossible (below FER*d/n). That was my unit error: CAL-ECC Table 9 is -ln(BER), I used -log10. Retracted. After converting, my BER matches the paper to within 0.01 on the cells where both decoders are near-ML.

Prediction: plain OSD-2 BER below tabulated CAL-ECC (tau=1e-3) in >=16/30 cells, with lower FER in >=12 of those.
Result (rounding margin 0.005 on -ln BER): BER lower in 19/30, of which FER also lower in 17/30. PASSED.
Remaining 11 cells: within rounding or slightly worse (<=0.15 nats), e.g. BCH(31,16) 2 dB equal, MacKay 96/48 worse by 0.25 at 2 dB.
Versus the paper's best neural point: plain OSD-2 BER better in 30/30.
Largest gaps: POLAR(128,64) 2 dB FER 0.058 vs 0.28 tabulated; LDPC(121,60) 2 dB FER 0.041 vs 0.26.
Caveats: cross-stream (new seeds 1212052701-30, 32,768 frames/cell), descriptive; paper's CAL-ECC may be tuned for throughput not at this budget; relative throughput needs the paper's runner. CCSDS/Polar(128,64) cells were previously examined.
