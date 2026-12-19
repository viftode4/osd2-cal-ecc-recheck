# Independent cross-check: plain OSD order 2 from Sionna 1.2.1 (sionna.phy.fec.linear.OSDecoder)
# on the parity-check matrices of certified-osd/matrices, all-zero codeword, BPSK AWGN,
# same sigma convention as replay.cpp: sigma = 1/sqrt(2 R 10^(db/10)), y = 1 + noise.
# Usage: osd2_check.py HEXFILE DB FRAMES SEED BATCH
import sys, time
import numpy as np
import tensorflow as tf
from sionna.phy.fec.linear import OSDecoder

hexpath, db, frames, seed, batch = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
with open(hexpath) as fh:
    tok = fh.read().split()
n, k = int(tok[0]), int(tok[1])
rows = [int(h, 16) for h in tok[2:]]
# Some files carry redundant checks (replay.cpp reduces them and requires rank == n-k).
# Reduce to an independent basis over GF(2) before handing the matrix to Sionna.
pivots = {}  # leading bit -> row
for r in rows:
    while r:
        h = r.bit_length() - 1
        if h in pivots:
            r ^= pivots[h]
        else:
            pivots[h] = r
            break
assert len(pivots) == n - k, (len(rows), len(pivots), n - k)
rows = list(pivots.values())
H = np.array([[(r >> c) & 1 for c in range(n)] for r in rows], dtype=np.uint8)  # bit c = column c (replay.cpp read_code)
R = k / n
sigma = 1.0 / np.sqrt(2 * R * 10 ** (db / 10))
dec = OSDecoder(enc_mat=H, t=2, is_pcm=True)
rng = np.random.default_rng(seed)
fe = be = done = 0
t0 = time.time()
while done < frames:
    b = min(batch, frames - done)
    y = 1.0 + sigma * rng.standard_normal((b, n))
    # Sionna convention is llr = log p(x=1)/p(x=0): the all-zero word needs a negative value
    llr = (-2.0 / sigma**2 * y).astype(np.float32)
    c_hat = dec(tf.constant(llr)).numpy()
    errs = (c_hat != 0).sum(axis=1)
    fe += int((errs > 0).sum()); be += int(errs.sum()); done += b
print(f"code={hexpath.split('/')[-1]} n={n} k={k} db={db} frames={frames} seed={seed} "
      f"fe={fe} FER={fe/frames:.5f} BER={be/(frames*n):.6g} sec={time.time()-t0:.1f}")
