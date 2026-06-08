#!/usr/bin/env python3
"""
LevSeq barcode analysis — reproduces every number in FINDINGS.md.

Usage:
    python3 barcode_analysis.py [path/to/minion_barcodes.fasta]

Default fasta path: ../data/minion_barcodes.fasta

Metrics:
  - Hamming, Levenshtein (edit), and Sequence-Levenshtein (Buschmann & Bystrykh
    2013) minimum distances of the 96-barcode set.
  - Closest pairs (the ones that cap the set).
  - Homopolymer / GC design-quality stats.
  - Monte-Carlo estimate of the valid-replacement pool size + generation cost.
  - Orientation-confusion distance for the reused-barcode scheme.

Why Sequence-Levenshtein: nanopore errors are indel-dominated, so the boundary-
aware edit metric — not Hamming — governs real demultiplexing robustness.
"""
import sys, os, random, re, time, itertools, statistics
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
FASTA = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "data", "minion_barcodes.fasta")


def load(fasta):
    seqs, name = {}, None
    for line in open(fasta):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
        elif line:
            seqs[name] = line
    return seqs


def rc(s):
    c = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(c[b] for b in reversed(s))


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def lev(a, b):
    n, m = len(a), len(b)
    prev = list(range(m + 1))
    for i in range(1, n + 1):
        cur = [i] + [0] * m
        for j in range(1, m + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[m]


def seqlev(a, b):
    """Sequence-Levenshtein: min over last row and last column of the edit DP."""
    n, m = len(a), len(b)
    D = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        D[i][0] = i
    for j in range(m + 1):
        D[0][j] = j
    for i in range(1, n + 1):
        ai, Di, Dp = a[i - 1], D[i], D[i - 1]
        for j in range(1, m + 1):
            Di[j] = min(Dp[j] + 1, Di[j - 1] + 1, Dp[j - 1] + (ai != b[j - 1]))
    return min(min(D[i][m] for i in range(n + 1)), min(D[n][j] for j in range(m + 1)))


def maxhp(s):
    return max(len(m.group()) for m in re.finditer(r"(.)\1*", s))


def main():
    seqs = load(FASTA)
    names = [f"NB{k:02d}" for k in range(1, 97)]
    bcs = [seqs[n] for n in names]
    assert len(set(bcs)) == 96 and all(len(b) == 24 for b in bcs)
    print(f"Loaded {len(bcs)} barcodes (24-mer) from {FASTA}\n")

    # --- minimum distances ---
    print("== Minimum distances (whole-set floor) ==")
    for label, fn in [("Hamming", hamming), ("Levenshtein (edit)", lev), ("Sequence-Levenshtein", seqlev)]:
        per = [min(fn(a, b) for j, b in enumerate(bcs) if bcs[i] is not b) for i, a in enumerate(bcs)]
        gmin = min(min(fn(bcs[i], bcs[j]) for j in range(i + 1, 96)) for i in range(95))
        print(f"  {label:22s} min = {gmin:2d}   mean nearest-neighbor = {statistics.mean(per):.2f}")

    # --- closest pairs by SL ---
    print("\n== Closest pairs by Sequence-Levenshtein ==")
    pairs = sorted((seqlev(bcs[i], bcs[j]), lev(bcs[i], bcs[j]), hamming(bcs[i], bcs[j]), names[i], names[j])
                   for i, j in itertools.combinations(range(96), 2))
    for sl, ed, hm, a, b in pairs[:4]:
        print(f"  SL={sl} edit={ed} Ham={hm}  {a} {seqs[a]} / {b} {seqs[b]}")
    weak = sorted({n for sl, ed, hm, a, b in pairs if sl <= 7 for n in (a, b)})
    print(f"  barcodes in any SL<=7 pair (replacement candidates): {weak}")

    # --- design quality ---
    print("\n== Design quality ==")
    hp = [maxhp(b) for b in bcs]
    gc = [(b.count("G") + b.count("C")) / 24 for b in bcs]
    print(f"  max homopolymer run: {dict(sorted(Counter(hp).items()))}  (>=4nt: {sum(h>=4 for h in hp)}/96)")
    print(f"  GC: min {min(gc):.0%}  mean {statistics.mean(gc):.0%}  max {max(gc):.0%}")

    # --- orientation-confusion (reused scheme) ---
    rcbcs = [rc(b) for b in bcs]
    cross = min(seqlev(a, b) for a in bcs for b in rcbcs)
    print("\n== Orientation robustness of the REUSED scheme ==")
    print(f"  min SL  well-barcode vs revcomp(plate-barcode) = {cross}  (well==plate is SL=0; only read position separates them)")

    # --- replacement pool Monte Carlo ---
    print("\n== Replacement pool (drop NB05, NB27; 94 retained) ==")
    random.seed(0)
    retained = [seqs[n] for n in names if n not in {"NB05", "NB27"}]
    def gc_ok(s): g = s.count("G") + s.count("C"); return 10 <= g <= 13
    def hp_ok(s): return maxhp(s) <= 3
    N = 50000
    cpass = sum(1 for _ in range(N) if (lambda s: hp_ok(s) and gc_ok(s))("".join(random.choice("ACGT") for _ in range(24))))
    p_c = cpass / N
    M, tried, t0 = 1500, 0, time.time()
    got = []
    while len(got) < M:
        s = "".join(random.choice("ACGT") for _ in range(24)); tried += 1
        if not (hp_ok(s) and gc_ok(s)):
            continue
        got.append(min(seqlev(s, b) for b in retained) >= 8)
    p_sl = sum(got) / M
    dt = time.time() - t0
    pool = 4 ** 24 * p_c * p_sl
    print(f"  P(homopolymer<=3 & GC40-55%)            = {p_c:.3f}")
    print(f"  P(SL>=8 from 94 | constraint-pass)      = {p_sl:.3f}")
    print(f"  => valid replacements ~ {pool:.2e}  (of {4**24:.2e} total)")
    print(f"  expected random draws to find one       ~ {1/(p_c*p_sl):.1f}")
    print(f"  {M} validated candidates in {dt:.1f}s ({dt/M*1e3:.1f} ms each, naive Python)")


if __name__ == "__main__":
    main()
