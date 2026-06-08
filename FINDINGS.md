# LevSeq → Twist pT7 adaptation — findings

**Goal:** port the LevSeq Nanopore variant-sequencing pipeline (fhalab / Arnold lab)
off its native **pET-22b(+)** backbone onto **Twist's pT7** vector, and decide whether
to keep or redesign the demultiplexing barcodes.

All numbers below are reproducible via `scripts/barcode_analysis.py`
(operates on `data/minion_barcodes.fasta`, copied from the repo so this folder is
self-contained even after `/tmp` is wiped).

Repo inspected: `github.com/fhalab/LevSeq` (cloned to `/tmp/LevSeq` — ephemeral).
Paper: Long et al., *LevSeq*, bioRxiv 2024.09.04.611255 (ACS Synth. Biol.).

---

## 1. How LevSeq works (the parts that matter here)

Workflow: one-step **colony PCR** with barcoded primers → pool → Oxford Nanopore
(MinION, ligation kit) → demultiplex → variant calling → sequence-function pairing.

A LevSeq colony-PCR primer is modular:

```
5'—[ 24-mer barcode ]—[ constant backbone-annealing tail ]—3'
        demux tag            the ONLY backbone-specific part
```

- **Barcode** = pure demultiplexing tag. Backbone-independent.
- **Annealing tail** = anneals to the plasmid; this is what's tied to pET-22b.
  The published tail sequences live in the paper SI (Tables S1/S2), **not in the repo**.

### The pipeline is backbone-agnostic

- Demux is **Smith-Waterman** alignment of the 24-mer in the outer ~150 bp of each read
  (`levseq/globals.py`: `front/rear_window_size: 150`, `min_score_barcode_front: 60`,
  score matrix "Adapted from Guppy Barcoder"). It is **not** ONT's Guppy/Dorado barcoder.
- Variant calling uses a **user-supplied reference** (`refseq` column in
  `example/levseq-ref.csv`). No pET-22b sequence is hardcoded anywhere.
- `levseq/filter_orientation.py` exists specifically to resolve read orientation
  (RBC/FBC folder structure) — orientation is a real, handled concern (see §5).

**Consequence:** switching backbones = redesign the annealing tails only, keep the
barcodes, supply your own `refseq`. No code changes.

---

## 2. The barcodes are ONT's, not custom-developed

`levseq/barcoding/minion_barcodes.fasta` = 192 entries: 96 `NB` (forward/well) +
96 `RB` (reverse/plate), all 24-mers. But:

- Orientation-agnostic, there are **only 96 distinct identities** — the **Oxford
  Nanopore Native Barcode set (NB01–96)**. `NB01 = CACAAAGACACCGACAACTTTCTT` is the
  canonical ONT Native Barcode 1.
- `NB` and `RB` are the **same 96 barcodes** reused on both ends (84 RB byte-identical
  to their NB; 12 listed as reverse complements). 96 wells × 96 plates = 9,216 wells
  addressable with one physical 96-barcode set.

**LevSeq's contribution is the strategy, not the sequences:** moving ONT barcodes off
the ligation kit and into colony-PCR primers (dual-barcode approach credited to
**Currin et al.**), the well×plate combinatorial reuse, and the matched SW demuxer.

The README flags a forthcoming **LevSeq 2.0** with "strain-aware / sequence-aware"
barcodes that "resolve demultiplexing challenges in the original set" — i.e. the
off-the-shelf ONT set has real-world quirks in this in-primer context. (Contact for
current barcoded-primer orders: lyming2021@gmail.com.)

---

## 3. Barcode distances — Hamming is the wrong metric

Nanopore errors are **indel-dominated** (esp. homopolymers). Hamming counts only
substitutions and assumes no frame shift; a single indel slides the frame and inflates
apparent Hamming distance. Design/decode on **edit / Sequence-Levenshtein** distance
(Buschmann & Bystrykh 2013), which is boundary-aware.

Current 96-barcode set:

| Metric | Min | Mean NN | Corrects |
|---|---|---|---|
| Hamming | 11 | 12.8 | — (misleading) |
| Levenshtein (edit) | 8 | 11.2 | up to 3 |
| **Sequence-Levenshtein** | **6** | 8.8 | **up to 2** |

Design quality is actually good: **max homopolymer run = 3** (0 barcodes with ≥4),
**GC 38–54%, mean 48%**. So on distance the set is fine; SL-6 is solid for R10.4.1.

### What caps the set: only 2 pairs (of 4,560)

| Pair | SL | edit | Hamming | Note |
|---|---|---|---|---|
| **NB05 / NB76** | 6 | 9 | 17 | share motif `ACCCTGGAC` at different offsets |
| **NB27 / NB96** | 7 | 12 | 19 | |

NB05/NB76 is the textbook case: Hamming says "17, totally safe"; SL says "6, your floor"
— and SL is the truthful one for nanopore. Only **4 barcodes** (NB05, NB76, NB27, NB96)
appear in any SL≤7 pair. **Replacing ~2 of them lifts the whole set to SL≥8.**

---

## 4. What edit distance to target (current MinION)

Error rate is **config-dependent** — pin it:

| Setup | Modal accuracy | ~per-base error |
|---|---|---|
| R9.4.1 (legacy, when ONT set designed) | Q10–13 | 5–10% |
| **R10.4.1 + Kit 14 + Dorado `sup`** (current) | ~Q20 (99%) | ~1% |
| R10.4.1 duplex | Q30+ | ~0.1% |

Rules: detect *k* errors → d ≥ k+1; correct *t* → d ≥ 2t+1. For a 24-mer at ~1%,
P(≥3 errors)≈0.19%.

**Recommendation:** design on Sequence-Levenshtein; target **min SL ≥ 7** (corrects 3,
margin for the indel tail + dual-barcode compounding), **≥5 floor**. Current SL-6 is
acceptable but thin-tailed.

---

## 5. Two design questions answered

### Shorter barcodes? — No.
- Upside is marginal: a few cents of oligo; 8–16 nt off a ~1–1.5 kb amplicon (noise).
- Downside is real: **length is the error-correction budget** (can't hold SL-8 across 96
  codewords at short length), and the barcode sits at the **noisiest part of the read**
  (the very end) where you want *more* redundancy. Keep ~24; don't go below ~18–20.

### Unique barcodes on the reverse primers? — Yes, and nearly free.
- You already synthesize **192 distinct primers** either way (fwd/rev have different
  annealing tails), so a disjoint plate set costs **nothing** extra in synthesis.
- Reused scheme leans entirely on read **position** to tell well from plate (well==plate
  barcode is SL=0). Orientation mis-calls → well↔plate swap → systematic misassignment.
  `filter_orientation.py` shows orientation is already a wrestled-with problem.
- Measured weakness: well-barcode vs **revcomp(plate-barcode)** is only **SL=5** (reads
  come both directions and get revcomp'd).
- Disjoint, mutually-distant well/plate alphabets → role identifiable from sequence alone,
  + **chimera/mixed-well detection**, no loss of 96×96 capacity.
- **Subtlety:** enforce cross-set distance in **both orientations** (well vs plate AND
  well vs revcomp(plate)). Doubles constraints; trivial in a 10¹⁴ space.

---

## 6. Replacement-barcode pool & compute cost

Monte Carlo against the 94 retained barcodes (drop NB05, NB27):

| Filter | Pass rate |
|---|---|
| homopolymer ≤3 AND GC 40–55% | 46% |
| AND SL ≥ 8 from all 94 retained | ×96% |
| **valid replacement** | **~44% of all random 24-mers** |

- **~1.25 × 10¹⁴ valid replacement barcodes** (of 2.8 × 10¹⁴ total). Effectively unlimited.
- **~2.3 random draws** to find one. ~11 ms/candidate in naive Python (μs if vectorized).
- Complexity note: replacing *k* against a fixed set = **trivial** (rejection sampling).
  Only *maximum*-codebook-from-scratch is NP-hard (max independent set) — not our problem.

---

## 7. Twist pT7 target

- **pT7 blank**: AMP **4166 bp** / KAN **3326 bp**. Ships with **no ATG, no stop, no tag**
  ("add to insert"). Insert sits between **T7 promoter/RBS** (upstream) and **T7 terminator**
  (downstream).
- pET-22b and pT7 are **both T7 systems** → the **T7 promoter** and **T7 terminator** are
  shared, conserved, backbone-constant priming sites — ideal anneal targets.

**Proposed annealing tails** (verify exact bases against the pT7 GenBank):
- Forward: T7 promoter `5'-TAATACGACTCACTATAGGG…-3'` (extend ~5–8 nt into constant 5'UTR for Tm ~60)
- Reverse: T7 terminator `5'-GCTAGTTATTGCTCAGCGGT…-3'`

**Key open question:** where do LevSeq's *existing* pET-22b tails (SI S1/S2) anneal?
- If on the T7 promoter/terminator → existing barcoded primer plates may work on pT7 **as-is**.
- If on pET-22b-specific regions (pelB, His-tag, MCS) → redesign tails onto the T7 elements.

---

## 8. Decisions still open
- Reuse ONT 96 set (patched: swap NB05/NB76 + NB27/NB96 → SL≥8) **vs** build disjoint
  96-well + 96-plate sets (SL≥7 within, ≥6 across in both orientations). Leaning disjoint
  — it fixes the orientation/chimera weakness for ~zero extra cost.
- Whether to wait for / request the LevSeq 2.0 barcode set.
- His-tag: pT7 blank has none → `refseq` must match the actual cloned construct.

See `NEXT_STEPS.md` for the ordered morning task list.
