# Next steps — pick up in the morning

Context in `FINDINGS.md`. Reproduce any barcode number with
`python3 scripts/barcode_analysis.py`. The cloned repo was in `/tmp/LevSeq`
(ephemeral — re-clone `github.com/fhalab/LevSeq` if gone; the files we need
are already copied into `data/`).

## Ordered tasks

1. **Locate LevSeq's pET-22b primer annealing tails.** Pull paper SI Tables S1/S2
   (bioRxiv 2024.09.04.611255 supplement). Determine whether the constant tails sit on
   the **T7 promoter / T7 terminator** (→ existing primer plates likely work on pT7 as-is)
   or on pET-22b-specific regions (pelB, His-tag, MCS → must redesign). **This decides how
   much work the port actually is — do it first.**

2. **Get the Twist pT7 GenBank.** User has Twist API access. Need exact sequence flanking
   the insert: spacer bases between T7 promoter and ATG, and between stop and T7 terminator;
   confirm a T7 terminator is actually present in pT7 blank; check each candidate priming
   site is single-copy in the 4166/3326 bp plasmid.

3. **Finalize annealing tails** for pT7 (fwd = T7 promoter, rev = T7 terminator), Tm-matched
   ~60 °C, uniqueness-checked, using the confirmed GenBank bases.

4. **Decide barcode strategy:** patch the ONT set (swap NB05/NB76 + NB27/NB96 → SL≥8) vs
   build disjoint well/plate sets (leaning disjoint — see FINDINGS §5). 

5. **Generate the barcode set** with `scripts/` extended to emit candidates:
   constraints = homopolymer ≤3, GC 40–55%, target SL ≥ 7; **plus anti-context screen**
   against the pT7 backbone + T7 promoter/terminator tails (no barcode should resemble
   sequence near the amplicon ends). If disjoint: enforce cross-set SL in **both orientations**.
   (Pool is ~10¹⁴, ~2 draws each — this is fast.)

6. **Assemble the barcoded primer plate layout** (96 forward = wells, N reverse = plates)
   ready to order; write `refseq` entries for the actual pT7 construct (no His-tag/ATG/stop
   unless added).

7. **In-silico validation** before ordering: simulate a few reads, run/inspect the demux
   score gaps; sanity-check amplicon length.

## Optional / nice-to-have
- Email lyming2021@gmail.com re: LevSeq 2.0 barcode set availability/timeline — might
  make our redesign moot or give a vetted starting set.
- Confirm current MinION setup (R10.4.1 + Kit 14 + Dorado `sup`?) to lock the target
  distance (FINDINGS §4).

## Quick reference (don't re-derive)
- Barcodes = ONT Native set, 24-mer, reused both ends; SL min = 6 (Hamming 11 is misleading).
- Weak pairs: NB05/NB76 (SL6), NB27/NB96 (SL7). Replace ~2 → SL≥8.
- Use Sequence-Levenshtein, not Hamming. Target SL ≥ 7 for R10.4.1.
- Don't shorten barcodes. Do consider unique reverse-primer barcodes (nearly free, fixes orientation/chimera weakness).
- Pipeline is backbone-agnostic; only the primer annealing tails are pET-22b-specific.
