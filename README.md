# levseq-pt7

Notes, analysis, and design work for adapting **[LevSeq](https://github.com/fhalab/LevSeq)**
— the Arnold Lab's long-read Nanopore variant-sequencing pipeline — from its native
**pET-22b(+)** backbone onto the **Twist pT7** expression backbone, plus a quantitative
look at LevSeq's demultiplexing barcodes and whether to redesign them.

This is a research/working repository, not a fork of the LevSeq software.

## Contents

| Path | What |
|---|---|
| [`FINDINGS.md`](FINDINGS.md) | Full writeup: how LevSeq's primers/barcodes work, why the pipeline is backbone-agnostic, barcode distance analysis (Hamming vs Sequence-Levenshtein), and the pT7 port plan. |
| [`NEXT_STEPS.md`](NEXT_STEPS.md) | Ordered task list to take the port forward. |
| [`scripts/barcode_analysis.py`](scripts/barcode_analysis.py) | Reproduces every number in `FINDINGS.md` (min distances, closest pairs, design stats, orientation-confusion distance, replacement-pool Monte Carlo). |
| [`data/`](data/) | Reference files vendored from LevSeq (see Attribution). |

## Reproduce the barcode analysis

```bash
python3 scripts/barcode_analysis.py
```

No dependencies beyond the Python 3 standard library.

## Key takeaways (see `FINDINGS.md` for detail)

- A LevSeq colony-PCR primer is `[24-mer barcode]-[constant backbone-annealing tail]`;
  **only the tail is backbone-specific.** The pipeline itself (Smith-Waterman demux +
  user-supplied reference) is backbone-agnostic, so porting to pT7 means redesigning the
  annealing tails — pET-22b and pT7 are both T7 systems, so the conserved T7
  promoter/terminator are the natural priming sites.
- LevSeq's barcodes are the **Oxford Nanopore Native Barcode set** (96 × 24-mer), reused
  on both primer ends. Evaluate barcode robustness with **Sequence-Levenshtein** distance,
  not Hamming, because Nanopore errors are indel-dominated.

## Attribution

This work builds on **LevSeq** (Long et al., *LevSeq: Rapid Generation of Sequence-Function
Data for Directed Evolution and Machine Learning*, bioRxiv 2024.09.04.611255;
<https://github.com/fhalab/LevSeq>), which is licensed GPL-3.0.

The files under [`data/`](data/) are **vendored unmodified from fhalab/LevSeq** for
reference and reproducibility:

- `data/minion_barcodes.fasta` — the barcode set (`levseq/barcoding/minion_barcodes.fasta`)
- `data/levseq_globals.py` — demultiplexer scoring parameters (`levseq/globals.py`)

They remain under their original copyright and GPL-3.0 license.

## License

[GPL-3.0-or-later](LICENSE), matching the upstream LevSeq project.
