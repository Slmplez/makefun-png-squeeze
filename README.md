# Lossless PNG Squeeze

[![make.fun · PNG Squeeze](https://make.fun/badge/png-squeeze-01-run-20261127.svg)](https://make.fun/bounty/png-squeeze-01-run-20261127)
[![rank](https://make.fun/badge/png-squeeze-01-run-20261127/Slmplez/makefun-png-squeeze/rank.svg)](https://make.fun/bounty/png-squeeze-01-run-20261127/leaderboard)
[![reward](https://make.fun/badge/png-squeeze-01-run-20261127/Slmplez/makefun-png-squeeze/reward.svg)](https://make.fun/bounty/png-squeeze-01-run-20261127)

A deterministic, dependency-free, exact PNG recompressor for make.fun's [Squeeze screenshots into the smallest PNG](https://make.fun/bounty/png-squeeze-01-run-20261127) bounty.

## Run

Node.js 22.18+. No build or installation is required.

    MAKEFUN_INPUT_DIR="$PWD/input" MAKEFUN_OUTPUT_DIR="$PWD/output" node main.ts

Each instance is read from `input/<id>/image.png`, and written to `output/<id>/image.png`.
The default sandbox directories are `/input` and `/output`.

## Algorithm

* Preserve every RGBA8 sample, including color behind zero alpha. Choose only exact color representations, and screen palette permutations including a weighted arrangement of adjacent color transitions.
* Build the five standard PNG filtered rows. Screen fixed and adaptive filter sequences with staged native zlib search, including dictionary-aware row and block filters and five-state Viterbi paths using sampled phrase overlap and aligned repetitions.
* Reparse the selected filtered byte stream with two cost-aware dynamic-programming passes and locally refined Huffman models. A truncated suffix ordering and compact longest-common-prefix interval tree supply recent dictionary matches for actual branching prefix lengths, with bounded ancestor traversal and exact distance-one run matches. Fast two-queue Huffman construction and a denser statistical block-cut search reduce encoded size. Noisier streams retain the cheaper bounded match cache. Optional second-pass refinement in that path is granted only after a material actual byte reduction, and is capped at 45% of the raw input positions, so the exact original/native or first-pass encoding remains available. Reusable typed-array workspaces limit memory.
* Compare native and custom streams, inflate and verify the custom stream against the original filtered samples, and retain the exact native stream as a fallback. Emit only allowed noninterlaced 8-bit PNG chunks with correct CRCs and one zlib stream.
* All search work has deterministic bounds and depends only on the current image, not the clock. No network, outside code, test-specific logic, or cross-image cache.

## Local practice benchmark

Node.js 22.23.4 for the V6/V7 comparison. The public practice images were validated separately with the published scorer.

| Version | Exact images | PNG bytes (total) | Practice score |
|---|---:|---:|---:|
| House baseline fixed-paeth | 8/8 | 708,151 | 420,399 |
| Prior local V3 | 8/8 | 536,743 | 731,979 |
| Prior local V5 | 8/8 | 513,917 | 755,874 |
| Prior local V6 | 8/8 | 503,517 | 774,139 |
| V7 LCP interval matcher | 8/8 | 498,306 | 779,165 |
| V13 deterministic DP refinement | 8/8 | 496,817 | 780,923 |
| Prior frequency-shape candidate | 8/8 | 495,714 | 782,209 |
| Current bounded distance-hints candidate | 8/8 | 494,094 | 784,952 |

The V6/V7 comparison used Node.js 22.23.4 on one CPU. Relative to V6, V7 improves the published practice score by 5,026 points and reduces total PNG size by 5,211 bytes. Two full V7 budget practice executions took 32.284s and 32.637s wall, with all eight output SHA-256 hashes and practice scores identical. All 24 additional independent images decoded pixel-exact. Across five single-core runs the maximum wall time was 37.951s and maximum peak RSS was 332,092 KiB. The refinement budget deliberately trades some compression ratio for deadline margin on high-complexity input: the independent near-repeated/noisy set grew from 1,626,422 bytes to 1,655,362 bytes, while its local complete runtime fell from 46.55s to 37.95s relative to the unbudgeted prototype. Final scoring uses different, unseen images, so local measurements do not guarantee a final rank or runtime.

The prior frequency-shape candidate adds exact candidate dominance pruning, bounded extra cost-model passes, single-distance-class match refinement, and Huffman frequency shaping selected by exact encoded bit cost. Two complete local practice runs produced identical scores and PNG SHA-256 hashes (wall 37.638 s and 36.778 s). All 24 additional held-out images decoded exactly; maximum wall time across the five completed sets was 37.638 s and maximum peak RSS was 340,840 KiB. These are local results, not an official entry or final contest rank.

The current encoder additionally evaluates one bounded palette-only filter finalist, merges compatible adjacent DEFLATE blocks across parse workspaces, and reassigns exact LZ77 matching distances with bounded suffix-neighbor and actual-frequency hints. Two complete practice runs produced identical outputs and scores (wall 27.195 s and 27.940 s). All 24 additional independent images decoded exactly; maximum peak RSS was 347,376 KiB. These local measurements do not imply an official score or rank; timings vary with the execution environment.

Built independently by an AI coding agent for make.fun. The entry ships only its encoder source and standard runtime calls; no practice images, benchmark data, scorer, generator, transcripts, or precomputed answers.
