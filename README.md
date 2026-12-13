# Maximum sum of radii of 3 and 4 disks in a square: optimality proofs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25146094.svg)](https://doi.org/10.5281/zenodo.25146094)

Author: Novain Shibu (ORCID 0009-0001-5143-6088)
Cite: Novain Shibu, *Maximum sum of radii of 3 and 4 disks in a square: computer-assisted optimality proofs*,
Zenodo, 2026. https://doi.org/10.5281/zenodo.25146095 (v1.0.0)

**Claim (computer-assisted).** Among all ways to place n disks with disjoint interiors inside a unit square, the
largest possible sum of radii is

| n | largest sum of radii | value |
|---|---|---|
| 3 | 4 - 3/sqrt(2) - sqrt(4 - 2 sqrt(2)) | 0.79628745614796345799... |
| 4 | 6 - 2 sqrt(2) - 2 sqrt(4 - 2 sqrt(2)) | 1.00678847466902196479... |

Both are attained by the packings David W. Cantrell found in April 2011 (Erich Friedman's page "Circles in
Squares", sum of radii), which listed them as found, not proved. This repository proves they are optimal.

Read PROOF.md first. Every step is either proved on paper there or checked by a program with exact arithmetic.

## Check it (about 1 minute)
`sh reproduce.sh`, or step by step:

| step | command | needs | result file |
|---|---|---|---|
| 1. the packing is valid and reaches the value (exact) | `python check_lower.py 3` / `4` | sympy | certificates/check_lower_n3/n4_2026-12-13.txt |
| 2. local certificate + every box of the search (exact) | `python verify.py 3` / `4` | standard library only | certificates/verify_n3/n4_2026-12-13.txt |

`verify.py` shares no code with the programs that made the certificates. It re-creates every box of the search
itself and checks every claim with fractions and integer square roots.

## Rebuild everything from scratch (about 5 minutes, 6 cores)
`sh regenerate.sh` (numpy, scipy, mpmath): writes the local certificates (`cert_local.py`), the search logs
(`prove_log.py`, using `bb.py`) and verifies them again.

Status: not yet peer reviewed. Corrections and independent re-implementations are very welcome.

## How this was made
The code was written with the help of an AI coding assistant. Every result above is produced by the scripts in this
repository and can be re-run.

## License
Code (*.py, *.sh): MIT License (LICENSE). Text and data (PROOF.md, README.md, certificates/, logs/): CC BY 4.0
(LICENSE-text).
