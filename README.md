# Maximum sum of radii of 3, 4 and 5 disks in a square: optimality proofs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25146094.svg)](https://doi.org/10.5281/zenodo.25146094)

Author: Novain Shibu (ORCID 0009-0001-5143-6088)
Cite: Novain Shibu, *Maximum sum of radii of 3, 4 and 5 disks in a square: computer-assisted optimality proofs*,
Zenodo, 2026. https://doi.org/10.5281/zenodo.25146094 (all versions; v1.0.0, n = 3 and 4: https://doi.org/10.5281/zenodo.25146095)

**Claim (computer-assisted).** Among all ways to place n disks with disjoint interiors inside a unit square, the
largest possible sum of radii is

| n | largest sum of radii | value |
|---|---|---|
| 3 | 4 - 3/sqrt(2) - sqrt(4 - 2 sqrt(2)) | 0.79628745614796345799... |
| 4 | 6 - 2 sqrt(2) - 2 sqrt(4 - 2 sqrt(2)) | 1.00678847466902196479... |
| 5 | (3 + sqrt(2)) / 4 | 1.10355339059327376220... |

All three are attained by the packings David W. Cantrell found in April 2011 (Erich Friedman's page "Circles in
Squares", sum of radii), which listed them as found, not proved. This repository proves they are optimal.
n = 5 is new in v1.1.0: four disks of radius 1/4 in the corners and one of radius (sqrt(2) - 1)/4 in the middle.

Read PROOF.md first. Every step is either proved on paper there or checked by a program with exact arithmetic.

## Check it (n = 3, 4: about 1 minute; n = 5: about 30 minutes more)
`sh reproduce.sh`, or step by step:

| step | command | needs | result file |
|---|---|---|---|
| 1. the packing is valid and reaches the value (exact) | `python check_lower.py 3` / `4` / `5` | sympy | certificates/check_lower_n{3,4,5}_2026-12-13.txt |
| 2. local certificate + every box of the search (exact) | `python verify.py 3` / `4` / `5` | standard library only | certificates/verify_n{3,4,5}_2026-12-13.txt |

The n = 5 search log is too big for the repository (30.9 million boxes, 35 MB). It is attached to the v1.1.0
release as `logs_n5.tar`: download it into this folder and run `tar -xf logs_n5.tar` (it creates logs/n5/), then
`python verify.py 5`. `python check_logs_n5.py` checks that every unpacked file matches the fingerprints in
certificates/n5_log_hashes.json (sha256 of each log after unzipping, line endings as \n). You can also rebuild
the log yourself (below) and compare the same fingerprints.

`verify.py` shares no code with the programs that made the certificates. It re-creates every box of the search
itself and checks every claim with fractions and integer square roots.

## Rebuild everything from scratch (n = 3, 4: about 5 minutes on 6 cores; n = 5: about 75 minutes on 2 cores)
`sh regenerate.sh` (numpy, scipy, mpmath, sympy): writes the exact n = 5 packing (`exact_n5.py`), the local
certificates (`cert_local.py`), the search logs (`prove_log.py`, using `bb.py`) and verifies them again.

Status: not yet peer reviewed. Corrections and independent re-implementations are very welcome.

## How this was made
The code was written with the help of an AI coding assistant. Every result above is produced by the scripts in this
repository and can be re-run.

## License
Code (*.py, *.sh): MIT License (LICENSE). Text and data (PROOF.md, README.md, certificates/, logs/): CC BY 4.0
(LICENSE-text).
