#!/bin/sh
# Rebuild the certificates and search logs from scratch, then verify them (numpy, scipy, mpmath; ~5 min, 6 cores).
# This OVERWRITES certificates/local_n*.json and logs/; keep a copy of the shipped files if you want to compare.
set -e
python cert_local.py 3
python cert_local.py 4
python prove_log.py 3 6
SYM=D8 python prove_log.py 4 6
python verify.py 3
python verify.py 4
