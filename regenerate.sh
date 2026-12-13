#!/bin/sh
# Rebuild the certificates and search logs from scratch, then verify them
# (numpy, scipy, mpmath, sympy; n = 3, 4: ~5 min on 6 cores; n = 5: ~45 min search + ~30 min check on 2 cores).
# This OVERWRITES certificates/exact_n5.json, certificates/local_n*.json and logs/; keep a copy to compare.
set -e
python cert_local.py 3
python cert_local.py 4
python exact_n5.py
RHO_FACTOR=1.9 python cert_local.py 5
python prove_log.py 3 6
SYM=D8 python prove_log.py 4 6
SYM=D8 DUAL=vert python prove_log.py 5 6
python verify.py 3
python verify.py 4
python check_logs_n5.py || echo "Rebuilt n = 5 logs differ from the shipped ones: still a valid proof if verify.py 5 passes (another machine can pick other, equally valid price lists)."
python verify.py 5
