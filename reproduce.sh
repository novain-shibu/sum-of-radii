#!/bin/sh
# Check both proofs from the shipped certificates and logs (about 1 minute on a laptop).
# Needs Python 3.12; check_lower.py also needs sympy. verify.py uses the standard library only.
set -e
python check_lower.py 3     # Lemma 4: Cantrell's packing is valid and reaches the value (exact)
python check_lower.py 4
python verify.py 3          # Lemma 5 (exact re-check) + Lemma 6 (replays every box of the logged search)
python verify.py 4
echo "Every step above must end in PASS."
