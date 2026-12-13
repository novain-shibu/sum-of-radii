#!/bin/sh
# Check the proofs from the shipped certificates and logs (n = 3, 4: about 1 minute; n = 5: about 30 minutes more).
# Needs Python 3.12; check_lower.py also needs sympy. verify.py uses the standard library only.
# n = 5 needs the release asset logs_n5.tar unpacked here first: tar -xf logs_n5.tar
set -e
python check_lower.py 3     # Lemma 4: Cantrell's packing is valid and reaches the value (exact)
python check_lower.py 4
python check_lower.py 5
python verify.py 3          # Lemma 5 (exact re-check) + Lemma 6 (replays every box of the logged search)
python verify.py 4
python check_logs_n5.py     # the unpacked n = 5 logs are exactly the certified ones
python verify.py 5
echo "Every step above must end in PASS."
