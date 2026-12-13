"""Check that the unpacked n = 5 search logs (logs/n5/, from the release asset logs_n5.tar or rebuilt with
prove_log.py) are exactly the ones certified: sha256 of every log after unzipping (line endings as \n, so a log
written on Windows or Linux gives the same value) must match
certificates/n5_log_hashes.json. Standard library only. Usage: python check_logs_n5.py"""
import gzip, hashlib, json

H = json.load(open("certificates/n5_log_hashes.json"))
bad = [k for k in range(1024)
       if hashlib.sha256(gzip.open(f"logs/n5/sub{k}.txt.gz", "rb").read().replace(b"\r\n", b"\n")).hexdigest() != H["per_sub"][str(k)]]
joined = hashlib.sha256("".join(H["per_sub"][str(k)] for k in range(1024)).encode()).hexdigest()
assert joined == H["all_logs_sha256"], "hash file is not self-consistent"
assert not bad, f"{len(bad)} log files differ, first: sub{bad[0]}"
print(f"LOGS n=5: all 1024 files match (joined sha256 {joined}) : PASS")
