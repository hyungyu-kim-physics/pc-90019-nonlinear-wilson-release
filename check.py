"""Run from anywhere with python3 -I check.py. Requires a trusted copy of this program."""
import hashlib, json, subprocess, sys
from pathlib import Path
root = Path(__file__).resolve().parent
files = (root/"SHA256SUMS").read_text(encoding="utf-8").splitlines()
for line in files:
    digest, name = line.split("  ", 1)
    path = (root/name).resolve()
    if root not in path.parents or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
        raise SystemExit("Checksum mismatch: "+name)
print("SHA-256 OK",len(files),"files",flush=True)
for trace in sorted((root/'trace').glob('*.jsonl')):
    for line in trace.read_text(encoding='utf-8').splitlines():json.loads(line)
for step in ['verify','compare']:
    print("Running",step,flush=True)
    got=subprocess.check_output([sys.executable,"-I",str(root/(step+".py"))],cwd=root,text=True)
    print(got,end='')
    if got!=(root/(step+".txt")).read_text(encoding="utf-8"):
        raise SystemExit("Unexpected output: "+step)
print("PASS: finite checks and expected output. Analytic arguments require review.")
