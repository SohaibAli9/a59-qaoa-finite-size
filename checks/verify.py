"""One-command standard-library-only verification. Never run with -O."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import json,time
from pathlib import Path
import kernel_checks,replay,certify,higher,corruptions
ROOT=Path(__file__).resolve().parents[1]
start=time.monotonic()
kernel_checks.main()
replay.main()
for module,name in ((certify,'certificate.json'),(higher,'higher_certificate.json')):
 module.verify(json.loads((ROOT/'data'/name).read_text()))
corruptions.controls()
print('PASS: all A59 certificates, numerical proof constants, and corruption controls (%.3fs)'%(time.monotonic()-start))
