"""Regenerate both certificates and require byte-identical results."""
import os,subprocess,sys,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
env=dict(os.environ,OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2')
files=[ROOT/'data/certificate.json',ROOT/'data/higher_certificate.json']
before=[p.read_bytes() for p in files]
for script in ('certify.py','higher.py'):
 subprocess.run([sys.executable,'-B',str(ROOT/'checks'/script),'--generate'],cwd=ROOT,env=env,check=True)
for p,expected in zip(files,before):
 assert p.read_bytes()==expected, 'regeneration changed '+p.name
 print('BYTE-IDENTICAL',p.name,hashlib.sha256(expected).hexdigest())
print('PASS: exact byte-identical regeneration of both certificates')
