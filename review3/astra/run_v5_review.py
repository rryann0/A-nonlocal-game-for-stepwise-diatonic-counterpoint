"""Run the QSound v5 review checks and print a reproducible transcript."""
from pathlib import Path
import hashlib
import os
import subprocess
import sys
import numpy
import scipy
import sympy

def main():
    if len(sys.argv)!=2:
        raise SystemExit("Usage: python run_v5_review.py /path/to/qsound-paper")
    archive=Path(sys.argv[1]).resolve()
    scripts=Path(__file__).resolve().parent
    if not (archive/"paper/check_numbers.py").is_file():
        raise SystemExit("Expected an extracted qsound-paper directory.")
    print("QSound v5 independent review",flush=True)
    for file in ("paper/paper.tex","paper/paper.pdf"):
        print(file,"SHA-256",hashlib.sha256((archive/file).read_bytes()).hexdigest(),flush=True)
    print("Python",sys.version.split()[0],"NumPy",numpy.__version__,"SciPy",scipy.__version__,"SymPy",sympy.__version__,flush=True)
    jobs=[
        ("Author's manuscript checker",archive/"paper/check_numbers.py",[]),
        ("Independent game, profiles, Bell-pair masks and P11",scripts/"verify_v5.py",[archive]),
        ("Three-answer rational quantum certificate",scripts/"repeat_bound.py",[]),
        ("Entire cyclic census with exact tie checks",scripts/"census_v5.py",[]),
        ("All range games and the three search leaders",scripts/"ranking_v5.py",[archive]),
        ("Independent general quantum ceilings",scripts/"full_bounds_v5.py",[archive]),
        ("Rational witnesses, duplicate tables, two author implementation checks",scripts/"audit_details_v5.py",[archive]),
    ]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    for label,script,arguments in jobs:
        print("\n"+label,flush=True)
        subprocess.run([sys.executable,"-u",str(script),*map(str,arguments)],check=True,env=env)
    print("\nAll review checks completed.",flush=True)
if __name__=="__main__":
    main()
