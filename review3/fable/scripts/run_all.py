"""Runs every script of the third review against an unpacked copy of the package and saves what each prints.

    python -I run_all.py /path/to/qsound-paper [output folder]

Each script is started as  python -I -B <script> <package>  so that nothing is imported from the package's folder or
from the current directory, and no bytecode is written. The package is only read. About a quarter of an hour on two
cores; s10 takes most of it.
Needs numpy, scipy, mpmath and cvxpy (with the Clarabel solver; SCS is used as a fallback in one place).
"""
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = ["s01_generic_and_odd_cycle", "s02_exact_c_major", "s03_scope_real_profiles", "s04_other_referees",
           "s05_repeated_notes", "s06_p11_thresholds", "s07_ranged_games", "s07b_same_games", "s08_census",
           "s10_npa_bounds", "s11_small_checks"]


def main():
    pkg = sys.argv[1]
    out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "output"
    out.mkdir(parents=True, exist_ok=True)
    failed = []
    for name in SCRIPTS:
        t0 = time.time()
        r = subprocess.run([sys.executable, "-I", "-B", str(HERE / f"{name}.py"), pkg], capture_output=True, text=True)
        text = r.stdout + (("\n[stderr]\n" + r.stderr) if r.stderr.strip() else "")
        (out / f"{name}.txt").write_text(text)
        last = [line for line in r.stdout.strip().splitlines() if line.strip()][-1] if r.stdout.strip() else "(no output)"
        print(f"{name:28s} exit {r.returncode}  {time.time() - t0:5.0f} s   {last[:90]}", flush=True)
        if r.returncode != 0:
            failed.append(name)
    print("\nall scripts passed" if not failed else f"\nFAILED: {failed}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
