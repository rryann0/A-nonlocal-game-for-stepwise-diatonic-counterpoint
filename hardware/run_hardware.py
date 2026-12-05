"""Run the experiment suite on an IBM quantum computer (or rehearse it on a local device snapshot).

    python hardware/run_hardware.py --backend fake_kingston            # rehearsal on a simulated snapshot, no account needed
    python hardware/run_hardware.py --backend auto --shots 4096        # least busy real device on your account
    python hardware/run_hardware.py --backend ibm_kingston --groups chsh step --rounds 4

Before the first real run, save your IBM Quantum credentials once, in your own terminal:

    python -c "from qiskit_ibm_runtime import QiskitRuntimeService; QiskitRuntimeService.save_account(token='...', instance='...')"

The script never reads or prints the token. Each run writes one JSON file with the raw counts of every
circuit, the job id, the device calibration medians and their time stamp, the software versions, the order in which
the circuits were submitted and the compiled gate counts, then prints the analysis.

--rounds N splits the shots of every circuit into N rounds, each with the circuits in a fresh random order, so that
slow drift of the device does not fall on particular questions of a game. Recommended for the games: --rounds 4.

Cost: the full suite is 95 circuits. At 4096 shots that is about 389,000 shots; start with
--groups chsh step (59 two-qubit circuits, one entangling gate each) if you want to spend less of the monthly
allowance first, then add magic and z4.
"""

import argparse
import datetime as dt
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qharmony import runner, suite  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from analyze_run import analyze  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--backend", default="fake_kingston", help="'auto', a device name, or fake_<device> for a local snapshot")
    ap.add_argument("--shots", type=int, default=4096)
    ap.add_argument("--groups", nargs="*", default=None, help="subset of: chsh magic step z4 z8 tet12 pcset species")
    ap.add_argument("--out", default=str(ROOT / "results" / "hardware"))
    ap.add_argument("--optimization-level", type=int, default=3)
    ap.add_argument("--rounds", type=int, default=1, help="split the shots into this many rounds with the circuits shuffled in each (shots must divide)")
    args = ap.parse_args()

    items = suite.build_suite(args.groups)
    backend = runner.get_backend(args.backend)
    print(f"{len(items)} circuits x {args.shots} shots on {backend.name}")
    record = runner.run_suite(items, backend, shots=args.shots, optimization_level=args.optimization_level, rounds=args.rounds)
    record["groups"] = args.groups or "all"

    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    path = out / f"{backend.name}_{stamp}.json"
    path.write_text(json.dumps(record))
    print(f"saved {path}")
    analyze(path)


if __name__ == "__main__":
    main()
