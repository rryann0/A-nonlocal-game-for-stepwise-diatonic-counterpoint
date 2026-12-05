"""E7. Rehearsal of the hardware runs on device snapshots: what to expect before spending real QPU time.

Each snapshot is the calibration data of a real IBM device as shipped with qiskit-ibm-runtime, turned into a
noise model and simulated locally. The suite is compiled to the device's own gates and layout and sampled with
the same primitive and the same parsing code as a real run. These are predictions from a model, not hardware results:
they carry the model's assumptions and none of a real device's drift, crosstalk or calibration error.

If results/snapshots/<device>.json exists, its counts are replayed and only the analysis is redone; delete the file to
simulate again. Verdicts: the pooled test of PROOFS.md P11 for the games (an exact binomial calculation; the interval
printed beside it is for information), certified bounds for the witnesses (hardware/analyze_run.py); 300 bootstrap
resamples are used only for the descriptive statistics.

The analysis code is the one a real run would use, and it calls its estimates "measured". Nothing here was measured:
the tables this experiment writes call the same column "simulated" (renamed after the third review).

Writes results/snapshots/<device>.json (simulated counts), results/e07_snapshot_claims.csv, results/e07_snapshot_costs.csv,
results/e07_snapshot_statistics.csv
"""

import json
import pathlib
import sys
import time

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "hardware"))
OUT = ROOT / "results"
(OUT / "snapshots").mkdir(parents=True, exist_ok=True)

from analyze_run import analyze  # noqa: E402

from qharmony import runner, suite  # noqa: E402

DEVICES = ["fake_sherbrooke", "fake_torino", "fake_kingston", "fake_boston"]
SHOTS = 4096

items = suite.build_suite()
claims, costs, results = [], [], {}
for name in DEVICES:
    t0 = time.time()
    path = OUT / "snapshots" / f"{name}.json"
    if not path.exists():  # delete the file to simulate the device again; otherwise only the analysis is redone
        backend = runner.get_backend(name)
        record = runner.run_suite(items, backend, shots=SHOTS)
        path.write_text(json.dumps(record))
    res = analyze(path, quiet=True)
    results[name] = res
    c = res["claims"].rename(columns={"measured": "simulated"}).assign(device=name)
    claims.append(c)
    cost = res["cost"].assign(device=name)
    costs.append(cost)
    print(f"[{name}: {time.time() - t0:.0f} s]")

claims = pd.concat(claims)
costs = pd.concat(costs)
claims.to_csv(OUT / "e07_snapshot_claims.csv", index=False)
costs.to_csv(OUT / "e07_snapshot_costs.csv", index=False)

pd.set_option("display.width", 250, "display.max_columns", 20, "display.max_rows", 200, "display.max_colwidth", 60)
cal = {n: json.loads((OUT / "snapshots" / f"{n}.json").read_text())["calibration"] for n in DEVICES}
print("== Calibration medians of the snapshots ==")
print(pd.DataFrame(cal).T.drop(columns=["backend"]).to_string())
print("\n== Verdicts by device snapshot (games: pooled test of P11, one-sided level 2.5%; witnesses: certified 95% upper bound below log2 d) ==")
print(claims.pivot(index="quantity", columns="device", values="verdict")[DEVICES].to_string())
print("\n== Simulated values by device snapshot ==")
print(claims.pivot(index="quantity", columns="device", values="simulated")[DEVICES].round(3).to_string())
claims["interval"] = claims.apply(lambda r: f"[{r.ci_low:.3f}, {r.ci_high:.3f}]" if r.kind == "game" else f"<= {r.ci_high:.3f}", axis=1)
print("\n== 95% intervals (games) and certified 95% upper bounds (witnesses) ==")
print(claims.pivot(index="quantity", columns="device", values="interval")[DEVICES].to_string())
stats = pd.concat([results[n]["stats"].rename(columns={"measured": "simulated"}).assign(device=n) for n in DEVICES])
stats.to_csv(OUT / "e07_snapshot_statistics.csv", index=False)
print("\n== Rule satisfaction and related statistics ==")
print(stats.pivot(index="quantity", columns="device", values="simulated")[DEVICES].round(3).to_string())
print("\n== Two-qubit gates after compilation to each device (median over the circuits of a group) ==")
costs["group"] = costs["circuit"].str.split("_").str[0]
print(costs.pivot_table(index="group", columns="device", values="two_qubit_gates", aggfunc="median")[DEVICES].to_string())
