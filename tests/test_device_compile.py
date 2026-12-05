"""The device-compiled circuits, simulated WITHOUT noise, must still obey every exact property.

This guards the bookkeeping of the hardware path: shared preparations, placement of the measurement parts on the
qubits where the preparation ends, routing, and the mapping from measured bits back to notes.
"""

import pathlib
import sys

import numpy as np
from qiskit_aer import AerSimulator

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from qharmony import runner, suite

SHOTS = 4000


def _noiseless_counts(compiled, circuit, seed=5):
    res = AerSimulator(method="statevector").run(compiled, shots=SHOTS, seed_simulator=seed).result()
    out = np.zeros(2**circuit.num_clbits, dtype=int)
    order = [c.name for c in circuit.cregs]
    for key, n in res.get_counts().items():
        parts = key.split(" ")[::-1]  # Qiskit prints the last register first
        assert len(parts) == len(order)
        idx, offset = 0, 0
        for creg, bits in zip(circuit.cregs, parts):
            idx |= int(bits, 2) << offset
            offset += creg.size
        out[idx] += n
    return out


def test_device_compiled_suite_is_exact_without_noise():
    backend = runner.get_backend("fake_kingston")
    items = suite.build_suite(["chsh", "magic", "step", "z4", "tet12", "pcset"])
    compiled, cost = runner.compile_suite(items, backend)
    counts = {it.name: _noiseless_counts(t, it.circuit) for it, t in zip(items, compiled)}
    summary, scores = suite.summarize_counts(items, counts)

    # shared preparations really are shared: same physical qubits within each group of circuits
    for key in {it.prep_key for it in items if it.prep_key}:
        qubits = {tuple(cost[it.name]["physical_qubits"]) for it in items if it.prep_key == key}
        assert len(qubits) == 1

    assert summary["magic_min_win"] > 1 - 1e-9
    assert abs(summary["chsh_mean_win"] - 0.8536) < 0.02
    ideal = suite.summarize(items, {it.name: suite.ideal_distribution(it) for it in items})[0]
    for game in suite.STEP_GAMES:   # 4000 shots on each of 27 or 28 verticals: standard error about 0.001
        assert abs(summary[f"step_{game}_win"] - ideal[f"step_{game}_win"]) < 0.006
    for rule in suite.Z4_RULES:
        assert summary[f"z4_{rule}_rule_satisfaction"] > 1 - 1e-9
        assert summary[f"z4_{rule}_fourier_anticorrelation"] > 1 - 1e-9
        assert summary[f"z4_{rule}_decohered_rule_satisfaction"] > 1 - 1e-9
        assert abs(summary[f"z4_{rule}_decohered_fourier_anticorrelation"] - 0.25) < 0.03
    for rule in suite.TET12_RULES:
        assert summary[f"tet12_{rule}_rule_satisfaction"] > 1 - 1e-9
        assert summary[f"tet12_{rule}_fourier_anticorrelation"] > 1 - 1e-9
        assert summary[f"tet12_{rule}_leakage"] < 1e-9
    for name in suite.PCSETS:
        assert summary[f"pcset_{name}_tvd_from_dft_spectrum"] < 0.05


def test_rounds_shuffle_the_circuits_and_keep_every_shot(tmp_path):
    """The hardware path with --rounds: same totals, per-round counts kept, a recorded random order, versions recorded."""
    import json

    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "hardware"))
    import analyze_run

    backend = runner.get_backend("fake_kingston")
    items = suite.build_suite(["chsh"])
    record = runner.run_suite(items, backend, shots=64, rounds=4)
    names = [it.name for it in items]
    assert record["rounds"] == 4 and record["simulated_snapshot"] and record["job_id"] is None
    assert all(sum(record["counts"][n]) == 64 for n in names)
    for n in names:
        per_round = np.array(record["counts_by_round"][n])
        assert per_round.shape[0] == 4 and (per_round.sum(axis=1) == 16).all()
        assert (per_round.sum(axis=0) == np.array(record["counts"][n])).all()
    order = record["submission_order"]
    assert len(order) == 16
    for r in range(4):
        assert sorted(name for rr, name in order if rr == r) == sorted(names)
    assert any([name for rr, name in order if rr == r] != names for r in range(4))      # shuffled, not suite order
    assert record["versions"]["qiskit"] and record["versions"]["python"]
    path = tmp_path / "run.json"
    path.write_text(json.dumps(record))
    res = analyze_run.analyze(path, B=10, quiet=True)
    assert list(res["rounds"]["round"]) == [1, 2, 3, 4]
    assert "CHSH counterpoint game, success rate" in res["rounds"].columns
    # one round keeps the suite order, as in the archived snapshot records
    single = runner.run_suite(items, backend, shots=16)
    assert [name for _, name in single["submission_order"]] == names and "counts_by_round" not in single
