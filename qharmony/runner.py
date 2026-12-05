"""Run the suite on a device: a real IBM backend, or a device snapshot ('fake_torino', ...) simulated locally.

The same function serves both, so a snapshot run is a full rehearsal of the hardware run: same compilation
to the device's gates and layout, same sampler primitive, same result parsing.
"""

import datetime as dt

import numpy as np
from qiskit import QuantumCircuit
from qiskit.transpiler import generate_preset_pass_manager


def get_backend(name="auto", min_qubits=8):
    """'fake_<device>' -> local snapshot; 'auto' -> least busy real device on the saved account; else a named device.

    Real devices need an IBM Quantum account saved beforehand with QiskitRuntimeService.save_account(...).
    """
    if name.startswith("fake_"):
        import qiskit_ibm_runtime.fake_provider as fp

        cls = "Fake" + "".join(part.capitalize() for part in name[5:].split("_"))
        return getattr(fp, cls)()
    from qiskit_ibm_runtime import QiskitRuntimeService

    service = QiskitRuntimeService()
    if name == "auto":
        return service.least_busy(operational=True, simulator=False, min_num_qubits=min_qubits)
    return service.backend(name)


def calibration_summary(backend):
    """Median error rates of the device at run time, for the methods section."""
    t = backend.target
    out = {"backend": backend.name, "num_qubits": backend.num_qubits}
    for g in ("cz", "ecr", "cx", "sx", "measure"):
        if g in t.operation_names:
            errs = [p.error for p in t[g].values() if p is not None and p.error is not None]
            if errs:
                out[f"median_{g}_error"] = float(np.median(errs))
    return out


def best_line(backend, k):
    """The k neighbouring physical qubits in a line with the lowest combined two-qubit and readout error."""
    t = backend.target
    two = next(g for g in ("cz", "ecr", "cx") if g in t.operation_names)
    edge_err = {}
    for qargs, props in t[two].items():
        e = props.error if props is not None and props.error is not None else 0.01
        key = tuple(sorted(qargs))
        edge_err[key] = min(e, edge_err.get(key, 1.0))
    ro = {q[0]: (p.error if p is not None and p.error is not None else 0.02) for q, p in t["measure"].items()}
    nbrs = {}
    for a, b in edge_err:
        nbrs.setdefault(a, set()).add(b)
        nbrs.setdefault(b, set()).add(a)
    best, best_score = None, -1.0

    def extend(path, score):
        nonlocal best, best_score
        if len(path) == k:
            if score > best_score:
                best, best_score = list(path), score
            return
        for nxt in nbrs.get(path[-1], ()):
            if nxt not in path:
                e = edge_err[tuple(sorted((path[-1], nxt)))]
                extend(path + [nxt], score * (1 - e) * (1 - ro.get(nxt, 0.02)))

    for q in nbrs:
        extend([q], 1 - ro.get(q, 0.02))
    return best


def _cost(t):
    ops = t.count_ops()
    return {"two_qubit_gates": int(sum(v for g, v in ops.items() if g in ("cz", "ecr", "cx", "rzz"))), "depth": int(t.depth())}


def compile_suite(items, backend, optimization_level=3, seed=11):
    """Compile every circuit to the device; returns the compiled circuits and their cost.

    Circuits that share a preparation (same prep_key) are built from ONE compiled preparation followed by their own
    compiled measurement part, placed on the physical qubits where the preparation leaves the logical qubits. Both
    bases of a rule-state experiment, and all cue pairs of a game, therefore act on the same physically prepared state.
    """
    pm = generate_preset_pass_manager(optimization_level=optimization_level, backend=backend, seed_transpiler=seed)
    compiled, cost, shared = [], {}, {}
    for it in items:
        if it.prep is None:
            t = pm.run(it.circuit)
            layout = t.layout.final_index_layout(filter_ancillas=True) if t.layout is not None else list(range(t.num_qubits))
            cost[it.name] = {**_cost(t), "physical_qubits": [int(q) for q in layout], "shared_preparation": None}
            compiled.append(t)
            continue
        if it.prep_key not in shared:
            if it.line is not None:  # games: fix the qubits by hand, on the best line of neighbours
                path = best_line(backend, len(it.line))
                init = [None] * len(it.line)
                for pos, logical in enumerate(it.line):
                    init[logical] = path[pos]
                pm_prep = generate_preset_pass_manager(optimization_level=optimization_level, backend=backend,
                                                       seed_transpiler=seed, initial_layout=init)
            else:
                pm_prep = pm
            P = pm_prep.run(it.prep)
            shared[it.prep_key] = (P, [int(q) for q in P.layout.final_index_layout(filter_ancillas=True)])
        P, where = shared[it.prep_key]
        pm_tail = generate_preset_pass_manager(optimization_level=optimization_level, backend=backend,
                                               seed_transpiler=seed, initial_layout=where)
        M = pm_tail.run(it.tail)
        if [int(q) for q in M.layout.initial_index_layout(filter_ancillas=True)] != where:
            raise RuntimeError(f"{it.name}: the measurement part was not placed on the qubits of the preparation")
        t = QuantumCircuit(P.num_qubits)
        for creg in M.cregs:
            t.add_register(creg)
        t.compose(P, qubits=range(P.num_qubits), inplace=True)
        t.compose(M, qubits=range(M.num_qubits), clbits=range(M.num_clbits), inplace=True)
        cost[it.name] = {**_cost(t), "physical_qubits": where, "shared_preparation": it.prep_key,
                         "preparation_two_qubit_gates": _cost(P)["two_qubit_gates"]}
        compiled.append(t)
    return compiled, cost


def counts_over_clbits(pub_result, circuit):
    """Integer counts over the circuit's classical bits (index = sum_c bit_c 2^c, registers in circuit order)."""
    shots_index = None
    offset = 0
    for creg in circuit.cregs:
        bits = getattr(pub_result.data, creg.name)
        vals = np.array([int(s, 2) for s in bits.get_bitstrings()], dtype=np.int64)
        shots_index = (vals << offset) if shots_index is None else shots_index | (vals << offset)
        offset += creg.size
    return np.bincount(shots_index, minlength=2**offset)


def _versions():
    import platform

    out = {"python": platform.python_version(), "numpy": np.__version__}
    for mod in ("qiskit", "qiskit_ibm_runtime", "qiskit_aer"):
        try:
            out[mod] = __import__(mod).__version__
        except Exception:
            out[mod] = None
    return out


def _calibration_time(backend):
    """When the device's calibration data were last updated, if the backend says so (real devices only)."""
    try:
        return backend.properties().last_update_date.isoformat()
    except Exception:
        return None


def run_suite(items, backend, shots=4096, optimization_level=3, seed=11, simulator_seed=1234, rounds=1, order_seed=2026):
    """Compile and run every circuit; returns a JSON-serialisable record with raw counts.

    rounds: split the shots of every circuit into this many rounds. Within each round the circuits run in a fresh
    random order (drawn with order_seed and recorded), so that slow drift of the device is spread over all circuits
    instead of falling on whichever questions happen to run last. The counts of every round are kept as well as
    their sum. With rounds=1 the circuits run once each in suite order, as in the archived snapshot records.
    """
    from qiskit_ibm_runtime import SamplerV2

    if shots % rounds:
        raise ValueError("shots must be a multiple of rounds")
    compiled, cost = compile_suite(items, backend, optimization_level, seed)
    rng = np.random.default_rng(order_seed)
    order = []
    for r in range(rounds):
        idx = range(len(items)) if rounds == 1 else rng.permutation(len(items))
        order += [(r, int(i)) for i in idx]
    sampler = SamplerV2(mode=backend)
    sampler.options.default_shots = shots // rounds
    is_fake = type(backend).__name__.startswith("Fake")
    if is_fake:
        try:
            sampler.options.simulator.seed_simulator = simulator_seed
        except Exception:  # option layout differs between versions; a missing seed only affects repeatability
            pass
    started = dt.datetime.now(dt.timezone.utc).isoformat()
    job = sampler.run([compiled[i] for _, i in order])
    result = job.result()
    record = {
        "backend": backend.name,
        "simulated_snapshot": is_fake,
        "shots": shots,
        "rounds": rounds,
        "order_seed": order_seed if rounds > 1 else None,
        "submission_order": [[r, items[i].name] for r, i in order],
        "started_utc": started,
        "finished_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "job_id": None if is_fake else job.job_id(),
        "calibration": calibration_summary(backend),
        "calibration_last_update": _calibration_time(backend),
        "versions": _versions(),
        "optimization_level": optimization_level,
        "transpiler_seed": seed,
        "cost": cost,
        "counts": {},
    }
    by_round = {it.name: [None] * rounds for it in items}
    for (r, i), pub in zip(order, result):
        by_round[items[i].name][r] = counts_over_clbits(pub, items[i].circuit)
    for it in items:
        record["counts"][it.name] = np.sum(by_round[it.name], axis=0).tolist()
    if rounds > 1:
        record["counts_by_round"] = {name: [c.tolist() for c in cs] for name, cs in by_round.items()}
    return record
