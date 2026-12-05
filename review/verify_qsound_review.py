"""Reproduce the private-note game, spacing and finite-shot findings in the QSound review.

Usage: python verify_qsound_review.py /path/to/qsound-paper
Requires NumPy and SciPy. Pass --package-bootstrap to call the original QSound
bootstrap as well (requires the paper's requirements). No network or device access.
"""
import argparse
import itertools
import json
from fractions import Fraction
from math import lcm, log2
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.special import xlogy
from scipy.stats import beta

SCALE = (0, 2, 4, 5, 7, 9, 11)
CONSONANCES = {0, 3, 4, 7, 8, 9}
PERFECT = {0, 7}


def pitch(degree):
    octave, index = divmod(degree, 7)
    return 48 + octave * 12 + SCALE[index]


def adjacent_game(cap):
    lower = range(8)
    upper = range(7, 15)
    options = lambda own, notes: [step for step in (-1, 1) if own + step in notes]
    lower_moves = {x: options(x, lower) for x in lower}
    upper_moves = {y: options(y, upper) for y in upper}

    def vertical(x, y):
        distance = pitch(y) - pitch(x)
        if 0 < distance <= cap and distance % 12 in CONSONANCES:
            return distance % 12
        return None

    wins = {}
    for x, y in itertools.product(lower, upper):
        before = vertical(x, y)
        if before is None:
            continue
        accepted = set()
        for a, b in itertools.product(lower_moves[x], upper_moves[y]):
            after = vertical(x + a, y + b)
            if after is None or (after in PERFECT and (before == after or a == b)):
                continue
            accepted.add((a, b))
        wins[x, y] = accepted
    return wins, lower_moves, upper_moves


def classical_count(wins, lower_moves, upper_moves):
    """Enumerate the entire lower plan and take each upper note's best reply."""
    best = 0
    for options in itertools.product(*lower_moves.values()):
        lower = dict(zip(lower_moves, options))
        total = 0
        for y, moves in upper_moves.items():
            total += max(
                sum((lower[x], b) in accepted for (x, u), accepted in wins.items() if u == y)
                for b in moves
            )
        best = max(total, best)
    return best


def certified_ns_upper(wins, lower_moves, upper_moves):
    """Minimize minus wins. Verify a rational dual feasible point in integer arithmetic."""
    keys = [
        (x, y, a, b) for x, y in wins
        for a, b in itertools.product(lower_moves[x], upper_moves[y])
    ]
    margins = [("A", x, a) for x, moves in lower_moves.items() for a in moves]
    margins += [("B", y, b) for y, moves in upper_moves.items() for b in moves]
    indices = {key: i for i, key in enumerate(keys + margins)}
    matrix = []
    rhs = []

    def equality(positive, negative=(), value=0):
        row = np.zeros(len(indices), dtype=int)
        for key in positive:
            row[indices[key]] = 1
        for key in negative:
            row[indices[key]] = -1
        matrix.append(row)
        rhs.append(value)

    for x, y in wins:
        for a in lower_moves[x]:
            equality([(x, y, a, b) for b in upper_moves[y]], [("A", x, a)])
        for b in upper_moves[y]:
            equality([(x, y, a, b) for a in lower_moves[x]], [("B", y, b)])
    for party, choices in (("A", lower_moves), ("B", upper_moves)):
        for note, moves in choices.items():
            equality([(party, note, step) for step in moves], value=1)

    cost = np.zeros(len(indices), dtype=int)
    for x, y, a, b in keys:
        cost[indices[x, y, a, b]] = -int((a, b) in wins[x, y])
    matrix = np.array(matrix)
    result = linprog(cost, A_eq=matrix, b_eq=rhs, bounds=(0, None), method="highs")
    assert result.success
    dual = [Fraction(float(y)).limit_denominator(10000) for y in result.eqlin.marginals]
    denominator = lcm(*(y.denominator for y in dual))
    scaled = np.array([int(y * denominator) for y in dual], dtype=object)
    assert all(matrix.T @ scaled <= cost * denominator)
    return -Fraction(int(scaled @ rhs), denominator)


def circle_game(generic):
    degrees = range(7)
    moves = {x: [-1, 1] for x in degrees}

    def classify(x, y):
        if generic:
            return {0: 0, 2: 3, 4: 7, 5: 8}.get((y - x) % 7)
        distance = (pitch(y) - pitch(x)) % 12
        return distance if distance in CONSONANCES else None

    wins = {}
    for x, y in itertools.product(degrees, repeat=2):
        before = classify(x, y)
        if before is None:
            continue
        accepted = set()
        for a, b in itertools.product(moves[x], moves[y]):
            after = classify(x + a, y + b)
            if after is not None and not (after in PERFECT and (after == before or a == b)):
                accepted.add((a, b))
        wins[x, y] = accepted
    return wins, moves, moves


def planar_effects(angles):
    effects = {}
    for degree, angle in enumerate(angles):
        cosine, sine = np.cos(angle), np.sin(angle)
        observable = np.array([[cosine, sine], [sine, -cosine]])
        effects[degree] = {
            sign: (np.eye(2) + sign * observable) / 2 for sign in (-1, 1)
        }
    return effects


def born_score(game, state, lower, upper):
    wins, lower_moves, upper_moves = game
    assert abs(np.vdot(state, state) - 1) < 1e-10
    for family in (lower, upper):
        for measurement in family.values():
            assert np.max(abs(sum(measurement.values()) - np.eye(2))) < 1e-10
            for effect in measurement.values():
                assert np.max(abs(effect - effect.conj().T)) < 1e-10
                assert np.linalg.eigvalsh(effect).min() >= -1e-10
    score = white_score = 0.0
    for x, y in itertools.product(lower, upper):
        table = np.zeros((len(lower_moves[x]), len(upper_moves[y])))
        for i, a in enumerate(lower_moves[x]):
            for j, b in enumerate(upper_moves[y]):
                effect = np.kron(lower[x][a], upper[y][b])
                table[i, j] = np.vdot(state, effect @ state).real
                if (a, b) in wins.get((x, y), ()):
                    score += table[i, j]
                    white_score += np.trace(effect).real / 4
        assert abs(table.sum() - 1) < 1e-10
        for party, note, moves, observed in (
            ("A", x, lower_moves[x], table.sum(axis=1)),
            ("B", y, upper_moves[y], table.sum(axis=0)),
        ):
            for i, move in enumerate(moves):
                marginal_effect = (np.kron(lower[note][move], np.eye(2)) if party == "A"
                                   else np.kron(np.eye(2), upper[note][move]))
                assert abs(observed[i] - np.vdot(state, marginal_effect @ state).real) < 1e-10
    return score / len(wins), white_score / len(wins)


def decode_complex(data):
    pair = np.asarray(data)
    return pair[..., 0] + 1j * pair[..., 1]


def pitch_name(degree):
    octave, index = divmod(degree, 7)
    return "CDEFGAB"[index] + str(3 + octave)


def read_measurements(source, choices):
    return {
        note: {
            move: decode_complex(source[pitch_name(note)][pitch_name(note + move)])
            for move in moves
        }
        for note, moves in choices.items()
    }


def headline_games(package):
    generic = circle_game(True)
    major = circle_game(False)
    adjacent = adjacent_game(24)
    degrees = np.arange(7)
    # Fourier eigenvalue on the mode that maximizes the row's transform.
    root = np.exp(2j * np.pi / 7)
    eigenvalues = -.5 - root ** (4 * degrees) / 4 + root ** (5 * degrees) / 4
    assert np.isclose(abs(eigenvalues[2]), max(abs(eigenvalues)))
    angles = 4 * np.pi * degrees / 7
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    lower = planar_effects(angles)
    upper = planar_effects(angles - np.angle(eigenvalues[2]))
    strategies = [
        ("generic", generic, bell, lower, upper),
        ("C major with generic measurements", major, bell, lower, upper),
    ]
    saved = json.loads((package / "qharmony/data/cmajor_planar_strategy.json").read_text())
    theta = saved["state_angle"]
    strategies.append(("C major", major, np.array([np.cos(theta), 0, 0, np.sin(theta)]),
                       planar_effects(saved["angles_A"]), planar_effects(saved["angles_B"])))
    saved = json.loads((package / "results/e09_adjacent_octaves_strategy.json").read_text())
    strategies.append(("adjacent octaves", adjacent, decode_complex(saved["psi"]).ravel(),
                       read_measurements(saved["lower_voice"], adjacent[1]),
                       read_measurements(saved["upper_voice"], adjacent[2])))
    for name, game, state, first, second in strategies:
        score, white = born_score(game, state, first, second)
        count = classical_count(*game)
        classical = count / len(game[0])
        visibility = (classical - white) / (score - white)
        print(f"{name}: classical {count}/{len(game[0])}, achieved {score:.10f}, visibility {visibility:.6f}")


def conditional_entropy(counts):
    """Miller–Madow H(A|B), accepting one table or a batch of tables."""
    total = counts.sum(axis=(-1, -2))
    marginal = counts.sum(axis=-2)
    numerator = xlogy(marginal, marginal).sum(axis=-1) - xlogy(counts, counts).sum(axis=(-1, -2))
    correction = ((counts > 0).sum(axis=(-1, -2)) - (marginal > 0).sum(axis=-1)) / 2
    return (numerator + correction) / (total * np.log(2))


def sparse_null(repeats=350):
    # A is a fixed note. B is diagonal in the Fourier basis with the following weights.
    # A's note conditional entropy is identically zero for every sample and bootstrap.
    shots = 4096
    d = 12
    bob = np.array([1 - 33 / shots] + [3 / shots] * 11)
    fourier = np.tile(bob / d, d)
    draws = np.random.default_rng(1729)
    resamples = np.random.default_rng(308)
    false_positives = 0
    for run in range(repeats):
        counts = draws.multinomial(shots, fourier).reshape(d, d)
        samples = resamples.multinomial(shots, counts.ravel() / shots, size=300).reshape(-1, d, d)
        upper = 2 * conditional_entropy(counts) - np.quantile(conditional_entropy(samples), .025)
        false_positives += int(upper < log2(d))
        if run == 3:
            fourth = counts.copy()
    print(f"Independent bootstrap: {false_positives}/{repeats} false positives at true W = log2(12)")
    return fourth


def crt_index(note, fourier):
    four_code = ((3 if fourier else 1) * note) % 4
    return four_code + 4 * (note % 3)


def package_example(package, fourth_fourier):
    sys.path.insert(0, str(package.resolve()))
    from qharmony import suite
    items = [item for item in suite.build_suite(["tet12"]) if item.name.startswith("tet12_consonances_")]
    note_probability = np.zeros((12, 12))
    note_probability[0, :] = 1 / 12
    note_rng = np.random.default_rng(602)
    for _ in range(4):
        note_counts = note_rng.multinomial(4096, note_probability.ravel()).reshape(12, 12)
    counts = {}
    for item in items:
        fourier = item.meta["basis"] == "fourier"
        table = fourth_fourier if fourier else note_counts
        raw = np.zeros(256, dtype=int)
        for x, y in itertools.product(range(12), repeat=2):
            raw[crt_index(x, fourier) + 16 * crt_index(y, fourier)] = table[x, y]
        counts[item.name] = raw
    key = "tet12_consonances_witness_W_postselected"
    point = suite.summarize_counts(items, counts)[0][key]
    ci = suite.bootstrap(items, counts, B=300, seed=0)[key]
    print(f"Package bootstrap on fourth draw: W = {point:.9f}, CI = {ci}, target = {log2(12):.9f}")


def entropy_upper(errors, kept, allowed):
    """Set-membership entropy bound with a 97.5% binomial upper confidence limit."""
    d = 12
    upper = 1 if errors == kept else beta.ppf(.975, errors + 1, kept - errors)
    e = min(1 - allowed / d, upper)
    binary_entropy = -(xlogy(e, e) + xlogy(1 - e, 1 - e)) / np.log(2)
    return binary_entropy + (1 - e) * log2(allowed) + e * log2(d - allowed)


def snapshot_bounds(package):
    for path in sorted((package / "results" / "snapshots").glob("*.json")):
        counts = json.loads(path.read_text())["counts"]
        for rule, choices in (("consonances", CONSONANCES), ("fifths", {7})):
            upper = 0
            for fourier, basis in ((False, "note"), (True, "fourier")):
                raw = counts[f"tet12_{rule}_{basis}"]
                kept = errors = 0
                for a, b in itertools.product(range(12), repeat=2):
                    count = raw[crt_index(a, fourier) + 16 * crt_index(b, fourier)]
                    kept += count
                    success = (a + b) % 12 == 0 if fourier else (b - a) % 12 in choices
                    if not success:
                        errors += count
                upper += entropy_upper(errors, kept, 1 if fourier else len(choices))
            print(f"{path.stem} {rule}: upper W = {upper:.6f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("--package-bootstrap", action="store_true")
    args = parser.parse_args()
    headline_games(args.package)
    for limit in (12, 16, 19, 24):
        game = adjacent_game(limit)
        print(f"Spacing {limit}: {len(game[0])} questions, classical {classical_count(*game)}, "
              f"certified no-signalling upper {certified_ns_upper(*game)} (win counts)")
    fourth_draw = sparse_null()
    if args.package_bootstrap:
        package_example(args.package, fourth_draw)
    snapshot_bounds(args.package)
