import math
import re
from pathlib import Path


DATA_DIR = Path("data")
RM_ORDER = 3
MIN_DUAL_WEIGHT = 16
CASES = (10, 11)
TERM_RE = re.compile(r"(?:(\d+)\s+)?x\^(\d+)")


def rm_dimension(m, r):
    return sum(math.comb(m, i) for i in range(r + 1))


def gaussian_binom(n, k):
    k = min(k, n - k)
    numerator = 1
    denominator = 1
    for i in range(k):
        numerator *= (1 << (n - i)) - 1
        denominator *= (1 << (k - i)) - 1
    assert numerator % denominator == 0
    return numerator // denominator


def expected_min_dual_count(m):
    flat_dim = RM_ORDER + 1
    return (1 << (m - flat_dim)) * gaussian_binom(m, flat_dim)


def macwilliams_transform(weights, n, k):
    terms = [(w, c) for w, c in enumerate(weights) if c]
    code_size = 1 << k
    dual = []

    k_prev = [0] * len(terms)
    k_cur = [1] * len(terms)

    for j in range(n + 1):
        total = sum(c * k_cur[i] for i, (_, c) in enumerate(terms))
        if total % code_size != 0:
            raise AssertionError(f"MacWilliams coefficient B_{j} is not integral")
        dual.append(total // code_size)

        if j == n:
            break

        k_next = []
        for i, (w, _) in enumerate(terms):
            numerator = (n - 2 * w) * k_cur[i] - (n - j + 1) * k_prev[i]
            denominator = j + 1
            if numerator % denominator != 0:
                raise AssertionError(
                    f"Krawtchouk recurrence failed at j={j}, w={w}"
                )
            k_next.append(numerator // denominator)
        k_prev, k_cur = k_cur, k_next

    return dual


def parse_weight_enumerator(path, n):
    if not path.exists():
        raise AssertionError(f"missing {path}; run this script from the repository root")

    weights = [0] * (n + 1)
    with path.open(encoding="ascii") as file:
        for raw in file:
            line = raw.split("#", 1)[0].strip()
            if line.endswith("+"):
                line = line[:-1].strip()
            if not line:
                continue

            if line == "1":
                coeff = 1
                weight = 0
            else:
                match = TERM_RE.fullmatch(line)
                if match is None:
                    raise AssertionError(f"cannot parse {path}: {raw.rstrip()!r}")
                coeff = int(match.group(1) or "1")
                weight = int(match.group(2))

            if weight < 0 or weight > n:
                raise AssertionError(f"weight {weight} outside [0,{n}] in {path}")
            if weights[weight] != 0:
                raise AssertionError(f"duplicate coefficient for weight {weight} in {path}")
            weights[weight] = coeff

    if weights[0] != 1:
        raise AssertionError(f"{path} must have A_0 = 1")
    return weights

def check_case(m):
    n = 1 << m
    k = rm_dimension(m, RM_ORDER)
    name = f"RM({RM_ORDER},{m})"
    dual_name = f"RM({m - RM_ORDER - 1},{m})"
    path = DATA_DIR / f"enumerator_rm3_{m}.txt"
    coeffs = macwilliams_transform(parse_weight_enumerator(path, n), n, k)

    if coeffs[0] != 1:
        raise AssertionError(f"{dual_name}: expected B_0 = 1, got {coeffs[0]}")
    if any(c < 0 for c in coeffs):
        first = next(i for i, c in enumerate(coeffs) if c < 0)
        raise AssertionError(f"{dual_name}: B_{first} is negative")
    if sum(coeffs) != (1 << (n - k)):
        raise AssertionError(f"{dual_name}: sum B_w is not 2^{n - k}")

    for w in range(1, MIN_DUAL_WEIGHT):
        if coeffs[w] != 0:
            raise AssertionError(
                f"{dual_name}: expected B_{w} = 0, got {coeffs[w]}"
            )

    actual_weight = next(w for w in range(1, n + 1) if coeffs[w] != 0)
    actual_count = coeffs[actual_weight]
    expected_count = expected_min_dual_count(m)

    if actual_weight != MIN_DUAL_WEIGHT:
        raise AssertionError(
            f"{dual_name}: first nonzero dual weight is {actual_weight}"
        )
    if actual_count != expected_count:
        raise AssertionError(
            f"{dual_name}: expected B_{MIN_DUAL_WEIGHT} = {expected_count}, "
            f"got {actual_count}"
        )

    return name, dual_name, actual_weight, actual_count, expected_count


def print_report(results):
    headers = ("code", "dual", "first nonzero B_w", "expected", "status")
    rows = [
        (
            code,
            dual_name,
            f"B_{actual_weight} = {actual_count}",
            f"B_{MIN_DUAL_WEIGHT} = {expected_count}",
            "OK",
        )
        for code, dual_name, actual_weight, actual_count, expected_count in results
    ]

    widths = [len(h) for h in headers]
    for row in rows:
        for i, value in enumerate(row):
            widths[i] = max(widths[i], len(value))

    print("  ".join(h.ljust(widths[i]) for i, h in enumerate(headers)))
    print("  ".join("-" * widths[i] for i in range(len(headers))))
    for row in rows:
        print("  ".join(value.ljust(widths[i]) for i, value in enumerate(row)))


print_report([check_case(case) for case in CASES])
