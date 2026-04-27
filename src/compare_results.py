#!/usr/bin/env python3
"""
compare_results.py

Compare actual results against expected reference values for ACM reproducibility.

Usage:
    python compare_results.py <expected_dir> <actual_dir>

Exit codes:
    0 - all checks passed
    1 - one or more checks failed or files missing
"""

import json
import math
import sys
from pathlib import Path


def relative_close(expected, actual, tol):
    """True if |actual - expected| / max(|expected|, 1) <= tol."""
    denom = max(abs(expected), 1.0)
    return abs(actual - expected) / denom <= tol


def make_result_key(result):
    """Build a string key identifying a result row, for error messages."""
    parts = []
    for k in ('curve', 'm0', 'm1', 'block_size', 'query_sizes', 'dims', 'm', 'w'):
        if k in result:
            parts.append(f"{k}={result[k]}")
    return ", ".join(parts) if parts else str(result)


def compare_value(field, expected_val, actual_val, tol, errors):
    """Compare a single field value; append to errors on mismatch."""
    if expected_val is None and actual_val is None:
        return
    if expected_val is None or actual_val is None:
        errors.append(f"  {field}: expected={expected_val!r}, actual={actual_val!r} (null mismatch)")
        return
    if isinstance(expected_val, list):
        if expected_val != actual_val:
            errors.append(f"  {field}: expected={expected_val!r}, actual={actual_val!r}")
        return
    if isinstance(expected_val, str):
        if expected_val != actual_val:
            errors.append(f"  {field}: expected={expected_val!r}, actual={actual_val!r}")
        return
    if isinstance(expected_val, bool):
        if expected_val != actual_val:
            errors.append(f"  {field}: expected={expected_val}, actual={actual_val}")
        return
    if isinstance(expected_val, int) and isinstance(actual_val, int):
        if expected_val != actual_val:
            errors.append(f"  {field}: expected={expected_val}, actual={actual_val}")
        return
    # Floating-point comparison
    exp_f = float(expected_val)
    act_f = float(actual_val)
    if math.isnan(exp_f) and math.isnan(act_f):
        return
    if not relative_close(exp_f, act_f, tol):
        denom = max(abs(exp_f), 1.0)
        pct = abs(act_f - exp_f) / denom * 100
        errors.append(
            f"  {field}: expected={exp_f}, actual={act_f}, "
            f"diff={pct:.2f}% > tolerance {tol * 100:.2f}%"
        )


def compare_json_files(expected_path, actual_path):
    """
    Compare two JSON result files.
    Returns (passed: bool, message: str).
    """
    with open(expected_path) as f:
        expected = json.load(f)
    with open(actual_path) as f:
        actual = json.load(f)

    meta = expected.get('metadata', {})
    is_deterministic = meta.get('deterministic', True)
    tol = meta.get('tolerance', 1e-4) if not is_deterministic else 1e-4

    exp_results = expected.get('results', [])
    act_results = actual.get('results', [])

    if len(exp_results) != len(act_results):
        return False, (
            f"  Result count mismatch: expected {len(exp_results)}, "
            f"got {len(act_results)}"
        )

    all_errors = []
    for i, (exp_row, act_row) in enumerate(zip(exp_results, act_results)):
        row_errors = []
        # Compare every field present in the expected row
        for field, exp_val in exp_row.items():
            act_val = act_row.get(field)
            compare_value(field, exp_val, act_val, tol, row_errors)
        if row_errors:
            key = make_result_key(exp_row)
            all_errors.append(f"  Result {i} ({key}):")
            all_errors.extend(row_errors)

    tol_desc = f"{tol * 100:.2f}% relative" if not is_deterministic else f"{tol:.0e} relative"
    if all_errors:
        return False, "\n".join(all_errors)
    return True, f"  PASS: {len(exp_results)} results compared (tolerance: {tol_desc})"


def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <expected_dir> <actual_dir>", file=sys.stderr)
        sys.exit(1)

    expected_dir = Path(sys.argv[1])
    actual_dir = Path(sys.argv[2])

    if not expected_dir.is_dir():
        print(f"ERROR: expected directory not found: {expected_dir}", file=sys.stderr)
        sys.exit(1)

    expected_files = sorted(expected_dir.glob('*.json'))
    if not expected_files:
        print(f"ERROR: No JSON files found in {expected_dir}", file=sys.stderr)
        sys.exit(1)

    failures = 0

    for exp_path in expected_files:
        act_path = actual_dir / exp_path.name
        print(f"Checking {exp_path.name}...")

        if not act_path.exists():
            print(f"  FAIL: {act_path} not found (run 'make snippets' first)")
            failures += 1
            continue

        passed, message = compare_json_files(exp_path, act_path)
        print(message)
        if not passed:
            failures += 1

    print()
    if failures == 0:
        print(f"All {len(expected_files)} check(s) passed.")
    else:
        print(f"{failures} of {len(expected_files)} check(s) failed.")
        sys.exit(1)


if __name__ == "__main__":
    main()
