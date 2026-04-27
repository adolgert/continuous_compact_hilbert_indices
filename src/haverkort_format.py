#!/usr/bin/env python3
"""
haverkort_format.py

Reads haverkort_metrics_results.csv and outputs a LaTeX tabular snippet
comparing Hamilton-CHI and LC-CHI-BRGC worst-case locality metrics.

Usage:
    python haverkort_format.py [input.csv] [--json-output FILE]

If no input file specified, looks for haverkort_metrics_results.csv in the same directory.
"""

import argparse
import csv
import json
import sys
from pathlib import Path


def format_number(val, decimals=2):
    """Format a number with specified decimal places, removing trailing zeros."""
    if abs(val - round(val)) < 0.001:
        return str(int(round(val)))
    formatted = f"{val:.{decimals}f}"
    if '.' in formatted:
        formatted = formatted.rstrip('0').rstrip('.')
    return formatted


def domain_label(m0, m1):
    """Create domain label like '$512 \\times 512$' from m values."""
    side0 = 2 ** m0
    side1 = 2 ** m1
    return f"${side0} \\times {side1}$"


def aspect_ratio(m0, m1):
    """Calculate aspect ratio as max_side:min_side."""
    side0 = 2 ** m0
    side1 = 2 ** m1
    max_side = max(side0, side1)
    min_side = min(side0, side1)
    ratio = max_side // min_side
    return f"{ratio}:1"


def main():
    parser = argparse.ArgumentParser(description="Format Haverkort metrics CSV to LaTeX")
    parser.add_argument('input', nargs='?', default=None,
                        help='Input CSV file (default: haverkort_metrics_results.csv)')
    parser.add_argument('--json-output', default=None, metavar='FILE',
                        help='Also write raw results as JSON to this file')
    args = parser.parse_args()

    if args.input:
        input_file = Path(args.input)
    else:
        input_file = Path(__file__).parent / "haverkort_metrics_results.csv"

    if not input_file.exists():
        print(f"Error: Input file not found: {input_file}", file=sys.stderr)
        sys.exit(1)

    rows = []
    with open(input_file, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)

    rows_2d = [r for r in rows if int(r['dims']) == 2]

    if not rows_2d:
        print("Error: No 2D data found in CSV", file=sys.stderr)
        sys.exit(1)

    standard_domains = [
        (9, 9),   # 512×512
        (11, 7),  # 2048×128
        (12, 6),  # 4096×64
        (13, 5),  # 8192×32
    ]

    # Build table data: {(m0, m1): {curve: row}}
    table_data = {}
    for row in rows_2d:
        m0 = int(row['m0'])
        m1 = int(row['m1'])
        key = (m0, m1)
        if key not in table_data:
            table_data[key] = {}
        table_data[key][row['curve']] = row

    print("\\begin{tabular}{llrrrr}")
    print("\\toprule")
    print("Domain & Aspect & Hamilton $\\mathrm{WL}_\\infty$ & "
          "LC-BRGC $\\mathrm{WL}_\\infty$ & Hamilton WBA & LC-BRGC WBA \\\\")
    print("\\midrule")

    json_results = []

    for m0, m1 in standard_domains:
        if (m0, m1) not in table_data:
            continue

        domain_data = table_data[(m0, m1)]
        hamilton = domain_data.get('Hamilton-CHI', {})
        lc_chi = domain_data.get('LC-CHI-BRGC', {})

        if not hamilton or not lc_chi:
            continue

        domain_str = domain_label(m0, m1)
        aspect_str = aspect_ratio(m0, m1)

        hamilton_wl_inf = float(hamilton['WL_inf'])
        lc_chi_wl_inf = float(lc_chi['WL_inf'])
        hamilton_wba = float(hamilton['WBA'])
        lc_chi_wba = float(lc_chi['WBA'])

        print(f"{domain_str:18} & {aspect_str:5} & "
              f"{format_number(hamilton_wl_inf):4} & {format_number(lc_chi_wl_inf):5} & "
              f"{format_number(hamilton_wba):4} & {format_number(lc_chi_wba):4} \\\\")

        json_results.append({
            "m0": m0, "m1": m1,
            "curve": "Hamilton-CHI",
            "WL_inf": hamilton_wl_inf,
            "WBA": hamilton_wba,
        })
        json_results.append({
            "m0": m0, "m1": m1,
            "curve": "LC-CHI-BRGC",
            "WL_inf": lc_chi_wl_inf,
            "WBA": lc_chi_wba,
        })

    print("\\bottomrule")
    print("\\end{tabular}")

    if args.json_output:
        output = {
            "metadata": {
                "program": "haverkort_metrics",
                "deterministic": True,
                "random_seed": None,
            },
            "results": json_results,
        }
        with open(args.json_output, 'w') as f:
            json.dump(output, f, indent=2)


if __name__ == "__main__":
    main()
