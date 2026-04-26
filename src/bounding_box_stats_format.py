#!/usr/bin/env python3
"""
bounding_box_stats_format.py

Reads bounding_box_stats_results.csv and outputs a LaTeX tabular snippet
for Table 4 (Practical block bounding-box statistics) for all 4 standard domains.

Usage:
    python bounding_box_stats_format.py [input.csv] [--json-output FILE]

If no input file specified, looks for bounding_box_stats_results.csv in the same directory.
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
    """Create domain label like '512$\\times$512' from m values."""
    side0 = 2 ** m0
    side1 = 2 ** m1
    return f"{side0}$\\times${side1}"


def main():
    parser = argparse.ArgumentParser(description="Format bounding box stats CSV to LaTeX")
    parser.add_argument('input', nargs='?', default=None,
                        help='Input CSV file (default: bounding_box_stats_results.csv)')
    parser.add_argument('--json-output', default=None, metavar='FILE',
                        help='Also write raw results as JSON to this file')
    args = parser.parse_args()

    if args.input:
        input_file = Path(args.input)
    else:
        input_file = Path(__file__).parent / "bounding_box_stats_results.csv"

    if not input_file.exists():
        print(f"Error: Input file not found: {input_file}", file=sys.stderr)
        sys.exit(1)

    rows = []
    with open(input_file, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)

    # All 4 standard 2D domains
    standard_domains = [
        (9, 9),   # 512×512
        (11, 7),  # 2048×128
        (12, 6),  # 4096×64
        (13, 5),  # 8192×32
    ]

    # Only show these block sizes (matching the paper)
    target_block_sizes = [32, 100, 500, 1024]

    curves = ['Hamilton-CHI', 'LC-CHI-BRGC']

    active_domains = [d for d in standard_domains
                      if any(int(r['m0']) == d[0] and int(r['m1']) == d[1] for r in rows)]

    print("\\begin{tabular}{llrrrrr}")
    print("\\toprule")
    print("Domain & Curve & Block size $B$ & Mean $\\frac{\\text{bbox}}{B}$ & "
          "P95 $\\frac{\\text{bbox}}{B}$ & Max $\\frac{\\text{bbox}}{B}$ & "
          "Max $\\frac{\\text{peri}}{\\sqrt{B}}$ \\\\")
    print("\\midrule")

    json_results = []

    for domain_idx, (m0, m1) in enumerate(active_domains):
        domain_rows = [r for r in rows if int(r['m0']) == m0 and int(r['m1']) == m1]

        # Build table data: {block_size: {curve: row}}
        table_data = {}
        for row in domain_rows:
            bs = int(row['block_size'])
            curve = row['curve']
            if bs not in table_data:
                table_data[bs] = {}
            table_data[bs][curve] = row

        domain_str = domain_label(m0, m1)
        is_first_row = True

        for block_size in target_block_sizes:
            if block_size not in table_data:
                continue

            for curve in curves:
                if curve not in table_data[block_size]:
                    continue

                row = table_data[block_size][curve]

                mean_area = float(row['mean_area_ratio'])
                p95_area = float(row['p95_area_ratio'])
                max_area = float(row['max_area_ratio'])
                max_peri = float(row['max_peri_ratio'])

                curve_display = (curve
                    .replace('Hamilton-CHI', 'Hamilton')
                    .replace('LC-CHI-BRGC', 'LC-BRGC'))

                domain_col = domain_str if is_first_row else ""
                is_first_row = False

                print(f"{domain_col} & {curve_display} & {block_size} & "
                      f"{format_number(mean_area)} & {format_number(p95_area)} & "
                      f"{format_number(max_area)} & {format_number(max_peri)} \\\\")

                json_results.append({
                    "m0": m0, "m1": m1,
                    "block_size": block_size,
                    "curve": curve,
                    "mean_area_ratio": mean_area,
                    "p95_area_ratio": p95_area,
                    "max_area_ratio": max_area,
                    "max_peri_ratio": max_peri,
                })

        if domain_idx < len(active_domains) - 1:
            print("\\addlinespace")

    print("\\bottomrule")
    print("\\end{tabular}")

    if args.json_output:
        output = {
            "metadata": {
                "program": "bounding_box_stats",
                "deterministic": True,
                "random_seed": None,
            },
            "results": json_results,
        }
        with open(args.json_output, 'w') as f:
            json.dump(output, f, indent=2)


if __name__ == "__main__":
    main()
