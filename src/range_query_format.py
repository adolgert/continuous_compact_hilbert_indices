#!/usr/bin/env python3
"""
range_query_format.py

Reads range_query_clustering_results.csv and outputs a LaTeX tabular snippet
for Table 5 (Range-query clustering on rectangular domains).

Supports both 2D (legacy) and 4D (new) CSV formats.

Usage:
    python range_query_format.py [input.csv] [--json-output FILE]

If no input file specified, looks for range_query_clustering_results.csv in the same directory.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

# Random seed used by range_query_clustering.c for sampled statistics.
SAMPLE_SEED = 42


def format_number(val, decimals=2):
    """Format a number with specified decimal places, removing trailing zeros."""
    if abs(val - round(val)) < 0.001:
        return str(int(round(val)))
    formatted = f"{val:.{decimals}f}"
    if '.' in formatted:
        formatted = formatted.rstrip('0').rstrip('.')
    return formatted


def query_window_label_nd(sizes):
    """Create an n-dimensional query window label like '4×4×4×4'."""
    return "$\\times$".join(str(s) for s in sizes)


def get_query_sizes_from_row(row, ndims):
    """Extract query sizes from a row based on dimensionality."""
    if 'q0' in row:
        return tuple(int(row[f'q{i}']) for i in range(ndims))
    else:
        return (int(row['query_w']), int(row['query_h']))


def get_m_from_row(row, ndims):
    """Extract m values from a row based on dimensionality."""
    return tuple(int(row[f'm{i}']) for i in range(ndims))


def detect_ndims(rows):
    """Detect the maximum dimensionality from available m columns."""
    first_row = rows[0]
    ndims = 0
    for i in range(10):
        if f'm{i}' in first_row:
            ndims = i + 1
        else:
            break
    return ndims


def main():
    parser = argparse.ArgumentParser(description="Format range query CSV to LaTeX")
    parser.add_argument('input', nargs='?', default=None,
                        help='Input CSV file (default: range_query_clustering_results.csv)')
    parser.add_argument('--json-output', default=None, metavar='FILE',
                        help='Also write raw results as JSON to this file')
    args = parser.parse_args()

    if args.input:
        input_file = Path(args.input)
    else:
        input_file = Path(__file__).parent / "range_query_clustering_results.csv"

    if not input_file.exists():
        print(f"Error: Input file not found: {input_file}", file=sys.stderr)
        sys.exit(1)

    rows = []
    with open(input_file, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)

    if not rows:
        print("Error: No data in CSV file", file=sys.stderr)
        sys.exit(1)

    max_ndims = detect_ndims(rows)
    print(f"% Detected up to {max_ndims}D data", file=sys.stderr)

    # Select target domain
    if max_ndims >= 4 and 'dims' in rows[0]:
        target_m = (7, 7, 5, 5)
        ndims = 4
        filtered_rows = [r for r in rows
                         if int(r.get('dims', 4)) == 4 and get_m_from_row(r, 4) == target_m]
    elif max_ndims >= 3:
        ndims = 3
        domains_3d = [get_m_from_row(r, 3) for r in rows if int(r.get('dims', 3)) == 3]
        if domains_3d:
            target_m = domains_3d[0]
            filtered_rows = [r for r in rows
                             if int(r.get('dims', 3)) == 3 and get_m_from_row(r, 3) == target_m]
        else:
            filtered_rows = []
    else:
        target_m = (12, 6)
        ndims = 2
        filtered_rows = [r for r in rows
                         if int(r['m0']) == 12 and int(r['m1']) == 6]

    if not filtered_rows:
        print(f"Error: No data found for target domain", file=sys.stderr)
        sys.exit(1)

    # Preserve query size order from CSV
    query_sizes = []
    seen_sizes = set()
    for row in filtered_rows:
        key = get_query_sizes_from_row(row, ndims)
        if key not in seen_sizes:
            seen_sizes.add(key)
            query_sizes.append(key)

    # Build table data: {query_size_tuple: {curve: row}}
    table_data = {}
    for row in filtered_rows:
        qsize = get_query_sizes_from_row(row, ndims)
        curve = row['curve']
        if qsize not in table_data:
            table_data[qsize] = {}
        table_data[qsize][curve] = row

    print("\\begin{tabular}{lrrrr}")
    print("\\toprule")
    print("Curve & Query window & Mean clusters & P95 clusters & Max clusters \\\\")
    print("\\midrule")

    curves = ['Hamilton-CHI', 'LC-CHI-BRGC', 'LC-CHI-Balanced', 'LC-CHI-Random']

    json_results = []

    for qsize in query_sizes:
        if qsize not in table_data:
            continue

        query_label = query_window_label_nd(qsize)

        for curve in curves:
            if curve not in table_data[qsize]:
                continue

            row = table_data[qsize][curve]

            mean_clusters = float(row['mean_clusters'])
            p95_clusters = float(row['p95_clusters'])
            max_clusters = int(row['max_clusters'])

            curve_display = (curve
                .replace('Hamilton-CHI', 'Hamilton')
                .replace('LC-CHI-BRGC', 'LC-BRGC')
                .replace('LC-CHI-Balanced', 'LC-Balanced')
                .replace('LC-CHI-Random', 'LC-Random'))

            print(f"{curve_display} & {query_label} & "
                  f"{format_number(mean_clusters)} & {format_number(p95_clusters)} & "
                  f"{max_clusters} \\\\")

            json_results.append({
                "dims": ndims,
                "m": list(target_m),
                "query_sizes": list(qsize),
                "curve": curve,
                "mean_clusters": mean_clusters,
                "p95_clusters": p95_clusters,
                "max_clusters": max_clusters,
            })

        if qsize != query_sizes[-1]:
            print("\\addlinespace")

    print("\\bottomrule")
    print("\\end{tabular}")

    if args.json_output:
        output = {
            "metadata": {
                "program": "range_query_clustering",
                "deterministic": False,
                "random_seed": SAMPLE_SEED,
                "random_algorithm": "xorshift64",
                "tolerance": 0.02,
            },
            "results": json_results,
        }
        with open(args.json_output, 'w') as f:
            json.dump(output, f, indent=2)


if __name__ == "__main__":
    main()
