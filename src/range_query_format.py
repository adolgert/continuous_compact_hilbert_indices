#!/usr/bin/env python3
"""
range_query_format.py

Reads range_query_clustering_results.csv and outputs a LaTeX tabular snippet
for Table 5 (Range-query clustering on rectangular domains).

Supports both 2D (legacy) and 4D (new) CSV formats.

Usage:
    python range_query_format.py [input.csv] > table5.tex

If no input file specified, looks for range_query_clustering_results.csv in the same directory.
"""

import csv
import sys
from pathlib import Path


def format_number(val, decimals=2):
    """Format a number with specified decimal places, removing trailing zeros."""
    if abs(val - round(val)) < 0.001:
        return str(int(round(val)))
    formatted = f"{val:.{decimals}f}"
    # Remove trailing zeros after decimal point
    if '.' in formatted:
        formatted = formatted.rstrip('0').rstrip('.')
    return formatted


def query_window_label_2d(w, h):
    """Create a 2D query window label like '4×4' or '64×4'."""
    return f"{w}$\\times${h}"


def query_window_label_nd(sizes):
    """Create an n-dimensional query window label like '4×4×4×4'."""
    return "$\\times$".join(str(s) for s in sizes)


def get_query_sizes_from_row(row, ndims):
    """Extract query sizes from a row based on dimensionality."""
    if 'q0' in row:
        # New 4D format
        sizes = []
        for i in range(ndims):
            sizes.append(int(row[f'q{i}']))
        return tuple(sizes)
    else:
        # Legacy 2D format
        return (int(row['query_w']), int(row['query_h']))


def get_m_from_row(row, ndims):
    """Extract m values from a row based on dimensionality."""
    m_values = []
    for i in range(ndims):
        m_values.append(int(row[f'm{i}']))
    return tuple(m_values)


def detect_ndims(rows):
    """Detect the maximum dimensionality from available m columns."""
    first_row = rows[0]
    ndims = 0
    for i in range(10):  # Check up to 10 dimensions
        if f'm{i}' in first_row:
            ndims = i + 1
        else:
            break
    return ndims


def get_available_domains(rows, ndims):
    """Get all available domain configurations from the data."""
    available = set()
    for r in rows:
        if 'dims' in r:
            d = int(r['dims'])
        else:
            d = ndims
        m = get_m_from_row(r, d)
        available.add((d, m))
    return sorted(available)


def main():
    # Determine input file
    if len(sys.argv) > 1:
        input_file = Path(sys.argv[1])
    else:
        input_file = Path(__file__).parent / "range_query_clustering_results.csv"

    if not input_file.exists():
        print(f"Error: Input file not found: {input_file}", file=sys.stderr)
        sys.exit(1)

    # Read CSV data
    rows = []
    with open(input_file, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)

    if not rows:
        print("Error: No data in CSV file", file=sys.stderr)
        sys.exit(1)

    # Detect dimensionality from available columns
    max_ndims = detect_ndims(rows)
    print(f"% Detected up to {max_ndims}D data (m0..m{max_ndims-1} columns)", file=sys.stderr)

    # Show available domains
    available_domains = get_available_domains(rows, max_ndims)
    print("% Available domains:", file=sys.stderr)
    for d, m in available_domains:
        print(f"%   {d}D: m={m}", file=sys.stderr)

    # Select target domain based on dimensionality
    # Prefer highest dimensionality with largest domain
    if max_ndims >= 4 and 'dims' in rows[0]:
        # 4D format: filter for the primary domain (7,7,5,5) = 128×128×32×32
        target_m = (7, 7, 5, 5)
        ndims = 4
        filtered_rows = [r for r in rows
                         if int(r.get('dims', 4)) == 4 and get_m_from_row(r, 4) == target_m]
        domain_desc = f"4D domain m={target_m}"
    elif max_ndims >= 3:
        # 3D format: find the largest 3D domain
        ndims = 3
        domains_3d = [(get_m_from_row(r, 3), r) for r in rows
                      if int(r.get('dims', 3)) == 3]
        if domains_3d:
            # Use the first 3D domain found
            target_m = domains_3d[0][0]
            filtered_rows = [r for r in rows
                             if int(r.get('dims', 3)) == 3 and get_m_from_row(r, 3) == target_m]
            domain_desc = f"3D domain m={target_m}"
        else:
            filtered_rows = []
            domain_desc = "3D domain"
    else:
        # Legacy 2D format: filter for domain D2 (m0=12, m1=6 = 4096×64)
        target_m = (12, 6)
        ndims = 2
        filtered_rows = [r for r in rows
                         if int(r['m0']) == 12 and int(r['m1']) == 6]
        domain_desc = f"2D domain m={target_m}"

    if not filtered_rows:
        print(f"Error: No data found for {domain_desc}", file=sys.stderr)
        sys.exit(1)

    print(f"% Table for {domain_desc}", file=sys.stderr)

    # Get unique query window sizes, preserving order from CSV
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

    # Output LaTeX table
    print("\\begin{tabular}{lrrrrl}")
    print("\\toprule")
    print("Curve & Query window & Mean clusters & P95 clusters & Max clusters & Method \\\\")
    print("\\midrule")

    curves = ['Hamilton-CHI', 'LC-CHI-BRGC', 'LC-CHI-Balanced', 'LC-CHI-Random']

    for qsize in query_sizes:
        if qsize not in table_data:
            continue

        if ndims == 2:
            query_label = query_window_label_2d(qsize[0], qsize[1])
        else:
            query_label = query_window_label_nd(qsize)

        for curve in curves:
            if curve not in table_data[qsize]:
                continue

            row = table_data[qsize][curve]

            mean_clusters = float(row['mean_clusters'])
            p95_clusters = float(row['p95_clusters'])
            max_clusters = int(row['max_clusters'])
            method = row['method']
            num_queries = int(row['num_queries'])

            # Shorten curve name for display
            curve_display = (curve
                .replace('Hamilton-CHI', 'Hamilton')
                .replace('LC-CHI-BRGC', 'LC-BRGC')
                .replace('LC-CHI-Balanced', 'LC-Balanced')
                .replace('LC-CHI-Random', 'LC-Random'))

            # Format method column
            if method == 'exhaustive':
                method_display = f"exhaustive ({num_queries:,})"
            else:
                method_display = method

            print(f"{curve_display} & {query_label} & "
                  f"{format_number(mean_clusters)} & {format_number(p95_clusters)} & "
                  f"{max_clusters} & {method_display} \\\\")

        # Add spacing between query size groups (except after last)
        if qsize != query_sizes[-1]:
            print("\\addlinespace")

    print("\\bottomrule")
    print("\\end{tabular}")


if __name__ == "__main__":
    main()
