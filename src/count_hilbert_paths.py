#!/usr/bin/env python3
"""
count_hilbert_paths.py

Plot the number of valid Hilbert curve paths for different Gray codes.

Reads count_paths.csv and plots log2(log2(path_count)) vs dimension for k >= 3,
with different colors for each Gray code family.
"""

import argparse
import sys
from decimal import Decimal
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Double the default font sizes for better readability
plt.rcParams.update({
    'axes.titlesize': 24,
    'axes.labelsize': 20,
    'xtick.labelsize': 18,
    'ytick.labelsize': 18,
    'legend.fontsize': 14,
})

CSV_FILE = "count_paths.csv"

# Map family names to display labels
FAMILY_LABELS = {
    'brgc': 'BRGC',
    'theoremd': 'Theorem-D',
    'balanced': 'Balanced',
    'corollaryb': 'Corollary-B',
    'random': 'Random',
}

# Colors for each family
FAMILY_COLORS = {
    'brgc': 'C0',
    'theoremd': 'C1',
    'balanced': 'C2',
    'corollaryb': 'C3',
    'random': 'C4',
}

# Markers for each family
FAMILY_MARKERS = {
    'brgc': 'o',        # circle
    'theoremd': '+',    # plus
    'balanced': 's',    # square
    'corollaryb': '^',  # triangle up
    'random': 'x',      # x
}


def load_data(csv_file):
    """Load the path counts CSV file."""
    df = pd.read_csv(csv_file, dtype={'path_count': str})

    # Convert path_count from string to Decimal for arbitrary precision
    df['path_count_decimal'] = df['path_count'].apply(Decimal)

    # Compute log2(log2(path_count)) using high-precision arithmetic
    # We need to handle very large numbers, so use Decimal's ln()
    ln2 = float(Decimal(2).ln())  # ln(2) for base conversion
    def log_log(x):
        if x <= 1:
            return float('nan')
        # Use Python's Decimal for precision, then convert to float for plotting
        ln_x = float(x.ln())
        if ln_x <= 0:
            return float('nan')
        log2_x = ln_x / ln2
        if log2_x <= 0:
            return float('nan')
        return np.log2(log2_x)

    df['log_log_count'] = df['path_count_decimal'].apply(log_log)

    return df


def save_plot(fig, basename):
    """Save figure to both PDF and PNG formats."""
    fig.savefig(f"{basename}.pdf", bbox_inches='tight')
    fig.savefig(f"{basename}.png", bbox_inches='tight', dpi=150)
    print(f"Saved {basename}.pdf and {basename}.png")


def plot_path_counts(df, output_basename):
    """Plot ln(ln(path_count)) vs dimension for all Gray code families."""
    # Filter for k >= 3
    df_filtered = df[df['k'] >= 3].copy()

    fig, ax = plt.subplots(figsize=(10, 7))

    # Plot each family as scatter points (no lines)
    for family in FAMILY_LABELS.keys():
        df_family = df_filtered[df_filtered['family'] == family]
        if df_family.empty:
            continue

        label = FAMILY_LABELS[family]
        color = FAMILY_COLORS[family]
        marker = FAMILY_MARKERS[family]

        # Plot all individual points with transparency
        ax.scatter(df_family['k'], df_family['log_log_count'],
                   s=100, alpha=0.6, color=color, label=label,
                   marker=marker, linewidths=2)

    ax.set_xlabel('Dimension')
    ax.set_ylabel(r'Path Count [$\log_2$-$\log_2$]')
    ax.set_title('Number of Paths for Different Gray Codes')

    # Set x-axis to show integer ticks up to max dimension in data
    max_k = int(df_filtered['k'].max()) if not df_filtered.empty else 8
    ax.set_xticks(range(3, max_k + 1))

    ax.grid(True, alpha=0.3)
    ax.legend(loc='upper left', fontsize=18)

    save_plot(fig, output_basename)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description='Plot Hilbert path counts for different Gray codes.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python count_hilbert_paths.py
  python count_hilbert_paths.py --input count_paths.csv --output ../paper/figures/path_counts
"""
    )

    parser.add_argument('--input', '-i', default=CSV_FILE,
                        help=f'Input CSV file (default: {CSV_FILE})')
    parser.add_argument('--output', '-o', default='../paper/figures/path_counts',
                        help='Output file basename (default: ../paper/figures/path_counts)')

    args = parser.parse_args()

    # Load data
    print(f"Loading data from {args.input}...")
    try:
        df = load_data(args.input)
    except FileNotFoundError:
        print(f"Error: File not found: {args.input}", file=sys.stderr)
        sys.exit(1)

    print(f"Loaded {len(df)} rows")

    # Filter and report
    df_filtered = df[df['k'] >= 3]
    print(f"Plotting {len(df_filtered)} rows with k >= 3")

    # Generate plot
    plot_path_counts(df, args.output)

    print("Done!")


if __name__ == '__main__':
    main()
