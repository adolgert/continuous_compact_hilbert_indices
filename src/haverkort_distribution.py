#!/usr/bin/env python3
"""
Generate jittered strip plot of WL_inf values by Gray code.

Reads haverkort_distribution_larger.csv and creates a scatter plot with
horizontal strips for each Gray code, with jittered points to show
overlapping values.
"""

import argparse
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Name mappings for display
NAME_MAP = {
    'brgc': 'BRGC',
    'random': 'Random',
    'balanced': 'Balanced',
    'theoremd': 'Theorem-D',
    'corollaryb': 'Corollary-B',
}


def main():
    parser = argparse.ArgumentParser(
        description='Generate WL_inf strip plot by Gray code'
    )
    parser.add_argument(
        '--input', '-i',
        default='haverkort_distribution_larger.csv',
        help='Input CSV file'
    )
    parser.add_argument(
        '--output', '-o',
        default='haverkort_distribution',
        help='Output file basename (without extension)'
    )
    args = parser.parse_args()

    # Read data
    df = pd.read_csv(args.input)

    # Create a unique identifier for each Gray code (gray_name, gray_index)
    df['gray_code'] = df['gray_name'] + '_' + df['gray_index'].astype(str)

    # Get unique Gray codes in order they appear
    gray_codes = df['gray_code'].unique()

    # Create y-position mapping (0 to n-1)
    y_positions = {gc: i for i, gc in enumerate(gray_codes)}

    # Create display labels (using only gray_name with mapping)
    display_labels = []
    for gc in gray_codes:
        name = gc.rsplit('_', 1)[0]
        display_labels.append(NAME_MAP.get(name, name))

    # Set up the figure (narrower height to reduce y-axis spacing)
    fig, ax = plt.subplots(figsize=(8, 4))

    # Jitter amount for y-axis
    jitter_y = 0.15

    # Plot each Gray code as a strip
    for gc in gray_codes:
        subset = df[df['gray_code'] == gc]
        y_base = y_positions[gc]

        # Add random jitter to y positions
        np.random.seed(42 + y_base)  # Reproducible jitter
        y_jittered = y_base + np.random.uniform(-jitter_y, jitter_y, len(subset))

        ax.scatter(
            subset['wl_inf'],
            y_jittered,
            alpha=0.7,
            s=40,
            edgecolors='black',
            linewidths=0.5,
        )

    # Configure axes
    ax.set_title('Chebyshev Locality for Multiple Gray Codes and Curves', fontsize=16)
    ax.set_xlabel(r'$WL_{\infty}$', fontsize=14)
    ax.set_yticks(range(len(gray_codes)))
    ax.set_yticklabels(display_labels, fontsize=12)
    ax.tick_params(axis='x', labelsize=12)

    # Add horizontal grid lines to separate strips
    for i in range(len(gray_codes) - 1):
        ax.axhline(y=i + 0.5, color='lightgray', linestyle='-', linewidth=0.5)

    # Set y-axis limits with padding
    ax.set_ylim(-0.5, len(gray_codes) - 0.5)

    # Add light vertical grid
    ax.xaxis.grid(True, linestyle='--', alpha=0.5)

    plt.tight_layout()

    # Save outputs
    plt.savefig(f'{args.output}.pdf', bbox_inches='tight')
    plt.savefig(f'{args.output}.png', bbox_inches='tight', dpi=150)
    print(f"Saved {args.output}.pdf and {args.output}.png")


if __name__ == '__main__':
    main()
