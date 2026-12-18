"""
Generate the result tables (CSV) and figures (PNG) of the project.

Usage:
    python generate_results.py                      # uses data/example_sequences.fasta
    python generate_results.py data/other_file.csv  # FASTA or CSV (columns: id, sequence)

Outputs:
    results/*.csv  - base statistics, mutation results, motif positions, set analysis
    figures/*.png  - GC content, similarity, mutation map and motif map

The calculations are done by the functions of dna_analysis.py.
The charts are an optional extra and need matplotlib.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")  # draw to files, no window needed
import matplotlib.pyplot as plt
import pandas as pd

import dna_analysis as dna

COLORS = ["#2a6f97", "#e76f51", "#2a9d8f", "#e9c46a"]


def positions_to_text(positions):
    """Convert a list of positions to text such as '7;12' for CSV files."""
    return ";".join(str(position) for position in positions)


def save_tables(sequence_table, mutation_table, loop_table, motif_positions,
                verification, mutation_sets, detected_motifs):
    """Save all result tables as CSV files in the results folder."""
    sequence_table.to_csv("results/base_statistics.csv", index=False,
                          float_format="%.2f")

    for table, file_name in [(mutation_table, "mutation_results_numpy.csv"),
                             (loop_table, "mutation_results_loop.csv")]:
        output = table.copy()
        output["positions"] = output["positions"].apply(positions_to_text)
        output.to_csv("results/" + file_name, index=False, float_format="%.2f")

    rows = []
    for name, found in motif_positions.items():
        for motif, positions in found.items():
            rows.append({"id": name, "motif": motif,
                         "count": len(positions),
                         "positions": positions_to_text(positions)})
    pd.DataFrame(rows).to_csv("results/motif_positions.csv", index=False)

    rows = []
    common, unique = dna.compare_sets(mutation_sets)
    rows.append({"analysis": "mutation positions", "group": "common (all samples)",
                 "items": positions_to_text(sorted(common))})
    for name in unique:
        rows.append({"analysis": "mutation positions", "group": f"unique to {name}",
                     "items": positions_to_text(sorted(unique[name]))})

    common, unique = dna.compare_sets(detected_motifs)
    rows.append({"analysis": "motifs", "group": "common (all samples)",
                 "items": ";".join(sorted(common))})
    for name in unique:
        rows.append({"analysis": "motifs", "group": f"unique to {name}",
                     "items": ";".join(sorted(unique[name]))})

    for motif in dna.DEFAULT_MOTIFS:
        position_sets = {name: set(found[motif])
                         for name, found in motif_positions.items()}
        common, unique = dna.compare_sets(position_sets)
        rows.append({"analysis": f"positions of motif {motif}",
                     "group": "common (all samples)",
                     "items": positions_to_text(sorted(common))})
        for name in unique:
            rows.append({"analysis": f"positions of motif {motif}",
                         "group": f"unique to {name}",
                         "items": positions_to_text(sorted(unique[name]))})
    pd.DataFrame(rows).to_csv("results/set_analysis.csv", index=False)

    pd.DataFrame(
        [{"id": name, "loop_matches_numpy": same}
         for name, same in verification.items()]
    ).to_csv("results/verification.csv", index=False)


def plot_gc_content(sequence_table):
    """Bar chart of the GC percentage of every sequence."""
    fig, ax = plt.subplots(figsize=(7, 4))
    bars = ax.bar(sequence_table["id"], sequence_table["gc_percent"], color=COLORS[0])
    ax.bar_label(bars, fmt="%.1f%%")
    ax.set_ylabel("GC content (%)")
    ax.set_ylim(0, 100)
    ax.set_title("GC content of the sequences")
    fig.tight_layout()
    fig.savefig("figures/gc_content.png", dpi=150)
    plt.close(fig)


def plot_similarity(mutation_table):
    """Bar chart of the similarity (%) of every sample to the reference."""
    fig, ax = plt.subplots(figsize=(7, 4))
    bars = ax.bar(mutation_table["id"], mutation_table["similarity"], color=COLORS[2])
    ax.bar_label(bars, labels=[
        f"{s:.1f}% ({m} mut.)"
        for s, m in zip(mutation_table["similarity"], mutation_table["mutations"])
    ])
    ax.set_ylabel("Similarity to reference (%)")
    ax.set_ylim(0, 110)
    ax.set_title("Similarity to the reference (Hamming distance)")
    fig.tight_layout()
    fig.savefig("figures/similarity.png", dpi=150)
    plt.close(fig)


def plot_mutation_map(mutation_table, length):
    """Map of mutation positions per sample (0-based).
    Positions found in all samples are drawn in a different color."""
    mutation_sets = {row["id"]: set(row["positions"])
                     for _, row in mutation_table.iterrows()}
    common, _ = dna.compare_sets(mutation_sets)

    fig, ax = plt.subplots(figsize=(9, 3.2))
    for y, (name, positions) in enumerate(mutation_sets.items()):
        ax.hlines(y, -0.5, length - 0.5, color="#cccccc")
        for position in positions:
            color = COLORS[1] if position in common else COLORS[0]
            ax.plot(position, y, "o", markersize=11, color=color)
    ax.set_yticks(range(len(mutation_sets)))
    ax.set_yticklabels(list(mutation_sets))
    ax.set_xticks(range(length))
    ax.set_xlim(-0.5, length - 0.5)
    ax.invert_yaxis()  # first sample on top
    ax.set_xlabel("Position (0-based)")
    ax.set_title("Mutation positions (orange = common to all samples)")
    fig.tight_layout()
    fig.savefig("figures/mutation_map.png", dpi=150)
    plt.close(fig)


def plot_motif_map(motif_positions, length):
    """Map of the motif occurrences along each sample sequence."""
    fig, ax = plt.subplots(figsize=(9, 3.6))
    for y, (name, found) in enumerate(motif_positions.items()):
        ax.hlines(y, 0, length, color="#cccccc")
        for color, (motif, positions) in zip(COLORS, found.items()):
            for position in positions:
                ax.barh(y, len(motif), left=position, height=0.5, color=color,
                        label=motif)
    handles, labels = ax.get_legend_handles_labels()
    unique_labels = dict(zip(labels, handles))
    ax.legend(unique_labels.values(), unique_labels.keys(), loc="upper left",
              bbox_to_anchor=(1.01, 1))
    ax.set_yticks(range(len(motif_positions)))
    ax.set_yticklabels(list(motif_positions))
    ax.set_xlim(0, length)
    ax.invert_yaxis()  # first sample on top
    ax.set_xlabel("Position (0-based)")
    ax.set_title("Motif occurrences")
    fig.tight_layout()
    fig.savefig("figures/motif_map.png", dpi=150)
    plt.close(fig)


def main():
    """Run the analysis of dna_analysis.py and save the tables and figures."""
    input_file = sys.argv[1] if len(sys.argv) > 1 else "data/example_sequences.fasta"
    os.makedirs("results", exist_ok=True)
    os.makedirs("figures", exist_ok=True)

    records = dna.load_records(input_file)
    sequence_table = dna.build_sequence_table(records)

    if not records or sequence_table.empty or sequence_table.iloc[0]["id"] != records[0][0]:
        print("Error: the reference sequence (first record) is missing or empty.")
        return

    reference = sequence_table.iloc[0]["sequence"]
    samples = {row["id"]: row["sequence"]
               for _, row in sequence_table.iloc[1:].iterrows()
               if len(row["sequence"]) == len(reference)}
    if not samples:
        print("No sample has the same length as the reference.")
        return

    mutation_table = dna.analyze_mutations(reference, samples)
    loop_table = dna.analyze_loop(reference, samples)
    motif_positions = dna.analyze_motifs(samples, dna.DEFAULT_MOTIFS)
    verification = dna.verify_loop_against_numpy(loop_table, mutation_table)

    mutation_sets = {row["id"]: set(row["positions"])
                     for _, row in mutation_table.iterrows()}
    detected_motifs = {name: {m for m in dna.DEFAULT_MOTIFS if found[m]}
                       for name, found in motif_positions.items()}

    save_tables(sequence_table, mutation_table, loop_table, motif_positions,
                verification, mutation_sets, detected_motifs)
    plot_gc_content(sequence_table)
    plot_similarity(mutation_table)
    plot_mutation_map(mutation_table, len(reference))
    plot_motif_map(motif_positions, len(reference))

    print("Saved CSV files to results/ and figures to figures/.")


if __name__ == "__main__":
    main()
