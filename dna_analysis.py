"""
Group 13 - DNA Sequence Analysis and Mutation/Similarity Calculator

Pipeline:
    1. Data input, validation and base statistics (Biopython, pandas, dict)
    2. Mutation and similarity calculation (NumPy)
    3. Motif searching and set analysis (string searching, sets)
    4. Loop-based distance and similarity scoring (loops, verified against NumPy)

Usage:
    python dna_analysis.py                 # runs the built-in example
    python dna_analysis.py data.fasta      # FASTA input
    python dna_analysis.py data.csv        # CSV input with columns: id, sequence

The first record of the input is always used as the reference sequence.
All positions use Python indexing (starting at 0).
"""

import sys
from io import StringIO

import numpy as np
import pandas as pd
from Bio import SeqIO

VALID_BASES = "ATGC"
DEFAULT_MOTIFS = ["GAATTC", "CCGG", "GCATTC"]

# Artificial example sequences for testing, not experimental data.
EXAMPLE_FASTA = """>Reference
GAATTCAACCGGTTGAATTC
>Sample_1
gaattcatccggctgaattc
>Sample_2
GAATTCATCA
GGTTGAATTC
>Sample_3
GAATTCATCCGGTTGCATTC
"""


# ---------------------------------------------------------------------------
# Part 1: Data input, validation and base statistics
# ---------------------------------------------------------------------------

def clean_sequence(sequence):
    """Convert a sequence to uppercase and keep only the valid bases A, T, G, C."""
    return "".join(base for base in str(sequence).upper() if base in VALID_BASES)


def validate_sequence(sequence):
    """Return True if the sequence is not empty and contains only A, T, G, C."""
    return len(sequence) > 0 and set(sequence) <= set(VALID_BASES)


def count_bases(sequence):
    """
    Count A, T, G and C in a cleaned sequence using a dictionary and
    calculate the GC percentage: (G + C) / length * 100.
    """
    counts = {"A": 0, "T": 0, "G": 0, "C": 0}

    for base in sequence:
        counts[base] += 1

    gc_count = counts["G"] + counts["C"]
    counts["gc_percent"] = gc_count / len(sequence) * 100

    return counts


def load_fasta(source):
    """Read a FASTA file (path or file-like object) with Bio.SeqIO.

    Returns a list of (id, sequence) tuples.
    """
    return [(record.id, str(record.seq)) for record in SeqIO.parse(source, "fasta")]


def load_csv(file_name):
    """Read a CSV file that has the columns 'id' and 'sequence'.

    Returns a list of (id, sequence) tuples.
    """
    data = pd.read_csv(file_name)

    missing_columns = {"id", "sequence"} - set(data.columns)
    if missing_columns:
        raise ValueError(
            f"CSV file must contain the columns 'id' and 'sequence'. "
            f"Missing: {sorted(missing_columns)}"
        )

    return list(zip(data["id"], data["sequence"]))


def load_records(file_name):
    """Load records from a CSV file (by extension) or from a FASTA file."""
    if file_name.lower().endswith(".csv"):
        return load_csv(file_name)
    return load_fasta(file_name)


def build_sequence_table(records):
    """
    Clean and validate all records and store them in a pandas DataFrame
    with the columns: id, sequence, A, T, G, C, gc_percent.

    Invalid characters are removed (a warning is printed) and sequences that
    are empty after cleaning are skipped.
    """
    rows = []

    for sequence_id, raw_sequence in records:
        if pd.isna(raw_sequence):
            raw_sequence = ""

        raw_length = len("".join(str(raw_sequence).split()))
        sequence = clean_sequence(raw_sequence)

        if raw_length != len(sequence):
            print(
                f"Warning: {raw_length - len(sequence)} invalid character(s) "
                f"removed from {sequence_id}."
            )

        if not validate_sequence(sequence):
            print(f"Warning: {sequence_id} is empty after cleaning and was skipped.")
            continue

        row = {"id": sequence_id, "sequence": sequence}
        row.update(count_bases(sequence))
        rows.append(row)

    columns = ["id", "sequence", "A", "T", "G", "C", "gc_percent"]
    return pd.DataFrame(rows, columns=columns)


# ---------------------------------------------------------------------------
# Part 2: Mutation and similarity calculation (NumPy)
# ---------------------------------------------------------------------------

def calculate_mutations(reference, sample):
    """
    Compare a reference and a sample sequence of equal length with NumPy.

    Hamming distance d = number of positions where the sequences differ.
    Similarity (%) = (n - d) / n * 100, where n is the sequence length.

    Returns a dictionary with the sequence length, the Hamming distance,
    the similarity percentage and the mutation positions (0-based).
    """
    if len(reference) == 0 or len(sample) == 0:
        raise ValueError("Sequences cannot be empty.")

    if len(reference) != len(sample):
        raise ValueError("Sequences must have equal length for Hamming distance.")

    reference_array = np.array(list(reference.upper()))
    sample_array = np.array(list(sample.upper()))

    # Boolean mask: True at every position where the bases differ
    mismatch_mask = reference_array != sample_array

    hamming_distance = int(np.sum(mismatch_mask))
    sequence_length = len(reference)
    similarity = (sequence_length - hamming_distance) / sequence_length * 100
    mutation_positions = np.where(mismatch_mask)[0].tolist()

    return {
        "length": sequence_length,
        "hamming_distance": hamming_distance,
        "similarity": similarity,
        "mutation_positions": mutation_positions,
    }


def analyze_mutations(reference, samples):
    """
    Compare every sample with the reference using NumPy.

    samples: dictionary of {sample_id: sequence}
    Returns a DataFrame with the columns: id, mutations, similarity, positions.
    """
    rows = []

    for name, sequence in samples.items():
        result = calculate_mutations(reference, sequence)
        rows.append(
            {
                "id": name,
                "mutations": result["hamming_distance"],
                "similarity": result["similarity"],
                "positions": result["mutation_positions"],
            }
        )

    return pd.DataFrame(rows, columns=["id", "mutations", "similarity", "positions"])


# ---------------------------------------------------------------------------
# Part 3: Motif searching and set analysis
# ---------------------------------------------------------------------------

def find_motif(sequence, motif):
    """Return the starting indices (0-based) of all occurrences of a motif,
    including overlapping occurrences."""
    if not motif:
        raise ValueError("Motif cannot be empty.")

    positions = []
    start = sequence.find(motif)

    while start != -1:
        positions.append(start)
        start = sequence.find(motif, start + 1)

    return positions


def compare_sets(sample_sets):
    """
    Compare sets of items (mutation positions, motifs, ...) between samples.

    sample_sets: dictionary of {sample_id: set}
    Returns (common, unique): the items shared by all samples, and a
    dictionary with the items found only in each single sample.
    """
    if not sample_sets:
        raise ValueError("At least one sample is required.")

    common = list(sample_sets.values())[0].copy()
    for items in sample_sets.values():
        common = common & items

    unique = {}
    for name in sample_sets:
        others = set()
        for other_name in sample_sets:
            if other_name != name:
                others = others | sample_sets[other_name]
        unique[name] = sample_sets[name] - others

    return common, unique


def analyze_motifs(samples, motifs):
    """
    Search every motif in every sample.

    Returns a nested dictionary: {sample_id: {motif: [start positions]}}
    """
    motif_positions = {}

    for name, sequence in samples.items():
        motif_positions[name] = {}
        for motif in motifs:
            motif_positions[name][motif] = find_motif(sequence, motif)

    return motif_positions


# ---------------------------------------------------------------------------
# Part 4: Loop-based distance and similarity scoring
# ---------------------------------------------------------------------------

def hamming_loop(reference, sample):
    """Count the mismatching positions between two sequences with a loop."""
    reference = reference.upper()
    sample = sample.upper()

    if len(reference) == 0 or len(sample) == 0:
        raise ValueError("Sequences cannot be empty.")

    if len(reference) != len(sample):
        raise ValueError("Sequences must have equal length for Hamming distance.")

    mutation_count = 0
    for i in range(len(reference)):
        if reference[i] != sample[i]:
            mutation_count += 1

    return mutation_count


def similarity_loop(reference, sample):
    """Calculate the similarity (%) from the loop-based Hamming distance."""
    mutation_count = hamming_loop(reference, sample)
    sequence_length = len(reference)

    return (sequence_length - mutation_count) / sequence_length * 100


def mutation_positions_loop(reference, sample):
    """Return the mutation positions (0-based) with a loop."""
    reference = reference.upper()
    sample = sample.upper()

    if len(reference) == 0 or len(sample) == 0:
        raise ValueError("Sequences cannot be empty.")

    if len(reference) != len(sample):
        raise ValueError("Sequences must have equal length for Hamming distance.")

    positions = []
    for i in range(len(reference)):
        if reference[i] != sample[i]:
            positions.append(i)

    return positions


def analyze_loop(reference, samples):
    """
    Compare every sample with the reference using loops only.

    Returns a DataFrame with the columns: id, mutations, similarity, positions.
    """
    rows = []

    for name, sequence in samples.items():
        rows.append(
            {
                "id": name,
                "mutations": hamming_loop(reference, sequence),
                "similarity": similarity_loop(reference, sequence),
                "positions": mutation_positions_loop(reference, sequence),
            }
        )

    return pd.DataFrame(rows, columns=["id", "mutations", "similarity", "positions"])


def verify_loop_against_numpy(loop_table, numpy_table):
    """
    Check that the loop-based and the NumPy-based results are identical
    (same mutation count, similarity and mutation positions).

    Returns a dictionary of {sample_id: True/False}.
    """
    verification = {}

    for i in range(len(loop_table)):
        loop_row = loop_table.iloc[i]
        numpy_row = numpy_table.iloc[i]

        verification[loop_row["id"]] = bool(
            loop_row["mutations"] == numpy_row["mutations"]
            and np.isclose(loop_row["similarity"], numpy_row["similarity"])
            and loop_row["positions"] == numpy_row["positions"]
        )

    return verification


# ---------------------------------------------------------------------------
# Output and main program
# ---------------------------------------------------------------------------

def print_section(title):
    """Print a section title surrounded by separator lines."""
    print("\n" + "=" * 60)
    print(title)
    print("=" * 60)


def print_set_analysis(mutation_table, motif_positions, motifs):
    """Print motif positions and the common/unique mutation positions,
    motifs and motif positions between the samples."""
    mutation_sets = {}
    for i in range(len(mutation_table)):
        row = mutation_table.iloc[i]
        mutation_sets[row["id"]] = set(row["positions"])

    detected_motifs = {}
    for name, found in motif_positions.items():
        detected_motifs[name] = {motif for motif in motifs if found[motif]}

    print("MOTIF POSITIONS (0-based)")
    for name, found in motif_positions.items():
        print("\n" + name)
        for motif in motifs:
            print(motif, ":", found[motif])

    common, unique = compare_sets(mutation_sets)
    print("\nCOMMON MUTATION POSITIONS:", sorted(common))
    for name in unique:
        print(name, "unique mutation positions:", sorted(unique[name]))

    common, unique = compare_sets(detected_motifs)
    print("\nSHARED MOTIFS:", sorted(common))
    for name in unique:
        print(name, "unique motifs:", sorted(unique[name]))

    print("\nSHARED AND UNIQUE POSITIONS FOR EACH MOTIF")
    for motif in motifs:
        position_sets = {
            name: set(found[motif]) for name, found in motif_positions.items()
        }
        common, unique = compare_sets(position_sets)
        print("\nMotif:", motif)
        print("Common positions:", sorted(common))
        for name in unique:
            print(name, "unique positions:", sorted(unique[name]))


def main():
    """Run the whole pipeline on a FASTA/CSV file or on the built-in example."""
    try:
        if len(sys.argv) > 1:
            records = load_records(sys.argv[1])
        else:
            records = load_fasta(StringIO(EXAMPLE_FASTA))
    except (OSError, ValueError) as error:
        print(f"Error: {error}")
        return

    print_section("1. DATA INPUT, VALIDATION AND BASE STATISTICS")
    sequence_table = build_sequence_table(records)

    # The first record is the reference; stop if it was removed during cleaning
    if not records or sequence_table.empty or sequence_table.iloc[0]["id"] != records[0][0]:
        print("Error: the reference sequence (first record) is missing or empty.")
        return

    if len(sequence_table) < 2:
        print("At least one reference and one sample sequence are required.")
        return

    print(sequence_table.to_string(index=False, float_format="{:.2f}".format))

    reference_id = sequence_table.iloc[0]["id"]
    reference = sequence_table.iloc[0]["sequence"]
    samples = {}

    for i in range(1, len(sequence_table)):
        row = sequence_table.iloc[i]
        if len(row["sequence"]) != len(reference):
            print(f"Warning: {row['id']} has a different length and was skipped.")
            continue
        samples[row["id"]] = row["sequence"]

    if not samples:
        print("No sample has the same length as the reference.")
        return

    print(f"\nReference: {reference_id}")

    print_section("2. MUTATION AND SIMILARITY CALCULATION (NumPy)")
    mutation_table = analyze_mutations(reference, samples)
    print(mutation_table.to_string(index=False, float_format="{:.2f}".format))

    print_section("3. MOTIF SEARCHING AND SET ANALYSIS")
    motif_positions = analyze_motifs(samples, DEFAULT_MOTIFS)
    print_set_analysis(mutation_table, motif_positions, DEFAULT_MOTIFS)

    print_section("4. LOOP-BASED DISTANCE AND SIMILARITY SCORING")
    loop_table = analyze_loop(reference, samples)
    print(loop_table.to_string(index=False, float_format="{:.2f}".format))

    verification = verify_loop_against_numpy(loop_table, mutation_table)
    print("\nVERIFICATION (loop results vs NumPy results)")
    for name, is_same in verification.items():
        print(f"{name}: {'MATCH' if is_same else 'MISMATCH'}")


if __name__ == "__main__":
    main()
