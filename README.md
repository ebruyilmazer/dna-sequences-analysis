# DNA Sequence Analysis and Mutation/Similarity Calculator

**Group 13:** Tuba Yılmaz, Nehir Yılmaz, Ebru Yılmazer, Hatice Melis Zehiroğlu

A modular Python pipeline that reads raw nucleotide sequences, removes invalid characters, computes base statistics (base counts and GC content), measures mutations and similarity against a reference sequence with the Hamming distance, searches target motifs (e.g. restriction enzyme recognition sites), and compares mutation positions and motifs between samples.

## Project Structure

| File / folder | Content |
|---|---|
| `dna_analysis.py` | The whole pipeline (Parts 1-4) |
| `generate_results.py` | Saves the result tables (CSV) and figures (PNG); the charts are an optional extra (matplotlib) |
| `data/example_sequences.fasta` | Example input (FASTA) |
| `data/example_sequences.csv` | The same example input as CSV (columns `id`, `sequence`) |
| `results/` | CSV result tables produced by the code |
| `figures/` | Workflow diagram and figures produced by the code |
| `requirements.txt` | Required Python packages |

```
dna-sequence-analysis/        (repository root)
├── dna_analysis.py
├── generate_results.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   ├── example_sequences.fasta
│   └── example_sequences.csv
├── results/
│   ├── base_statistics.csv
│   ├── mutation_results_numpy.csv
│   ├── mutation_results_loop.csv
│   ├── motif_positions.csv
│   ├── set_analysis.csv
│   └── verification.csv
└── figures/
    ├── workflow.png
    ├── gc_content.png
    ├── similarity.png
    ├── mutation_map.png
    └── motif_map.png
```

## Data

The sequences in `data/` are **artificial example sequences created by the group for testing and demonstration; they are not experimental data and do not come from a database or a paper.** The first record is the reference (20 bp), followed by three samples (`Sample_1`, `Sample_2`, `Sample_3`) with a few substitutions. The sequences contain the motif `GAATTC` (the EcoRI recognition site, see REBASE; Roberts et al., 2015) and `CCGG`; `GCATTC` is a variant of `GAATTC` created to show a sample-specific motif.

Input formats: FASTA, or CSV with the columns `id` and `sequence`. **The first record is always the reference.**

## Installation

```bash
pip install -r requirements.txt
```

## Usage

```bash
python dna_analysis.py                          # built-in example, prints all results
python dna_analysis.py data/example_sequences.fasta
python dna_analysis.py data/example_sequences.csv
python generate_results.py                      # saves results/*.csv and figures/*.png
```

## Methods and Formulas

**Workflow.** The input is cleaned and validated (Part 1), each sample is compared with the reference (Part 2), motifs and mutation positions are analysed with sets (Part 3), and the results are verified with a loop-based calculation (Part 4).

<p align="center"><img src="figures/workflow.png" alt="Workflow of the pipeline" width="380"></p>

**Part 1: Input, validation and base statistics (Biopython, pandas, dict).** Sequences are read with `Bio.SeqIO` (FASTA; Cock et al., 2009) or `pandas.read_csv` (CSV). Every character other than A, T, G and C is removed (a warning is printed), sequences that are empty after cleaning are skipped, and the bases are counted with a Python dictionary. All sequences and statistics are stored in a `pandas.DataFrame` (McKinney, 2010).

GC content (%) = (G + C) / (A + T + G + C) × 100

**Part 2: Mutation and similarity calculation (NumPy).** The Hamming distance (Hamming, 1950) between a reference and a sample of equal length *n* is the number of positions where the two sequences differ. Each mismatch is one point mutation (a base substitution).

d = number of positions *i* where reference[i] ≠ sample[i]

Similarity (%) = (n − d) / n × 100

Both sequences are converted to NumPy arrays (Harris et al., 2020). The comparison `reference != sample` gives a boolean mask; `np.sum` gives d and `np.where` gives the mutation positions. Sequences of different lengths are rejected, because the Hamming distance is undefined for them.

**Part 3: Motif searching and set analysis.** The start positions of every motif are found with `str.find` (overlapping occurrences included). Python sets are used to find the mutation positions, the motifs and the motif positions that are common to all samples or unique to one sample:

common = S₁ ∩ S₂ ∩ … ∩ Sₖ  unique(Sᵢ) = Sᵢ − (union of all other sets)

**Part 4: Loop-based scoring.** The same distance, similarity and mutation positions are calculated with explicit `for` loops and compared with the NumPy results of Part 2 (`VERIFICATION` in the output, `results/verification.csv`).

**All positions use Python indexing (starting at 0).**

## Results (example data)

Reference: `GAATTCAACCGGTTGAATTC` (20 bp). Full tables are in `results/`.

| Sample | Mutations (d) | Similarity | Mutation positions (0-based) |
|---|---|---|---|
| Sample_1 | 2 | 90.0% | 7, 12 |
| Sample_2 | 2 | 90.0% | 7, 9 |
| Sample_3 | 2 | 90.0% | 7, 15 |

- Position 7 is mutated in all samples; positions 12, 9 and 15 are unique to Sample_1, Sample_2 and Sample_3.
- `GAATTC` is found in all samples (shared motif); `GCATTC` is found only in Sample_3. `CCGG` is found in Sample_1 and Sample_3 only.
- The loop-based results match the NumPy results for every sample.

| Result file | Content |
|---|---|
| `results/base_statistics.csv` | Cleaned sequences, A/T/G/C counts, GC % |
| `results/mutation_results_numpy.csv` | Mutations, similarity and positions (NumPy) |
| `results/mutation_results_loop.csv` | The same results calculated with loops |
| `results/motif_positions.csv` | Start positions of each motif in each sample |
| `results/set_analysis.csv` | Common and unique mutation positions, motifs and motif positions |
| `results/verification.csv` | Loop results vs NumPy results |

### Figures

| | |
|---|---|
| ![GC content](figures/gc_content.png) | ![Similarity](figures/similarity.png) |
| ![Mutation map](figures/mutation_map.png) | ![Motif map](figures/motif_map.png) |

## Limitations

- The Hamming distance needs sequences of equal length and counts only substitutions. Insertions and deletions need alignment based on edit distance (Berger et al., 2020).
- All mismatches are weighted equally, regardless of their biological effect.
- The example data are artificial.

## References

Berger, B., Waterman, M. S., & Yu, Y. W. (2020). Levenshtein distance, sequence comparison and biological database search. *IEEE Transactions on Information Theory*. https://doi.org/10.1109/TIT.2020.2996543

Cock, P. J. A., Antao, T., Chang, J. T., Chapman, B. A., Cox, C. J., Dalke, A., Friedberg, I., Hamelryck, T., Kauff, F., Wilczynski, B., & de Hoon, M. J. L. (2009). Biopython: Freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics, 25*(11), 1422–1423. https://doi.org/10.1093/bioinformatics/btp163

Hamming, R. W. (1950). Error detecting and error correcting codes. *The Bell System Technical Journal, 29*(2), 147–160.

Harris, C. R., Millman, K. J., van der Walt, S. J., et al. (2020). Array programming with NumPy. *Nature, 585*(7825), 357–362. https://doi.org/10.1038/s41586-020-2649-2

McKinney, W. (2010). Data structures for statistical computing in Python. In *Proceedings of the 9th Python in Science Conference* (pp. 56–61). https://doi.org/10.25080/Majora-92bf1922-00a

Roberts, R. J., Vincze, T., Posfai, J., & Macelis, D. (2015). REBASE: A database for DNA restriction and modification: Enzymes, genes and genomes. *Nucleic Acids Research, 43*(D1), D298–D299. https://doi.org/10.1093/nar/gku1046
