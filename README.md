# codon-tools

A small collection of command-line utilities for common DNA/protein sequence tasks (translation, deduplication, codon optimization, shuffling, format conversion, and identity matrix calculation).

## Requirements

- Python 3
- Biopython 1.81+

## Installation

```bash
pip install -r requirements.txt
```

## Usage

Each script provides `-h/--help` with full options and defaults.

```bash
python codon-optimize.py -h
python shuffle-template.py -h
```

## Tools

| Script | Description |
| --- | --- |
| `codon-optimize.py` | Optimize DNA codons for a target organism with constraints. |
| `deduplicate.py` | Remove duplicate sequences from a FASTA file. |
| `fasta-merge.py` | Merge sequences from files in a directory into a FASTA file. |
| `fasta-split.py` | Split a multi-FASTA file into per-sequence FASTA files. |
| `fasta-tsv.py` | Convert between FASTA and TSV formats. |
| `identity-matrix.py` | Compute a pairwise identity matrix from FASTA sequences. |
| `shuffle-generate.py` | Generate shuffled sequences from an aligned DNA/protein FASTA. |
| `shuffle-template.py` | Generate DNA shuffling templates from a reference and protein targets. |
| `translate.py` | Translate DNA FASTA sequences to proteins. |
| `ungap.py` | Remove gaps from FASTA sequences (MSA mode optional). |

## Notes

- Most scripts accept `-i/--input` and `-o/--output` arguments.
- Input/Output defaults are documented in each script’s help text.
