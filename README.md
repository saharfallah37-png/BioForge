# BioForge

A six-stage Python project for Quera Python Alpha. BioForge reads one FASTA record from standard input and prints a report of qualifying proteins. It uses only the Python standard library.

[All six functions](main.py) · [Pipeline diagram](flowchart-pipeline.png) · [ORF diagram](flowchart-orf.png) · [Function contracts](CONTRACTS.md)

## اجرای سریع در ویندوز

در CMD دستورهای زیر را به‌ترتیب اجرا کنید. اگر پوشهٔ پروژه را قبلاً دریافت کرده‌اید، ترمینال را در پوشهٔ نسخهٔ به‌روز شاخهٔ اصلی باز کنید و فقط دستور آخر را اجرا کنید.

```bat
git clone https://github.com/saharfallah37-png/BioForge.git
cd BioForge
python main.py < sample.fasta
```

در PowerShell از دستور زیر استفاده کنید.

```powershell
Get-Content sample.fasta | python main.py
```

## Run on macOS or Linux

From the repository root, run `python3 main.py < sample.fasta`. Use Python 3.10 or newer. No pip install is needed. For interactive input, run `python main.py`, paste a record and end input on a new line with Ctrl+Z then Enter on Windows or Ctrl+D on Unix.

### Example input

```text
>demo
AGCT NNN ATGAAA GCATTTGGGTAG GTC
```

### Expected output

```text
======= BioForge Analysis Report =======
ID | Length | MW (kDa) | Strand
BFG_001 | 5 | 0.55 | forward
```

## How the data moves

| Module | Function | Output |
|---|---|---|
| 1 | `parse_fasta` | Identifier and cleaned sequence, or `None` for invalid input |
| 2 | `generate_strands` | Forward and reverse-complement strings |
| 3 | `find_orfs` | Complete records with strand and zero-based start position |
| 4 | `calculate_weights` | Length and molecular weight in daltons |
| 5 | `filter_proteins` | Records of length ≥ 4 and mass 500–200,000 Da inclusive, numbered in input order |
| 6 | `generate_report` | Descending mass order, stable ties and two decimal places in kDa |

The supplied reference tables live in [codon_map.py](codon_map.py) and [weight.py](weight.py). The entry point `analyze` connects the functions. Invalid input stops processing with `Invalid FASTA input.`. A valid input without accepted records returns `No valid proteins found.`.

## Run the checks

```bash
python test_bioforge.py input
python test_bioforge.py report
python -m unittest -v test_pipeline
```

The first two commands exercise the parser, strands and report. The last command checks the full example, invalid input, empty results, all reading offsets, stop handling, repeated starts, weights and filter boundaries.

## Flowcharts

![Input validation and six processing stages](flowchart-pipeline.png)

![ORF search, termination, incomplete frames and output](flowchart-orf.png)
