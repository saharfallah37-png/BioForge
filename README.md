# BioForge
A Python-based bioinformatics data pipeline for DNA sequence processing and protein analysis. Developed as a team project for Quera Python Alpha QBC14.

## Project status

Planning and interface design. The six functions in `main.py` are placeholders.
Running `python main.py` with Python 3 checks the imports and displays a status message.
No third-party packages are required.

![BioForge pipeline flowchart in English and Persian](flowchart-pipeline.png)

## Team interfaces

| Part | Functions | Expected output |
| --- | --- | --- |
| 1 | `parse_fasta(fasta_text)`, `generate_strands(sequence)` | A parsed record or `None`, then a dictionary of both strands |
| 2 | `find_orfs(strands, codon_map)` | A list of candidate records |
| 3 | `calculate_weights(proteins, weights)`, `filter_proteins(proteins)` | Records with length, mass and an ID for each accepted result |
| 4 | `generate_report(proteins)` | A text report |

The starter imports the supplied tables from `codon_map.py` and `weight.py`.
Use the function docstrings to coordinate inputs and outputs. Test each function independently
and commit meaningful changes as you go.

## Remaining work

- Add the ORF flowchart in `flowchart-orf.png`.
- Implement and test the six functions, then connect them in `main.py`.
- Check invalid input and empty results. Add a verified example run here before submission.
