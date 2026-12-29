"""BioForge team starter. The six functions below are still to be implemented."""

from codon_map import CODON_MAP
from weight import AMINO_ACID_WEIGHTS


def parse_fasta(fasta_text):
    """Return a dict with id and sequence, or None for invalid input."""
    pass


def generate_strands(sequence):
    """Return a dict with forward and reverse_complement."""
    pass


def find_orfs(strands, codon_map):
    """Return records with sequence, strand and start_pos, or an empty list."""
    pass


def calculate_weights(proteins, weights):
    """Return records extended with length and mw in daltons."""
    pass


def filter_proteins(proteins):
    """Return accepted records with protein_id in input order."""
    pass


def generate_report(proteins):
    """Return a formatted report string, including the empty-list case."""
    if not proteins:
        return "No valid proteins found."

    lines = [
        "======= BioForge Analysis Report =======",
        "ID | Length | MW (kDa) | Strand",
    ]
    for record in sorted(proteins, key=lambda item: item["mw"], reverse=True):
        lines.append(
            f"{record['protein_id']} | {record['length']} | "
            f"{record['mw'] / 1000:.2f} | {record['strand']}"
        )
    return "\n".join(lines)


if __name__ == "__main__":
    print("BioForge starter only. Pipeline implementation is pending.")
