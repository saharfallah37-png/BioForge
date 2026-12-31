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
    for protein in proteins:
        sequence = protein["sequence"]

        length = len(sequence)

        total_weight = 0

        for amino in sequence:
            total_weight = total_weight + weights[amino]

        mw = total_weight - 18.015 * (length - 1)

        protein["length"] = length
        protein["mw"] = mw
    return proteins


def filter_proteins(proteins):
    """Return accepted records with protein_id in input order."""
    filtered_proteins = []
    counter = 0

    for protein in proteins:
        if protein["length"] >= 4 and 500 <= protein["mw"] <= 200000:
            counter = counter + 1
            protein["protein_id"] = "BFG_" + str(counter).zfill(3)
            filtered_proteins.append(protein)
    return filtered_proteins


def generate_report(proteins):
    """Return a formatted report string, including the empty-list case."""
    pass


if __name__ == "__main__":
    print("BioForge starter only. Pipeline implementation is pending.")

