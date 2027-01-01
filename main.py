"""BioForge team project."""

from codon_map import CODON_MAP
from weight import AMINO_ACID_WEIGHTS


# 1  |  Parse and validate input
def parse_fasta(fasta_text):
    """Return a dict with id and sequence, or None for invalid input."""
    if not isinstance(fasta_text, str) or not fasta_text.startswith(">"):
        return None

    lines = fasta_text.splitlines()
    identifier = lines[0][1:].strip()
    if not identifier:
        return None

    sequence = "".join(lines[1:]).upper().replace(" ", "").replace("N", "")
    if not sequence:
        return None
    for base in sequence:
        if base not in "ATCG":
            return None

    return {"id": identifier, "sequence": sequence}


# 2  |  Generate strands
def generate_strands(sequence):
    """Return a dict with forward and reverse_complement."""
    pairs = {"A": "T", "T": "A", "G": "C", "C": "G"}
    reverse_complement = "".join(pairs[base] for base in reversed(sequence))
    return {"forward": sequence, "reverse_complement": reverse_complement}


# 3  |  Find ORFs (pending implementation)
def find_orfs(strands, codon_map):
    """Return records with sequence, strand and start_pos, or an empty list."""
    pass


# 4  |  Calculate molecular weights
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


# 5  |  Filter and assign IDs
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


# 6  |  Generate the report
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
    print("BioForge: modules 1, 2, 4, 5 and 6 are available. Module 3 is pending.")
