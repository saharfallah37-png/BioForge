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


# 3  |  Find and translate complete ORFs
def find_orfs(strands, codon_map):
    """Return complete ORFs in strand, frame and start order."""
    results = []

    for strand_name in ("forward", "reverse_complement"):
        sequence = strands[strand_name]
        rna = sequence.replace("T", "U")

        for i in range(3):
            frame = rna[i:]
            orf_found = False
            protein_codons = []
            start_pos = None

            for j in range(0, len(frame), 3):
                if j + 3 > len(frame):
                    break

                codon = frame[j:j+3]

                if not orf_found:
                    if codon == "AUG":
                        orf_found = True
                        start_pos = i + j
                        protein_codons.append(codon)

                else:
                    if codon in ["UAA", "UAG", "UGA"]:
                        amino_acids = []

                        for item in protein_codons:
                            amino_acids.append(codon_map[item])

                        protein = "".join(amino_acids)

                        results.append({
                            "sequence": protein,
                            "strand": strand_name,
                            "start_pos": start_pos
                        })

                        orf_found = False
                        protein_codons = []
                        start_pos = None

                    else:
                        protein_codons.append(codon)

    return results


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


def analyze(fasta_text):
    """Process one FASTA record and return the report or validation message."""
    parsed = parse_fasta(fasta_text)
    if parsed is None:
        return "Invalid FASTA input."

    strands = generate_strands(parsed["sequence"])
    proteins = find_orfs(strands, CODON_MAP)
    weighted = calculate_weights(proteins, AMINO_ACID_WEIGHTS)
    accepted = filter_proteins(weighted)
    return generate_report(accepted)


if __name__ == "__main__":
    import sys

    print(analyze(sys.stdin.read()))
