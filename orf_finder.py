def find_orfs(strands):
    results = []

    for strand_name, sequence in strands.items():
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
                            amino_acids.append(CODON_MAP[item])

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
