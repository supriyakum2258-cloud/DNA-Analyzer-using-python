
def analyze_dna(dna):

    # 1. Convert DNA sequence to uppercase
    dna = dna.upper()

    # 2. Validate DNA sequence
    valid = True

    for base in dna:
        if base not in "ATGC":
            valid = False
            break

    if len(dna) == 0 or valid == False:
        return {"error": "Invalid DNA sequence"}

    # 3. Calculate DNA length
    length = len(dna)

    # 4. Count nucleotides
    A = dna.count("A")
    T = dna.count("T")
    G = dna.count("G")
    C = dna.count("C")

    # 5. Calculate GC and AT content
    gc = G + C
    gc_percentage = (gc / length) * 100

    at = A + T
    at_percentage = (at / length) * 100

    # 6. Find complementary DNA
    complement = ""

    for base in dna:
        if base == "A":
            complement += "T"
        elif base == "T":
            complement += "A"
        elif base == "G":
            complement += "C"
        elif base == "C":
            complement += "G"

    # 7. Transcribe DNA into RNA
    rna = ""

    for base in dna:
        if base == "A":
            rna += "U"
        elif base == "T":
            rna += "A"
        elif base == "G":
            rna += "C"
        elif base == "C":
            rna += "G"

    # 8. Find reverse complement
    reverse_complement = complement[::-1]

    # 9. Transcribe reverse complement into RNA
    reverse_rna = ""

    for base in reverse_complement:
        if base == "A":
            reverse_rna += "U"
        elif base == "T":
            reverse_rna += "A"
        elif base == "G":
            reverse_rna += "C"
        elif base == "C":
            reverse_rna += "G"

    # 10. Genetic code dictionary
    genetic_code = {
        "UUU": "Phenylalanine", "UUC": "Phenylalanine",
        "UUA": "Leucine", "UUG": "Leucine",
        "UCU": "Serine", "UCC": "Serine",
        "UCA": "Serine", "UCG": "Serine",
        "UAU": "Tyrosine", "UAC": "Tyrosine",
        "UAA": "Stop", "UAG": "Stop",
        "UGU": "Cysteine", "UGC": "Cysteine",
        "UGA": "Stop", "UGG": "Tryptophan",

        "CUU": "Leucine", "CUC": "Leucine",
        "CUA": "Leucine", "CUG": "Leucine",
        "CCU": "Proline", "CCC": "Proline",
        "CCA": "Proline", "CCG": "Proline",
        "CAU": "Histidine", "CAC": "Histidine",
        "CAA": "Glutamine", "CAG": "Glutamine",
        "CGU": "Arginine", "CGC": "Arginine",
        "CGA": "Arginine", "CGG": "Arginine",

        "AUU": "Isoleucine", "AUC": "Isoleucine",
        "AUA": "Isoleucine", "AUG": "Methionine",
        "ACU": "Threonine", "ACC": "Threonine",
        "ACA": "Threonine", "ACG": "Threonine",
        "AAU": "Asparagine", "AAC": "Asparagine",
        "AAA": "Lysine", "AAG": "Lysine",
        "AGU": "Serine", "AGC": "Serine",
        "AGA": "Arginine", "AGG": "Arginine",

        "GUU": "Valine", "GUC": "Valine",
        "GUA": "Valine", "GUG": "Valine",
        "GCU": "Alanine", "GCC": "Alanine",
        "GCA": "Alanine", "GCG": "Alanine",
        "GAU": "Aspartic acid", "GAC": "Aspartic acid",
        "GAA": "Glutamic acid", "GAG": "Glutamic acid",
        "GGU": "Glycine", "GGC": "Glycine",
        "GGA": "Glycine", "GGG": "Glycine"
    }

    # 11. Divide RNA into codons
    codons = []

    for i in range(0, len(rna) - 2, 3):
        codon = rna[i:i+3]
        codons.append(codon)

    # 12. Translate RNA into protein
    protein = []

    for codon in codons:
        amino_acid = genetic_code.get(codon, "Unknown")

        if amino_acid == "Stop":
            break

        protein.append(amino_acid)

    # 13. Find ORFs
    stop_codons = ["UAA", "UAG", "UGA"]

    def find_orfs(sequence):

        orfs = []

        for frame in range(3):

            for i in range(frame, len(sequence) - 2, 3):

                codon = sequence[i:i+3]

                if codon == "AUG":

                    for j in range(i + 3, len(sequence) - 2, 3):

                        stop = sequence[j:j+3]

                        if stop in stop_codons:

                            orf = sequence[i:j+3]
                            orfs.append(orf)
                            break

        return orfs

    # 14. Find ORFs in both RNA sequences
    original_orfs = find_orfs(rna)
    reverse_orfs = find_orfs(reverse_rna)

    # 15. Store all results in a dictionary
    results = {

        "dna": dna,
        "length": length,

        "A": A,
        "T": T,
        "G": G,
        "C": C,

        "gc_percentage": round(gc_percentage, 2),
        "at_percentage": round(at_percentage, 2),

        "complement": complement,
        "reverse_complement": reverse_complement,

        "rna": rna,
        "reverse_rna": reverse_rna,

        "codons": codons,
        "protein": protein,

        "original_orfs": original_orfs,
        "reverse_orfs": reverse_orfs
    }

    return results



