
def get_minimizers(sequence, k, w):
    """
    Extracts minimizers from a sequence.
    k: k-mer length
    w: window size
    """
    minimizers = []
    for i in range(len(sequence) - w + 1):
        window = sequence[i : i + w]
        min_kmer = ""
        min_hash = float('inf')
        for j in range(len(window) - k + 1):
            kmer = window[j : j + k]
            # Einfache Hash-Funktion (kann verbessert werden)
            current_hash = hash(kmer)
            if current_hash < min_hash:
                min_hash = current_hash
                min_kmer = kmer
        minimizers.append((min_kmer, i + window.find(min_kmer)))
    return minimizers

def greedy_minimizer_alignment(seq1, seq2, k=3, w=5):
    """
    Greedy minimizer-based alignment.
    1. Extract minimizers from both sequences.
    2. Find matching minimizers.
    3. Attempt to align the regions around the matching minimizers.
    """
    minimizers1 = get_minimizers(seq1, k, w)
    minimizers2 = get_minimizers(seq2, k, w)

    # Find matching minimizers
    matching_minimizers = []
    for m1_kmer, m1_pos in minimizers1:
        for m2_kmer, m2_pos in minimizers2:
            if m1_kmer == m2_kmer:
                matching_minimizers.append((m1_pos, m2_pos, m1_kmer))

    # Sort by position in seq1
    matching_minimizers.sort(key=lambda x: x[0])

    alignments = []
    # Simplified alignment construction: only the matching minimizers
    # A full implementation would apply a local alignment method here
    # (e.g., Smith-Waterman) around the minimizers.
    for m1_pos, m2_pos, kmer in matching_minimizers:
        alignments.append(f"K-mer '{kmer}' matched at seq1[{m1_pos}] and seq2[{m2_pos}]")

    return alignments

if __name__ == '__main__':
    seq1 = "GATTACAGATTACA"
    seq2 = "GATTAGACAGATTACA"
    alignments = greedy_minimizer_alignment(seq1, seq2, k=3, w=5)
    print("Greedy Minimizer Alignments:")
    for aln in alignments:
        print(aln)

    seq3 = "ATGCATGCATGC"
    seq4 = "GCATGCATGCAT"
    alignments3 = greedy_minimizer_alignment(seq3, seq4, k=3, w=4)
    print("\nGreedy Minimizer Alignments (shifted):")
    for aln in alignments3:
        print(aln)
