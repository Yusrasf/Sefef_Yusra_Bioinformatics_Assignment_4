
def blast_style(seq1, seq2, k=3, threshold=2):
    """
    Simple BLAST-style heuristic.
    1. Generate k-mers from seq1.
    2. Find exact matches (seeds) in seq2.
    3. Extend the seeds without gaps.
    """
    # 1. Erstelle k-mere aus seq1 (Query)
    kmers = {}
    for i in range(len(seq1) - k + 1):
        kmer = seq1[i:i+k]
        if kmer not in kmers:
            kmers[kmer] = []
        kmers[kmer].append(i)

    # 2. Finde Seeds in seq2 (Database)
    seeds = []
    for j in range(len(seq2) - k + 1):
        kmer = seq2[j:j+k]
        if kmer in kmers:
            for i in kmers[kmer]:
                seeds.append((i, j))

    # 3. Erweitere die Seeds (Extend)
    alignments = []
    for i, j in seeds:
        # Erweitere nach links
        left_i, left_j = i, j
        score = k # Start-Score für das k-mer
        while left_i > 0 and left_j > 0:
            left_i -= 1
            left_j -= 1
            if seq1[left_i] == seq2[left_j]:
                score += 1
            else:
                score -= 1
                if score < threshold:
                    break

        # Erweitere nach rechts
        right_i, right_j = i + k - 1, j + k - 1
        score = k # Start-Score für das k-mer
        while right_i < len(seq1) - 1 and right_j < len(seq2) - 1:
            right_i += 1
            right_j += 1
            if seq1[right_i] == seq2[right_j]:
                score += 1
            else:
                score -= 1
                if score < threshold:
                    break

        # Speichere das Alignment, wenn es lang genug ist
        if right_i - left_i + 1 >= k:
            alignments.append((left_i, right_i, left_j, right_j, score))


    best_alignments = []
    for a in alignments:
        if not any(a[0] >= b[0] and a[1] <= b[1] and a[2] >= b[2] and a[3] <= b[3] for b in best_alignments):
            best_alignments.append(a)

    return best_alignments

if __name__ == '__main__':
    seq1 = "ATGCATGCATGC"
    seq2 = "GCATGCATGCAT"
    alignments = blast_style(seq1, seq2, k=3, threshold=2)
    print(f"BLAST-style Alignments: {alignments}")

    seq3 = "AGCTAGCTAGCT"
    seq4 = "AGCTAGCTAGCT"
    alignments3 = blast_style(seq3, seq4, k=4, threshold=3)
    print(f"\nBLAST-style Alignments (identical): {alignments3}")

    seq5 = "GAATTC"
    seq6 = "GGATCA"
    alignments5 = blast_style(seq5, seq6, k=2, threshold=1)
    print(f"\nBLAST-style Alignments (short): {alignments5}")
