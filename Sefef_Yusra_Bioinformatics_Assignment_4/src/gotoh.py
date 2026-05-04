import numpy as np


def gotoh(seq1, seq2, match=2, mismatch=-1, gap_open=-5, gap_extend=-1):
    """
    Gotoh Algorithm with Affine Gap Penalties (Global Alignment)
    Parameters adjusted to work well on short sequences.
    """
    n = len(seq1)
    m = len(seq2)

    V = np.zeros((n + 1, m + 1))
    Ix = np.zeros((n + 1, m + 1))
    Iy = np.zeros((n + 1, m + 1))
    pointer = np.zeros((n + 1, m + 1), dtype=int)

    # Initialization
    for i in range(1, n + 1):
        Ix[i, 0] = gap_open + i * gap_extend
        V[i, 0] = Ix[i, 0]
        pointer[i, 0] = 1

    for j in range(1, m + 1):
        Iy[0, j] = gap_open + j * gap_extend
        V[0, j] = Iy[0, j]
        pointer[0, j] = 2

    # Fill DP tables
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch

            diag = V[i - 1, j - 1] + s
            from_del = Ix[i - 1, j - 1] + s
            from_ins = Iy[i - 1, j - 1] + s

            V[i, j] = max(diag, from_del, from_ins)

            if V[i, j] == diag:
                pointer[i, j] = 0
            elif V[i, j] == from_del:
                pointer[i, j] = 1
            else:
                pointer[i, j] = 2

            Ix[i, j] = max(V[i - 1, j] + gap_open + gap_extend, Ix[i - 1, j] + gap_extend)
            Iy[i, j] = max(V[i, j - 1] + gap_open + gap_extend, Iy[i, j - 1] + gap_extend)

    final_score = V[n, m]

    # Traceback
    align1 = []
    align2 = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and pointer[i, j] == 0:
            align1.append(seq1[i - 1])
            align2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and pointer[i, j] == 1:
            align1.append(seq1[i - 1])
            align2.append('-')
            i -= 1
        else:
            align1.append('-')
            align2.append(seq2[j - 1])
            j -= 1

    return ''.join(reversed(align1)), ''.join(reversed(align2)), final_score


def print_alignment(seq1, seq2, aligned1, aligned2, score, title="Gotoh Alignment"):
    print(f"\n=== {title} ===")
    print(f"Score: {score}\n")
    print("Seq1: " + aligned1)
    print("      " + "".join("|" if a == b else " " for a, b in zip(aligned1, aligned2)))
    print("Seq2: " + aligned2)
    print("-" * 50)


# ====================== test ======================
if __name__ == "__main__":
    seq1 = "GAATTC"
    seq2 = "GGATCA"
    a1, a2, score = gotoh(seq1, seq2)
    print_alignment(seq1, seq2, a1, a2, score, "Gotoh - GAATTC vs GGATCA")

    print("\nIdentical test:")
    seq3 = "AGCTAGCT"
    seq4 = "AGCTAGCT"
    a3, a4, score3 = gotoh(seq3, seq4)
    print(f"Score: {score3}")