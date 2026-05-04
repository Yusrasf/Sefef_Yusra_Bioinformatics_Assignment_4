import random
from needleman_wunsch import needleman_wunsch


def calculate_msa_score(msa, match=2, mismatch=-1, gap=-2):
    if not msa or len(msa) < 2:
        return 0
    score = 0
    length = len(msa[0])
    for i in range(len(msa)):
        for j in range(i + 1, len(msa)):
            pair_score = 0
            for k in range(length):
                c1 = msa[i][k]
                c2 = msa[j][k]
                if c1 == '-' or c2 == '-':
                    pair_score += gap
                elif c1 == c2:
                    pair_score += match
                else:
                    pair_score += mismatch
            score += pair_score
    return score


def print_msa(msa, title="MSA Result"):
    print(f"\n=== {title} ===")
    print(f"Number of sequences: {len(msa)}")
    print(f"Alignment length: {len(msa[0]) if msa else 0}\n")
    for i, seq in enumerate(msa):
        print(f"Seq {i + 1}: {seq}")
    print("-" * 80)


def iterative_refinement(sequences, iterations=5, match=2, mismatch=-1, gap=-2):
    if len(sequences) <= 1:
        return sequences

    from progressive_alignment import progressive_alignment

    #  Progressive Alignment
    current_msa = progressive_alignment(sequences, match, mismatch, gap)
    best_msa = [seq[:] for seq in current_msa]
    best_score = calculate_msa_score(best_msa, match, mismatch, gap)

    print(f"Initial SP Score: {best_score}")

    for it in range(iterations):
        idx = random.randint(0, len(current_msa) - 1)
        seq_to_refine = current_msa[idx]
        remaining = [current_msa[i] for i in range(len(current_msa)) if i != idx]

        if remaining:
            aligned_seq, _, _ = needleman_wunsch(seq_to_refine, remaining[0], match, mismatch, gap)

            new_msa = [aligned_seq]
            for other in remaining:
                new_other = []
                seq_idx = 0
                for char in aligned_seq:
                    if char == '-':
                        new_other.append('-')
                    else:
                        new_other.append(other[seq_idx] if seq_idx < len(other) else '-')
                        seq_idx += 1
                new_msa.append(''.join(new_other))

            new_score = calculate_msa_score(new_msa, match, mismatch, gap)

            if new_score > best_score:
                best_score = new_score
                best_msa = [seq[:] for seq in new_msa]
                current_msa = new_msa
                print(f"Iteration {it + 1}: Improved SP Score = {best_score}")

    return best_msa


# ====================== test ======================
if __name__ == "__main__":
    print("=== Iterative Refinement Test ===\n")

    test_seqs = [
        "ATGCATGCATGC",
        "ATGCGTGCATGC",
        "ATGCATGGATGC",
        "ATGCTTGCATGC"
    ]

    msa = iterative_refinement(test_seqs, iterations=4)
    print_msa(msa, "Improved Iterative Refinement")