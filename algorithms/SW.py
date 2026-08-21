'''
Smith-Waterman Algorithm implementation as described in:
    `Identification of Common Molecular Subsequences`
    T.F. Smith and M.S. Waterman
    Journal of Molecular Biology, 1981, Volume 147, Pages 195-197

Local alignment algorithm that finds pairs of segments with maximum similarity.
- Uses dynamic programming with a similarity matrix H
- Allows for arbitrary length deletions and insertions
- Time complexity: O(mn(m+n)) with the general gap weight W(k) used here, i.e. an inner
  rescan over all preceding gap lengths k, l at each of the O(mn) cells; an affine-gap
  (Gotoh) reformulation with two auxiliary matrices would reduce this to O(mn)
- Space complexity: O(mn)
- Returns aligned subsequences with gaps
'''

import argparse

def smith_waterman(A, B, match_score=1.0, mismatch_score=-1/3, gap_penalty_base=1.0, gap_penalty_extension=1/3):
    """Implements the Smith-Waterman algorithm for local sequence alignment.

    Args:
        A: First sequence (string)
        B: Second sequence (string)
        match_score: Score for matching characters (default: 1.0)
        mismatch_score: Score for mismatching characters (default: -1/3)
        gap_penalty_base: Base penalty for gaps (default: 1.0)
        gap_penalty_extension: Extension penalty per gap length (default: 1/3)

    Returns:
        aligned_A: First aligned sequence with gaps marked as '-'
        aligned_B: Second aligned sequence with gaps marked as '-'
        max_score: Maximum similarity score achieved
    """
    m = len(A)
    n = len(B)

    # Initialize H matrix with zeros
    H = [[0.0 for _ in range(n + 1)] for _ in range(m + 1)]

    # Traceback matrix to store the direction
    traceback = [[None for _ in range(n + 1)] for _ in range(m + 1)]

    # Gap penalty function: W_k = w_0 + w_e * k
    def gap_penalty(k):
        return gap_penalty_base + gap_penalty_extension * k

    # Similarity function
    def similarity(a, b):
        return match_score if a == b else mismatch_score

    # Fill the H matrix according to equation (1)
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            # Case 1: Match/mismatch (diagonal)
            match = H[i-1][j-1] + similarity(A[i-1], B[j-1])

            # Case 2: Deletion in A (vertical - gap in sequence B)
            delete_A = 0
            delete_A_k = 0
            for k in range(1, i + 1):
                score = H[i-k][j] - gap_penalty(k)
                if score > delete_A:
                    delete_A = score
                    delete_A_k = k

            # Case 3: Deletion in B (horizontal - gap in sequence A)
            delete_B = 0
            delete_B_l = 0
            for l in range(1, j + 1):
                score = H[i][j-l] - gap_penalty(l)
                if score > delete_B:
                    delete_B = score
                    delete_B_l = l

            # Take maximum of all cases including 0
            H[i][j] = max(match, delete_A, delete_B, 0)

            # Store traceback information
            if H[i][j] == 0:
                traceback[i][j] = None
            elif H[i][j] == match:
                traceback[i][j] = ('diag', 1, 1)
            elif H[i][j] == delete_A:
                traceback[i][j] = ('vert', delete_A_k, 0)
            else:  # delete_B
                traceback[i][j] = ('horiz', 0, delete_B_l)

    # Find maximum value in H matrix
    max_score = 0
    max_i, max_j = 0, 0
    for i in range(m + 1):
        for j in range(n + 1):
            if H[i][j] > max_score:
                max_score = H[i][j]
                max_i, max_j = i, j

    # Traceback to reconstruct alignment
    aligned_A = []
    aligned_B = []
    i, j = max_i, max_j

    while i > 0 or j > 0:
        if traceback[i][j] is None:
            break

        direction, di, dj = traceback[i][j]

        if direction == 'diag':
            # Match or mismatch
            aligned_A.append(A[i-1])
            aligned_B.append(B[j-1])
            i -= 1
            j -= 1
        elif direction == 'vert':
            # Gap in B (deletion in A)
            for k in range(di):
                aligned_A.append(A[i-1])
                aligned_B.append('-')
                i -= 1
        else:  # horizontal
            # Gap in A (deletion in B)
            for l in range(dj):
                aligned_A.append('-')
                aligned_B.append(B[j-1])
                j -= 1

    # Reverse sequences (we built them backwards)
    aligned_A = ''.join(reversed(aligned_A))
    aligned_B = ''.join(reversed(aligned_B))

    return aligned_A, aligned_B, max_score

def read_file(filepath):
    """Reads the content of a file."""
    try:
        with open(filepath, 'r') as f:
            return f.read().strip()
    except FileNotFoundError:
        print(f"Error: File {filepath} not found")
        raise SystemExit(1)

def main():
    """Handles command line interface."""
    parser = argparse.ArgumentParser(description='Smith-Waterman Algorithm - Local sequence alignment')

    # Positional arguments
    parser.add_argument('file1', help='First sequence file')
    parser.add_argument('file2', help='Second sequence file')
    parser.add_argument('length', nargs='?', type=int, default=100,
                       help='Length of sequences to examine (default: 100)')

    # Optional scoring parameters
    parser.add_argument('--match', type=float, default=1.0,
                       help='Score for matching characters (default: 1.0)')
    parser.add_argument('--mismatch', type=float, default=-1/3,
                       help='Score for mismatching characters (default: -0.333)')
    parser.add_argument('--gap-base', type=float, default=1.0,
                       help='Base gap penalty (default: 1.0)')
    parser.add_argument('--gap-ext', type=float, default=1/3,
                       help='Gap extension penalty per unit length (default: 0.333)')

    args = parser.parse_args()

    # Read sequences from files
    seq1 = read_file(args.file1)
    seq2 = read_file(args.file2)

    # Truncate sequences to specified length
    A = seq1[:args.length]
    B = seq2[:args.length]
    m = len(A)
    n = len(B)

    print("=" * 70)
    print("SMITH-WATERMAN LOCAL ALIGNMENT")
    print("=" * 70)
    print(f"\nSequence A (first {args.length} chars): {A}")
    print(f"Sequence B (first {args.length} chars): {B}")
    print(f"\nSequence lengths: m = {m}, n = {n}")

    print(f"\nScoring parameters:")
    print(f"  Match score:        {args.match:6.3f}")
    print(f"  Mismatch score:     {args.mismatch:6.3f}")
    print(f"  Gap penalty:        W_k = {args.gap_base:.3f} + {args.gap_ext:.3f}*k")
    print()

    # Execute Smith-Waterman algorithm
    aligned_A, aligned_B, max_score = smith_waterman(
        A, B,
        match_score=args.match,
        mismatch_score=args.mismatch,
        gap_penalty_base=args.gap_base,
        gap_penalty_extension=args.gap_ext
    )

    # Display results
    print("=" * 70)
    print("ALIGNMENT RESULTS")
    print("=" * 70)
    print(f"\nMaximum similarity score: {max_score:.2f}")
    print(f"\nAligned subsequences:")
    print(f"  Sequence A: {aligned_A}")
    print(f"  Sequence B: {aligned_B}")
    print(f"\nAlignment length: {len(aligned_A)}")

    # Calculate alignment statistics
    matches = sum(1 for a, b in zip(aligned_A, aligned_B) if a == b and a != '-')
    mismatches = sum(1 for a, b in zip(aligned_A, aligned_B) if a != b and a != '-' and b != '-')
    gaps_A = aligned_A.count('-')
    gaps_B = aligned_B.count('-')

    print(f"\nAlignment statistics:")
    print(f"  Matches:      {matches}")
    print(f"  Mismatches:   {mismatches}")
    print(f"  Gaps in A:    {gaps_A}")
    print(f"  Gaps in B:    {gaps_B}")
    if len(aligned_A) > 0:
        identity = (matches / len(aligned_A)) * 100
        print(f"  Identity:     {identity:.1f}%")
    print("=" * 70)

if __name__ == "__main__":
    main()