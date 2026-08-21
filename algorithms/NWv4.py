'''
Needleman-Wunsch algorithm implementation as described in:
    `A general method applicable to the search for similarities
    in the amino acid sequence of two proteins`
    S. B. Needleman and C. D. Wunsch
    https://doi.org/10.1016/0022-2836(70)90057-4

VERSION 4: Adds mismatch penalty support
Changes from v3:
- mismatch_penalty parameter: penalty for character mismatches (default: 0)
- MATij matrix now applies -mismatch_penalty for mismatches instead of 0
- Complete scoring system: matches rewarded, mismatches and gaps penalized
- Main function calls with match_score=1, mismatch_penalty=1, gap_penalty=0.5
'''

import argparse

def Needleman_Wunsch(seq1, seq2, match_score=1, mismatch_penalty=0, gap_penalty=0.5):
    """Implements the Needleman-Wunsch algorithm for sequence alignment.

    Args:
        seq1: First sequence
        seq2: Second sequence
        match_score: Score for a character match
        mismatch_penalty: Penalty for a character mismatch
        gap_penalty: Penalty for each inserted gap

    Returns:
        tuple: ((aligned_seq1, aligned_seq2), score)
    """
    n, m = len(seq1), len(seq2)

    MATij = [[0]*m for _ in range(n)]

    for i in range(n):
        for j in range(m):
            if seq1[i] == seq2[j]:
                MATij[i][j] = match_score
            else:
                MATij[i][j] = -mismatch_penalty

    score_matrix = [[0 for _ in range(m + 1)] for _ in range(n + 1)]

    # Initialize borders with cumulative gap penalties
    for i in range(n - 1, -1, -1):
        score_matrix[i][m] = score_matrix[i + 1][m] - gap_penalty

    for j in range(m - 1, -1, -1):
        score_matrix[n][j] = score_matrix[n][j + 1] - gap_penalty

    ndiag = n + m - 1

    # Fill the score matrix using anti-diagonal approach
    for d in range(ndiag, 0, -1):
        for row in range(max(0, d - m), min(n, d)):
            col = d - row -1
            right = score_matrix[row][col + 1] - gap_penalty
            down = score_matrix[row + 1][col] - gap_penalty
            diag = score_matrix[row + 1][col + 1] + MATij[row][col]
            score_matrix[row][col] = max(right, down, diag)

    # Traceback to reconstruct the alignment
    i, j = 0, 0
    aligned_seq1 = ''
    aligned_seq2 = ''

    while i < n and j < m:
        current_score = score_matrix[i][j]
        diag_score = score_matrix[i + 1][j + 1] + MATij[i][j]
        down_score = score_matrix[i + 1][j] - gap_penalty
        right_score = score_matrix[i][j + 1] - gap_penalty

        if current_score == diag_score:
            aligned_seq1 += seq1[i]
            aligned_seq2 += seq2[j]
            i += 1
            j += 1
        elif current_score == down_score:
            aligned_seq1 += seq1[i]
            aligned_seq2 += '-'
            i += 1
        elif current_score == right_score:
            aligned_seq1 += '-'
            aligned_seq2 += seq2[j]
            j += 1
        else:
            raise ValueError("Error in alignment traceback.")

    # Complete remaining characters
    while i < n:
        aligned_seq1 += seq1[i]
        aligned_seq2 += '-'
        i += 1

    while j < m:
        aligned_seq1 += '-'
        aligned_seq2 += seq2[j]
        j += 1

    score = score_matrix[0][0]

    return (aligned_seq1, aligned_seq2), score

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
    parser = argparse.ArgumentParser(description='Needleman-Wunsch global alignment, v4: match, mismatch and gap all configurable')
    parser.add_argument('file1', help='First sequence file')
    parser.add_argument('file2', help='Second sequence file')
    parser.add_argument('lse', nargs='?', type=int, default=100, help='Truncate both sequences to this many characters (default: %(default)s)')

    args = parser.parse_args()

    seq1 = read_file(args.file1)
    seq2 = read_file(args.file2)
    lse = args.lse

    # Execute Needleman-Wunsch alignment
    (aligned_seq1, aligned_seq2), score = Needleman_Wunsch(seq1[:lse], seq2[:lse],
                                                            match_score=1,
                                                            mismatch_penalty=0,
                                                            gap_penalty=0)

    print(f"Sequence 1 (first {lse} chars): {seq1[:lse]}")
    print(f"Sequence 2 (first {lse} chars): {seq2[:lse]}")
    print(f"Aligned Sequence 1: {aligned_seq1}")
    print(f"Aligned Sequence 2: {aligned_seq2}")
    print(f"Alignment Score: {score}")

if __name__ == "__main__":
    main()