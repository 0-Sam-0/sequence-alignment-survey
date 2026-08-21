'''
Hirschberg's Algorithm A implementation as described in:
    `A Linear Space Algorithm for Computing Maximal Common Subsequences`
    D.S. Hirschberg
    Communications of the ACM, June 1975, Volume 18, Number 6

VERSION 1: Algorithm A - Baseline implementation
- Computes the full L(i,j) matrix
- Time complexity: O(mn)
- Space complexity: O(mn)
- Returns the complete matrix of longest common subsequence lengths
'''

import argparse

def Algorithm_A(m, n, A, B):
    """Implements Algorithm A from Hirschberg's paper.
    Computes the full L matrix where L(i,j) is the maximum length
    of any common subsequence of A[1:i] and B[1:j].

    Args:
        m: Length of sequence A
        n: Length of sequence B
        A: First sequence (string)
        B: Second sequence (string)

    Returns:
        L: Matrix (m+1)x(n+1) with LCS lengths
    """

    L = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m+1):
        L[i][0] = 0

    for j in range(n+1):
        L[0][j] = 0

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if A[i-1] == B[j-1]:
                L[i][j] = L[i-1][j-1] + 1
            else:
                L[i][j] = max(L[i][j-1], L[i-1][j])

    return L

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
    parser = argparse.ArgumentParser(description='Hirschberg Algorithm A - Full matrix computation')
    parser.add_argument('file1', help='First sequence file')
    parser.add_argument('file2', help='Second sequence file')
    parser.add_argument('lse', nargs='?', type=int, default=100, help='Truncate both sequences to this many characters (default: %(default)s)')

    args = parser.parse_args()

    # Read sequences from files
    seq1 = read_file(args.file1)
    seq2 = read_file(args.file2)
    lse = args.lse

    # Truncate sequences to specified length
    A = seq1[:lse]
    B = seq2[:lse]
    m = len(A)
    n = len(B)

    print(f"Sequence A (first {lse} chars): {A}")
    print(f"Sequence B (first {lse} chars): {B}")
    print(f"Length m = {m}, n = {n}")
    print()

    # Execute Algorithm A
    L = Algorithm_A(m, n, A, B)

    # Display results
    print(f"LCS Length L(m,n) = {L[m][n]}")
    print()
    print("L Matrix (first 15x15 if larger):")
    display_rows = min(15, m + 1)
    display_cols = min(15, n + 1)
    for i in range(display_rows):
        print([L[i][j] for j in range(display_cols)])

if __name__ == "__main__":
    main()