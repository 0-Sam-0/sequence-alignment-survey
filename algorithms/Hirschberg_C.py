'''
Hirschberg's Algorithm C implementation as described in:
    `A Linear Space Algorithm for Computing Maximal Common Subsequences`
    D.S. Hirschberg
    Communications of the ACM, June 1975, Volume 18, Number 6

VERSION 3: Algorithm C - Recursive divide-and-conquer with linear space
- Uses Algorithm B recursively to find the actual LCS
- Time complexity: O(mn)
- Space complexity: O(m+n)
- Returns the actual longest common subsequence string
'''

import argparse

def Algorithm_B(m, n, A, B):
    """Implements Algorithm B from Hirschberg's paper.
    Helper function for Algorithm C.

    Args:
        m: Length of sequence A
        n: Length of sequence B
        A: First sequence (string)
        B: Second sequence (string)

    Returns:
        LL: Vector of length (n+1) where LL[j] = L(m,j)
    """

    K = [[0] * (n + 1) for _ in range(2)]

    for j in range(n + 1):
        K[1][j] = 0

    for i in range(1, m + 1):
        K[0] = K[1][:]
        for j in range(1, n + 1):
            if A[i - 1] == B[j - 1]:
                K[1][j] = K[0][j - 1] + 1
            else:
                K[1][j] = max(K[1][j - 1], K[0][j])

    LL = K[1]

    return LL

def Algorithm_C(m, n, A, B):
    """Implements Algorithm C from Hirschberg's paper.
    Recursively computes the actual LCS using divide-and-conquer
    with linear space complexity.

    Args:
        m: Length of sequence A
        n: Length of sequence B
        A: First sequence (string)
        B: Second sequence (string)

    Returns:
        C: The longest common subsequence string
    """
    if m == 0 or n == 0:
        return ""
    elif m == 1:
        for j in range(n):
            if A[0] == B[j]:
                return A[0]
        return ""
    else:
        i = m // 2

        L1 = Algorithm_B(i, n, A[:i], B)
        L2 = Algorithm_B(m - i, n, A[i:][::-1], B[::-1])

        max_index = 0
        max_value = 0
        for j in range(n + 1):
            if L1[j] + L2[n - j] > max_value:
                max_value = L1[j] + L2[n - j]
                max_index = j

        C1 = Algorithm_C(i, max_index, A[:i], B[:max_index])
        C2 = Algorithm_C(m - i, n - max_index, A[i:], B[max_index:])

        return C1 + C2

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
    parser = argparse.ArgumentParser(description='Hirschberg Algorithm C - Linear space LCS reconstruction')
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

    # Execute Algorithm C
    C = Algorithm_C(m, n, A, B)

    # Display results
    print(f"Longest Common Subsequence: {C}")
    print(f"LCS Length: {len(C)}")

if __name__ == "__main__":
    main()