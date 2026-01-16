import sys
from collections import defaultdict

def find_clumps(sequence, k, L, t):
    """
    Finds all unique k-mers that form (L, k, t)-clumps.
    """
    clump_kmers = set()
    
    # We only need to look at windows of size L
    for i in range(len(sequence) - L + 1):
        window = sequence[i : i + L]
        counts = defaultdict(int)
        
        # Count k-mers in this specific window
        for j in range(len(window) - k + 1):
            kmer = window[j : j + k]
            counts[kmer] += 1
            
            # If a k-mer reaches threshold t, add to our result set
            if counts[kmer] >= t:
                clump_kmers.add(kmer)
                
    return clump_kmers

def main():
    if len(sys.argv) < 2:
        print("Usage: python script2.py <filename.fa>")
        sys.exit(1)

    filename = sys.argv[1]
    
    # Read the FASTA file
    sequence = ""
    try:
        with open(filename, 'r') as f:
            for line in f:
                if not line.startswith(">"):
                    sequence += line.strip().upper()
    except FileNotFoundError:
        print(f"Error: File {filename} not found.")
        sys.exit(1)

    # Parameters given
    K = 8
    L = 1000
    T = 3

    print(f"Searching for ({L}, {K}, {T})-clumps in {filename}...")
    
    found_kmers = find_clumps(sequence, K, L, T)

    # Output results
    print("-" * 30)
    print(f"Found {len(found_kmers)} unique k-mer(s) forming clumps:")
    if found_kmers:
        print(" ".join(found_kmers))
    else:
        print("No clumps found with these parameters.")
    print("-" * 30)

if __name__ == "__main__":
    main()
