import sys
import matplotlib.pyplot as plt
from collections import Counter

def get_kmer_enrichment(sequence, k, window_size, step):
    positions = []
    enrichment_scores = []
    window_ranges = []

    # Slide the window across the sequence
    for i in range(0, len(sequence) - window_size + 1, step):
        window = sequence[i : i + window_size]
        
        # Count all k-mers in the current window
        kmers = [window[j : j + k] for j in range(len(window) - k + 1)]
        kmer_counts = Counter(kmers)
        
        if kmer_counts:
            # Find the frequency of the most common k-mer
            most_common_kmer, count = kmer_counts.most_common(1)[0]
            enrichment_scores.append(count)
            positions.append(i + (window_size // 2))
            window_ranges.append((i, i + window_size, most_common_kmer))

    return positions, enrichment_scores, window_ranges

def main():
    if len(sys.argv) < 2:
        print("Usage: python script1.py <filename.fa>")
        sys.exit(1)

    filename = sys.argv[1]
    
    # Read FASTA
    sequence = ""
    try:
        with open(filename, 'r') as f:
            for line in f:
                if not line.startswith(">"):
                    sequence += line.strip().upper()
    except FileNotFoundError:
        print(f"Error: File {filename} not found.")
        sys.exit(1)

    # Parameters
    K = 8
    WINDOW = 5000
    STEP = 500

    print(f"Analyzing {filename}...")
    pos, scores, ranges = get_kmer_enrichment(sequence, K, WINDOW, STEP)

    # Identify the most enriched region
    max_score = max(scores)
    max_index = scores.index(max_score)
    start, end, motif = ranges[max_index]

    print("-" * 30)
    print(f"MOST ENRICHED REGION FOUND:")
    print(f"Range: {start} to {end} bp")
    print(f"Max Frequency: {max_score} occurrences")
    print(f"Top K-mer Motif: {motif}")
    print("-" * 30)

    # Plotting
    plt.figure(figsize=(10, 5))
    plt.plot(pos, scores, color='firebrick', label='K-mer Frequency')
    
    # Highlight the peak
    plt.axvspan(start, end, color='yellow', alpha=0.3, label='Max Enriched Region')
    
    plt.title(f"K-mer Enrichment Analysis (k={K})")
    plt.xlabel("Genomic Position (bp)")
    plt.ylabel(f"Max {K}-mer Count per Window")
    plt.legend()
    plt.grid(True, alpha=0.3)
    
    # Show the plot window immediately
    plt.show()

if __name__ == "__main__":
    main()
