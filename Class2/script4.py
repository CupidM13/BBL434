import sys
import matplotlib.pyplot as plt
from collections import Counter

def get_metrics(sequence, k, window_size, step):
    positions = []
    cum_skew = []
    max_kmer_counts = []
    current_skew = 0
    
    for i in range(0, len(sequence) - window_size + 1, step):
        window = sequence[i : i + window_size]
        
        # 1. Calculate GC Skew
        g = window.count('G')
        c = window.count('C')
        skew = (g - c) / (g + c) if (g + c) > 0 else 0
        current_skew += skew
        cum_skew.append(current_skew)
        
        # 2. Calculate K-mer Enrichment
        kmers = [window[j : j + k] for j in range(len(window) - k + 1)]
        if kmers:
            most_common_count = Counter(kmers).most_common(1)[0][1]
            max_kmer_counts.append(most_common_count)
        else:
            max_kmer_counts.append(0)
            
        positions.append(i + (window_size // 2))
        
    return positions, cum_skew, max_kmer_counts

def main():
    if len(sys.argv) < 2:
        print("Usage: python script4.py <filename.fa>")
        sys.exit(1)

    # Parameters
    K = 8
    WINDOW = 5000
    STEP = 500

    # Load Sequence
    sequence = ""
    with open(sys.argv[1], 'r') as f:
        for line in f:
            if not line.startswith(">"):
                sequence += line.strip().upper()

    pos, cum_skew, kmer_counts = get_metrics(sequence, K, WINDOW, STEP)

    # Logic: The ORI is usually at the Minimum Cumulative Skew
    min_skew_val = min(cum_skew)
    ori_index = cum_skew.index(min_skew_val)
    ori_pos = pos[ori_index]

    print(f"--- ORI Analysis Results ---")
    print(f"Predicted ORI Location (Min Skew): ~{ori_pos} bp")
    print(f"Max K-mer frequency at this location: {kmer_counts[ori_index]}")

    # Plotting both metrics
    fig, ax1 = plt.subplots(figsize=(12, 7))

    # Plot Cumulative GC Skew
    ax1.set_xlabel('Genomic Position (bp)')
    ax1.set_ylabel('Cumulative GC Skew', color='tab:blue')
    ax1.plot(pos, cum_skew, color='tab:blue', linewidth=2, label='GC Skew')
    ax1.tick_params(axis='y', labelcolor='tab:blue')

    # Create a second y-axis for K-mer counts
    ax2 = ax1.twinx()
    ax2.set_ylabel(f'Max {K}-mer Frequency', color='tab:red')
    ax2.plot(pos, kmer_counts, color='tab:red', alpha=0.3, label='K-mer Enrichment')
    ax2.tick_params(axis='y', labelcolor='tab:red')

    # Mark the ORI
    plt.axvline(x=ori_pos, color='black', linestyle='--', label='Predicted ORI')
    
    plt.title(f"ORI Finder: GC Skew & K-mer Enrichment (k={K})")
    fig.tight_layout()
    plt.legend(loc='upper left')
    plt.show()

if __name__ == "__main__":
    main()
