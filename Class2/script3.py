import sys
import matplotlib.pyplot as plt

def calculate_gc_skew(sequence, window_size, step):
    positions = []
    cumulative_skew = []
    current_cumulative = 0
    
    # Iterate through the sequence with sliding windows
    for i in range(0, len(sequence) - window_size + 1, step):
        window = sequence[i : i + window_size]
        
        g_count = window.count('G')
        c_count = window.count('C')
        
        # Calculate skew for this window; handle division by zero
        if (g_count + c_count) > 0:
            skew = (g_count - c_count) / (g_count + c_count)
        else:
            skew = 0
            
        current_cumulative += skew
        cumulative_skew.append(current_cumulative)
        positions.append(i + (window_size // 2))
        
    return positions, cumulative_skew

def main():
    if len(sys.argv) < 2:
        print("Usage: python script3.py <filename.fa>")
        sys.exit(1)

    filename = sys.argv[1]
    
    # Read FASTA file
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
    WINDOW = 5000
    STEP = 500

    print(f"Calculating Cumulative GC Skew for {filename}...")
    pos, cum_skew = calculate_gc_skew(sequence, WINDOW, STEP)

    # Find the minimum and maximum points
    min_val = min(cum_skew)
    max_val = max(cum_skew)
    min_pos = pos[cum_skew.index(min_val)]
    max_pos = pos[cum_skew.index(max_val)]

    print(f"Minimum Cumulative Skew (Potential OriC): {min_pos} bp")
    print(f"Maximum Cumulative Skew (Potential Ter): {max_pos} bp")

    # Plotting
    plt.figure(figsize=(12, 6))
    plt.plot(pos, cum_skew, color='forestgreen', linewidth=2)
    
    # Mark the potential Origin and Terminus
    plt.scatter(min_pos, min_val, color='red', label=f'Min (Potential Ori): {min_pos}bp')
    plt.scatter(max_pos, max_val, color='blue', label=f'Max (Potential Ter): {max_pos}bp')

    plt.title(f"Cumulative GC Skew Plot (Window={WINDOW}, Step={STEP})")
    plt.xlabel("Genomic Position (bp)")
    plt.ylabel("Cumulative Skew")
    plt.axhline(0, color='black', linestyle='--', alpha=0.5)
    plt.legend()
    plt.grid(True, alpha=0.3)
    
    plt.show()

if __name__ == "__main__":
    main()
