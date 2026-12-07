import argparse
import sys
import bisect

def parse_fai(fai_path):
    """Parses a .fai file to get chromosome/scaffold lengths."""
    scaffold_lengths = {}
    with open(fai_path, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                scaffold_lengths[parts[0]] = int(parts[1])
    return scaffold_lengths

def generate_custom_windows(scaffold_lengths, window_size):
    """
    Generates custom windows based on the specified rules:
    1. If the remaining part of a chromosome at the end is less than window_size,
       combine it with the previous one.
    2. If the chromosome is less than the required window, use the whole chromosome as a window.
    
    Returns a dictionary: {scaffold_name: [(start, end), ...], ...}
    """
    custom_windows = {}
    for scaffold, length in scaffold_lengths.items():
        windows_for_scaffold = []
        if length <= window_size:
            windows_for_scaffold.append((0, length))
        else:
            num_full_windows = length // window_size
            for i in range(num_full_windows):
                windows_for_scaffold.append((i * window_size, (i + 1) * window_size))
            
            remaining_length = length % window_size
            if remaining_length > 0:
                if remaining_length < window_size and len(windows_for_scaffold) > 0:
                    last_window_start, _ = windows_for_scaffold[-1]
                    windows_for_scaffold[-1] = (last_window_start, length)
                else:
                    windows_for_scaffold.append((num_full_windows * window_size, length))
        custom_windows[scaffold] = windows_for_scaffold
    return custom_windows

def analyze_features(gff_path, custom_windows, feature_type, filter_key=None, filter_values=None):
    """
    Analyzes features in custom windows, calculating both feature counts and base coverage.
    Returns two dictionaries: one for counts and one for covered bases.
    """
    window_counts = {scaffold: [0] * len(windows) for scaffold, windows in custom_windows.items()}
    window_coverage = {scaffold: [0] * len(windows) for scaffold, windows in custom_windows.items()}
    window_starts_map = {scaffold: [w[0] for w in windows] for scaffold, windows in custom_windows.items()}

    with open(gff_path, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue

            scaffold = parts[0]
            ftype = parts[2]
            
            if ftype == feature_type and scaffold in custom_windows:
                if filter_key and filter_values:
                    attributes_str = parts[8]
                    attributes = dict(pair.split('=', 1) for pair in attributes_str.split(';') if '=' in pair)
                    if attributes.get(filter_key) not in filter_values:
                        continue

                try:
                    feat_start = int(parts[3]) - 1
                    feat_end = int(parts[4])
                    window_starts = window_starts_map[scaffold]

                    count_idx = bisect.bisect_right(window_starts, feat_start) - 1
                    if count_idx >= 0:
                        win_start, win_end = custom_windows[scaffold][count_idx]
                        if feat_start >= win_start and feat_start < win_end:
                            window_counts[scaffold][count_idx] += 1

                    start_iter_idx = bisect.bisect_right(window_starts, feat_start) - 1
                    if start_iter_idx < 0:
                        start_iter_idx = 0 

                    for i in range(start_iter_idx, len(custom_windows[scaffold])):
                        win_start, win_end = custom_windows[scaffold][i]
                        if win_start >= feat_end:
                            break
                        
                        overlap_start = max(feat_start, win_start)
                        overlap_end = min(feat_end, win_end)
                        
                        if overlap_start < overlap_end:
                            window_coverage[scaffold][i] += (overlap_end - overlap_start)

                except (ValueError, IndexError) as e:
                    sys.stderr.write(f"Skipping malformed line: {line.strip()} | Error: {e}\n")

    return window_counts, window_coverage

def write_output(output_path, custom_windows, window_counts, window_coverage):
    """Writes the window analysis results to a file."""
    with open(output_path, 'w') as f:
        f.write("scaffold\tstart\tend\tcount\tbase_density\n")
        
        sorted_scaffolds = sorted(custom_windows.keys())

        for scaffold in sorted_scaffolds:
            windows = custom_windows[scaffold]
            counts = window_counts.get(scaffold, [])
            coverage = window_coverage.get(scaffold, [])
            
            for i, (win_start, win_end) in enumerate(windows):
                feature_count = counts[i]
                covered_bases = coverage[i]
                actual_win_len = win_end - win_start
                
                density = covered_bases / actual_win_len if actual_win_len > 0 else 0
                f.write(f"{scaffold}\t{win_start}\t{win_end}\t{feature_count}\t{density:.6f}\n")

def main():
    """Main function to parse arguments and run the script."""
    parser = argparse.ArgumentParser(
        description="Perform genomic window analysis, calculating both feature count and base density.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("-g", "--gff", required=True, help="Path to the input GFF3 or GTF file.")
    parser.add_argument("-f", "--fai", required=True, help="Path to the FASTA index (.fai) file.")
    parser.add_argument("-t", "--feature_type", required=True, help="The feature type to analyze (e.g., 'gene', 'CDS').")
    parser.add_argument("-w", "--window_size", required=True, type=int, help="Target size of genomic windows.")
    parser.add_argument("-o", "--output", required=True, help="Path to the output file.")
    parser.add_argument("--filter_attribute", help="Optional attribute to filter by, in 'key=value1,value2,...' format.")

    args = parser.parse_args()

    filter_key, filter_values = None, None
    if args.filter_attribute:
        if '=' not in args.filter_attribute:
            sys.exit("Error: --filter_attribute must be in 'key=value' format.")
        filter_key, filter_value_str = args.filter_attribute.split('=', 1)
        filter_values = filter_value_str.split(',')

    try:
        print("Parsing .fai file...")
        scaffold_lengths = parse_fai(args.fai)
        if not scaffold_lengths:
            sys.exit("Error: FAI file is empty or could not be parsed.")
        
        print("Generating custom windows...")
        custom_windows = generate_custom_windows(scaffold_lengths, args.window_size)

        filter_message = f" with filter '{args.filter_attribute}'" if args.filter_attribute else ""
        
        print(f"Analyzing '{args.feature_type}' features in custom {args.window_size}bp windows{filter_message}...")
        counts, coverage = analyze_features(args.gff, custom_windows, args.feature_type, filter_key, filter_values)
        
        print(f"Writing results to {args.output}...")
        write_output(args.output, custom_windows, counts, coverage)
        
        print("Done.")

    except FileNotFoundError as e:
        sys.exit(f"Error: Input file not found - {e}")
    except Exception as e:
        sys.exit(f"An unexpected error occurred: {e}")

if __name__ == "__main__":
    main()
