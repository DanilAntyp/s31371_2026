import random
import csv
from collections import Counter


NUCLEOTIDES = ("A", "C", "G", "T")
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
STOP_CODONS = {"TAA", "TAG", "TGA"}
DEFAULT_LINE_WIDTH = 80



def generate_sequence(length: int) -> str:
    """Returns a random DNA sequence of the specified length."""
    return "".join(random.choices(NUCLEOTIDES, k=length))


def calculate_stats(sequence: str) -> dict:
    """Returns a dictionary of sequence statistics.
    """
    n = len(sequence)
    if n == 0:
        return {"A": 0.0, "C": 0.0, "G": 0.0, "T": 0.0, "GC": 0.0}

    counts = Counter(sequence.upper())
    stats = {nt: round(counts.get(nt, 0) / n * 100, 2) for nt in NUCLEOTIDES}
    stats["GC"] = round((counts.get("G", 0) + counts.get("C", 0)) / n * 100, 2)
    return stats


def insert_name(sequence: str, name: str) -> str:
    """Inserts a name at a random position in the sequence."""
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name.lower() + sequence[pos:]


def format_fasta(seq_id: str,
                 description: str,
                 sequence: str,
                 line_width: int = DEFAULT_LINE_WIDTH) -> str:
    """Returns a formatted FASTA record as a single string.
    Description is optional; if empty, the header is just '>ID'."""
    header = f">{seq_id}" if not description else f">{seq_id} {description}"
    lines = [sequence[i:i + line_width] for i in range(0, len(sequence), line_width)]
    return header + "\n" + "\n".join(lines)


def validate_positive_int(prompt: str,
                          min_val: int = 1,
                          max_val: int = 100_000) -> int:
    """Gets an integer from the user in a range.    """
    err = f"Error: value must be an integer in the range [{min_val}, {max_val}]."
    while True:
        raw = input(prompt)
        try:
            value = int(raw)
        except ValueError:
            print(err)
            continue
        if min_val <= value <= max_val:
            return value
        print(err)

def validate_id(prompt: str) -> str:
    """Reads a FASTA ID from stdin. Re-prompts if empty or contains whitespace."""
    while True:
        seq_id = input(prompt)
        if not seq_id:
            print("Error: ID cannot be empty.")
            continue
        if any(c.isspace() for c in seq_id):
            print("Error: ID cannot contain whitespace.")
            continue
        return seq_id


def validate_name(prompt: str) -> str:
    """Reads a name. Allows letters only (so it doesn't get confused for nucleotides
    in a downstream parser). Re-prompts on empty input or whitespace."""
    while True:
        name = input(prompt).strip()
        if not name:
            print("Error: name cannot be empty.")
            continue
        if not name.isalpha():
            print("Error: name should contain letters only (no spaces, digits, or punctuation).")
            continue
        return name



# -----Motif search
def find_motif(sequence: str, motif: str) -> list:
    """Find all 1-indexed positions where `motif` occurs in `sequence`."""
    positions = []
    motif = motif.upper()
    seq = sequence.upper()
    if not motif:
        return positions
    start = 0
    while True:
        idx = seq.find(motif, start)
        if idx == -1:
            break
        positions.append(idx + 1)
        start = idx + 1
    return positions


# -----Complement / reverse complement
def complementary(sequence: str) -> str:
    """Return the complementary DNA strand (A<->T, C<->G), 5'->3' direction"""
    return "".join(COMPLEMENT[n] for n in sequence.upper())


def reverse_complementary(sequence: str) -> str:
    """Return the reverse complementary strand. This is what you usually want
    when looking at the opposite strand in 5'->3' orientation."""
    return complementary(sequence)[::-1]


# -----Sliding-window GC analysis
def sliding_window_gc(sequence: str, window: int, step: int = 1) -> list:
    """Compute GC% over a sliding window of size `window` advancing by `step`."""
    results = []
    seq = sequence.upper()
    if window <= 0 or step <= 0 or window > len(seq):
        return results
    for i in range(0, len(seq) - window + 1, step):
        sub = seq[i:i + window]
        gc = (sub.count("G") + sub.count("C")) / window * 100
        results.append((i + 1, round(gc, 2)))
    return results


def write_sliding_csv(results: list, csv_path: str) -> None:
    """Write sliding-window results to a CSV file with the required columns."""
    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["start_position", "gc_content"])
        writer.writerows(results)


# ----- Open Reading Frame (ORF) detection
def find_orfs(sequence: str, min_length: int = 30) -> list:
    """Find ORFs in the three forward reading frames."""
    orfs = []
    seq = sequence.upper()
    for frame in range(3):
        i = frame
        while i <= len(seq) - 3:
            if seq[i:i + 3] == "ATG":
                j = i + 3
                found_stop = False
                while j <= len(seq) - 3:
                    if seq[j:j + 3] in STOP_CODONS:
                        length = (j + 3) - i
                        if length >= min_length:
                            orfs.append({
                                "frame": frame + 1,
                                "start": i + 1,
                                "end": j + 3,
                                "length": length,
                            })
                        found_stop = True
                        i = j + 3
                        break
                    j += 3
                if not found_stop:
                    i += 3
            else:
                i += 3
    return orfs



def print_stats(stats: dict, n: int) -> None:
    print(f"\nSequence statistics (n={n}):")
    print(f"A: {stats['A']:.2f}%")
    print(f"C: {stats['C']:.2f}%")
    print(f"G: {stats['G']:.2f}%")
    print(f"T: {stats['T']:.2f}%")
    print(f"GC-content: {stats['GC']:.2f}%")


def write_fasta_file(path: str, records: list) -> None:
    with open(path, "w") as f:
        f.write("\n\n".join(records))
        f.write("\n")

def main():
    print("=== DNA FASTA Generator ===")

    batch_mode = input("Generate multiple sequences (multi-FASTA)? (y/N): ").strip().lower() in ("y", "yes")
    n_seqs = validate_positive_int("Number of sequences: ", 1, 1000) if batch_mode else 1

    length = validate_positive_int("Enter sequence length: ")

    if batch_mode:
        base_id = validate_id("Enter base sequence ID (sequences will be ID_001, ID_002, ...): ")
    else:
        base_id = validate_id("Enter sequence ID: ")

    description = input("Enter a description of the sequence: ")  # may be empty
    name = validate_name("Enter your name: ")

    pure_seqs = []
    display_seqs = []
    ids = []

    for k in range(n_seqs):
        sid = f"{base_id}_{k + 1:03d}" if batch_mode else base_id
        pure = generate_sequence(length)
        with_name = insert_name(pure, name)
        ids.append(sid)
        pure_seqs.append(pure)
        display_seqs.append(with_name)

    records = [
        format_fasta(sid, description, seq)
        for sid, seq in zip(ids, display_seqs)
    ]


    primary_seq = pure_seqs[0]
    primary_id = ids[0]

    motif = input("Enter a motif to search for (or leave empty to skip): ").strip()
    if motif:
        if not all(c.upper() in "ACGT" for c in motif):
            print("Warning: motif contains non-ACGT characters; searching anyway.")
        positions = find_motif(primary_seq, motif)
        if positions:
            print(f"Motif '{motif.upper()}' found at {len(positions)} position(s) (1-indexed): {positions}")
        else:
            print(f"Motif '{motif.upper()}' not found in {primary_id}.")

    add_comp = input("Add complement / reverse-complement records to FASTA? (y/N): ").strip().lower() in ("y", "yes")
    if add_comp:
        comp = complementary(primary_seq)
        revcomp = reverse_complementary(primary_seq)
        records.append(format_fasta(f"{primary_id}_complement", "complementary strand", comp))
        records.append(format_fasta(f"{primary_id}_revcomp", "reverse complementary strand", revcomp))

    do_window = input("Run sliding-window GC analysis (writes CSV)? (y/N): ").strip().lower() in ("y", "yes")
    if do_window:
        # Window must fit inside the sequence. Cap upper bound at length.
        window = validate_positive_int(f"Window size [1, {length}]: ", 1, length)
        win_results = sliding_window_gc(primary_seq, window, step=1)
        csv_path = f"{primary_id}_gc_window.csv"
        write_sliding_csv(win_results, csv_path)
        print(f"Sliding-window GC data ({len(win_results)} rows) saved to: {csv_path}")

    do_orf = input("Search for ORFs? (y/N): ").strip().lower() in ("y", "yes")
    if do_orf:
        min_len = validate_positive_int(f"Minimum ORF length in nt [3, {length}]: ", 3, length)
        orfs = find_orfs(primary_seq, min_len)
        if orfs:
            print(f"Found {len(orfs)} ORF(s) on the forward strand:")
            for o in orfs:
                print(f"  Frame {o['frame']}: positions {o['start']}-{o['end']} (length {o['length']} nt)")
        else:
            print("No ORFs found at the specified minimum length.")


    fasta_path = f"{base_id}.fasta"
    write_fasta_file(fasta_path, records)
    print(f"\nSequence saved to file: {fasta_path}")

    if batch_mode:
        for sid, pure in zip(ids, pure_seqs):
            print(f"\n--- {sid} ---")
            print_stats(calculate_stats(pure), len(pure))
    else:
        print_stats(calculate_stats(primary_seq), len(primary_seq))


if __name__ == "__main__":
    main()