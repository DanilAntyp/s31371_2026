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

