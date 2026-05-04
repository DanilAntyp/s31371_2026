import random
import csv
from collections import Counter


NUCLEOTIDES = ("A", "C", "G", "T")
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
STOP_CODONS = {"TAA", "TAG", "TGA"}
DEFAULT_LINE_WIDTH = 80



def generate_sequence(length: int) -> str:
    """Returns a random DNA sequence of the specified length.

    Uses random.choices which samples *with replacement* from {A,C,G,T} with
    uniform probability — exactly what we want for a pseudo-random sequence.
    """
    return "".join(random.choices(NUCLEOTIDES, k=length))


def calculate_stats(sequence: str) -> dict:
    """Returns a dictionary of sequence statistics.

    Keys: "A", "C", "G", "T" (float values, %),
          "GC"               (float value,  %).

    The sequence passed in must NOT contain the inserted name — the name is a
    visual marker, not part of the biological sequence, so it must not affect
    composition or length.
    """
    n = len(sequence)
    if n == 0:
        # Defensive: avoid division by zero. Won't happen given input validation,
        # but the function should still behave sensibly if called directly.
        return {"A": 0.0, "C": 0.0, "G": 0.0, "T": 0.0, "GC": 0.0}

    # Counter is O(n) and slightly faster / clearer than four separate .count()
    counts = Counter(sequence.upper())
    stats = {nt: round(counts.get(nt, 0) / n * 100, 2) for nt in NUCLEOTIDES}
    stats["GC"] = round((counts.get("G", 0) + counts.get("C", 0)) / n * 100, 2)
    return stats


def insert_name(sequence: str, name: str) -> str:
    """Inserts a name at a random position in the sequence.

    The name is written in lowercase to make it visually distinguishable from
    the uppercase nucleotides. Inserted at a random index in [0, len(sequence)]
    (inclusive of both ends — name can land at the very start or very end).
    """
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name.lower() + sequence[pos:]


def format_fasta(seq_id: str,
                 description: str,
                 sequence: str,
                 line_width: int = DEFAULT_LINE_WIDTH) -> str:
    """Returns a formatted FASTA record as a single string.

    Format:
        >ID description
        <sequence wrapped to line_width characters per line>

    Description is optional; if empty, the header is just '>ID'.
    """
    header = f">{seq_id}" if not description else f">{seq_id} {description}"
    # Slice the sequence into fixed-width chunks. The last chunk may be shorter,
    # which is allowed by the FASTA convention.
    lines = [sequence[i:i + line_width] for i in range(0, len(sequence), line_width)]
    return header + "\n" + "\n".join(lines)


def validate_positive_int(prompt: str,
                          min_val: int = 1,
                          max_val: int = 100_000) -> int:
    """Gets an integer from the user in a range.

    On invalid input (non-integer or out of range) prints an error and re-asks
    instead of raising. Loop terminates only when a valid integer is supplied.
    """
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
