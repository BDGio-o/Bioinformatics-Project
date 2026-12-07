"""Generate reproducible 16S sequence variants for the alignment experiment.

Run from the project folder with:
    python dataset/generate_16S_variants.py

The script creates:
    dataset/16S_variants.fasta
    dataset/16S_variant_metadata.tsv
"""

import random
from pathlib import Path


INPUT_FASTA = Path(__file__).resolve().parent / "16S_reference_sequences.fasta"
OUTPUT_FASTA = Path(__file__).resolve().parent / "16S_variants.fasta"
OUTPUT_METADATA = Path(__file__).resolve().parent / "16S_variant_metadata.tsv"

SEED = 20261203
ERROR_LEVELS = (0.01, 0.05, 0.10, 0.20)
ERROR_TYPES = ("substitution", "insertion", "deletion", "sequencing_error")
BASES = "ACGT"


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    header = None
    parts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts).upper()))
            header = line[1:]
            parts = []
        else:
            parts.append(line)
    if header is not None:
        records.append((header, "".join(parts).upper()))
    return records


def choose_new_base(old_base: str, rng: random.Random) -> str:
    choices = [base for base in BASES if base != old_base]
    return rng.choice(choices)


def substitution_variant(sequence: str, events: int, rng: random.Random) -> str:
    bases = list(sequence)
    positions = rng.sample(range(len(bases)), min(events, len(bases)))
    for position in positions:
        bases[position] = choose_new_base(bases[position], rng)
    return "".join(bases)


def insertion_variant(sequence: str, events: int, rng: random.Random) -> str:
    result = sequence
    positions = sorted(rng.choices(range(len(result) + 1), k=events), reverse=True)
    for position in positions:
        result = result[:position] + rng.choice(BASES) + result[position:]
    return result


def deletion_variant(sequence: str, events: int, rng: random.Random) -> str:
    positions = set(rng.sample(range(len(sequence)), min(events, len(sequence) - 1)))
    return "".join(base for index, base in enumerate(sequence) if index not in positions)


def sequencing_error_variant(sequence: str, events: int, rng: random.Random) -> str:
    """Apply a mixture of substitution, insertion, and deletion errors."""
    result = list(sequence)
    for _ in range(events):
        if not result:
            result.append(rng.choice(BASES))
            continue
        operation = rng.choices(
            ("substitution", "insertion", "deletion"),
            weights=(0.70, 0.15, 0.15),
            k=1,
        )[0]
        position = rng.randrange(len(result))
        if operation == "substitution":
            result[position] = choose_new_base(result[position], rng)
        elif operation == "insertion":
            result.insert(position, rng.choice(BASES))
        else:
            result.pop(position)
    return "".join(result)


def make_variant(sequence: str, error_type: str, events: int, rng: random.Random) -> str:
    if error_type == "substitution":
        return substitution_variant(sequence, events, rng)
    if error_type == "insertion":
        return insertion_variant(sequence, events, rng)
    if error_type == "deletion":
        return deletion_variant(sequence, events, rng)
    return sequencing_error_variant(sequence, events, rng)


def main() -> None:
    if not INPUT_FASTA.exists():
        raise FileNotFoundError(
            f"Missing {INPUT_FASTA}. Run download_and_qc_16S.py first."
        )

    references = parse_fasta(INPUT_FASTA)
    rng = random.Random(SEED)
    fasta_lines = []
    metadata_lines = [
        "variant_id\treference_header\terror_type\terror_rate\t"
        "requested_events\tvariant_length\trandom_seed"
    ]

    for reference_index, (header, sequence) in enumerate(references, start=1):
        for error_type in ERROR_TYPES:
            for rate in ERROR_LEVELS:
                events = max(1, round(len(sequence) * rate))
                variant_id = (
                    f"ref{reference_index}_{error_type}_{int(rate * 100)}pct"
                )
                variant = make_variant(sequence, error_type, events, rng)
                fasta_lines.append(f">{variant_id}\n{variant}\n")
                metadata_lines.append(
                    f"{variant_id}\t{header}\t{error_type}\t{rate:.2f}\t"
                    f"{events}\t{len(variant)}\t{SEED}"
                )

    OUTPUT_FASTA.write_text("".join(fasta_lines), encoding="utf-8")
    OUTPUT_METADATA.write_text("\n".join(metadata_lines) + "\n", encoding="utf-8")
    print(f"Generated {len(fasta_lines)} variants from {len(references)} references.")
    print(f"Saved variants: {OUTPUT_FASTA}")
    print(f"Saved metadata: {OUTPUT_METADATA}")


if __name__ == "__main__":
    main()
