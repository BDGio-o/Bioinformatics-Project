"""Run the DNA alignment benchmark.

Run from the dataset folder with:
    python run_alignment_benchmark.py

Inputs:
    16S_reference_sequences.fasta
    16S_variants.fasta
    16S_variant_metadata.tsv
    16S_reference_db.*

Outputs:
    alignment_results.tsv
    alignment_runtime_summary.tsv
    blastn_results_raw.tsv
"""

import csv
import re
import shutil
import subprocess
import time
from pathlib import Path

from Bio.Align import PairwiseAligner


HERE = Path(__file__).resolve().parent
REFERENCES = HERE / "16S_reference_sequences.fasta"
VARIANTS = HERE / "16S_variants.fasta"
METADATA = HERE / "16S_variant_metadata.tsv"
BLAST_DB = HERE / "16S_reference_db"
BLAST_RAW = HERE / "blastn_results_raw.tsv"
RESULTS = HERE / "alignment_results.tsv"
RUNTIME_SUMMARY = HERE / "alignment_runtime_summary.tsv"

BLASTN_DEFAULT = Path(
    r"C:\Program Files\NCBI\blast-2.17.0+\bin\blastn.exe"
)

MATCH_SCORE = 1.0
MISMATCH_SCORE = -1.0
GAP_OPEN_SCORE = -2.0
GAP_EXTEND_SCORE = -0.5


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


def accession_from_header(header: str) -> str:
    match = re.search(r"(?:ref\|)?(NR_\d+\.\d+)", header)
    if not match:
        raise ValueError(f"Could not find accession in header: {header}")
    return match.group(1)


def build_aligner(mode: str) -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = MATCH_SCORE
    aligner.mismatch_score = MISMATCH_SCORE
    aligner.open_gap_score = GAP_OPEN_SCORE
    aligner.extend_gap_score = GAP_EXTEND_SCORE
    return aligner


def alignment_metrics(aligner: PairwiseAligner, query: str, reference: str) -> dict:
    alignment = aligner.align(query, reference)[0]
    coordinates = alignment.coordinates
    matches = 0
    mismatches = 0
    gaps = 0

    for column in range(coordinates.shape[1] - 1):
        q_start, q_end = coordinates[0, column : column + 2]
        r_start, r_end = coordinates[1, column : column + 2]
        q_length = int(q_end - q_start)
        r_length = int(r_end - r_start)

        if q_length and r_length:
            for q_base, r_base in zip(
                query[int(q_start) : int(q_end)],
                reference[int(r_start) : int(r_end)],
            ):
                if q_base == r_base:
                    matches += 1
                else:
                    mismatches += 1
        else:
            gaps += max(q_length, r_length)

    comparable = matches + mismatches
    identity = (100.0 * matches / comparable) if comparable else 0.0
    return {
        "score": alignment.score,
        "identity": identity,
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
    }


def blastn_path() -> str:
    found = shutil.which("blastn")
    if found:
        return found
    if BLASTN_DEFAULT.exists():
        return str(BLASTN_DEFAULT)
    raise FileNotFoundError("blastn.exe was not found on PATH or at its default path.")


def run_blastn(variant_path: Path) -> tuple[dict[str, dict], float]:
    executable = blastn_path()
    command = [
        executable,
        "-query",
        str(variant_path),
        "-db",
        str(BLAST_DB),
        "-outfmt",
        "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
        "-max_target_seqs",
        "5",
        "-max_hsps",
        "1",
        "-num_threads",
        "1",
        "-out",
        str(BLAST_RAW),
    ]
    start = time.perf_counter()
    subprocess.run(command, check=True)
    elapsed = time.perf_counter() - start

    hits = {}
    for line in BLAST_RAW.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) != 12:
            continue
        query_id = fields[0]
        subject_id = fields[1]
        subject_match = re.search(r"(NR_\d+\.\d+)", subject_id)
        if query_id in hits or not subject_match:
            continue
        hits[query_id] = {
            "top_reference": subject_match.group(1),
            "pident": fields[2],
            "alignment_length": fields[3],
            "mismatch": fields[4],
            "gapopen": fields[5],
            "evalue": fields[10],
            "bitscore": fields[11],
        }
    return hits, elapsed


def main() -> None:
    references = parse_fasta(REFERENCES)
    variants = parse_fasta(VARIANTS)
    metadata = {}
    with METADATA.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metadata[row["variant_id"]] = row

    reference_records = {
        accession_from_header(header): sequence for header, sequence in references
    }
    reference_order = list(reference_records)

    print(f"Loaded {len(reference_records)} references and {len(variants)} variants.")
    print("Running BLASTN against the local reference database...")
    blast_hits, blast_seconds = run_blastn(VARIANTS)

    nw = build_aligner("global")
    sw = build_aligner("local")
    output_rows = []
    nw_seconds = 0.0
    sw_seconds = 0.0

    for variant_id, variant_sequence in variants:
        row = metadata[variant_id]
        reference_index = int(variant_id.split("_", 1)[0][3:]) - 1
        true_reference = reference_order[reference_index]
        true_sequence = reference_records[true_reference]

        start = time.perf_counter()
        nw_scores = {
            accession: nw.score(variant_sequence, sequence)
            for accession, sequence in reference_records.items()
        }
        nw_seconds += time.perf_counter() - start
        nw_metrics = alignment_metrics(nw, variant_sequence, true_sequence)
        nw_top = max(nw_scores, key=nw_scores.get)

        start = time.perf_counter()
        sw_scores = {
            accession: sw.score(variant_sequence, sequence)
            for accession, sequence in reference_records.items()
        }
        sw_seconds += time.perf_counter() - start
        sw_metrics = alignment_metrics(sw, variant_sequence, true_sequence)
        sw_top = max(sw_scores, key=sw_scores.get)

        blast = blast_hits.get(variant_id, {})
        blast_top = blast.get("top_reference", "not_found")
        output_rows.append(
            {
                "variant_id": variant_id,
                "reference_accession": true_reference,
                "error_type": row["error_type"],
                "error_rate": row["error_rate"],
                "requested_events": row["requested_events"],
                "variant_length": row["variant_length"],
                "nw_score": f"{nw_metrics['score']:.3f}",
                "nw_identity": f"{nw_metrics['identity']:.3f}",
                "nw_mismatches": nw_metrics["mismatches"],
                "nw_gaps": nw_metrics["gaps"],
                "nw_top_reference": nw_top,
                "nw_correct_reference": int(nw_top == true_reference),
                "sw_score": f"{sw_metrics['score']:.3f}",
                "sw_identity": f"{sw_metrics['identity']:.3f}",
                "sw_mismatches": sw_metrics["mismatches"],
                "sw_gaps": sw_metrics["gaps"],
                "sw_top_reference": sw_top,
                "sw_correct_reference": int(sw_top == true_reference),
                "blast_top_reference": blast_top,
                "blast_correct_reference": int(blast_top == true_reference),
                "blast_pident": blast.get("pident", ""),
                "blast_alignment_length": blast.get("alignment_length", ""),
                "blast_mismatch": blast.get("mismatch", ""),
                "blast_gapopen": blast.get("gapopen", ""),
                "blast_evalue": blast.get("evalue", ""),
                "blast_bitscore": blast.get("bitscore", ""),
            }
        )

    fieldnames = list(output_rows[0])
    with RESULTS.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)

    query_count = len(variants)
    with RUNTIME_SUMMARY.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["method", "queries", "comparisons", "runtime_seconds", "average_ms_per_query"])
        writer.writerow(["Needleman-Wunsch", query_count, query_count * len(reference_records), f"{nw_seconds:.6f}", f"{1000 * nw_seconds / query_count:.6f}"])
        writer.writerow(["Smith-Waterman", query_count, query_count * len(reference_records), f"{sw_seconds:.6f}", f"{1000 * sw_seconds / query_count:.6f}"])
        writer.writerow(["BLASTN", query_count, query_count, f"{blast_seconds:.6f}", f"{1000 * blast_seconds / query_count:.6f}"])

    print(f"Saved detailed results: {RESULTS}")
    print(f"Saved runtime summary: {RUNTIME_SUMMARY}")
    print(f"Saved raw BLASTN output: {BLAST_RAW}")


if __name__ == "__main__":
    main()
