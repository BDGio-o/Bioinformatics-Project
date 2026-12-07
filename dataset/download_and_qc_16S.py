"""Download the approved NCBI 16S rRNA records and perform basic QC.

Run from the project folder with:
    python dataset/download_and_qc_16S.py
"""

import os
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen


RECORDS = {
    "Bacillus_subtilis": "NR_102783.2",
    "Bacteroides_fragilis": "NR_074784.2",
    "Mycobacterium_tuberculosis": "NR_102810.2",
    "Pseudomonas_aeruginosa": "NR_026078.1",
    "Staphylococcus_aureus": "NR_118997.2",
}

OUTPUT_DIR = Path(__file__).resolve().parent
FASTA_PATH = OUTPUT_DIR / "16S_reference_sequences.fasta"
QC_PATH = OUTPUT_DIR / "16S_qc.tsv"


def fetch_fasta(accessions: list[str]) -> str:
    email = os.environ.get("NCBI_EMAIL", "your_email@example.com")
    params = urlencode(
        {
            "db": "nuccore",
            "id": ",".join(accessions),
            "rettype": "fasta",
            "retmode": "text",
            "tool": "bioinformatics_course_project",
            "email": email,
        }
    )
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}"
    request = Request(
        url,
        headers={
            "User-Agent": f"BioinformaticsCourseProject/1.0 {email}"
        },
    )
    with urlopen(request, timeout=60) as response:
        return response.read().decode("utf-8")


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records = []
    header = None
    sequence_parts = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(sequence_parts).upper()))
            header = line[1:]
            sequence_parts = []
        else:
            sequence_parts.append(line)
    if header is not None:
        records.append((header, "".join(sequence_parts).upper()))
    return records


def main() -> None:
    print("Downloading approved 16S records from NCBI...")
    fasta_text = fetch_fasta(list(RECORDS.values()))
    FASTA_PATH.write_text(fasta_text, encoding="utf-8")

    parsed = parse_fasta(fasta_text)
    allowed = set("ACGTN")
    rows = ["sample\taccession\tlength\tinvalid_characters\tstatus"]

    accession_to_name = {accession: name for name, accession in RECORDS.items()}
    for index, (header, sequence) in enumerate(parsed):
        accession = next(
            (value for value in RECORDS.values() if value.split(".")[0] in header),
            list(RECORDS.values())[index] if index < len(RECORDS) else "unknown",
        )
        sample = accession_to_name.get(accession, f"record_{index + 1}")
        invalid = sorted(set(sequence) - allowed)
        status = "PASS" if sequence and not invalid else "CHECK"
        rows.append(
            f"{sample}\t{accession}\t{len(sequence)}\t"
            f"{','.join(invalid) if invalid else 'none'}\t{status}"
        )

    QC_PATH.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"Saved FASTA: {FASTA_PATH}")
    print(f"Saved QC table: {QC_PATH}")
    print("\nQC results:")
    print("\n".join(rows))


if __name__ == "__main__":
    main()
