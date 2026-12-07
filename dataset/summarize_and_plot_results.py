"""Summarize alignment results and create report figures.

Run from the dataset folder with:
    python summarize_and_plot_results.py

Outputs:
    accuracy_summary.tsv
    accuracy_by_error_type.png
    identity_by_error_type.png
    runtime_comparison.png
"""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "alignment_results.tsv"
RUNTIME = HERE / "alignment_runtime_summary.tsv"
SUMMARY = HERE / "accuracy_summary.tsv"

ERROR_TYPES = ["substitution", "insertion", "deletion", "sequencing_error"]
ERROR_LABELS = {
    "substitution": "Substitution",
    "insertion": "Insertion",
    "deletion": "Deletion",
    "sequencing_error": "Mixed sequencing error",
}
ERROR_RATES = [0.01, 0.05, 0.10, 0.20]
COLORS = {"NW": "#1f77b4", "SW": "#ff7f0e", "BLASTN": "#2ca02c"}


def read_results() -> dict:
    grouped = defaultdict(list)
    with RESULTS.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["error_type"], float(row["error_rate"]))
            grouped[key].append(row)
    return grouped


def mean(rows: list[dict], field: str) -> float:
    values = [float(row[field]) for row in rows if row.get(field, "") not in ("", None)]
    return sum(values) / len(values) if values else float("nan")


def proportion(rows: list[dict], field: str) -> float:
    return 100.0 * sum(int(row[field]) for row in rows) / len(rows)


def build_summary(grouped: dict) -> list[dict]:
    output = []
    for error_type in ERROR_TYPES:
        for rate in ERROR_RATES:
            rows = grouped[(error_type, rate)]
            output.append(
                {
                    "error_type": error_type,
                    "error_rate": f"{rate:.2f}",
                    "error_percent": f"{rate * 100:.0f}",
                    "total": len(rows),
                    "nw_accuracy": f"{proportion(rows, 'nw_correct_reference'):.2f}",
                    "sw_accuracy": f"{proportion(rows, 'sw_correct_reference'):.2f}",
                    "blast_accuracy": f"{proportion(rows, 'blast_correct_reference'):.2f}",
                    "nw_identity_mean": f"{mean(rows, 'nw_identity'):.3f}",
                    "sw_identity_mean": f"{mean(rows, 'sw_identity'):.3f}",
                    "blast_identity_mean": f"{mean(rows, 'blast_pident'):.3f}",
                }
            )
    return output


def write_summary(rows: list[dict]) -> None:
    with SUMMARY.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def plot_metric(summary: list[dict], metric_fields: dict, ylabel: str, output: Path, ylim: tuple[float, float]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    for axis, error_type in zip(axes.flat, ERROR_TYPES):
        rows = [row for row in summary if row["error_type"] == error_type]
        x = [float(row["error_percent"]) for row in rows]
        for label, field in metric_fields.items():
            y = [float(row[field]) for row in rows]
            axis.plot(x, y, marker="o", linewidth=2, label=label, color=COLORS[label])
        axis.set_title(ERROR_LABELS[error_type])
        axis.set_xticks([1, 5, 10, 20])
        axis.set_ylim(*ylim)
        axis.grid(alpha=0.25)
        axis.set_xlabel("Introduced errors (%)")
        axis.set_ylabel(ylabel)
    axes[0, 0].legend(loc="best")
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_runtime() -> None:
    methods = []
    seconds = []
    with RUNTIME.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            methods.append(row["method"])
            seconds.append(float(row["runtime_seconds"]))
    fig, axis = plt.subplots(figsize=(7, 5))
    bars = axis.bar(methods, seconds, color=[COLORS["NW"], COLORS["SW"], COLORS["BLASTN"]])
    axis.set_ylabel("Total runtime (seconds)")
    axis.set_title("Runtime for 80 test variants")
    axis.grid(axis="y", alpha=0.25)
    for bar, value in zip(bars, seconds):
        axis.text(bar.get_x() + bar.get_width() / 2, value, f"{value:.2f}s", ha="center", va="bottom")
    fig.tight_layout()
    fig.savefig(HERE / "runtime_comparison.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    grouped = read_results()
    summary = build_summary(grouped)
    write_summary(summary)
    plot_metric(
        summary,
        {"NW": "nw_accuracy", "SW": "sw_accuracy", "BLASTN": "blast_accuracy"},
        "Correct reference identification (%)",
        HERE / "accuracy_by_error_type.png",
        (0, 105),
    )
    plot_metric(
        summary,
        {"NW": "nw_identity_mean", "SW": "sw_identity_mean", "BLASTN": "blast_identity_mean"},
        "Mean sequence identity (%)",
        HERE / "identity_by_error_type.png",
        (0, 105),
    )
    plot_runtime()
    print(f"Saved summary: {SUMMARY}")
    print(f"Saved figure: {HERE / 'accuracy_by_error_type.png'}")
    print(f"Saved figure: {HERE / 'identity_by_error_type.png'}")
    print(f"Saved figure: {HERE / 'runtime_comparison.png'}")


if __name__ == "__main__":
    main()
