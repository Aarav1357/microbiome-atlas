from __future__ import annotations

import csv
import math
from pathlib import Path


def read_abundance_table(path: str | Path) -> dict[str, dict[str, float]]:
    """Read taxon rows into sample -> {taxon: abundance}."""
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or "taxon" not in rows[0]:
        raise ValueError("Table must contain a 'taxon' column and at least one row")
    samples = [key for key in rows[0] if key != "taxon"]
    if not samples:
        raise ValueError("Table must have at least one sample column")
    profiles = {sample: {} for sample in samples}
    for row in rows:
        for sample in samples:
            value = float(row[sample])
            if value < 0:
                raise ValueError("Abundances must be non-negative")
            profiles[sample][row["taxon"]] = value
    return profiles


def normalize(profile: dict[str, float]) -> dict[str, float]:
    total = sum(profile.values())
    if total <= 0:
        raise ValueError("A sample has zero total abundance")
    return {taxon: value / total for taxon, value in profile.items()}


def shannon(profile: dict[str, float]) -> float:
    return -sum(p * math.log(p) for p in normalize(profile).values() if p)


def simpson(profile: dict[str, float]) -> float:
    return 1 - sum(p * p for p in normalize(profile).values())


def bray_curtis(a: dict[str, float], b: dict[str, float]) -> float:
    pa, pb = normalize(a), normalize(b)
    taxa = set(pa) | set(pb)
    return sum(abs(pa.get(t, 0) - pb.get(t, 0)) for t in taxa) / 2


def summarize(profiles: dict[str, dict[str, float]]) -> list[dict]:
    result = []
    for sample, profile in profiles.items():
        others = {name: bray_curtis(profile, other) for name, other in profiles.items() if name != sample}
        nearest = min(others, key=others.get) if others else "—"
        result.append({"sample": sample, "shannon": shannon(profile), "simpson": simpson(profile), "nearest": nearest, "nearest_distance": others.get(nearest, 0.0)})
    return sorted(result, key=lambda item: item["sample"])


def write_report(profiles: dict[str, dict[str, float]], destination: str | Path) -> None:
    lines = ["# Microbiome Community Report", "", "## Alpha diversity", "", "| Sample | Shannon | Simpson | Nearest community | Bray–Curtis |", "|---|---:|---:|---|---:|"]
    for row in summarize(profiles):
        lines.append(f"| {row['sample']} | {row['shannon']:.3f} | {row['simpson']:.3f} | {row['nearest']} | {row['nearest_distance']:.3f} |")
    lines.extend(["", "## Interpretation guide", "", "Higher Shannon and Simpson values indicate greater within-sample diversity. Lower Bray–Curtis values indicate more similar community composition. These summaries are descriptive and should be interpreted alongside study design and controls."])
    Path(destination).write_text("\n".join(lines) + "\n", encoding="utf-8")
