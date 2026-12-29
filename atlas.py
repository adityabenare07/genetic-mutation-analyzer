"""Build a reproducible, offline report of selected human HBB annotations.

The input consists of ClinVar identifiers and paired coding and protein labels.
This small parser deliberately accepts only the notation used in this study.
"""

import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "hbb_clinvar.csv"
FIELDS = ["variation_id", "transcript", "coding_hgvs", "protein_hgvs"]
TRANSCRIPT = "NM_000518.5"
CLINVAR = "https://www.ncbi.nlm.nih.gov/clinvar/variation/"
SUB = re.compile(r"c\.([1-9]\d{0,2})([ACGT])>([ACGT])")
INDEL = re.compile(r"c\.([1-9]\d{0,2})(?:_([1-9]\d{0,2}))?(delins|del|dup|ins)([ACGT]*)")
AA = r"(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)"
PROTEIN = re.compile(
    rf"p\.({AA})([1-9]\d{{0,2}})(?:_{AA}([1-9]\d{{0,2}}))?"
    rf"(=|Ter|fs|{AA}|del|dup|(?:delins|ins)(?:{AA})+)"
)
KINDS = {"del": "Deletion", "dup": "Duplication", "ins": "Insertion",
         "delins": "Deletion-insertion"}


def parse_dna(hgvs):
    """Return type, first coordinate, last coordinate and net length change."""
    if match := SUB.fullmatch(hgvs):
        pos, old, new = match.groups()
        start = end = int(pos)
        if old == new:
            raise ValueError("substitution has identical bases")
        kind, delta = "Substitution", 0
    elif match := INDEL.fullmatch(hgvs):
        left, right, op, bases = match.groups()
        start, end = int(left), int(right or left)
        if right and start >= end:
            raise ValueError("coordinates must increase")
        if bool(bases) != (op in {"ins", "delins"}):
            raise ValueError("unexpected or absent inserted bases")
        if op == "ins" and end != start + 1:
            raise ValueError("insertion needs adjacent flanks")
        width = end - start + 1
        delta = {"del": -width, "dup": width, "ins": len(bases),
                 "delins": len(bases) - width}[op]
        kind = KINDS[op]
    else:
        raise ValueError(f"unsupported coding label {hgvs!r}")
    if not 4 <= start <= end <= 441:
        raise ValueError("study excludes start, stop and noncoding positions")
    return kind, start, end, delta


def parse_protein(hgvs):
    """Group a reported protein label. This does not predict protein effects."""
    match = PROTEIN.fullmatch(hgvs)
    if not match:
        raise ValueError(f"unsupported protein label {hgvs!r}")
    original, first, last, change = match.groups()
    position = int(first)
    if not 2 <= position <= 147 or (last and not position < int(last) <= 147):
        raise ValueError("protein span outside the study or reversed")
    if original == change:
        raise ValueError("use = for an unchanged amino acid")
    if change.startswith(("del", "dup", "ins")):
        effect = "Protein indel"
    else:
        if last:
            raise ValueError("unexpected protein range")
        effect = {"=": "Synonymous", "fs": "Frameshift", "Ter": "Stop gained"}.get(
            change, "Missense"
        )
    return position, effect


def annotate(row):
    """Join DNA features to reported protein labels, checking coordinate consistency."""
    if row["transcript"] != TRANSCRIPT:
        raise ValueError("expected HBB transcript " + TRANSCRIPT)
    vid = row["variation_id"]
    if not re.fullmatch(r"[1-9][0-9]{0,9}", vid):
        raise ValueError("invalid ClinVar variation ID")
    kind, start, end, delta = parse_dna(row["coding_hgvs"])
    pos, effect = parse_protein(row["protein_hgvs"])
    base = None
    if kind == "Substitution":
        codon, offset = divmod(start - 1, 3)
        if codon + 1 != pos:
            raise ValueError("DNA and protein coordinates disagree for a substitution")
        if effect not in {"Missense", "Synonymous", "Stop gained"}:
            raise ValueError("unexpected protein label for a substitution")
        base = offset + 1
    # These are cross-checks, not corrections to the source annotations.
    flag = ""
    if delta % 3 and effect == "Stop gained":
        flag = "Non-triplet change with a stop label"
    elif (delta % 3 != 0) != (effect == "Frameshift"):
        flag = "Review length and protein label"
    return {**row, "dna_type": kind, "coding_start": start, "coding_end": end,
            "net_bases": delta, "codon_base": base, "protein_position": pos,
            "protein_label": effect, "review_note": flag,
            "clinvar_url": f"{CLINVAR}{vid}/"}


def read_records(path=DATA):
    """Fail visibly on duplicate, malformed or out-of-scope records."""
    records, ids, changes = [], set(), set()
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != FIELDS:
            raise ValueError(f"expected column order {FIELDS}")
        for row in reader:
            try:
                if None in row or not all(row.values()):
                    raise ValueError("missing or extra fields")
                if row["variation_id"] in ids or row["coding_hgvs"] in changes:
                    raise ValueError("duplicate variation ID or coding change")
                records.append(annotate(row))
                ids.add(row["variation_id"])
                changes.add(row["coding_hgvs"])
            except ValueError as exc:
                raise ValueError(f"line {reader.line_num}: {exc}") from exc
    if not records:
        raise ValueError("no records")
    return sorted(records, key=lambda r: (r["coding_start"], r["coding_hgvs"]))


def summarize(records):
    """Count each variation ID once. Codon positions apply to substitutions only."""
    subs = [r for r in records if r["codon_base"] is not None]
    def counts(rows, field):
        return dict(sorted(Counter(r[field] for r in rows).items()))
    return {
        "records": len(records),
        "dna_types": counts(records, "dna_type"),
        "protein_labels": counts(records, "protein_label"),
        "substitutions_by_codon_base": {
            str(base): counts([r for r in subs if r["codon_base"] == base], "protein_label")
            for base in (1, 2, 3)
        },
        "non_triplet_changes": sum(r["net_bases"] % 3 != 0 for r in records),
        "review_ids": [r["variation_id"] for r in records if r["review_note"]],
    }


def draw_summary(stats):
    """Return an accessible SVG for the GitHub overview, with raw counts."""
    matrix = stats["substitutions_by_codon_base"]
    n = stats["dna_types"].get("Substitution", 0)
    total = sum(row.get("Synonymous", 0) for row in matrix.values())
    third = matrix["3"].get("Synonymous", 0)
    categories = [("Synonymous", "#087d75"), ("Missense", "#425f9d"), ("Stop gained", "#bb532d")]
    peak = max([1] + [sum(row.values()) for row in matrix.values()])
    title = f"{third} of {total} synonymous changes occur at the third base"
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="405" viewBox="0 0 1000 405" role="img" aria-labelledby="title detail">',
        f'<title id="title">{title}</title>',
        f'<desc id="detail">Counts by codon position in {n} selected HBB substitutions. Each bar segment is labelled with its count.</desc>',
        '<rect width="1000" height="405" fill="#f5f7f8" rx="17"/>',
        '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#122e42">',
        f'<text x="40" y="43" font-size="16" letter-spacing="2" font-weight="bold" fill="#087d75">HBB   /   {n} SINGLE-BASE SUBSTITUTIONS</text>',
        f'<text x="40" y="91" font-weight="bold" font-size="29">{title}</text>',
    ]
    for x, (label, color) in zip((41, 258, 436), categories):
        svg.append(f'<rect x="{x}" y="118" width="18" height="18" rx="4" fill="{color}"/>')
        svg.append(f'<text x="{x+28}" y="133" font-size="18">{label}</text>')
    svg.append('<text x="949" y="133" text-anchor="end" font-size="17" fill="#41596a">Total</text>')
    for i, (base, counts) in enumerate(matrix.items()):
        y, x = 162 + i * 62, 176
        svg.append(f'<text x="40" y="{y+28}" font-size="19">Base {base}</text>')
        for label, color in categories:
            value = counts.get(label, 0)
            if value:
                width = 699 * value / peak
                svg.append(f'<rect x="{x:.2f}" y="{y}" width="{width:.2f}" height="44" fill="{color}"/>')
                svg.append(f'<text x="{x+width/2:.2f}" y="{y+29}" text-anchor="middle" font-weight="bold" font-size="17" fill="white">{value}</text>')
                x += width
        svg.append(f'<text x="944" y="{y+29}" font-size="20" font-weight="bold" text-anchor="end">{sum(counts.values())}</text>')
    svg.append('<text x="40" y="375" font-size="16" fill="#41596a">Source: NCBI ClinVar, transcript NM_000518.5. Counts describe this selected sample only.</text></g></svg>')
    return "\n".join(svg) + "\n"


def build(out_dir, source=DATA):
    records = read_records(source)
    stats = summarize(records)
    template = (ROOT / "explorer_template.html.in").read_text(encoding="utf-8")
    if template.count("__HBB_DATA__") != 1:
        raise ValueError("expected exactly one data slot in the HTML template")
    payload = json.dumps(records, ensure_ascii=True, separators=(",", ":")).replace("<", r"\u003c")
    report = template.replace("__HBB_DATA__", payload)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "hbb_annotated.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    for name, body in [("HBB_Explorer.html", report), ("hbb_summary.svg", draw_summary(stats)),
                       ("summary.json", json.dumps(stats, indent=2) + "\n")]:
        (out_dir / name).write_bytes(body.encode("utf-8"))
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build"), help="Output folder")
    parser.add_argument("--input", type=Path, default=DATA, help="CSV of selected HBB labels")
    args = parser.parse_args()
    try:
        print(json.dumps(build(args.out, args.input), indent=2))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
