"""Compare three published examples at codon 7 of human HBB (NM_000518.5)."""

import argparse
import csv
import sys
from pathlib import Path

DATA = Path(__file__).with_name("hbb_examples.csv")
REFERENCE = "GAG"
FIRST_POSITION = 19
AMINO_ACIDS = {"GAG": "Glu", "GTG": "Val", "AAG": "Lys", "GAA": "Glu"}
COLUMNS = ("ClinVar ID", "Codon", "DNA", "From", "To", "Effect")


def compare_hbb(codon):
    """Return the DNA change, two amino acids and effect for a study codon."""
    if codon not in ("GTG", "AAG", "GAA"):
        raise ValueError("Choose GTG, AAG or GAA from this HBB exercise.")

    # All three examples differ from the reference at exactly one position.
    pairs = zip(REFERENCE, codon)
    for position, (before, after) in enumerate(pairs, start=FIRST_POSITION):
        if before != after:
            change = f"c.{position}{before}>{after}"
            break

    original = AMINO_ACIDS[REFERENCE]
    observed = AMINO_ACIDS[codon]
    effect = "synonymous" if original == observed else "missense"
    return change, original, observed, effect


def load_report():
    """Read the bundled records in file order and add the computed results."""
    rows = []
    with DATA.open(encoding="utf-8", newline="") as source:
        for record in csv.DictReader(source):
            codon = record["alternate_codon"]
            rows.append((record["clinvar_id"], codon, *compare_hbb(codon)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", action="store_true", help="Print the report as CSV.")
    args = parser.parse_args()
    rows = load_report()
    if args.csv:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    else:
        template = "{:<11} {:<6} {:<9} {:<5} {:<4} {}"
        print(template.format(*COLUMNS))
        for row in rows:
            print(template.format(*row))


if __name__ == "__main__":
    main()
