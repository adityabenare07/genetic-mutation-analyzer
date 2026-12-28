# Genetic Mutation Analyzer

Can a single DNA letter change while the amino acid stays the same? This Python exercise compares three published variants at codon 7 of the human *HBB* gene. The result depends on which codon the change produces.

[Open the guided notebook in Google Colab](https://colab.research.google.com/github/adityabenare07/genetic-mutation-analyzer/blob/main/HBB_Mutation_Analyzer_Day1.ipynb) · [View the notebook on GitHub](./HBB_Mutation_Analyzer_Day1.ipynb)

## One codon, three outcomes

The reference codon is **GAG** on transcript `NM_000518.5`. Its three letters are at coding DNA positions 19, 20 and 21. Read each row independently against the reference. Bold letters mark the change.

| ClinVar record | 19 | 20 | 21 | DNA change | Amino acid | Effect |
|:--|:--:|:--:|:--:|:--|:--|:--|
| Reference | G | A | G | — | Glu | — |
| [15333 · HbS](https://www.ncbi.nlm.nih.gov/clinvar/variation/15333/) | G | **T** | G | `c.20A>T` | Glu → Val | Missense |
| [15126 · HbC](https://www.ncbi.nlm.nih.gov/clinvar/variation/15126/) | **A** | A | G | `c.19G>A` | Glu → Lys | Missense |
| [933190](https://www.ncbi.nlm.nih.gov/clinvar/variation/933190/) | G | A | **A** | `c.21G>A` | Glu → Glu | Synonymous |

**Why the last row matters**  
GAG and GAA both encode glutamic acid (Glu). The DNA differs, yet the amino acid stays the same. The other two examples replace glutamic acid with valine (Val) or lysine (Lys).

## Run locally

The script and tests use only the Python standard library. With Python 3.9 or later, open a terminal in the project folder and run these commands.

```bash
python hbb_analyzer.py
python -m unittest -v
```

To save the results as a CSV file, run `python hbb_analyzer.py --csv > report.csv`. The notebook includes the same examples and uses pandas for its table and filtering exercise.

## How the code works

1. [Read three records](./hbb_examples.csv) containing the ClinVar ID and alternate codon.
2. [Compare each pair of letters](./hbb_analyzer.py) with `zip`. Start counting at 19 with `enumerate` so the output uses the correct coding DNA position.
3. Look up the amino acids and classify the change as missense or synonymous.
4. [Check the results](./test_hbb_analyzer.py) against the published examples. The tests also cover unsupported input, record IDs and CSV output.

## Data and scope

The alternate codons were reconstructed from the three ClinVar substitutions linked above. [Cook et al. (2013)](https://pubmed.ncbi.nlm.nih.gov/23297836/) describe the HbS and HbC codon changes. The records are bundled so a local run needs no network connection.

This first version covers only the three listed substitutions at one codon. It does not analyze patient samples, estimate population frequencies, handle insertions or deletions, or provide a clinical interpretation.
