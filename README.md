# HBB Variant Atlas

**How much can a DNA position or a change in length tell us about a protein label?** This Python project compares 126 selected human *HBB* variants from NCBI ClinVar. It tests two common shortcuts against the published protein descriptions and traces each exception back to the original record.

[Open the analysis in Colab](https://colab.research.google.com/github/adityabenare07/genetic-mutation-analyzer/blob/main/HBB_Analysis.ipynb) · [View the results table](./hbb_annotated.csv) · [Download the project](https://github.com/adityabenare07/genetic-mutation-analyzer/archive/refs/heads/main.zip)

![Among 66 substitutions, 25 of the 28 synonymous changes occur at base three and three occur at base one.](./hbb_summary.svg)

## Two findings

**1. Codon position alone misses nine cases.** Among the 66 substitutions, a rule that labels only changes at base three as synonymous misses three first-base changes and incorrectly labels six third-base changes. The three first-base examples all retain leucine. See [c.85C>T](https://www.ncbi.nlm.nih.gov/clinvar/variation/879840/), [c.265C>T](https://www.ncbi.nlm.nih.gov/clinvar/variation/2828894/) and [c.274C>T](https://www.ncbi.nlm.nih.gov/clinvar/variation/439144/).

**2. Two duplications carry a stop label.** Of 45 changes whose net length is not divisible by three, 43 have a frameshift protein description. The other two, [c.129dup](https://www.ncbi.nlm.nih.gov/clinvar/variation/869297/) and [c.417dup](https://www.ncbi.nlm.nih.gov/clinvar/variation/869317/), have immediate stop descriptions. [HGVS guidance](https://hgvs-nomenclature.org/main/recommendations/protein/frameshift/) explains this convention. The report preserves both published labels and flags the rows for review.

## Explore the records

Open **HBB_Explorer.html** from the extracted ZIP in a browser. The dashboard works offline. Switch between DNA type and codon position, select a count to inspect its records, or search by ClinVar ID, DNA change or protein label. Export CSV saves every row matching the filters, across all pages. Source links open ClinVar online.

The [analysis notebook](./HBB_Analysis.ipynb) uses pandas to verify coordinates and compare the two denominators. The [original three-record exercise](./HBB_Mutation_Analyzer_Day1.ipynb) and its [script](./hbb_analyzer.py) remain available for a shorter introduction.

## Reproduce the analysis

Use Python 3.10 or later. The command-line report and tests run offline with the standard library. Only the notebooks need pandas.

```bash
python atlas.py --out build
python -m unittest -v
```

The first command rebuilds the [annotated CSV](./hbb_annotated.csv), [JSON summary](./summary.json), [chart](./hbb_summary.svg) and [offline explorer](./HBB_Explorer.html) in a new output folder. The tests compare regenerated outputs with the files in the repository and check that the three original records agree with the expanded analysis.

### Method

1. [Read the four source fields](./hbb_clinvar.csv) and check the schema, transcript version, ID format, coordinates and duplicate rows.
2. [Parse supported HGVS descriptions](./atlas.py) for substitutions, deletions, duplications, insertions and deletion-insertions. For a deletion or duplication, count both endpoints. For an insertion, count the inserted bases only.
3. For single-base substitutions, compute the within-codon position from the one-based DNA coordinate and check the codon number against the reported protein position. Leave this field blank for other DNA changes.
4. Group the reported protein descriptions by notation. The protein indel group includes protein deletions, insertions, duplications and replacements. Compare the net length change with the reported label and retain review notes.
5. [Check the data and outputs](./test_atlas.py), including malformed inputs, immediate stops, first-position synonymous changes and agreement with the introductory exercise.

## Data and limits

The input is a fixed teaching sample assembled on 29 December 2026 from public [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) records. The transcript is **NM_000518.5**. Each row contains one Variation ID, transcript, coding HGVS and protein HGVS. The annotated table links every ID to its source. The HbC coding label uses the NM_000518.5 transcript mapping in [record 15126](https://www.ncbi.nlm.nih.gov/clinvar/variation/15126/).

Searches targeted synonymous, missense, stop, frameshift, insertion and in-frame deletion descriptions, plus HbC, HbS and HbE. Selection required paired, supported coding and protein labels. The sample excludes ambiguous bases, start and stop codon changes, intronic changes and noncoding positions. Search terms influence the mix of records. Counts describe this sample only and cannot establish prevalence, disease risk or predictive performance.

This is an annotation study. It does not call variants from reads, translate novel sequences, assess splicing or classify pathogenicity. The parser covers the notation used here and checks structural consistency. See [ClinVar's data use guidance](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) for limitations.
