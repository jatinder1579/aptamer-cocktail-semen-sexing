# Aptamer cocktail semen sexing — analysis scripts

[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.ijbiomac.2026.150202-blue)](https://doi.org/10.1016/j.ijbiomac.2026.150202)

These are the Python scripts I used for the NUPACK and statistical analyses
in our paper:

> Rani R., Chera J.S., Mathur M., Choudhary M., Prajapati S.N., Singh S.K., Kaushik J.K., Mohanty A.K., Kumar S. (2026). *A cocktail of structurally diverse single stranded DNA aptamers outperforms individual aptamers in sex sorting of bovine semen.* International Journal of Biological Macromolecules, 341, 150202.
> https://doi.org/10.1016/j.ijbiomac.2026.150202

I'm sharing these because the paper's Data Availability section says the
scripts can be provided on request — this is that, put in one place instead
of emailing them out one by one.

## What's here

- `scripts/nupack_tube_analysis.py` — runs the NUPACK tube analysis for
  individual and cocktail aptamer tubes. Computes complex concentrations,
  ensemble/MFE free energies, tube ensemble free energy, and dimer/trimer
  fractions at both the complex and strand level, and writes everything to
  Excel. This is what generated the numbers in Methods §2.3 and Results
  §3.5.
- `scripts/permutation_bootstrap_stats.py` — the permutation test +
  bootstrap CI + Hedges' g pipeline (with BH-FDR correction) I used to
  compare the sperm kinematic and functional parameters between control and
  cocktail-treated groups. Corresponds to Methods §2.9 and Results §3.4.

`permutation_bootstrap_stats.py` runs on the raw per-sample data from
Supplemental File 5.xlsx — each sheet is one assay (CASA, flow cytometry,
CTC staining, etc.) with a `Group` column and one column per variable. Run
it and you get the same output as Supplemental File 6.xlsx.

## A note on the data

I haven't included the aptamer sequences or the raw experimental data here.
We're holding off on releasing the sequences since we may file a patent, so
in `nupack_tube_analysis.py` the `seqs` list is deliberately left empty —
there's an inline comment showing the format it expects
(`seqs = ['ATGC', 'CAGC']`, `strand_names = ['Apt1', 'Apt2']`). Same goes
for the raw functional/kinematic data (Supplemental File 5.xlsx) — that's
available on request, same as mentioned in the paper.

So think of this repo as the analysis pipeline, not a plug-and-play
dataset — you'll need your own NUPACK license and your own sequences/data
to actually run it.

## Requirements

- Python ≥ 3.10
- [NUPACK](https://nupack.org/) v4 (separate install/license, needed for
  `nupack_tube_analysis.py`)
- `pandas`, `numpy`, `statsmodels`, `xlsxwriter`, `openpyxl`

```bash
pip install -r requirements.txt
```

## Running it

```bash
python scripts/nupack_tube_analysis.py
```
(after filling in `seqs` and `strand_names`)

```bash
python scripts/permutation_bootstrap_stats.py your_data.xlsx
```

## Using this

Feel free to use or adapt these for your own work — just cite the paper
above if you do.

## Questions

Reach out to me — Jatinder Singh Chera
([@jatinder1579](https://github.com/jatinder1579),
jatinder.chera13@gmail.com) — same contact as in the paper's Data
Availability statement.

## License

MIT — see [LICENSE](LICENSE).
