# Same problems, separate sciences — co-authorship network data and code

Data and code for the article *"Shared diseases, separate sciences: the mismatch between epidemiological and scientific geography in Amazonia and the Guianas, 2000–2025"* (Nacher et al., in preparation).

The study asks whether the territories of Amazonia and the Guianas — which share many health problems — also form a single scientific community. It analyses co-authorship in four fields of health research (parasitology–mycology, pathology, mental health, maternal and child health) using OpenAlex records, 2000–2025.

## Contents

```
code/
  classify.py              assigns each author affiliation to a territory (Amazonian part of Brazil,
                           Peru, Colombia, Ecuador, Bolivia, Venezuela; French Guiana; Suriname; Guyana;
                           rest of each Amazonian country; other countries)
  analysis.py              territory coordinates, borders, languages, colonial ties; community detection (Leiden)
  run_models.py            main pipeline for one theme: paper-level territories, fractional co-authorship
                           matrices, PPML gravity and partner-choice models with dyadic-robust SEs,
                           sensitivity analyses, periods, descriptives, communities and permutation tests
  topic_similarity.py      cosine similarity of research topics between territories (Figure 4)
  figures.py               Figures 1-4
  export_tables.py         CSV exports and Supplementary Tables S1-S4
  fetch_openalex_by_ids.py re-fetches full OpenAlex records from the ID lists
data/
  openalex_ids/            OpenAlex work IDs of the four corpora
  openalex_works/          the OpenAlex records used (gzipped JSON lines; id, DOI, year, type, topic, authorships)
  search_strategies/       the search strategies that produced each corpus
results/
  res2_<theme>.pkl         full model results per theme (Python pickle)
  similarity.pkl           topic-similarity results
  csv/                     the same results as CSV files
  flows_pooled.csv         territory-pair link weights pooled across themes (Figure 1)
  models_summary.csv       key rate ratios by theme and specification
figures/                   Figures 1-4 as published in the manuscript draft
supplementary/             Supplementary Tables S1-S4
```

## Reproducing the analysis

Python 3.10+ with `numpy pandas scipy statsmodels scikit-learn python-igraph leidenalg matplotlib openpyxl`.

```
cd code
python run_models.py parasitology      # also: pathology, mentalhealth, mch  (writes ../results/res2_<theme>.pkl)
python topic_similarity.py
python export_tables.py
python figures.py
```

The OpenAlex records were retrieved between November and December 2026 and OpenAlex changes over time; the files in `data/openalex_works/` are the exact records analysed. To refresh them, use `fetch_openalex_by_ids.py` (OpenAlex now requires a free API key, read from the `OPENALEX_API_KEY` environment variable).

Figures 1-4 were drawn with a house figure-style helper; `figures.py` contains simple stand-ins, so re-drawn figures may differ slightly in fonts and panel letters.

## Not yet included

- Table S5 (validation of the affiliation classification by double manual coding of 200 affiliations) is in progress and will be added when complete.

## Licence and data source

Bibliographic metadata come from [OpenAlex](https://openalex.org) (CC0).
