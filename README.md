# Evaluating Classical Mendelian Inheritance Assumptions Against a Two-Parent Human Trait Inventory

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25356956.svg)](https://doi.org/10.5281/zenodo.25356956)

**A Pedagogical Case Study and Mathematical Audit**

**Author:** Andrew Robinson (Independent Researcher)  
**Date:** December 17, 2026  
**Zenodo DOI:** https://doi.org/10.5281/zenodo.25356956  
**Live Article (GitHub Pages):** https://andrewrobinson8-blip.github.io/mendelian-trait-audit/  
**PDF Manuscript:** [`article.pdf`](https://andrewrobinson8-blip.github.io/mendelian-trait-audit/article.pdf)  
**Raw Dataset:** [`dataset_traits.tsv`](dataset_traits.tsv)

---

## Abstract

Informal two-parent human trait inventories are widely used in introductory biology classrooms and personal explorations to predict hypothetical offspring phenotypes using single-locus Punnett squares. This working paper preserves and audits a 36-row self-reported trait spreadsheet spanning **34 distinct human phenotypes** recorded across two adult individuals (Subjects A and B), combining:

1. **A formal probabilistic audit** of the spreadsheet's implicit uniform-prior Mendelian model (`75%` dominant-offspring heuristic) versus Hardy–Weinberg equilibrium (HWE) carrier priors ($P_{\text{HWE}}(\text{Dom}) = \frac{1}{1+q}$), identifying five internal coding and mathematical discrepancies.
2. **A literature-grounded reclassification** of all 34 traits against modern human genetics studies (McDonald 2011; Yamamoto et al. 1990; Kim et al. 2003; Eiberg et al. 2008; Eriksson et al. 2010; Shaffer et al. 2017; Yengo et al. 2022).

## Summary of Findings

| Genetic Architecture Tier | Distinct Traits | Share |
| --- | ---: | ---: |
| Classical Mendelian | 6 | 17.6% |
| Oligogenic / Major-Locus | 6 | 17.6% |
| Polygenic / Quantitative Morphological | 13 | 38.2% |
| Complex Multifactorial | 9 | 26.5% |
| **Total** | **34** | **100.0%** |

## Repository Structure

- [`index.html`](index.html) — Canonical GitHub Pages manuscript with Highwire Press (`citation_*`), Dublin Core, and Schema.org `ScholarlyArticle` metadata for Google Scholar indexing.
- [`article.pdf`](article.pdf) — Print-ready 8-page PDF rendered directly from `index.html`.
- [`article.md`](article.md) — Plain Markdown manuscript.
- [`dataset_traits.tsv`](dataset_traits.tsv) — Complete 36-row raw trait spreadsheet preserved verbatim.
- [`CITATION.cff`](CITATION.cff) & [`citation.bib`](citation.bib) — Citation metadata (GitHub "Cite this repository" + BibTeX).
- [`robots.txt`](robots.txt), [`sitemap.xml`](sitemap.xml), `.nojekyll` — Static GitHub Pages & crawler configuration.

## Citation

```bibtex
@techreport{robinson2026mendelian,
  author      = {Robinson, Andrew},
  title       = {Evaluating Classical Mendelian Inheritance Assumptions Against a Two-Parent Human Trait Inventory: A Pedagogical Case Study and Mathematical Audit},
  institution = {Independent Working Paper},
  year        = {2026},
  month       = dec,
  type        = {Working Paper / Pedagogical Technical Note},
  doi         = {10.5281/zenodo.25356956},
  url         = {https://doi.org/10.5281/zenodo.25356956}
}
```
