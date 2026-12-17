# Evaluating Classical Mendelian Inheritance Assumptions Against a Two-Parent Human Trait Inventory: A Pedagogical Case Study and Mathematical Audit

**Author:** Andrew Robinson  
**Affiliation:** Independent Researcher  
**Date:** December 17, 2026  
**Document Type:** Working Paper / Pedagogical Technical Note  

---

## Abstract

Informal two-parent human trait inventories are widely used in introductory biology classrooms and personal explorations to predict hypothetical offspring phenotypes using single-locus Punnett squares. In this pedagogical case study, we preserve and audit a 36-row self-reported trait spreadsheet spanning 34 distinct human phenotypes recorded across two adult individuals (Subjects A and B). Our evaluation combines (i) a formal probabilistic audit of the spreadsheet's implicit Mendelian calculations and (ii) a literature-grounded reclassification of each trait's genetic architecture. Mathematically, the spreadsheet's recurring 75% dominant-offspring predictions in dominant-by-recessive pairings derive from an implicit uniform 50/50 prior over homozygous dominant ($DD$) and heterozygous ($Dd$) parental genotypes. Comparing this heuristic against Hardy–Weinberg equilibrium (HWE) carrier priors shows that the marginal probability of a dominant offspring is $P(\text{Dom}) = 1/(1+q)$, which equals $0.75$ only at recessive allele frequency $q = 1/3$ and substantially overestimates transmission for rare autosomal dominant conditions (where $P(\text{Dom}) \to 0.50$ as $q \to 1$). The mathematical audit also identifies five concrete coding and logical discrepancies, including a marginal-versus-conditional probability mismatch in astigmatism ($93.75\%$ vs. $75\%$), an allele-dominance inversion in tone deafness, an ABO phenotype–genotype scope conflation, and omitted sex-influenced carrier transmission in male pattern baldness. Genetically, only 6 of the 34 distinct traits ($17.6\%$) approximate classical single-locus Mendelian inheritance, whereas 22 traits ($64.7\%$) are polygenic or complex multifactorial and 6 ($17.6\%$) are oligogenic or major-locus traits with substantial modifiers. Auditing everyday trait spreadsheets thus provides a transparent, quantitative bridge from introductory Punnett-square heuristics to contemporary genomic architecture.

**Keywords:** Mendelian inheritance; human genetics pedagogy; Punnett square; Hardy–Weinberg prior; polygenic traits; phenotypic inventory

---

## 1. Introduction

Introductory genetics curricula frequently rely on observable human traits—such as earlobe attachment, tongue rolling, widow's peak, cleft chin, eye color, and relative toe length—to illustrate Gregor Mendel's laws of segregation and dominance. This pedagogical convention has also carried into informal "offspring trait prediction" spreadsheets compiled by students, educators, and couples curious about how parental phenotypes might combine in a hypothetical child. Yet decades of twin studies, linkage analyses, and large-scale genome-wide association studies (GWAS) have demonstrated that the vast majority of textbook "single-gene" human traits do not follow simple one-locus, two-allele Mendelian inheritance (McDonald, 2011; Shaffer et al., 2017; Yengo et al., 2022).

Beyond biological oversimplification, informal Mendelian spreadsheets also encode subtle probabilistic assumptions that are rarely stated explicitly. Whenever a parent displays a putative dominant phenotype without molecular genotyping, their genotype is unobserved—potentially homozygous dominant ($DD$) or heterozygous ($Dd$). Computing a single offspring probability requires placing a prior distribution over those two parental genotypes. In practice, spreadsheets commonly average the homozygous cross ($100\%$ dominant) and heterozygous cross ($50\%$ dominant) with equal weights, yielding a universal $75\%$ estimate regardless of how common or rare the allele is in the population.

In this note, we present a complete transcription and two-stage audit of an original 36-row, two-parent human trait spreadsheet (Subjects A and B, originally labeled "Ashley" and "Drew"). First, we formalize the spreadsheet's implicit probability model, compare it to Hardy–Weinberg equilibrium (HWE) priors, and catalog internal arithmetic and coding errors. Second, we reclassify every inventoried trait against established human genetics literature to quantify the exact proportion of traits for which a classical single-locus model is biologically defensible.

---

## 2. Materials and Methods

### 2.1 Source Dataset

The empirical source material consists of a 36-row tab-separated phenotypic inventory recorded for two unrelated adult individuals: Subject A ("Ashley") and Subject B ("Drew"). The spreadsheet is organized into two structural blocks:

- **Section I (14 rows):** Commonly taught morphological, sensory, and physiological traits recorded without explicit dominance assignments (e.g., `yes`, `no`, `semi`, `slight`).
- **Section II (22 rows):** Putative "Dominant Trait in Humans" and "Recessive Trait in Humans" pairs accompanied by parental phenotypes, inferred parental genotypes, conditional Punnett-square outcomes, and pooled offspring probability estimates.

Across the 36 raw rows, two redundancies occur: anterior hairline shape (`hairline shape` in Section I and `widows peak` in Section II) appears twice, and the ABO blood group system is split across two rows (`A blood type / O blood type` and `B blood type / O blood type`). Consolidating these yields **34 distinct human traits**, of which 32 have recorded observations for both subjects and 2 (PTC bitter tasting and eye size) were left unrecorded. All raw entries are preserved verbatim in `dataset_traits.tsv`.

### 2.2 Formalization of the Implicit Mendelian Probability Model

Consider a single autosomal diallelic locus with dominant allele $D$ (frequency $p$) and recessive allele $d$ (frequency $q = 1 - p$), assuming complete penetrance. Three parental phenotypic pairings occur:

1. **Recessive × Recessive ($dd \times dd$):** $P(\text{Dom}) = 0$, $P(\text{Rec}) = 1$.
2. **Dominant × Recessive ($\{DD, Dd\} \times dd$):** Letting $w = P(DD \mid \text{Dom})$ denote the prior probability that the dominant-phenotype parent is homozygous:
   $$P(\text{Dom offspring}) = w(1) + (1 - w)\left(\frac{1}{2}\right) = \frac{1 + w}{2}$$
   Under the spreadsheet's implicit uniform prior ($w = 0.5$), $P(\text{Dom offspring}) = 0.75$. Under Hardy–Weinberg equilibrium ($w_{\text{HWE}} = \frac{p^2}{p^2 + 2pq} = \frac{1 - q}{1 + q}$):
   $$P_{\text{HWE}}(\text{Dom offspring} \mid \text{Dom} \times \text{Rec}) = \frac{1}{1 + q}, \qquad P_{\text{HWE}}(\text{Rec offspring} \mid \text{Dom} \times \text{Rec}) = \frac{q}{1 + q}$$
   This matches $0.75$ if and only if $q = 1/3$ ($p = 2/3$), and converges to $0.50$ for rare dominant alleles ($q \to 1$).
3. **Dominant × Dominant ($\{DD, Dd\} \times \{DD, Dd\}$):**
   $$P(\text{Dom offspring} \mid \text{Dom} \times \text{Dom}) = 1 - \frac{(1 - w)^2}{4}$$
   Under $w = 0.5$, this equals $1 - (0.25 \times 0.25) = 15/16 = 93.75\%$ (not $75\%$, which is the conditional probability given $Dd \times Dd$).

### 2.3 Literature-Based Genetic Architecture Classification

Each of the 34 distinct traits was assigned to one of four mutually exclusive tiers:

- **Tier A — Classical Mendelian:** Single well-characterized locus (autosomal dominant, recessive, codominant, or X-linked recessive).
- **Tier B — Oligogenic / Major-Locus:** Strongly influenced by one or a few major loci alongside polygenic modifiers, variable expressivity, or environmental exposure.
- **Tier C — Polygenic / Quantitative Morphological:** Continuous anatomical or pigmentation traits controlled by tens to thousands of small-effect loci.
- **Tier D — Complex Multifactorial:** Physiological, behavioral, sensory, or clinical traits shaped by polygenic liability and substantial environmental/developmental factors.

---

## 3. Results

### 3.1 Summary of Genetic-Architecture Audit ($n = 34$ Distinct Traits)

| Architecture Tier | Count | Share | Examples from Dataset |
| --- | ---: | ---: | --- |
| Classical Mendelian | 6 | 17.6% | ABO blood group, RhD factor, red–green color blindness, achondroplasia, polydactyly, congenital piebaldism |
| Oligogenic / Major-Locus | 6 | 17.6% | PTC tasting (*TAS2R38*), asparagus olfaction (*OR2M7*), eye color (*HERC2*/*OCA2*), freckles, clinodactyly, syndactyly |
| Polygenic / Quantitative Morphological | 13 | 38.2% | Earlobe attachment, stature, hairline, chin cleft, lip/nose breadth, body hair, baldness, Morton's toe, dimples, curly hair |
| Complex Multifactorial | 9 | 26.5% | Astigmatism, myopia, hypertension, migraine, allergies, handedness, tongue rolling, 2D:4D ratio, congenital amusia |
| **Total** | **34** | **100.0%** | **82.4% (28/34) depart from strict single-locus Mendelian inheritance** |

### 3.2 Table 1: Section I Observational Trait Inventory (14 Raw Rows)

| # | Spreadsheet Trait | Subject A (Ashley) | Subject B (Drew) | Spreadsheet Pheno | Architecture Tier | Key Genetic Notes |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | Earlobe attachment | further | closer detached | — | Polygenic | Continuous; ≥49 GWAS loci (Shaffer et al., 2017) |
| 2 | Tongue rolling | yes | semi | — | Multifactorial | Twin discordance; learned motor component (McDonald, 2011) |
| 3 | Dimples | no | yes | — | Polygenic | Variable facial zygomaticus musculature |
| 4 | Handedness | right | right | — | Multifactorial | Weak polygenic heritability + developmental factors |
| 5 | Freckles | no | no | — | Oligogenic | Major loci (*MC1R*, *IRF4*, *BNC2*) + UV exposure |
| 6 | Curly hair | no | yes | — | Polygenic | *TCHH*, *EDAR*, *WNT10A*, and additional loci |
| 7 | Color blindness | no | no | no | Mendelian | X-linked recessive (*OPN1LW*/*OPN1MW*); mother could still be carrier |
| 8 | Hairline shape† | full | widows peak | — | Polygenic | Duplicates Row 20; continuous anterior hairline |
| 9 | Asparagus smells | yes | no | — | Oligogenic | *OR2M7* locus (rs4481887; Eriksson et al., 2010) |
| 10 | PTC bitter tasting | *unrecorded* | *unrecorded* | — | Oligogenic | *TAS2R38* explains 55–85% of variance (Kim et al., 2003) |
| 11 | Bent pinkie (clinodactyly) | no | no | — | Oligogenic | Familial with incomplete penetrance / variable expressivity |
| 12 | Chin cleft | slight | slight | — | Polygenic | Continuous mandibular symphysis variation (McDonald, 2011) |
| 13 | Ring finger > index (2D:4D) | yes | yes | — | Multifactorial | Polygenic + prenatal hormonal environment |
| 14 | Allergies | no; yes to ant | yes to different | — | Multifactorial | Polygenic atopic predisposition + allergen exposure |

### 3.3 Table 2: Section II Dominant/Recessive Inventory & Mathematical Audit (22 Raw Rows)

| # | Putative Dom / Rec Pair | Subject A (Ashley) | Subject B (Drew) | Spreadsheet Output | Audited Uniform Prior ($w=0.5$) | Audit Flag | Architecture Tier |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 15 | A blood type / O blood type | O | A (Ao or AAorAb) | 3/4 A 1/4 O; 100% (AO); Ao/bo 50%; 75% (A or B) | 75% A, 25% O (if Type A: $I^A I^A$ or $I^A i$) | Scope: $I^A I^B$ is Type AB, not A | Mendelian |
| 16 | Abundant / Little body hair | L | L | 100% (LL) → 100% little | 100% Rec | Consistent | Polygenic |
| 17 | Astigmatism / Normal vision | A (AA or An) | A | 100% (AA); .25 nn .5 An .25 AA; 75% astigmatism | **93.75%** Dom, 6.25% Rec | Math: Used conditional $An \times An$ (75%) | Multifactorial |
| 18 | B blood type / O blood type‡ | O | *blank* | — | Merged with Row 15 (ABO) | Split ABO locus | Mendelian |
| 19 | Baldness (male) / Not bald | N | N | (100% not bald) | 100% Rec (autosomal); carrier risk if sex-influenced | Model: Ignores sex-influenced & X-linked *AR* | Polygenic |
| 20 | Widow's peak / [Straight]† | N | Y | — | 75% Dom, 25% Rec | Duplicates Row 8 | Polygenic |
| 21 | Broad lips / Thin lips | thin | broad (Bn or BB) | 100% Bn; 50/50 → 75% broad | 75% Dom, 25% Rec | Consistent | Polygenic |
| 22 | Broad nose / Narrow nose | narrow | broad (Bn or BB) | 100% Bn; 50%thin / 50% broad → 75% broad | 75% Dom, 25% Rec | Typo: "thin" copied from Row 21 | Polygenic |
| 23 | Dwarfism / Normal growth | normal | normal | 100% Normal growth | 100% Rec (excl. *de novo*) | Consistent (~80% *FGFR3* *de novo*) | Mendelian |
| 24 | Hazel or green / Blue or gray eyes | blue | green | — | 75% Dom, 25% Rec | Uncomputed | Oligogenic |
| 25 | High BP / Normal BP | normal/low | high | — | 75% Dom, 25% Rec | Uncomputed | Multifactorial |
| 26 | Large eyes / Small eyes | *unrecorded* | *unrecorded* | — | N/A | Unrecorded | Polygenic |
| 27 | Migraine / Normal | normal | normal | 100% Normal | 100% Rec | Consistent | Multifactorial |
| 28 | Epicanthic fold / No fold | no | no | No fold | 100% Rec | Consistent | Polygenic |
| 29 | Nearsightedness / Normal | normal (rr) | nearsighted (RR or Rr) | 100% rR; 50/50 (summary blank) | 75% Dom, 25% Rec | Consistent (summary omitted) | Multifactorial |
| 30 | Rh factor (+) / Rh (−) | normal | low (ll) | — | 75% Rh+, 25% Rh− | Uncomputed (*RHD* Mendelian) | Mendelian |
| 31 | Second toe longest / Big toe | second (21 or 22) | big toe (11) | 100% 2nd; 50/50 → 75% 2nd | 75% Dom, 25% Rec | Consistent | Polygenic |
| 32 | Short stature / Tall stature | tall | normal | — | Ambiguous (intermediate) | Continuous trait | Polygenic |
| 33 | Six fingers / Five fingers | five fingers | five fingers | 5 | 100% Rec | Consistent | Mendelian |
| 34 | Webbed fingers / Normal | normal | slight webbage | — | 75% Dom (if monogenic) | Uncomputed | Oligogenic |
| 35 | Tone deafness / Normal hearing | normal (TD,TD or TD,td) | tone deaf (td,td) | 100% normal (Td) → 75% Td | Inversion: header says Dom=deaf; geno says Dom=normal | Inversion: Allele polarity flipped | Multifactorial |
| 36 | White hair streak / Normal | white (WW or Wn) | normal (nn) | 100$ white (Wn); 50/50 → 75% White | 75% ($w=0.5$); **~50%** HWE (rare) | Typo & Prior: "100$"; rare Dom → 50% | Mendelian |

### 3.4 Five Specific Mathematical and Coding Discrepancies

1. **Marginal vs. Conditional Probability Mismatch (Row 17, Astigmatism):** Under the spreadsheet's uniform 50/50 prior over `{AA, An}` for both parents, the marginal probability of astigmatism is $15/16 = 93.75\%$, whereas the sheet reported the conditional double-heterozygote value ($75\%$).
2. **Allele-Dominance Polarity Inversion (Row 35, Tone Deafness):** The reference columns define tone deafness as dominant, yet the genotype entries code normal hearing as dominant (`TD,TD` or `TD,td`) and tone deafness as recessive (`td,td`), predicting `75%` normal instead of `75%` tone deaf.
3. **ABO Phenotype–Genotype Scope Conflation (Row 15):** Genotype $I^A I^B$ (`Ab`) yields blood type AB rather than Type A; restricting Subject B to Type A genotypes $\{I^A I^A, I^A i\}$ yields $75\%$ Type A / $25\%$ Type O under a uniform prior (or ~58% A / ~42% O under typical European-ancestry HWE allele frequencies).
4. **Sex-Influenced and X-Linked Carrier Omissions (Rows 7 & 19):** Two non-bald parents (`N × N`) do not imply `100% not bald` in sons under either classical sex-influenced inheritance or X-linked *AR* / polygenic inheritance; similarly, an unaffected mother can silently carry X-linked red–green color vision deficiency.
5. **Data Hygiene & Rare-Dominant Prior Bias (Rows 8/20, 22, 36):** Hairline shape is duplicated across sections, two traits are unrecorded, Row 22 repeats `"50%thin"` from Row 21, Row 36 contains `"100$"` for `"100%"`, and for a genuinely rare dominant trait (congenital piebaldism), HWE yields ~50% transmission rather than 75%.

---

## 4. Discussion & Conclusion

Auditing a 36-row, two-parent human trait spreadsheet illustrates both biological model misspecification and uncalibrated probabilistic priors. Only 6 of 34 distinct inventoried traits (17.6%) approximate single-locus Mendelian inheritance, while 82.4% reflect oligogenic, polygenic, or multifactorial architectures—including iconic classroom myths such as earlobe attachment (≥49 GWAS loci; Shaffer et al., 2017) and adult height (12,111 independent variants; Yengo et al., 2022). Meanwhile, the sheet's uniform-prior 75% heuristic matches Hardy–Weinberg equilibrium only at $q = 1/3$ and overstates dominant transmission for rare dominant traits. Limitations include the single self-reported dyad ($N = 2$), absence of molecular genotyping or clinical phenotyping, and absence of observed offspring outcomes. Framed transparently, auditing personal trait spreadsheets offers an accessible pedagogical bridge from Punnett squares to Bayesian carrier priors and complex-trait genetics.

---

## Data Availability

The complete raw phenotypic inventory transcribed from the original spreadsheet is preserved in Tables 1 and 2 and in `dataset_traits.tsv`.

---

## References

- Eiberg, H., Troelsen, J., Nielsen, M., Mikkelsen, A., Mengel-From, J., Kjaer, K. W., & Hansen, L. (2008). Blue eye color in humans may be caused by a perfectly associated founder mutation in a regulatory element located within the *HERC2* gene inhibiting *OCA2* expression. *Human Genetics*, 123(2), 177–187. https://doi.org/10.1007/s00439-007-0460-x
- Eriksson, N., Macpherson, J. M., Tung, J. Y., Hon, L. S., Naughton, B., Saxonov, S., Avey, L., Wojcicki, A., Pe'er, I., & Mountain, J. (2010). Web-based, participant-driven studies yield novel genetic associations for common traits. *PLoS Genetics*, 6(6), e1000993. https://doi.org/10.1371/journal.pgen.1000993
- Kim, U.-K., Jorgenson, E., Coon, H., Leppert, M., Risch, N., & Drayna, D. (2003). Positional cloning of the human quantitative trait locus underlying taste sensitivity to phenylthiocarbamide. *Science*, 299(5610), 1221–1225. https://doi.org/10.1126/science.1080190
- McDonald, J. H. (2011). *Myths of Human Genetics*. Sparky House Publishing, Baltimore, MD.
- Shaffer, J. R., Li, J., Lee, M. K., Roosenboom, J., Orlova, E., Adhikari, K., Gallo, C., Poletti, G., Schuler-Faccini, L., Bortolini, M. C., Canizales-Quinteros, S., Rothhammer, F., Bedoya, G., González-José, R., Pfeffer, P. E., Wollstein, A., Kayser, M., Ruiz-Linares, A., Hinds, D. A., … Weinberg, S. M. (2017). Multiethnic GWAS reveals polygenic architecture of earlobe attachment. *The American Journal of Human Genetics*, 101(6), 913–924. https://doi.org/10.1016/j.ajhg.2017.10.001
- Yamamoto, F., Clausen, H., White, T., Marken, J., & Hakomori, S. (1990). Molecular genetic basis of the histo-blood group ABO system. *Nature*, 345(6272), 229–233. https://doi.org/10.1038/345229a0
- Yengo, L., Vedantam, S., Marouli, E., Sidorenko, J., Bartell, E., Sakaue, S., Graff, M., Eliasen, A. U., Jiang, Y., Raghavan, S., Miao, J., Arias, J. D., Graham, S. E., Mukamel, R. E., Spracklen, C. N., Yin, X., Chen, S.-H., Ferreira, T., Highland, H. M., … Hirschhorn, J. N. (2022). A saturated map of common genetic variants associated with human height. *Nature*, 610(7933), 704–712. https://doi.org/10.1038/s41586-022-05275-y
