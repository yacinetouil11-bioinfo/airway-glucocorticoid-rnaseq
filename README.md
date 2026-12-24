# Glucocorticoid response in airway smooth muscle

RNA-seq analysis of human airway smooth muscle cells treated with steroids, the main anti-inflammatory drugs used in asthma. Genes are found in one public study and then tested in two others.

167 genes respond in the same direction in all three studies ([table](results/core_signature.csv), [report](report/report.pdf)).

![Signature genes in the two confirmation studies](figures/03_replication.png)

## Results

- 4,081 genes respond to dexamethasone at FDR 5%. 241 genes pass a stricter test for a change of more than two-fold; these are the signature.
- GSE130715, from another laboratory: 174 of 210 (83%) testable signature genes are confirmed. Among genes with no sign of a response in the discovery study, 7% pass the same test.
- GSE94335, which includes asthma donors: 212 of 230 (92%) are confirmed, against 18% of the comparison genes.
- With treatment labels swapped within donors, at most 20 genes pass FDR 5% and none pass the two-fold test.

A gene is confirmed if it changes in the same direction with FDR below 5%.

## Data

| Study | Samples used | Treatment |
|---|---|---|
| [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) (discovery) | 8, from 4 donors, paired | Dexamethasone, 18 h |
| [GSE130715](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130715) | 12, from 6 donors, paired; knock-down samples excluded | Budesonide, 24 h |
| [GSE94335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94335) | 34, from 9 fatal-asthma and 8 non-asthma donors | Budesonide, 24 h |

## Methods

Differential expression uses DESeq2 with donor in the model. The signature is tested against |log2FC| = 1 instead of filtering on fold change afterwards. The discovery analysis is repeated with edgeR and limma-voom, with each donor left out, without pairing, and with all 7 distinct label swaps. Each confirmation study is modelled separately, and p-values are adjusted over the signature genes. Pathways use fgsea with the MSigDB Hallmark sets.

## Usage

R 4.6, about two minutes on a laptop after the packages are installed.

```bash
Rscript -e 'install.packages("renv"); renv::restore()'
Rscript run_all.R
Rscript tests/run_tests.R
```

Settings are in `R/config.R`. Scripts in `scripts/` run in number order and write to `results/` and `figures/`.

## Limitations

- The discovery study has four donors, so weaker responses are missed.
- GSE94335 lists the same investigator as the discovery study and shared donors cannot be excluded. GSE130715 is the stricter test.
- GSE94335 does not say which samples share a donor, so it is analysed unpaired.
- Drug and exposure time differ between studies. A gene that is not confirmed may be specific to one of them.
- Swapped labels leave the real treatment effect in the data as noise, so that check is not an exact false-positive rate.
- These are cultured cells; the results do not show how patients respond.

## References

- Himes BE et al. 2014, *PLoS One* 9(6):e99625, [doi:10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625) (GSE52778, from the Bioconductor `airway` package)
- Nuñez FJ et al. 2020, *FASEB J* 34(2):2882-2895, [doi:10.1096/fj.201902521R](https://doi.org/10.1096/fj.201902521R) (GSE130715)
- Kan M et al. 2019, *Am J Respir Cell Mol Biol* 61(1):110-120, [doi:10.1165/rcmb.2018-0385OC](https://doi.org/10.1165/rcmb.2018-0385OC) (GSE94335)

Counts for GSE130715 and GSE94335 are the tables processed by NCBI. Code: MIT licence.
