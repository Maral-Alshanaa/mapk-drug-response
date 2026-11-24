# Literature and source table

Status labels: found = located by web search in this project; verified = content read; secondary = only seen through other documents.
Every entry must be checked in Zotero by the author.

| Source | Status | Used for |
|---|---|---|
| Wagle et al. 2018, npj Precision Oncology 2:7, doi 10.1038/s41698-018-0051-4 | verified (full text, PMC5871852) | MPAS definition; pan-cancer gCSI correlation with MEK/BRAF inhibitors, none for a PI3K inhibitor (GDC-0941) and a modest positive resistance correlation for an AKT inhibitor (GDC-0068) in breast; loss of correlation where MPAS variance is small (pancreas, melanoma) |
| Roberts et al. 2017, Ecography, doi 10.1111/ecog.02881 | found | block CV for dependent data; warns that blocking can force extrapolation (no numeric thresholds) |
| Corsello et al. 2020, Nature Cancer, doi 10.1038/s43018-019-0018-6 | found | PRISM Repurposing platform; MTS010 is not part of its analysis (PRISM README) |
| Cohen 1988, Statistical Power Analysis for the Behavioral Sciences | secondary (f² 0.02/0.15/0.35 seen via an arXiv paper citing chapter 9) | context only; not a threshold for out-of-fold ΔR² |
| Efron and Tibshirani 1993, An Introduction to the Bootstrap | secondary (replicate counts seen in other documents) | order of magnitude of replicates; page numbers unverified |
| DiCiccio and Efron 1996, Statistical Science 11(3):189-228, doi 10.1214/ss/1032280214 | found | bootstrap confidence intervals (BCa, percentile alternatives) |
| Bates, Hastie and Tibshirani 2024, JASA 119(546):1434-1445, doi 10.1080/01621459.2023.2197686 | found | naive CV intervals can under-cover; NCV; CV estimand |
| Cai et al., arXiv 2307.00260 (preprint, not peer reviewed) | found | candidate interval method for comparing models; not run |
| Venet, Dumont and Detours 2011, PLoS Comput Biol 7(10):e1002240, doi 10.1371/journal.pcbi.1002240 | found | random expression signatures often associated with outcome (breast cancer survival); analogy for random-signature control |
| Sigaud et al. 2023, Nature Communications, doi 10.1038/s41467-023-40235-8 | found (section title only) | MPAS reported as insufficient to predict sensitivity to all MAPK-inhibitor classes; no claim about MEKi versus other classes is used |
| Schubert et al. 2018, Nature Communications 9:20, doi 10.1038/s41467-017-02391-6 (PROGENy) | found as Wagle ref. 24; implementation unverified | candidate MAPK footprint genes for exclusion from random signatures |
| DepMap 26Q3 README | verified (local file) | PatientID definition; mutation matrix coding |
| PRISM Repurposing 20q2 secondary README | verified (local file) | MTS010 recommended; auc definition; convergence column listed |
| GDSC bulk download page and fitted-data description | found, not downloaded | possible external replication; AUC defined differently |
| CTRP portal | found, not downloaded | possible external replication |
| DepMap forum guidance (PR300/PR500, AUC above 1) | not citable | operational notes only; rules are author-defined |
