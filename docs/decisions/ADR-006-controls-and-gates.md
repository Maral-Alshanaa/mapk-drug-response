# ADR-006: Controls and gates (Phase 3 gate to Phase 4)

Status: accepted (pre-freeze draft)
Date: 2026-11-21

## Principle

Pipeline-safety failure => stop. Measure-validity failure (P1) => run the official analysis once and flag the interpretation.
Controls are computed in Phase 3 only; until then no association between MPAS (or any MAPK gene or score) and any drug response is computed.

## Positive controls

- P1, biological-sanity gate (direction only, not a power test): Spearman correlation between MPAS and AUC is negative in at least 2 of 3
  named MEK inhibitors available in MTS010: selumetinib, cobimetinib, AS-703026 (no multiplicity correction).
  Literature support for the sign is Wagle et al. 2018 only (MPAS correlated with sensitivity to MEK and BRAF inhibitors in a pan-cancer set);
  expressing it as a negative AUC association is an inference. Failure does not imply a negative scientific result; it implies MPAS may
  not track MAPK activity in this dataset: flag, no stop.
- Secondary, non-gating: dabrafenib and vemurafenib (BRAF mutation inside B0 absorbs most of their signal); sorafenib is excluded as multi-target.
- P2, pipeline recovery check (not real power): construction fixed in PREREG.md section 8 (P2 construction). MPAS_resid is not merely the residual of
  MPAS on B0: it is the residual of MPAS on the full B0 design matrix and on the full-data fitted expression component ŷ_E, so it is orthogonal to both by
  construction (but not to the individual expression features, which is impossible when p exceeds n). y* = ŷ_B1 + sign-flipped out-of-fold residuals by
  PatientID group + c · MPAS_resid, c giving an injected variance share of 0.02 of Var(y). 200 replicates; the primary pipeline must meet the joint
  criterion in at least 50% of them. The result depends on how much of the injected signal B1 absorbs and on the assumed model.

## Negative controls

- N1 (descriptive, literature-motivated, no gate): compounds whose MTS010 MOA equals "PI3K inhibitor" with at least 400 eligible lines:
  copanlisib, alpelisib, idelalisib. Wagle et al. 2018 report no MPAS correlation for a PI3K inhibitor (GDC-0941, not in MTS010) and a modest
  positive correlation between AKT-inhibitor resistance and MPAS in breast cancer; hence AKT, mTOR-only and mTOR/PI3K compounds are excluded.
  The three compounds share one target string in the Repurposing Hub although their isoform selectivity differs [from memory]; N1 is by analogy.
  Any association in N1 is a possible PI3K/MAPK biology signal, not a pipeline failure.
- N2 (gate), 7 compounds, class-first deterministic draw:
  - Pool: MTS010 compounds with at least 400 eligible lines (approximate counts; the alias/STR/PR rules are not applied to other compounds)
    and a non-missing MOA: 48 compounds in 35 classes; after exclusions 31 compounds in 18 classes.
  - MOA exclusion patterns (case-insensitive regex, alternation): EGFR, ERBB, HER2, MEK, MAP2K, \bRAF\b, \bERK\b, MAPK, \bRAS\b, KRAS, FGFR, VEGFR,
    PDGFR, \bKIT\b, FLT3, \bRET\b, \bMET\b, c-Met, IGF, \bJAK\b, \bSTAT\b, \bsrc\b, tyrosine kinase, PI3K, mTOR, \bAKT\b, \bCDK\b, \bCHK\b, \bPLK\b,
    aurora, tubulin, topoisomerase, \bDNA\b, folate, HDAC, HSP, proteasome, bromodomain (initial list); added after inspecting the pool by metadata only:
    kinesin, WEE1, thymidylate, purine, dihydroorotate, inosine monophosphate, protein synthesis, nedd, phosphoribosyltransferase,
    oxidative stress, caspase, apoptosis stimulant, hypoxia inducible, radical formation.
  - Name override: thiotepa (the Hub MOA field says cytochrome P450 inhibitor; it is an alkylating agent [from memory, to verify in the Hub]).
  - Draw: `h(x) = sha256("mapk-drug-response|negctrl|v1|" + x)`; classes ordered by `h("class|" + moa)`; compounds inside a class ordered by `h("cmpd|" + broad_id)`.
    The first 7 classes give N2 (first compound of each), later classes and later compounds inside a class are ordered backups.
  - Variance floor (computed in Phase 3): a compound whose AUC standard deviation is below the 25th percentile of the AUC standard deviations across
    the 174 compounds with at least 400 eligible lines is replaced by the next compound in its class, else by the next class in the order.

| Rank | MOA class | Compounds in draw order |
|---|---|---|
| 1 | phosphodiesterase inhibitor | icariin, anagrelide, exisulind |
| 2 | TGF beta receptor inhibitor | LY2157299 |
| 3 | calcium channel activator | cinacalcet |
| 4 | nuclear factor erythroid derived, like (NRF2) activator | oltipraz, bardoxolone-methyl |
| 5 | pyruvate dehydrogenase kinase inhibitor | dichloroacetate |
| 6 | PARP inhibitor | talazoparib, S-111, 3-amino-benzamide, veliparib, rucaparib, olaparib, niraparib |
| 7 | interferon inducer, toll-like receptor agonist | imiquimod |
| 8 | indoleamine 2,3-dioxygenase inhibitor | INCB-024360 |
| 9 | hedgehog pathway inhibitor, smoothened receptor antagonist | vismodegib |
| 10 | isocitrate dehydrogenase inhibitor | enasidenib, ivosidenib |
| 11 | endothelin receptor antagonist | zibotentan |
| 12 | BCL inhibitor | venetoclax, navitoclax, obatoclax |
| 13 | matrix metalloprotease inhibitor | batimastat |
| 14 | MDM inhibitor | idasanutlin |
| 15 | CC chemokine receptor antagonist | plerixafor |
| 16 | PPAR receptor agonist | elafibranor |
| 17 | smoothened receptor antagonist | sonidegib |
| 18 | retinoid receptor agonist | tamibarotene, bexarotene |

Disclosed after the draw: LY2157299 (TGF-β receptor kinase inhibitor, rank 2) may cross-talk with MAPK; it was not flagged before the draw and is kept
to avoid post-draw selection. A compound is "positive" if the joint primary criterion (B0 and B1) is met for it.

## Matched random signatures

- 10 genes, one per MPAS gene, matched on the decile of mean log2(TPM+1) and the tercile of standard deviation over the 2,130 reference lines;
  excluded from draws: the 10 MPAS genes, KEGG_MAPK_SIGNALING_PATHWAY, HALLMARK_KRAS_SIGNALING_UP and _DN (MSigDB) and the PROGENy MAPK footprint genes
  (PROGENy implementation unverified until downloaded; gene-set sizes and file hashes are recorded from the downloaded files, not asserted here).
- Genes correlated with MPAS are not excluded (the control measures what any matched expression signature achieves).
- Score = sum of z-scores / sqrt(10), same reference; B0 only; 1000 draws; seeds from `sha256("mapk-drug-response|randsig|v1|{k}")`.
- Rationale: Venet et al. 2011 showed that random expression signatures are often associated with outcome in breast cancer (analogy, not drug response).

## Gates

| Check | Hard stop | Flag only | Disclosure |
|---|---|---|---|
| P2 recovery < 0.5 | yes | | |
| N2: 2 or more of 7 positive | yes | | |
| N2: exactly 1 positive | | mandatory investigation | |
| Random signatures: more than 5% of 1000 meet the B0 criterion | yes | | |
| P1 failure | | yes (interpretation flag) | |
| Any N1 association | | descriptive | |
| Rank of MPAS among random signatures | | | mandatory |

Reasoning for the N2 count: the simulated joint type-I rate was 0/400 (upper bound about 0.75%), which gives P(at least 1 of 7) about 5% and
P(at least 2 of 7) about 0.1%; if the true per-drug positive rate were 5% (real weak associations), a stop at "1 or more" would trigger about 30% of the
time against about 4% for "2 or more" (binomial calculation, independence assumed).
