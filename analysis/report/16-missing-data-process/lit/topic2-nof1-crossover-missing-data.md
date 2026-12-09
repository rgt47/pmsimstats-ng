# Topic 2 literature base: missing data, dropout and withdrawal in N-of-1, aggregated N-of-1, crossover and single-case designs
*2026-12-09 08:24 PST*

Scope: paper 16 (missing outcome data in simulations of aggregated N-of-1
trials). Every entry below had its bibliographic fields (authors, title,
journal, year, volume, pages or article number, DOI) confirmed against the
Crossref record for the DOI, fetched in this task. The 'what it
establishes' column paraphrases text actually read in this task (abstract,
full text, or publisher table of contents); where only bibliographic data
were read, the cell says so. Quotations are kept under 125 characters.

The Zotero collection named 'nof1' does not exist in the library. The
project collection is 'pmsimstats-ng' (key L29UF4HU); it was read in full
(200 items) and searched with title and semantic queries.

## 1. Verified references

| key | citation | what it establishes | how verified | relevance to paper 16 |
|---|---|---|---|---|
| vohra2015cent | Vohra S, Shamseer L, Sampson M, et al. CENT Group. CONSORT extension for reporting N-of-1 trials (CENT) 2015 statement. BMJ 2015;350:h1738. | A CONSORT extension for single N-of-1 trials and series of prospectively planned crossover N-of-1 trials (checklist of 25 items) (abstract of the companion E&E paper; this statement itself has no abstract in Europe PMC). | Crossref 10.1136/bmj.h1738; Europe PMC PMID 25976398; Zotero EERJGZ48 (J Clin Epidemiol co-publication, 76:9-17, doi 10.1016/j.jclinepi.2015.05.004, Crossref-confirmed) | Reporting standard that defines what dropout information an N-of-1 series should disclose. |
| shamseer2016cent | Shamseer L, Sampson M, Bukutu C, et al. CONSORT extension for reporting N-of-1 trials (CENT) 2015: explanation and elaboration. J Clin Epidemiol 2016;76:18-46. | Elaborates 14 CONSORT 2010 items into 25 checklist items with 44 sub-items and recommends diagrams to track participants through trials (abstract). | Crossref 10.1016/j.jclinepi.2015.05.018; Europe PMC PMID 26272791 (full text not open; only abstract read) | Participant-flow reporting for N-of-1 series; the item text on losses was not read. |
| dwan2019consort | Dwan K, Li T, Altman DG, Elbourne D. CONSORT 2010 statement: extension to randomised crossover trials. BMJ 2019;366:l4378. | Full text states that dropping out might be informative, that missing data bias the estimate when carry over or period effects exist, that a mixed model using all available data is valid under missing at random, and that multiple imputation is preferred to LVCF or best/worst-case imputation (Items 12a, 13b, 16). | Crossref 10.1136/bmj.l4378; Europe PMC PMID 31366597; BMJ full text read via PMC6667942 | Primary authority that crossover dropout interacts with carryover and period effects; supports the mechanism-parameterized design of paper 16. |
| mills2009crossover | Mills EJ, Chan AW, Wu P, Vail A, Guyatt GH, Altman DG. Design, analysis, and presentation of crossover trials. Trials 2009;10:27. | In 127 randomized crossover trials, 90 (71%) did not address carryover in the methods; 117 (92%) adequately described attrition handling, of which 74 (63%) used intention to treat; only 3 (2%) had a patient-flow diagram. | Crossref 10.1186/1745-6215-10-27; Europe PMC PMID 19405975; full text read via PMC2683810 | Empirical figures on how crossover attrition is reported and analyzed. |
| senn2002crossover | Senn S. Cross-over Trials in Clinical Research, 2nd ed. Wiley, 2002. | Not read (bibliographic confirmation only; edition from the Crossref record of the Krebs-Brown review, doi 10.1002/pst.85). | Crossref 10.1002/0470854596 (monograph, Wiley, issued 2002-07-15); Open Library ISBN 9780471496533 (364 pages) | Standard textbook for the crossover model with period and carryover terms; chapter-level content on missing data not inspected. |
| jones2014crossover | Jones B, Kenward MG. Design and Analysis of Cross-Over Trials, 3rd ed. Chapman and Hall/CRC, 2014. | The table of contents lists a 'Missing Values' section (random subject effects model) and an 'Incomplete Data' section (baseline measurements) (publisher page; description itself does not mention dropout). | Crossref 10.1201/b17537 (issued 2014-10-08); Routledge page ISBN 9781439861424 (3rd ed., copyright 2015) | Standard textbook with a missing-values treatment; chapter text not read. |
| hendrickson2020optimizing | Hendrickson RC, Thomas RG, Schork NJ, Raskind MA. Optimizing aggregated N-of-1 trial designs for predictive biomarker validation: statistical methods and theoretical findings. Front Digit Health 2020;2:13. | Simulates dropout as a post hoc censoring filter whose per-unit-time hazard is a flat term plus a term in the squared symptom change; increased censoring lowered power in all designs, and OL+BDC lost power fastest (full text, Methods and Results). | Crossref 10.3389/fdgth.2020.00013; Frontiers full text (first 100,000 of 124,291 characters read) | Anchor paper: the only verified aggregated N-of-1 power study with a dropout process; its hazard depends on the current response, so it is a response-dependent (not random) mechanism, as inferred from the text. |
| zucker1997combining | Zucker DR, Schmid CH, McIntosh MW, D'Agostino RB, Selker HP, Lau J. Combining single patient (N-of-1) trials to estimate population treatment effects and to evaluate individual patient responses to treatment. J Clin Epidemiol 1997;50(4):401-410. | Presents a hierarchical Bayesian random-effects model combining N-of-1 trials, applied to 23 amitriptyline versus placebo fibromyalgia trials (abstract). | Crossref 10.1016/S0895-4356(96)00429-5; Zotero 2NGHVTQC (abstract) | Foundational series-of-N-of-1 model; the abstract does not mention missing data. |
| duan2013single | Duan N, Kravitz RL, Schmid CH. Single-patient (n-of-1) trials: a pragmatic clinical decision methodology for patient-centered comparative effectiveness research. J Clin Epidemiol 2013;66(8 Suppl):S21-S28. | Reviews the literature (2,154 trials in 108 studies) and identifies gaps (adaptive design, stopping rules, network meta-analysis, washout, communication) (abstract). | Crossref 10.1016/j.jclinepi.2013.04.006; Europe PMC PMID 23849149 | Standard N-of-1 methods review; missing data and dropout are not among the listed gaps in the abstract. |
| schork2015personalized | Schork NJ. Personalized medicine: time for one-person trials. Nature 2015;520(7549):609-611. | Not read (bibliographic confirmation only). | Crossref 10.1038/520609a; Zotero MBR7B4T6 | Motivating citation for N-of-1 designs; no missing-data content inspected. |
| hawksworth2024methodological | Hawksworth O, Chatters R, Julious S, Cook A, Biggs K, Solaiman K, Quah MCH, Cheong SC. A methodological review of randomised n-of-1 trials. Trials 2024;25:263. | In 74 trials the median number randomized was 9 and completing was 7; the article reports no dropout reasons or handling; its only missing-data statement concerns the review's own extraction (full text). | Crossref 10.1186/s13063-024-08100-1; PMC11020886 read; Zotero 95FNTE3H | Implies attrition of about two of nine participants in N-of-1 trials (median) but is silent on handling; use cautiously (medians of counts, not a per-trial rate). |
| nikles2011aggregating | Nikles J, Mitchell GK, Schluter P, Good P, Hardy J, Rowett D, Shelby-James T, Vohra S, Currow D. Aggregating single patient (n-of-1) trials in populations where recruitment and retention was difficult: the case of palliative care. J Clin Epidemiol 2011;64(5):471-480. | Proposes aggregated n-of-1 trials for settings where recruitment is a challenge; the abstract does not discuss retention, dropout or missing data. | Crossref 10.1016/j.jclinepi.2010.05.009; Europe PMC PMID 20933365 | Motivates aggregated designs where retention is poor; no dropout methodology. |
| gartner2023comparison | Gaertner T, Schneider J, Arnrich B, Konigorski S. Comparison of Bayesian networks, G-estimation and linear models to estimate causal treatment effects in aggregated N-of-1 trials with carry-over effects. BMC Med Res Methodol 2023;23:191. | Simulation adds row-wise missingness (dropout deleting 10% of points with probability rising over time; a 10-day vacation block); efficiency of all methods decreases slightly, and with carry-over one model overestimates the effect; multiple imputation is recommended. | Crossref 10.1186/s12874-023-02012-5; PMC10440905 full text read; Zotero LZC54NGS | Closest verified precedent: aggregated N-of-1 simulation with dropout and carryover. Authors are listed as Gaertner in the Crossref record (Gärtner in Zotero). |
| blackston2019comparison | Blackston JW, Chapple AG, McGree JM, McDonald S, Nikles J. Comparison of aggregated N-of-1 trials with parallel and crossover randomized controlled trials using simulation studies. Healthcare 2019;7(4):137. | Simulated 3-cycle aggregated N-of-1 trials; the article says 'issues of missing data and autocorrelation persist' and does not model missingness (Methods use complete data). | Crossref 10.3390/healthcare7040137; MDPI page read. Zotero item DEDFYGBL carries a stale tag 'FABRICATED-no-such-paper' and an indexed snippet with wrong authors; the paper exists and the Crossref and MDPI records agree. | Aggregated N-of-1 simulation that omits missing data; shows the gap. |
| wang2019power | Wang Y, Schork NJ. Power and design issues in crossover-based N-of-1 clinical trials with fixed data collection periods. Healthcare 2019;7(3):84. | Evaluates the power of N-of-1 crossover designs under AR(1) serial correlation, heteroscedasticity, number of periods, washout and carry-over by theory and simulation (abstract). | Crossref 10.3390/healthcare7030084; Zotero E7MB39IU | Power model for N-of-1 crossover; dropout not mentioned in the abstract. |
| chen2014comparison | Chen X, Chen P. A comparison of four methods for the analysis of N-of-1 trials. PLoS ONE 2014;9(2):e87752. | States 'The simulation study did not consider missing data' while noting mixed models can deal with missing data (PLOS full text). | Crossref 10.1371/journal.pone.0087752; PLOS page read; Zotero 9MPDR7TX | Another N-of-1 simulation that omits missingness. |
| elbourne2002meta | Elbourne DR, Altman DG, Higgins JPT, Curtin F, Worthington HV, Vail A. Meta-analyses involving cross-over trials: methodological issues. Int J Epidemiol 2002;31(1):140-149. | Describes analysis methods for two-period, two-treatment crossover trials, extends them to meta-analysis, and finds incomplete reporting often prevents pooling (abstract). | Crossref 10.1093/ije/31.1.140; Europe PMC PMID 11914310 | Meta-analysis of crossover data; abstract does not address missing periods. |
| matthews2013two | Matthews JNS, Henderson R. Two-period, two-treatment crossover designs subject to non-ignorable missing data. Biostatistics 2013;14(4):626-638. | Tests an analysis assuming missing at random when dropout depends on the outcomes; AB/BA performs well, and a four-sequence design (AB, BA, AA, BB) may be preferable if dropout depends on the period difference (abstract). | Crossref 10.1093/biostatistics/kxt009; Europe PMC PMID 23520209 | Direct methodological work on informative dropout in crossover trials. |
| matthews2023contrasting | Matthews JNS, Bazakou S, Henderson R, Sharples LD. Contrasting principal stratum and hypothetical strategy estimands in multi-period crossover trials with incomplete data. Biometrics 2023;79(3):1896-1907. | Derives the difference between principal stratum (complete-case) and hypothetical estimands under an assumed dropout model, for Williams designs with 4 and 6 periods; the difference exceeds 5% mainly when dropout is severe or within-subject correlation low (abstract). | Crossref 10.1111/biom.13777; Europe PMC PMID 36308035 | Estimand framing of crossover dropout; supports specifying the target of inference in paper 16. |
| rosenkranz2015analysis | Rosenkranz GK. Analysis of cross-over studies with missing data. Stat Methods Med Res 2015;24(4):420-433. | Literature review finds many methods valid only under missing completely at random; mixed models can recover within-subject information from between-subject data when missingness is ignorable; sensitivity analyses for more general mechanisms are presented (abstract). | Crossref 10.1177/0962280214521349 (online 2014-02-04); Europe PMC PMID 24501227 | Central crossover missing-data methods paper (mixed models and sensitivity analysis). |
| godolphin2019dropout | Godolphin PJ, Godolphin EJ. Robustness of crossover trials against subject drop-out: examples of perpetually connected designs. Stat Methods Med Res 2019;28(3):788-800. | Dropout can leave a repeated-measures design disconnected; uniformly balanced designs from two or more Latin squares stay connected after dropout if all subjects complete the first two periods (abstract). | Crossref 10.1177/0962280217736541 (online 2017-11-16); Europe PMC PMID 29145768 | Design-stage robustness to dropout; relevant to path (sequence) allocation in the simulated designs. |
| godolphin2019robust | Godolphin PJ, Godolphin EJ. Robust assessment of two-treatment higher-order cross-over designs against missing values. Comput Stat Data Anal 2019;132:31-45. | Studies the breakdown number and perpetual connectivity of two-treatment designs with more than two periods and proposes a procedure to assess planned designs against missing data (abstract). | Crossref 10.1016/j.csda.2018.06.020; EconPapers record | Two-treatment, multi-period designs resemble N-of-1 cycles. |
| pareek2023likelihood | Pareek S, Das K, Mukhopadhyay S. Likelihood-based missing data analysis in crossover trials. Braz J Probab Stat 2023;37(2):329-350. | Multivariate mixed-effects model with missing responses fitted by Monte Carlo EM, with likelihood ratio tests, motivated by gene expression data (arXiv abstract 2103.06567). | Crossref 10.1214/23-bjps570; arXiv abstract page read | Peripheral: likelihood-based missing-data method for crossover; application is gene expression. |
| peng2018handling | Peng CYJ, Chen LT. Handling missing data in single-case studies. J Mod Appl Stat Methods 2018;17(1):eP2488. | Illustrates multiple imputation on a published SCED study, compares it with available-data results and offers recommendations (abstract via OpenAlex). | Crossref 10.22237/jmasm/1525133280; OpenAlex record read | SCED missing-data guidance. |
| chen2019dealing | Chen LT, Feng Y, Wu PJ, Peng CYJ. Dealing with missing data by EM in single-case studies. Behav Res Methods 2019;52(1):131-150. | Reviewing 182 SCED articles (2015-2016), about 18% (33) had missing data (range 1% to 45% missing); simulation of AB designs under MAR missingness recommended EM, with autocorrelation having the strongest effect (publisher page). | Crossref 10.3758/s13428-019-01210-8; Springer page read | Only verified simulation of missing observations in SCEDs (MAR only, AB design). |
| peng2021assessing | Peng CYJ, Chen LT. Assessing intervention effects in the presence of missing scores. Educ Sci 2021;11(2):76. | About 21% of SCD articles from five journals (2015-2019) had missing scores, highest (24%) in multiple baseline or probe designs; nine handling methods reviewed (abstract). | Crossref 10.3390/educsci11020076; MDPI page read | Prevalence of missing data in SCEDs by design type. |
| de2022randomized | De TK, Onghena P. The randomized marker method for single-case randomization tests: handling data missing at random and data missing not at random. Behav Res Methods 2022;54(6):2905-2938. | The randomized marker method kept type I error valid and gave sufficient power for most simulated MAR and MNAR conditions; multiple imputation did better when covariates were strongly correlated (abstract). | Crossref 10.3758/s13428-021-01781-5; Springer page read | Simulation of MAR and MNAR missingness in SCED randomization tests. |
| tate2016scribe | Tate RL, Perdices M, Rosenkoetter U, et al. The Single-Case Reporting guideline In BEhavioural interventions (SCRIBE) 2016 statement. Arch Sci Psychol 2016;4(1):1-9. | Item 19 (sequence completed) asks, for participants who did not complete, to 'state when they stopped and the reasons'; no item on missing observations found (item text read in the co-published Aphasiology version, PMC4873717). | Crossref 10.1037/arc0000026; Europe PMC lists eight co-publications (also Can J Occup Ther 83:184-195, doi 10.1177/0008417416648124) | SCED reporting standard; asks for dropout timing and reasons, not missing-data handling. |

## 2. BibTeX (verified entries only)

```bibtex
@article{vohra2015cent,
  author  = {Vohra, Sunita and Shamseer, Larissa and Sampson, Margaret
             and Bukutu, Cecilia and Schmid, Christopher H. and Tate,
             Robyn and Nikles, Jane and Zucker, Deborah R. and Kravitz,
             Richard and Guyatt, Gordon and Altman, Douglas G. and
             Moher, David and {CENT Group}},
  title   = {{CONSORT} Extension for Reporting {N-of-1} Trials ({CENT})
             2015 Statement},
  journal = {BMJ},
  year    = {2015},
  volume  = {350},
  pages   = {h1738},
  doi     = {10.1136/bmj.h1738}
}

@article{shamseer2016cent,
  author  = {Shamseer, Larissa and Sampson, Margaret and Bukutu,
             Cecilia and Schmid, Christopher H. and Nikles, Jane and
             Tate, Robyn and Johnston, Bradley C. and Zucker, Deborah
             and Shadish, William R. and Kravitz, Richard and Guyatt,
             Gordon and Altman, Douglas G. and Moher, David and Vohra,
             Sunita},
  title   = {{CONSORT} Extension for Reporting {N-of-1} Trials
             ({CENT}) 2015: Explanation and Elaboration},
  journal = {Journal of Clinical Epidemiology},
  year    = {2016},
  volume  = {76},
  pages   = {18--46},
  doi     = {10.1016/j.jclinepi.2015.05.018}
}

@article{dwan2019consort,
  author  = {Dwan, Kerry and Li, Tianjing and Altman, Douglas G. and
             Elbourne, Diana},
  title   = {{CONSORT} 2010 Statement: Extension to Randomised
             Crossover Trials},
  journal = {BMJ},
  year    = {2019},
  volume  = {366},
  pages   = {l4378},
  doi     = {10.1136/bmj.l4378}
}

@article{mills2009crossover,
  author  = {Mills, Edward J. and Chan, An-Wen and Wu, Ping and Vail,
             Andy and Guyatt, Gordon H. and Altman, Douglas G.},
  title   = {Design, Analysis, and Presentation of Crossover Trials},
  journal = {Trials},
  year    = {2009},
  volume  = {10},
  pages   = {27},
  doi     = {10.1186/1745-6215-10-27}
}

@book{senn2002crossover,
  author    = {Senn, Stephen},
  title     = {Cross-over Trials in Clinical Research},
  edition   = {2},
  publisher = {Wiley},
  year      = {2002},
  doi       = {10.1002/0470854596}
}

@book{jones2014crossover,
  author    = {Jones, Byron and Kenward, Michael G.},
  title     = {Design and Analysis of Cross-Over Trials},
  edition   = {3},
  publisher = {Chapman and Hall/CRC},
  year      = {2014},
  doi       = {10.1201/b17537}
}

@article{hendrickson2020optimizing,
  author  = {Hendrickson, Rebecca C. and Thomas, Ronald G. and
             Schork, Nicholas J. and Raskind, Murray A.},
  title   = {Optimizing Aggregated {N-of-1} Trial Designs for
             Predictive Biomarker Validation: Statistical Methods and
             Theoretical Findings},
  journal = {Frontiers in Digital Health},
  year    = {2020},
  volume  = {2},
  pages   = {13},
  doi     = {10.3389/fdgth.2020.00013}
}

@article{zucker1997combining,
  author  = {Zucker, Deborah R. and Schmid, Christopher H. and
             McIntosh, Martin W. and D'Agostino, Ralph B. and Selker,
             Harry P. and Lau, Joseph},
  title   = {Combining Single Patient ({N-of-1}) Trials to Estimate
             Population Treatment Effects and to Evaluate Individual
             Patient Responses to Treatment},
  journal = {Journal of Clinical Epidemiology},
  year    = {1997},
  volume  = {50},
  number  = {4},
  pages   = {401--410},
  doi     = {10.1016/S0895-4356(96)00429-5}
}

@article{duan2013single,
  author  = {Duan, Naihua and Kravitz, Richard L. and Schmid,
             Christopher H.},
  title   = {Single-Patient ({n-of-1}) Trials: A Pragmatic Clinical
             Decision Methodology for Patient-Centered Comparative
             Effectiveness Research},
  journal = {Journal of Clinical Epidemiology},
  year    = {2013},
  volume  = {66},
  number  = {8, Supplement},
  pages   = {S21--S28},
  doi     = {10.1016/j.jclinepi.2013.04.006}
}

@article{schork2015personalized,
  author  = {Schork, Nicholas J.},
  title   = {Personalized Medicine: Time for One-Person Trials},
  journal = {Nature},
  year    = {2015},
  volume  = {520},
  number  = {7549},
  pages   = {609--611},
  doi     = {10.1038/520609a}
}

@article{hawksworth2024methodological,
  author  = {Hawksworth, Olivia and Chatters, Robin and Julious,
             Steven and Cook, Andrew and Biggs, Katie and Solaiman,
             Kiera and Quah, Michael C. H. and Cheong, Sxe Chang},
  title   = {A Methodological Review of Randomised {n-of-1} Trials},
  journal = {Trials},
  year    = {2024},
  volume  = {25},
  pages   = {263},
  doi     = {10.1186/s13063-024-08100-1}
}

@article{nikles2011aggregating,
  author  = {Nikles, Jane and Mitchell, Geoffrey K. and Schluter,
             Philip and Good, Phillip and Hardy, Janet and Rowett,
             Debra and Shelby-James, Tania and Vohra, Sunita and
             Currow, David},
  title   = {Aggregating Single Patient ({n-of-1}) Trials in
             Populations Where Recruitment and Retention Was
             Difficult: The Case of Palliative Care},
  journal = {Journal of Clinical Epidemiology},
  year    = {2011},
  volume  = {64},
  number  = {5},
  pages   = {471--480},
  doi     = {10.1016/j.jclinepi.2010.05.009}
}

@article{gartner2023comparison,
  author  = {G{\"a}rtner, Thomas and Schneider, Juliana and Arnrich,
             Bert and Konigorski, Stefan},
  title   = {Comparison of {Bayesian} Networks, {G-estimation} and
             Linear Models to Estimate Causal Treatment Effects in
             Aggregated {N-of-1} Trials with Carry-over Effects},
  journal = {BMC Medical Research Methodology},
  year    = {2023},
  volume  = {23},
  pages   = {191},
  doi     = {10.1186/s12874-023-02012-5}
}

@article{blackston2019comparison,
  author  = {Blackston, J. Walker and Chapple, Andrew G. and McGree,
             James M. and McDonald, Suzanne and Nikles, Jane},
  title   = {Comparison of Aggregated {N-of-1} Trials with Parallel
             and Crossover Randomized Controlled Trials Using
             Simulation Studies},
  journal = {Healthcare},
  year    = {2019},
  volume  = {7},
  number  = {4},
  pages   = {137},
  doi     = {10.3390/healthcare7040137}
}

@article{wang2019power,
  author  = {Wang, Yanpin and Schork, Nicholas J.},
  title   = {Power and Design Issues in Crossover-Based {N-of-1}
             Clinical Trials with Fixed Data Collection Periods},
  journal = {Healthcare},
  year    = {2019},
  volume  = {7},
  number  = {3},
  pages   = {84},
  doi     = {10.3390/healthcare7030084}
}

@article{chen2014comparison,
  author  = {Chen, Xinlin and Chen, Pingyan},
  title   = {A Comparison of Four Methods for the Analysis of
             {N-of-1} Trials},
  journal = {PLoS ONE},
  year    = {2014},
  volume  = {9},
  number  = {2},
  pages   = {e87752},
  doi     = {10.1371/journal.pone.0087752}
}

@article{elbourne2002meta,
  author  = {Elbourne, Diana R. and Altman, Douglas G. and Higgins,
             Julian P. T. and Curtin, Francois and Worthington, Helen
             V. and Vail, Andy},
  title   = {Meta-analyses Involving Cross-over Trials:
             Methodological Issues},
  journal = {International Journal of Epidemiology},
  year    = {2002},
  volume  = {31},
  number  = {1},
  pages   = {140--149},
  doi     = {10.1093/ije/31.1.140}
}

@article{matthews2013two,
  author  = {Matthews, John N. S. and Henderson, Robin},
  title   = {Two-Period, Two-Treatment Crossover Designs Subject to
             Non-Ignorable Missing Data},
  journal = {Biostatistics},
  year    = {2013},
  volume  = {14},
  number  = {4},
  pages   = {626--638},
  doi     = {10.1093/biostatistics/kxt009}
}

@article{matthews2023contrasting,
  author  = {Matthews, John N. S. and Bazakou, Sofia and Henderson,
             Robin and Sharples, Linda D.},
  title   = {Contrasting Principal Stratum and Hypothetical Strategy
             Estimands in Multi-Period Crossover Trials with
             Incomplete Data},
  journal = {Biometrics},
  year    = {2023},
  volume  = {79},
  number  = {3},
  pages   = {1896--1907},
  doi     = {10.1111/biom.13777}
}

@article{rosenkranz2015analysis,
  author  = {Rosenkranz, Gerd K.},
  title   = {Analysis of Cross-over Studies with Missing Data},
  journal = {Statistical Methods in Medical Research},
  year    = {2015},
  volume  = {24},
  number  = {4},
  pages   = {420--433},
  doi     = {10.1177/0962280214521349}
}

@article{godolphin2019dropout,
  author  = {Godolphin, P. J. and Godolphin, E. J.},
  title   = {Robustness of Crossover Trials Against Subject
             Drop-out: Examples of Perpetually Connected Designs},
  journal = {Statistical Methods in Medical Research},
  year    = {2019},
  volume  = {28},
  number  = {3},
  pages   = {788--800},
  doi     = {10.1177/0962280217736541}
}

@article{godolphin2019robust,
  author  = {Godolphin, P. J. and Godolphin, E. J.},
  title   = {Robust Assessment of Two-Treatment Higher-Order
             Cross-over Designs Against Missing Values},
  journal = {Computational Statistics \& Data Analysis},
  year    = {2019},
  volume  = {132},
  pages   = {31--45},
  doi     = {10.1016/j.csda.2018.06.020}
}

@article{pareek2023likelihood,
  author  = {Pareek, Savita and Das, Kalyan and Mukhopadhyay, Siuli},
  title   = {Likelihood-Based Missing Data Analysis in Crossover
             Trials},
  journal = {Brazilian Journal of Probability and Statistics},
  year    = {2023},
  volume  = {37},
  number  = {2},
  pages   = {329--350},
  doi     = {10.1214/23-BJPS570}
}

@article{peng2018handling,
  author  = {Peng, Chao-Ying Joanne and Chen, Li-Ting},
  title   = {Handling Missing Data in Single-Case Studies},
  journal = {Journal of Modern Applied Statistical Methods},
  year    = {2018},
  volume  = {17},
  number  = {1},
  pages   = {eP2488},
  doi     = {10.22237/jmasm/1525133280}
}

@article{chen2019dealing,
  author  = {Chen, Li-Ting and Feng, Yanan and Wu, Po-Ju and Peng,
             Chao-Ying Joanne},
  title   = {Dealing with Missing Data by {EM} in Single-Case
             Studies},
  journal = {Behavior Research Methods},
  year    = {2019},
  volume  = {52},
  number  = {1},
  pages   = {131--150},
  doi     = {10.3758/s13428-019-01210-8}
}

@article{peng2021assessing,
  author  = {Peng, Chao-Ying Joanne and Chen, Li-Ting},
  title   = {Assessing Intervention Effects in the Presence of
             Missing Scores},
  journal = {Education Sciences},
  year    = {2021},
  volume  = {11},
  number  = {2},
  pages   = {76},
  doi     = {10.3390/educsci11020076}
}

@article{de2022randomized,
  author  = {De, Tamal Kumar and Onghena, Patrick},
  title   = {The Randomized Marker Method for Single-Case
             Randomization Tests: Handling Data Missing at Random and
             Data Missing Not at Random},
  journal = {Behavior Research Methods},
  year    = {2022},
  volume  = {54},
  number  = {6},
  pages   = {2905--2938},
  doi     = {10.3758/s13428-021-01781-5}
}

@article{tate2016scribe,
  author  = {Tate, Robyn L. and Perdices, Michael and Rosenkoetter,
             Ulrike and Shadish, William and Vohra, Sunita and Barlow,
             David H. and Horner, Robert and Kazdin, Alan and
             Kratochwill, Thomas and McDonald, Skye and Sampson,
             Margaret and Shamseer, Larissa and Togher, Leanne and
             Albin, Richard},
  title   = {The Single-Case Reporting Guideline in {BEhavioural}
             Interventions ({SCRIBE}) 2016 Statement},
  journal = {Archives of Scientific Psychology},
  year    = {2016},
  volume  = {4},
  number  = {1},
  pages   = {1--9},
  doi     = {10.1037/arc0000026}
}
```

Sources that differed (year, volume, pages):

- Rosenkranz: Crossref 'issued' 2014-02-04 (online) against volume 24
  issue 4 (2015); the BibTeX uses 2015 (print volume).
- Godolphin and Godolphin SMRM: online 2017-11-16, print volume 28(3),
  2019; BibTeX uses 2019.
- Chen et al. 2019: Crossref issued 2019-02-25 (online) with volume 52
  issue 1; I did not confirm the print year of volume 52 (likely 2020,
  unverified), so the BibTeX keeps 2019 and the print year should be
  checked before submission.
- Matthews et al. 2023: online 2022-10-29, volume 79 (2023); BibTeX 2023.
- De and Onghena: online 2022-02-07, volume 54 (2022).
- Jones and Kenward: Crossref issued 2014-10-08 (e-book); Routledge page
  gives copyright 2015. BibTeX keeps 2014 (matches references.bib).
- Vohra CENT: BMJ 350:h1738 and a J Clin Epidemiol co-publication
  (76:9-17) both exist; both confirmed by Crossref.
- Gaertner/Gärtner: Crossref and PMC spell 'Gaertner' in the title
  metadata; the Zotero and the BibTeX above use the umlaut form.
- Repository defect found while checking: in references.bib the key
  kratochwillSinglecaseExperimentalDesigns2013 carries
  doi 10.1037/a0029312, which Crossref resolves to Smith JD (2012),
  Psychological Methods 17(4):510-550, not Kratochwill et al. The key
  kravitzSinglepatientNof1Trials2014 carries the same DOI as
  duan2013 (10.1016/j.jclinepi.2013.04.006), which Crossref assigns to
  Duan, Kravitz and Schmid (2013). I did not edit references.bib.

## 3. UNVERIFIED (kept out of the BibTeX)

- Lui (crossover with missing data): Crossref query 'Lui crossover trials
  missing data dropout' returned no Lui item; not found.
- Kratochwill et al. What Works Clearinghouse SCED pilot standards (2010,
  IES report): no source fetched. The journal version, Kratochwill et al.
  2013, Remedial Spec Educ 34(1):26-38, doi 10.1177/0741932512452794, was
  confirmed bibliographically in Crossref only; its text was not read, so
  nothing is claimed about missing data in it.
- Shadish and Sullivan 2011, Behav Res Methods 43(4):971-980, doi
  10.3758/s13428-011-0111-y, and Smith 2012, Psychol Methods 17(4):
  510-550, doi 10.1037/a0029312: bibliographic fields confirmed in
  Crossref; content not read; no attrition claim made.
- Moeyaert and colleagues: Zotero holds several Moeyaert multilevel
  SCED simulations (keys SG5GFBHN, 6WDHWY3M, 7NGPURI3); titles show no
  missing-data focus; not read and not kept.
- Curtin, Altman and Elbourne 2002, Stat Med 21(15):2131-2144, doi
  10.1002/sim.1205 (part I) and 2145-2159, doi 10.1002/sim.1206 (part II):
  confirmed (Crossref, Europe PMC PMID 12210629), but the abstract is
  about pooling parallel and crossover trials, not missing data.
- Cochrane Handbook ch. 23 (Higgins, Eldridge, Li 2019, doi
  10.1002/9781119536604.ch23, pp. 569-593): bibliographic record confirmed
  in Crossref; section 23.2 text not read.
- Bhattacharjee 2020, Ann Data Sci 7(3):447-460, doi
  10.1007/s40745-020-00303-y ('missing observations for three arms and
  three periods crossover'): bibliographic fields confirmed; abstract
  blocked by the publisher; content unknown.
- Bazakou, Henderson, Sharples, Matthews 2015, Trials 16(Suppl 2):P140,
  doi 10.1186/1745-6215-16-s2-p140 (complete-case bias in Williams
  squares under MNAR): a conference abstract; only the Crossref title was
  read.
- Senn 2002 and Schork 2015 are in the table on bibliographic evidence
  only; their relevance to missing data is unconfirmed.
- Kravitz et al. on N-of-1 trials: the Zotero chapter (WJR7DT6D) was
  not re-checked in this task; the only Kravitz item verified here is
  Duan, Kravitz and Schmid 2013.
- Percha et al. 2019, J Med Internet Res 21(4):e12641 (Crossref
  confirmed): page could not be fetched, so whether it models missing
  data is unknown.

## 4. Searches run and what was not found

| search | returned methodological work on missing data in N-of-1 or crossover? |
|---|---|
| Zotero title search 'crossover missing data' | No items |
| Zotero title search 'dropout N-of-1' | No items |
| Zotero title search 'CONSORT crossover' | No items |
| Zotero semantic: 'missing observations in single-case experimental designs' | No SCED missing-data item; hits were parallel-group longitudinal methods (Mallinckrodt, Hu et al.) |
| Zotero semantic: 'withdrawals and incomplete data in crossover trials analysis' | Only Blackston 2019, Duan chapter, Wang and Schork 2019, Senn 2024; none treats missing data |
| Full listing of Zotero collection pmsimstats-ng (200 items) | Gärtner 2023 only; no crossover-missing-data paper in the collection |
| Project files: references.bib, docs/29 lexicon, docs/90 literature file | Used for candidate DOIs only; entries re-verified against Crossref, not copied |
| Web: 'missing data single-case experimental designs multiple baseline simulation' | Yes: Chen 2019 (EM, MAR), Peng and Chen 2018, 2021, De and Onghena 2022 |
| Web: 'analysis of cross-over trials with missing data dropout mixed model multiple imputation' | Yes: Rosenkranz 2015, Pareek 2023, Matthews and Henderson 2013 |
| Web: 'N-of-1 trials missing data dropout withdrawal systematic review proportion' | Partly: Hawksworth 2024 (median randomized 9, completing 7); no pooled dropout rate; Gabler 2011 (108 trials) reports no attrition figures |
| Web: 'Rosenkranz analysis of cross-over studies with missing data' | Yes: bibliographic record; Godolphin papers surfaced |
| Web: 'N-of-1 ... missing data ... incomplete cycles ... series' | Only Gärtner 2023 simulates missingness; Chen and Chen 2014 states it did not |
| Web: 'ITT per-protocol crossover withdrawals carryover MNAR review' | Reporting review (Mills 2009), Dwan 2019; no dedicated review of MNAR withdrawal in crossover |
| Web: 'Cochrane Handbook chapter 23 crossover missing data' | Chapter located; crossover text not read |
| Web: 'estimands intercurrent events crossover dropout after first period' | Yes: Matthews et al. 2023; otherwise generic ICH E9(R1) material |
| Web: 'ABAB reversal missing data imputation SCED simulation attrition' | Partial: same Behav Res Methods work; no ABAB-specific dropout simulation found |
| Web: 'informative dropout crossover pattern mixture sensitivity analysis' | No crossover-specific pattern-mixture source beyond Matthews and Henderson 2013 |
| Crossref bibliographic queries (Rosenkranz, Godolphin, Lui, Matthews, Kenward and Roger, Peng and Chen, Percha, SCRIBE, Shadish, Kratochwill, Senn, Jones) | Located the entries above; no Lui item |

Subtopics with no methodological literature found:

- Aggregated or series-of-N-of-1 meta-analysis with missing periods: no
  paper found; Zucker 1997 and Nikles 2011 do not address it in their
  abstracts.
- Imputation or sensitivity analysis specific to N-of-1 trials: none
  found; only protocols and Gärtner 2023 (which recommends multiple
  imputation after simulating dropout).
- Missing data in ABAB or multiple-baseline designs with participant
  dropout (as opposed to missing observations within a series): none
  found. Simulation work covers AB designs under MAR (Chen 2019) and
  randomization tests under MAR and MNAR (De and Onghena 2022).
- Per-protocol versus intention-to-treat in crossover: only descriptive
  reporting evidence (Mills 2009) and CONSORT guidance (Dwan 2019); no
  dedicated methods paper found.
- Reviews of missing-data handling in N-of-1 trials: none; Hawksworth
  2024 reports counts only.

## 5. Synthesis

The verified literature establishes that dropout in crossover and N-of-1
designs is not ignorable by default. The CONSORT crossover extension
(Dwan 2019) states that dropout may be informative and that missing data
bias estimates when carryover or period effects exist; Mills 2009 shows
reporting is poor (71% of 127 trials ignored carryover; 2% had a flow
diagram). Methods work exists for the two-period and multi-period
crossover: mixed models under missing at random (Rosenkranz 2015),
non-ignorable dropout in AB/BA designs (Matthews and Henderson 2013),
estimand choice (Matthews 2023), and design-stage robustness to dropout
(Godolphin and Godolphin 2019). For SCEDs, about 18% to 24% of published
studies have missing data, and simulations cover AB designs under MAR (Chen
2019) and randomization tests under MAR and MNAR (De and Onghena 2022).
For aggregated N-of-1 designs, only Hendrickson 2020 (response-dependent
censoring hazard) and Gärtner 2023 (random and block missingness with
carryover) simulate dropout, while Blackston 2019 and Chen and Chen 2014
did not.

What is not established: a validated, mechanism-parameterized dropout
process for N-of-1 series; how carryover and informative dropout jointly
affect biomarker-by-treatment interaction tests; any N-of-1 meta-analytic
method for missing periods; and any population-level dropout rate for
N-of-1 trials (Hawksworth 2024 gives only median counts). These gaps
define the contribution of paper 16.
