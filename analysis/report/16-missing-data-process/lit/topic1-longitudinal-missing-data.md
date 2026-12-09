# Topic 1: robustness of longitudinal methods to missing outcome data, and simulation practice
*2026-12-09 12:00 PST*

Paper 16 literature base, topic 1. Every entry below was checked in this
task against the Crossref record for the DOI (fetched via the Crossref
REST API) and, where stated, a second source (Zotero library item,
PubMed or Europe PMC record, publisher page). 'Basis' in the table says
what text the one-sentence statement rests on: 'abstract' means the
abstract was read in this task; 'title' means only the verified title
and bibliographic record were read, so the statement is limited to what
the title asserts.

## 1. Table

| key | citation | what it establishes | how verified | relevance to paper 16 |
|---|---|---|---|---|
| rubin1976 | Rubin DB (1976) Inference and missing data. Biometrika 63(3):581-592 | Title only: introduces the framework under which the missingness process can be ignored for inference (basis: title). | Crossref 10.1093/biomet/63.3.581; Zotero M7C5BBF2 | Source of the MCAR/MAR/MNAR taxonomy that the dropout process parameterizes. |
| littlerubin2019 | Little RJA, Rubin DB (2019) Statistical Analysis with Missing Data, 3rd ed. Wiley | Standard textbook treatment of missing-data mechanisms and methods (basis: title and series record). | Crossref 10.1002/9781119482260 | General reference for mechanisms, complete-case, likelihood and weighting. |
| molenberghs2007 | Molenberghs G, Kenward MG (2007) Missing Data in Clinical Studies. Wiley | Book-length treatment of missing data in clinical studies (basis: title). | Crossref 10.1002/9780470510445 | Clinical-trial focused companion to Little and Rubin. |
| fitzmaurice2011 | Fitzmaurice GM, Laird NM, Ware JH (2011) Applied Longitudinal Analysis, 2nd ed. Wiley | Textbook for longitudinal regression (mixed models, GEE) including incomplete data (basis: title). | Crossref 10.1002/9781119513469 (2nd edition, 2011) | Background for mixed-model and GEE analyses of repeated outcomes. |
| liang1986 | Liang K-Y, Zeger SL (1986) Longitudinal data analysis using generalized linear models. Biometrika 73(1):13-22 | Title only: GEE for longitudinal data (basis: title; the missing-data behavior of GEE is described in Touloumi 2001 and Preisser 2002 abstracts below). | Crossref 10.1093/biomet/73.1.13 | Origin of GEE, the unweighted comparator to IPW. |
| diggle1994 | Diggle P, Kenward MG (1994) Informative drop-out in longitudinal data analysis. Applied Statistics 43(1):49-93 | Title only: a model for informative dropout in longitudinal data (basis: title). | Crossref 10.2307/2986113; Zotero QC3KSUD4 (pages 49-93) | Canonical selection model with dropout hazard depending on past and current outcome; closest model to the paper's dropout process. |
| wu1988 | Wu MC, Carroll RJ (1988) Estimation and comparison of changes in the presence of informative right censoring by modeling the censoring process. Biometrics 44(1):175-188 | Title only: models the censoring process to handle informative right censoring (basis: title; a later review describes it as a shared-parameter model, secondary). | Crossref 10.2307/2531905; OpenAlex; pages see note below | Origin of the shared-parameter idea; relevant to the latent-effect term. |
| little1993 | Little RJA (1993) Pattern-mixture models for multivariate incomplete data. JASA 88(421):125-134 | Title only: pattern-mixture models for multivariate incomplete data (basis: title). | Crossref 10.1080/01621459.1993.10594302 | Pattern-mixture framework for MNAR sensitivity. |
| little1995 | Little RJA (1995) Modeling the drop-out mechanism in repeated-measures studies. JASA 90(431):1112-1121 | Title only: models the dropout mechanism in repeated-measures studies (basis: title). | Crossref 10.1080/01621459.1995.10476615 | Taxonomy of selection, pattern-mixture and random-effect dropout models. |
| follmann1995 | Follmann D, Wu M (1995) An approximate generalized linear model with random effects for informative missing data. Biometrics 51(1):151-168 | Title only: random-effects model for informative missingness (basis: title). | Crossref 10.2307/2533322; Europe PMC (pages 151-168) | Shared-parameter model with a latent subject effect driving dropout. |
| hogan1997 | Hogan JW, Laird NM (1997) Mixture models for the joint distribution of repeated measures and event times. Stat Med 16(3):239-257 | Title only: mixture models jointly for repeated measures and event times (basis: title). | Crossref 10.1002/(sici)1097-0258(19970215)16:3<239::aid-sim483>3.0.co;2-x | Joint-modeling reference for dropout times and longitudinal outcomes. |
| robins1994 | Robins JM, Rotnitzky A, Zhao LP (1994) Estimation of regression coefficients when some regressors are not always observed. JASA 89(427):846-866 | Title only: estimation of regression coefficients when some regressors are not always observed (basis: title); the weighting approach is described in Seaman and White 2013 as IPW. | Crossref 10.1080/01621459.1994.10476818 | Foundation of inverse probability weighted estimating equations. |
| robins1995 | Robins JM, Rotnitzky A, Zhao LP (1995) Analysis of semiparametric regression models for repeated outcomes in the presence of missing data. JASA 90(429):106-121 | Title only: semiparametric regression for repeated outcomes with missing data (basis: title). | Crossref 10.1080/01621459.1995.10476493 | Longitudinal IPW/AIPW with dropout; basis of the weighted analysis arm. |
| rotnitzky1998 | Rotnitzky A, Robins JM, Scharfstein DO (1998) Semiparametric regression for repeated outcomes with nonignorable nonresponse. JASA 93(444):1321-1339 | Title only: semiparametric regression for repeated outcomes under nonignorable nonresponse (basis: title). | Crossref 10.1080/01621459.1998.10473795 | Sensitivity-parameter approach for MNAR with weighting. |
| carpenter2006 | Carpenter JR, Kenward MG, Vansteelandt S (2006) A comparison of multiple imputation and doubly robust estimation for analyses with missing data. JRSS A 169(3):571-584 | Abstract: IPW is conceptually simple but inefficient and sensitive to the weighting model, and doubly robust estimators were developed to improve it. | Crossref 10.1111/j.1467-985x.2006.00407.x (abstract read) | Compares weighting with imputation; context for the IPW arm's weight-model sensitivity. |
| bang2005 | Bang H, Robins JM (2005) Doubly robust estimation in missing data and causal inference models. Biometrics 61(4):962-973 | Title only: doubly robust estimation in missing data (basis: title). | Crossref 10.1111/j.1541-0420.2005.00377.x | Doubly robust estimator reference. |
| seaman2013 | Seaman SR, White IR (2013) Review of inverse probability weighting for dealing with missing data. Stat Methods Med Res 22(3):278-295 | Title only: reviews IPW for missing data (basis: title). | Crossref 10.1177/0962280210395740 (print 2013-06, online 2011-01-10); PubMed | Review of IPW methods and their assumptions. |
| seaman2018 | Seaman SR, Vansteelandt S (2018) Introduction to double robust methods for incomplete data. Stat Sci 33(2):184-197 | Abstract: most methods are IPW or imputation strategies, and double robust methods combine them to be more efficient than IPW and more robust to misspecification than imputation. | Crossref 10.1214/18-sts647 (abstract read) | Recent overview of the IPW versus imputation versus doubly robust trade-off. |
| preisser2002 | Preisser JS, Lohman KK, Rathouz PJ (2002) Performance of weighted estimating equations for longitudinal binary data with drop-outs missing at random. Stat Med 21(20):3035-3054 | Abstract: under MAR dropout unweighted GEE can be biased, weighted estimating equations are consistent when the dropout model is correct, and a simulation compares the two. | Crossref 10.1002/sim.1241 (abstract read) | Simulation precedent for weighted versus unweighted GEE under dropout. |
| touloumi2001 | Touloumi G, Babiker AG, Pocock SJ, Darbyshire JH (2001) Impact of missing data due to drop-outs on estimators for rates of change in longitudinal studies: a simulation study. Stat Med 20(24):3715-3728 | Abstract: compares bias and efficiency of six methods (GEE, OLS-based, conditional linear, random effects, joint model) under MCAR, MAR and non-ignorable dropout by simulation. | Crossref 10.1002/sim.1114; PubMed abstract read; Zotero S3LNNBI6 | Direct precedent: simulation of slope estimation under three mechanisms. |
| molenberghs2004 | Molenberghs G, Thijs H, Jansen I, Beunckens C, Kenward MG, Mallinckrodt C, Carroll RJ (2004) Analyzing incomplete longitudinal clinical trial data. Biostatistics 5(3):445-464 | Abstract (paraphrased): complete case and LOCF rest on restrictive assumptions, likelihood-based MAR analyses are valid under weaker assumptions, and MNAR models are best used in sensitivity analysis. | Crossref 10.1093/biostatistics/kxh001; OUP page read (full author list); Zotero 9QGT94QB | Supports likelihood-based as the default comparator and MNAR as sensitivity. |
| mallinckrodt2001 | Mallinckrodt CH, Clark WS, David SR (2001) Accounting for dropout bias using mixed-effects models. J Biopharm Stat 11(1-2):9-21 | Title only: mixed-effects models to account for dropout bias (basis: title). | Crossref 10.1081/bip-100104194; Zotero AFDDTQH5 | Mixed-model analysis of incomplete trial data. |
| mallinckrodt2008 | Mallinckrodt CH, Lane PW, Schnell D, Peng Y, Mancuso JP (2008) Recommendations for the primary analysis of continuous endpoints in longitudinal clinical trials. Drug Inf J 42(4):303-319 | Title only: recommendations for primary analysis of continuous longitudinal endpoints (basis: title). | Crossref 10.1177/009286150804200402 | Regulatory-oriented guidance favoring MMRM-type primary analyses. |
| hogan2004 | Hogan JW, Roy J, Korkontzelou C (2004) Handling drop-out in longitudinal studies. Stat Med 23(9):1455-1497 | Abstract: tutorial synthesizing techniques for outcome-related dropout, emphasizing regression-based methods and likelihood-based and semiparametric assumptions. | Crossref 10.1002/sim.1728 (abstract read) | Tutorial covering selection, pattern-mixture, shared-parameter and weighting. |
| ibrahim2009 | Ibrahim JG, Molenberghs G (2009) Missing data methods in longitudinal studies: a review. TEST 18(1):1-43 | Abstract: reviews patterns, mechanisms, modeling frameworks, inferential paradigms and sensitivity analysis frameworks for incomplete longitudinal data. | Crossref 10.1007/s11749-009-0138-x; PubMed abstract read | Single review spanning all method families in the topic. |
| philipson2008 | Philipson PM, Ho WK, Henderson R (2008) Comparative review of methods for handling drop-out in longitudinal studies. Stat Med 27(30):6276-6298 | Abstract: compares several dropout-handling methods, with attention to model misspecification and dependence on core assumptions. | Crossref 10.1002/sim.3450 (abstract read) | Evidence on robustness to misspecified dropout models. |
| matthews2013 | Matthews JNS, Henderson R (2013) Two-period, two-treatment crossover designs subject to non-ignorable missing data. Biostatistics 14(4):626-638 | Abstract: examines robustness of MAR-based analysis in two-period crossover designs when data are non-ignorably missing, finding AB/BA still has good properties unless dropout depends on the period difference. | Crossref 10.1093/biostatistics/kxt009; PubMed abstract read | Only crossover-specific dropout result found; directly relevant to N-of-1 style designs. |
| little2012 | Little RJ, D'Agostino R, Cohen ML, Dickersin K, Emerson SS, Farrar JT, Frangakis C, Hogan JW, Molenberghs G, Murphy SA, Neaton JD, Rotnitzky A, Scharfstein D, Shih WJ, Siegel JP, Stern H (2012) The prevention and treatment of missing data in clinical trials. N Engl J Med 367(14):1355-1360 | Title only (PubMed record has no abstract): the NEJM statement of the NRC panel's recommendations (basis: title). | Crossref 10.1056/nejmsr1203730; PubMed | Regulatory-facing summary of recommendations including sensitivity analysis. |
| nrc2010 | National Research Council (2010) The Prevention and Treatment of Missing Data in Clinical Trials. National Academies Press, Washington, DC | Title only: the panel report (basis: title; Permutt 2016 abstract, read, states the panel recommended sensitivity analyses be part of primary reporting). | Crossref 10.17226/12955; Zotero 9GY7ZSTY | Primary source for the sensitivity-analysis recommendation. |
| ich2019 | International Council for Harmonisation (2019) E9(R1) Addendum on estimands and sensitivity analysis in clinical trials to the guideline on statistical principles for clinical trials. Final version, adopted 20 November 2019 | Cover page read: final ICH guideline, Step 4, adopted 20 November 2019. | ICH PDF cover page (text extracted); EMA page (EMA/CHMP/ICH/436221/2017, effective 30 July 2020). No DOI. | Estimand framing for intercurrent events such as dropout. |
| cro2020 | Cro S, Morris TP, Kenward MG, Carpenter JR (2020) Sensitivity analysis for clinical trials with missing continuous outcome data using controlled multiple imputation: a practical guide. Stat Med 39(21):2815-2842 | Abstract: tutorial on controlled multiple imputation (delta-based and reference-based) for sensitivity analysis with missing continuous outcomes. | Crossref 10.1002/sim.8569 (abstract read) | Current MNAR sensitivity practice. |
| morris2019 | Morris TP, White IR, Crowther MJ (2019) Using simulation studies to evaluate statistical methods. Stat Med 38(11):2074-2102 | Abstract: simulation studies are often poorly designed, analyzed and reported, and the tutorial gives a structured approach to planning, coding, analysis and reporting. | Crossref 10.1002/sim.8086 (abstract read) | Governing reporting standard (ADEMP) for the paper's simulations. |
| burton2006 | Burton A, Altman DG, Royston P, Holder RL (2006) The design of simulation studies in medical statistics. Stat Med 25(24):4279-4292 | Abstract: very few published simulation studies give enough detail to understand how they were designed, and a detailed protocol is recommended. | Crossref 10.1002/sim.2673 (abstract read) | Earlier reporting guidance supporting disclosure of the data-generating details. |
| zhang2023 | Zhang X (2023) How to generate missing data for simulation studies. The Quantitative Methods for Psychology 19(2):100-122 | Abstract (paraphrased): literature gives little guidance on which values to delete in simulations, so researchers should specify missing data rules, with guidance on mechanisms, patterns, trade-offs and recommendations. | Crossref 10.20982/tqmp.19.2.p100; tqmp.org page read | Most direct guidance on how simulations generate missingness. |
| schouten2018 | Schouten RM, Lugtig P, Vink G (2018) Generating missing values for simulation purposes: a multivariate amputation procedure. J Stat Comput Simul 88(15):2909-2930 | Title only: a multivariate amputation procedure for generating missing values (basis: title; publisher page returned 403). | Crossref 10.1080/00949655.2018.1491577 | Algorithmic alternative for generating MAR/MNAR missingness; contrast with hazard-based dropout. |

Notes on bibliographic discrepancies between sources:

- Seaman and White: Crossref issued date is 2011 (online-first, 10 Jan
  2011); the print record (Crossref and PubMed) is vol. 22(3), June
  2013. BibTeX uses 2013.
- Wu and Carroll: Crossref and OpenAlex list only the first page (175).
  The end page 188 comes from a secondary citation (a Springer chapter
  citing 'Biometrics, 44, 175-188', seen in a search result snippet, not
  a primary record). Treat the page range as partially verified.
- Diggle and Kenward: Crossref gives page '49' only; Zotero gives 49-93.
- Hogan and Laird: the volume-16 issue number is 3 (February 1997) in
  the Crossref DOI string; an issue-8 form I first tried does not exist.
- Little and Rubin and Fitzmaurice et al.: Crossref gives no page count;
  editions (3rd, 2nd) are as stated in the Crossref title or record.
- Molenberghs et al. 2004: Crossref lists only 'Molenberghs, G.'; the
  full author list is from the OUP page and Zotero.
- NRC 2010: Crossref lists no author; the corporate author is from
  Zotero. The publisher page returned 403.

## 2. BibTeX (verified entries only)

```bibtex
@article{rubin1976inference,
  author  = {Rubin, Donald B.},
  title   = {Inference and missing data},
  journal = {Biometrika},
  year    = {1976},
  volume  = {63},
  number  = {3},
  pages   = {581--592},
  doi     = {10.1093/biomet/63.3.581}
}

@book{little2019statistical,
  author    = {Little, Roderick J. A. and Rubin, Donald B.},
  title     = {Statistical Analysis with Missing Data},
  edition   = {3},
  publisher = {Wiley},
  year      = {2019},
  doi       = {10.1002/9781119482260}
}

@book{molenberghs2007missing,
  author    = {Molenberghs, Geert and Kenward, Michael G.},
  title     = {Missing Data in Clinical Studies},
  publisher = {Wiley},
  year      = {2007},
  doi       = {10.1002/9780470510445}
}

@book{fitzmaurice2011applied,
  author    = {Fitzmaurice, Garrett M. and Laird, Nan M. and Ware, James H.},
  title     = {Applied Longitudinal Analysis},
  edition   = {2},
  publisher = {Wiley},
  year      = {2011},
  doi       = {10.1002/9781119513469}
}

@article{liang1986longitudinal,
  author  = {Liang, Kung-Yee and Zeger, Scott L.},
  title   = {Longitudinal data analysis using generalized linear models},
  journal = {Biometrika},
  year    = {1986},
  volume  = {73},
  number  = {1},
  pages   = {13--22},
  doi     = {10.1093/biomet/73.1.13}
}

@article{diggle1994informative,
  author  = {Diggle, Peter and Kenward, Michael G.},
  title   = {Informative Drop-Out in Longitudinal Data Analysis},
  journal = {Applied Statistics},
  year    = {1994},
  volume  = {43},
  number  = {1},
  pages   = {49--93},
  doi     = {10.2307/2986113}
}

@article{wu1988estimation,
  author  = {Wu, Margaret C. and Carroll, Raymond J.},
  title   = {Estimation and Comparison of Changes in the Presence of Informative Right Censoring by Modeling the Censoring Process},
  journal = {Biometrics},
  year    = {1988},
  volume  = {44},
  number  = {1},
  pages   = {175--188},
  doi     = {10.2307/2531905}
}

@article{little1993pattern,
  author  = {Little, Roderick J. A.},
  title   = {Pattern-Mixture Models for Multivariate Incomplete Data},
  journal = {Journal of the American Statistical Association},
  year    = {1993},
  volume  = {88},
  number  = {421},
  pages   = {125--134},
  doi     = {10.1080/01621459.1993.10594302}
}

@article{little1995modeling,
  author  = {Little, Roderick J. A.},
  title   = {Modeling the Drop-Out Mechanism in Repeated-Measures Studies},
  journal = {Journal of the American Statistical Association},
  year    = {1995},
  volume  = {90},
  number  = {431},
  pages   = {1112--1121},
  doi     = {10.1080/01621459.1995.10476615}
}

@article{follmann1995approximate,
  author  = {Follmann, Dean and Wu, Margaret},
  title   = {An Approximate Generalized Linear Model with Random Effects for Informative Missing Data},
  journal = {Biometrics},
  year    = {1995},
  volume  = {51},
  number  = {1},
  pages   = {151--168},
  doi     = {10.2307/2533322}
}

@article{hogan1997mixture,
  author  = {Hogan, Joseph W. and Laird, Nan M.},
  title   = {Mixture Models for the Joint Distribution of Repeated Measures and Event Times},
  journal = {Statistics in Medicine},
  year    = {1997},
  volume  = {16},
  number  = {3},
  pages   = {239--257},
  doi     = {10.1002/(sici)1097-0258(19970215)16:3<239::aid-sim483>3.0.co;2-x}
}

@article{robins1994estimation,
  author  = {Robins, James M. and Rotnitzky, Andrea and Zhao, Lue Ping},
  title   = {Estimation of Regression Coefficients When Some Regressors are not Always Observed},
  journal = {Journal of the American Statistical Association},
  year    = {1994},
  volume  = {89},
  number  = {427},
  pages   = {846--866},
  doi     = {10.1080/01621459.1994.10476818}
}

@article{robins1995analysis,
  author  = {Robins, James M. and Rotnitzky, Andrea and Zhao, Lue Ping},
  title   = {Analysis of Semiparametric Regression Models for Repeated Outcomes in the Presence of Missing Data},
  journal = {Journal of the American Statistical Association},
  year    = {1995},
  volume  = {90},
  number  = {429},
  pages   = {106--121},
  doi     = {10.1080/01621459.1995.10476493}
}

@article{rotnitzky1998semiparametric,
  author  = {Rotnitzky, Andrea and Robins, James M. and Scharfstein, Daniel O.},
  title   = {Semiparametric Regression for Repeated Outcomes with Nonignorable Nonresponse},
  journal = {Journal of the American Statistical Association},
  year    = {1998},
  volume  = {93},
  number  = {444},
  pages   = {1321--1339},
  doi     = {10.1080/01621459.1998.10473795}
}

@article{carpenter2006comparison,
  author  = {Carpenter, James R. and Kenward, Michael G. and Vansteelandt, Stijn},
  title   = {A Comparison of Multiple Imputation and Doubly Robust Estimation for Analyses with Missing Data},
  journal = {Journal of the Royal Statistical Society Series A: Statistics in Society},
  year    = {2006},
  volume  = {169},
  number  = {3},
  pages   = {571--584},
  doi     = {10.1111/j.1467-985x.2006.00407.x}
}

@article{bang2005doubly,
  author  = {Bang, Heejung and Robins, James M.},
  title   = {Doubly Robust Estimation in Missing Data and Causal Inference Models},
  journal = {Biometrics},
  year    = {2005},
  volume  = {61},
  number  = {4},
  pages   = {962--973},
  doi     = {10.1111/j.1541-0420.2005.00377.x}
}

@article{seaman2013review,
  author  = {Seaman, Shaun R. and White, Ian R.},
  title   = {Review of inverse probability weighting for dealing with missing data},
  journal = {Statistical Methods in Medical Research},
  year    = {2013},
  volume  = {22},
  number  = {3},
  pages   = {278--295},
  doi     = {10.1177/0962280210395740}
}

@article{seaman2018introduction,
  author  = {Seaman, Shaun R. and Vansteelandt, Stijn},
  title   = {Introduction to Double Robust Methods for Incomplete Data},
  journal = {Statistical Science},
  year    = {2018},
  volume  = {33},
  number  = {2},
  pages   = {184--197},
  doi     = {10.1214/18-sts647}
}

@article{preisser2002performance,
  author  = {Preisser, John S. and Lohman, Kurt K. and Rathouz, Paul J.},
  title   = {Performance of weighted estimating equations for longitudinal binary data with drop-outs missing at random},
  journal = {Statistics in Medicine},
  year    = {2002},
  volume  = {21},
  number  = {20},
  pages   = {3035--3054},
  doi     = {10.1002/sim.1241}
}

@article{touloumi2001impact,
  author  = {Touloumi, G. and Babiker, A. G. and Pocock, S. J. and Darbyshire, J. H.},
  title   = {Impact of missing data due to drop-outs on estimators for rates of change in longitudinal studies: a simulation study},
  journal = {Statistics in Medicine},
  year    = {2001},
  volume  = {20},
  number  = {24},
  pages   = {3715--3728},
  doi     = {10.1002/sim.1114}
}

@article{molenberghs2004analyzing,
  author  = {Molenberghs, Geert and Thijs, Herbert and Jansen, Ivy and Beunckens, Caroline and Kenward, Michael G. and Mallinckrodt, Craig and Carroll, Raymond J.},
  title   = {Analyzing incomplete longitudinal clinical trial data},
  journal = {Biostatistics},
  year    = {2004},
  volume  = {5},
  number  = {3},
  pages   = {445--464},
  doi     = {10.1093/biostatistics/kxh001}
}

@article{mallinckrodt2001accounting,
  author  = {Mallinckrodt, Craig H. and Clark, W. Scott and David, Stacy R.},
  title   = {Accounting for Dropout Bias Using Mixed-Effects Models},
  journal = {Journal of Biopharmaceutical Statistics},
  year    = {2001},
  volume  = {11},
  number  = {1--2},
  pages   = {9--21},
  doi     = {10.1081/bip-100104194}
}

@article{mallinckrodt2008recommendations,
  author  = {Mallinckrodt, Craig H. and Lane, Peter W. and Schnell, Dan and Peng, Yahong and Mancuso, James P.},
  title   = {Recommendations for the Primary Analysis of Continuous Endpoints in Longitudinal Clinical Trials},
  journal = {Drug Information Journal},
  year    = {2008},
  volume  = {42},
  number  = {4},
  pages   = {303--319},
  doi     = {10.1177/009286150804200402}
}

@article{hogan2004handling,
  author  = {Hogan, Joseph W. and Roy, Jason and Korkontzelou, Christina},
  title   = {Handling drop-out in longitudinal studies},
  journal = {Statistics in Medicine},
  year    = {2004},
  volume  = {23},
  number  = {9},
  pages   = {1455--1497},
  doi     = {10.1002/sim.1728}
}

@article{ibrahim2009missing,
  author  = {Ibrahim, Joseph G. and Molenberghs, Geert},
  title   = {Missing data methods in longitudinal studies: a review},
  journal = {TEST},
  year    = {2009},
  volume  = {18},
  number  = {1},
  pages   = {1--43},
  doi     = {10.1007/s11749-009-0138-x}
}

@article{philipson2008comparative,
  author  = {Philipson, Peter M. and Ho, Weang Kee and Henderson, Robin},
  title   = {Comparative review of methods for handling drop-out in longitudinal studies},
  journal = {Statistics in Medicine},
  year    = {2008},
  volume  = {27},
  number  = {30},
  pages   = {6276--6298},
  doi     = {10.1002/sim.3450}
}

@article{matthews2013two,
  author  = {Matthews, John N. S. and Henderson, Robin},
  title   = {Two-period, two-treatment crossover designs subject to non-ignorable missing data},
  journal = {Biostatistics},
  year    = {2013},
  volume  = {14},
  number  = {4},
  pages   = {626--638},
  doi     = {10.1093/biostatistics/kxt009}
}

@article{little2012prevention,
  author  = {Little, Roderick J. and D'Agostino, Ralph and Cohen, Michael L. and Dickersin, Kay and Emerson, Scott S. and Farrar, John T. and Frangakis, Constantine and Hogan, Joseph W. and Molenberghs, Geert and Murphy, Susan A. and Neaton, James D. and Rotnitzky, Andrea and Scharfstein, Daniel and Shih, Weichung J. and Siegel, Jay P. and Stern, Hal},
  title   = {The Prevention and Treatment of Missing Data in Clinical Trials},
  journal = {New England Journal of Medicine},
  year    = {2012},
  volume  = {367},
  number  = {14},
  pages   = {1355--1360},
  doi     = {10.1056/nejmsr1203730}
}

@book{nrc2010prevention,
  author    = {{National Research Council}},
  title     = {The Prevention and Treatment of Missing Data in Clinical Trials},
  publisher = {National Academies Press},
  address   = {Washington, DC},
  year      = {2010},
  doi       = {10.17226/12955}
}

@techreport{ich2019e9r1,
  author      = {{International Council for Harmonisation of Technical Requirements for Pharmaceuticals for Human Use}},
  title       = {{ICH} Harmonised Guideline: Addendum on Estimands and Sensitivity Analysis in Clinical Trials to the Guideline on Statistical Principles for Clinical Trials {E9(R1)}},
  institution = {ICH},
  year        = {2019},
  note        = {Final version, adopted 20 November 2019}
}

@article{cro2020sensitivity,
  author  = {Cro, Suzie and Morris, Tim P. and Kenward, Michael G. and Carpenter, James R.},
  title   = {Sensitivity analysis for clinical trials with missing continuous outcome data using controlled multiple imputation: A practical guide},
  journal = {Statistics in Medicine},
  year    = {2020},
  volume  = {39},
  number  = {21},
  pages   = {2815--2842},
  doi     = {10.1002/sim.8569}
}

@article{morris2019using,
  author  = {Morris, Tim P. and White, Ian R. and Crowther, Michael J.},
  title   = {Using simulation studies to evaluate statistical methods},
  journal = {Statistics in Medicine},
  year    = {2019},
  volume  = {38},
  number  = {11},
  pages   = {2074--2102},
  doi     = {10.1002/sim.8086}
}

@article{burton2006design,
  author  = {Burton, Andrea and Altman, Douglas G. and Royston, Patrick and Holder, Roger L.},
  title   = {The design of simulation studies in medical statistics},
  journal = {Statistics in Medicine},
  year    = {2006},
  volume  = {25},
  number  = {24},
  pages   = {4279--4292},
  doi     = {10.1002/sim.2673}
}

@article{zhang2023generate,
  author  = {Zhang, Xijuan},
  title   = {How to Generate Missing Data For Simulation Studies},
  journal = {The Quantitative Methods for Psychology},
  year    = {2023},
  volume  = {19},
  number  = {2},
  pages   = {100--122},
  doi     = {10.20982/tqmp.19.2.p100}
}

@article{schouten2018generating,
  author  = {Schouten, Rianne Margaretha and Lugtig, Peter and Vink, Gerko},
  title   = {Generating missing values for simulation purposes: a multivariate amputation procedure},
  journal = {Journal of Statistical Computation and Simulation},
  year    = {2018},
  volume  = {88},
  number  = {15},
  pages   = {2909--2930},
  doi     = {10.1080/00949655.2018.1491577}
}
```

Existing keys in other bib files that duplicate entries here
(rubin1976, diggle1994, morris2019simulation, zhang2023generate,
cro2020sensitivity, little2012prevention, wu1988informative,
little1993pattern, matthews2013crossover) use different key strings;
reconcile before merging.

## 3. UNVERIFIED

- Hogan and Laird 1997 second paper (Stat Med 16:259-272, 'Model-based
  approaches to analysing incomplete longitudinal and failure time
  data'): not searched or confirmed; not included.
- Wulfsohn and Tsiatis 1997 (Biometrics 53:330) and Henderson, Diggle and
  Dobson 2000 (Biostatistics 1:465): Crossref returned only the first
  page (Wulfsohn) and only the first author (Henderson), so authors or
  pages could not be fully confirmed; excluded. Both are listed in
  paper 09's bib; re-verify there if needed.
- Wu and Carroll 1988 end page (188): see discrepancy note; kept in
  BibTeX but only partially verified.
- Rubin 1976 and others marked 'title only': the content statements are
  limited to the titles; no full text of these classics was read.
- Little and Rubin 2019 page count and Molenberghs and Kenward 2007 page
  count were not available from Crossref and are omitted.
- Searches for a published review of how simulation studies generate
  dropout (beyond Zhang 2023 and Burton 2006) and for a published
  simulation of dropout specifically in N-of-1 or aggregated N-of-1
  trials found nothing verifiable in this task. Not established.

## 4. Synthesis

The verified sources establish a consistent core. Missingness
mechanisms are classified as MCAR, MAR or MNAR (Rubin 1976; Little and
Rubin 2019), and likelihood-based mixed-model analyses are valid under
MAR, whereas complete-case and LOCF analyses rest on more restrictive
assumptions (Molenberghs et al. 2004). Weighted estimating equations are consistent under
MAR when the dropout model is correct, unweighted GEE can be biased
(Preisser et al. 2002), and weighting is sensitive to the weight model
(Carpenter et al. 2006). MNAR analyses are recommended mainly as
sensitivity analyses (Molenberghs et al. 2004; Cro et al. 2020;
NRC 2010). Reviews cover selection, pattern-mixture and shared-parameter
families (Hogan et al. 2004; Ibrahim and Molenberghs 2009). Simulation
precedent exists for comparing GEE, weighted and joint methods under
MCAR, MAR and non-ignorable dropout for slopes (Touloumi et al. 2001).
Guidance on designing and reporting simulations exists (Burton et al.
2006; Morris et al. 2019), and Zhang (2023) states that guidance on
deleting values is sparse.

The gap: the only crossover-specific result located addresses
two-period, two-treatment designs under an MAR analysis (Matthews and
Henderson 2013). A simulation study of aggregated N-of-1 designs with a
hazard-based dropout process combining baseline, previous outcome,
current outcome and a latent effect, with the intercept calibrated to a
target overall rate and the realized rate reported, and evaluating a
biomarker-by-treatment interaction, is not established in the verified
sources. Calibration practice itself is covered only by Zhang's general
call for explicit missing data rules; detailed evidence on calibrating
rates is not established here.
