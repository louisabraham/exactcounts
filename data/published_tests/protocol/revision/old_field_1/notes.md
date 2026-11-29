# Revision part old_field_1: audits genetics, ecology, medicine, economics, genetics_h, medicine_h, ecology_h

## Method

- 149 papers (all rows of the 7 audits). PMCIDs from the NCBI ID converter; full texts from the PMC OAI service (JATS), with Europe PMC as fallback. All 149 full texts were read; no paper is `not accessible`. Files in `src/`.
- Image tables were read from the PMC table images (`src/img/`): medicine_h asil (Table 2), soyer (Table 1), ecology_h carrion (Table 1). Values read from the carrion image are in `src/PMC3735048_extra.txt` for the token check.
- For each paper, scripts (`scripts/paras.py`, `scripts/tables.py`, `scripts/show2.sh`) listed the sentences that name tests and the tables. I read the tables and wrote the rows. Some long tables were parsed by small scripts (`scripts/denture.py`, `scripts/fi.py`, `scripts/lauer.py`); their output was checked against the printed tables.
- Quotes: one per old row (466) in `quotes.csv` and one per new row in `new_rows.csv`. Quote `none` when the paper names no test for the row (8 old rows; auditor-added rows econ-02, econ-03, econ-18).
- New ids: numeric-id audits use `<first id of the paper>-n<j>` (gen-01-n1, econ-06-n1, eco-7-n1); label-id audits continue the paper stem with a new label (genetics_h-tan15-rs2619528-allele, medicine_h-lauer-6-paidmaternityl, med-Neurosurg_R12).
- Rules of `protocol/random_pmc/notes.md` were applied (derived n/N counts marked `derived`; counts rebuilt from percentages only when each value gives one integer, marked `rebuilt`; asterisk-only p as printed with `reported_significant` when needed; "chi-square or Fisher as appropriate" = `unspecified`).

## Scope per audit

- genetics_h, ecology_h, economics: every in-scope test with printed counts (2 x 2 included); genetics_h and ecology_h also get sizes rows (counts_public = false) for tests without printed counts, as their old rows.
- medicine_h: only k >= 3 tables, GOF, rank tests, power (searches.md rule). 2 x 2 tests not recorded.
- genetics, ecology, medicine (first audits, no written scope): their old rows hold only tests with k >= 3 cells, and in several papers the old audit skipped 2 x 2 and 1:1 tests next to recorded tests (gen-13 BC1/BC2 1:1 tests in the same table; gen-45 2 x 2 models; eco-4 size-class Fisher 2 x 2; med-Immun 2 x 2 rows). I applied the same rule: their new k >= 3 tests are in `new_rows.csv`; their new k = 2 tests (153 rows) are in `extra_k2_rows.csv` (same header) for the coordinator to accept or drop. No sizes rows for these three audits and economics (the old rows have none).

## Corrections of old rows (in quotes.csv)

- med-Neurosurg_age_mort, med-Neurosurg_cohort_mort: method_reported monte_carlo -> unspecified (the paper lists Pearson, Fisher, FFH or logistic regression "as appropriate", Monte Carlo "if necessary").
- genetics_h-pisanu15-t1-sex: test not named -> Fisher's exact test, method exact (abstract: dichotomous characteristics tested by Fisher's exact test).
- ecology_h-sz-aphid-surv: the pairwise chi2 values are post hoc contrasts of a binomial GLM, not contingency tests (test_reported_new; the row can be dropped).
- ecology_h-sz-carrion-rest: now replaced by 26 count rows read from the Table 1 image; drop the sizes row.
- ecology_h-sz-crab-pref: its full vs half test is now the count row ecology_h-crab-fullhalf.

## Token check

- 667 new rows, 576 with counts. Every count and p of rows marked exact was found in the full text, except: the 20 carrion rows (p printed `<0,001` in the image; recorded `<0.001`), genetics_h-grewal07-t2-cauc-la-c (non-c alleles = a + b, derived), ecology_h-sz-roach-spatial-day (several p in one cell). 151 other failures are rows marked derived (n minus count, sums) or rebuilt (from percentages): expected.
- Every method_quote occurs verbatim in the full text (white space normalised). The image footnotes (asil, soyer) are not in the XML, so their quotes are the methods sentences.

## Unclear cases per paper

### genetics, economics

- gen-39 paper (10.1038/s41598-025-98008-w): three more 1:1 chi-square tests (pollen semi-sterility in BC6F2, chi2 = 5.83; two test-crosses, chi2 = 113.32 and 0.87). Counts are in figures only. Not recorded. The paper names no method for the Table 1 test (only the chi2(1:2:1) column): quote `none`; the chi-square label is in the table header.
- gen-40 paper (10.1038/s41598-024-80011-2): Table 3 gives only *** marks. The 1:1 tests without a mark are recorded with `n.s. (no asterisk)`.
- gen-45 paper: Table 2 (by site) p-values belong to odds ratios (logistic model). Not recorded.
- gen-46 paper (MSH3/MSH6): the per-genotype and per-model p-values of Tables 2-3 are in a column marked "b" (chi-square), but footnote a says these p-values come from logistic regression with the adjusted OR. Not recorded. KPS and ECOG p-values in Table 1 are inside the case group only (test not clear). Not recorded.
- gen-48 paper (UGT1A1/BLVRA): Table 3 has 14 genotype and 14 allele tests. The old rows hold 6 genotype tests. Added 8 genotype and 14 allele tests. rs8330 has the same genotype counts and p as rs1042640: the recompute step can remove it as a duplicate. rs11888492 control counts do not sum to N = 114. Table 4-5 p-values come from odds ratios: not recorded.
- econ-01 paper: the order-by-pair chi-square (Pearson Chi-square (10) = 10.257) has no printed table. Not recorded.
- econ-12 paper: the switching-strategy chi-square (consistency of strategies DG to UG) has no printed result or table. Not recorded. The pairwise 1:1 tests econ-12-n3, n4 use the rebuilt counts of econ-12.
- econ-15 paper (Benford, 7 countries): 63 chi-square tests on digit percentages. Counts were rebuilt only when every percentage x n gives one integer and the counts sum to n (12 new tables: UK, Pakistan, Brazil). The other tables (USA, India, China with n > 10000; Russia, whose percentages do not sum to 100; several rows whose rebuilt sum differs from n) are not recorded. Only *** marks are read as p; most chi2 cells have no mark.
- econ-13 paper: group-level Mann-Whitney and Kruskal-Wallis tests on contributions are on continuous data. Not in scope.

### ecology, medicine

- eco-1 paper: the two 1:1 tests (gulls behind or in front of bears, chi2 = 18; eggs consumed, chi2 = 0.53) have counts in Figure 4 only. Not recorded.
- eco-2 paper: plastic type by species (chi2 = 5.47) and colour by species (chi2 = 4.29) have counts in figures only. Mann-Whitney on items per nest has no per-level counts. Not recorded.
- eco-3 paper: the other G-tests (day vs night; size before disturbance; colour after) give only some of the percentages, so the counts cannot be rebuilt. Only size after disturbance was rebuilt (n = 104). eco-4 paper: the exact binomial test (morning vs evening) is not in the test list.
- eco-5 paper: the GOF test among habitat sections has no printed result. eco-7 paper: 16 new tests; age and perch tests use counts rebuilt from percentages (unique). The low vs high perch laterality table (rebuilt) gives chi2 = 0.34, printed 0.11.
- med-LongCOVID paper: Tables 3-4 symptom rows (46 Fisher Monte Carlo tests) are not recorded: the denominators of the symptom counts are not clear (percentages fit neither the group n nor the Long COVID n). The reinfection chi-square (p = 0.02) has no printed table.
- med-Neurosurg paper (10.1371/journal.pone.0297167): Tables 1-2 give event rates (%) per level and one p per variable and outcome. 135 tables were rebuilt (events = % x level N; only when exactly one integer gives the printed %). Levels such as Unknown or None assigned are kept as printed; the paper does not say if the test used them. Binary rows (comorbidities, drugs) are not recorded: only the "yes" group is printed, and their p-values (many 0.999 with 0%) look like logistic regression. Coordinator: these 135 rebuilt rows are many for one paper; they can be dropped as a block (ids med-Neurosurg_R*). The method of the two old rows was changed to unspecified (list of tests "as appropriate").
- med-Denture paper: Tables 4-9, 23 new tests. Multiple-response items (cleaning agents, oral mucosal lesions) are not recorded. Table 5 bad-odor row is not recorded: its cells are shifted (first cell empty). Table 4 p for adhesives is printed 0.73 (Yates) for chi2 = 3.224, which does not agree.
- med-Immun paper: the Fisher Monte Carlo test of reasons (zero vs one dose) has counts in a figure only. Not recorded.
- med-Power_T1DM paper: Fisher and chi-square tests of Tables 2-6 print only bold and * marks; the marks are placed on rows and on column headers, so it is not clear which test is significant. Not recorded.
- med-Power_psychedelic paper: chi-square values are printed with one percentage per substance; no tables of counts. Not recorded. med-Power_PA paper: only odds ratios. med-mRS paper: Fisher tests for binary outcomes are not printed with counts.

### genetics_h

- salih10: Table 2 p-values are printed with odds ratios (VassarStats); the methods say alleles were compared by chi-square. Recorded as chi-square 2 x 2.
- varkonyi10: Table 5 HWE p-values (Haploview) are not recorded: the genotype sample is not stated and the allele labels do not fit the pooled genotype counts.
- tan15: stage 1 (n = 50 + 50) counts rebuilt from 2-decimal frequencies (unique). Stage 2 (Tables 4, 5, 7) gives only frequencies of 171 + 171 subjects (not unique): sizes rows, one per group and kind, with n_tests_same_size = 3 and no p-value (several p per row).
- ma19: the SNP filter by chi-square (9:7 model, 10,431 SNPs, critical value 9.49 with df = 4) is a filter with unclear classes; not recorded.
- yin19: gender-stratified tests are in Supplementary Table S3 (not read).
- korec19: the non-significant colour groups (1:1 confirmed) are not printed with counts; not recorded.
- cpg16: Table 3 lists only significant subgroup tests; two rows have unclear labels (55-65 allele test: both rows labelled Cases; rs2071008 age <= 55: Controls first). Counts copied as printed.
- cyrus16: Tables 2-4 p-values are printed with odds ratios; the methods name chi-square for discrete variables (as the old rows). The control HWE test has no p-value.
- grewal07: Table 2 marks (*, †) sit on single allele rows of subtype columns; the tests behind unmarked cells are not stated, so only the Fisher test named in the text is recorded. Table 1 hypertension and diabetes percentages do not give integer counts of 502 and 377; not recorded. Race rebuilt (unique).
- balaji12: Table 4 haplotype tests give frequencies only (no counts); not recorded.

### medicine_h

- vanloo: Table 2 spa types (controls all 0) and the infection-site row (p printed with an OR) are not recorded.
- asil: Table 2 is an image (src/img/medi-95-e3235-g005.jpg). The footnote (in the image) names the tests: * Fisher, † Fisher-Freeman-Halton. Preoperative hypoesthesia is a 2 x 2 table in effect (one empty level): out of scope. The quote for the old rows is the methods sentence (the image footnote is not in the XML text).
- soyer: Table 1 is an image (src/img/medi-96-e5513-g001.jpg); its footnote (Fisher-Freeman-Halton, Pearson Ki-kare) is not in the XML text; all its k >= 3 tests are old rows.
- vinluan: the trend of patients with no issue over the audit years (p < 0.001) has counts in a figure only.
- lauer: 47 new k >= 3 tables (Tables 2-6). The p marks * (significant after Bonferroni) and ^ (meaning not given in the XML footnote text read) are kept in reported_p. Not Reported levels kept as printed; empty levels dropped.
- jalal: education p (0.312) is for 'did not complete year 12 vs rest' (footnote 2), a 2 x 2 test: out of scope. Tables 2-4 are paired (McNemar): out of scope.
- akhtar: Table 3 trend tests (**) are recorded with reporting_error_manual = not_checkable; the epilepsy row (Goodman-Kruskal gamma) is not recorded.
- hanin: Table 4 column tests (per genotype across hosts) are not recorded: the cells of the host rows do not align with the genotype columns (NC cells). Squirrel row is a 2 x 2 test.
- troester: the FFH tests of mutation characteristics by expression class have no printed result. lipska: genotype counts and HWE are in supplementary files (not read).

### ecology_h

- artemia: 26 per-pair 1:1 tests added (Table 2; asterisk = P <= 0.05; no asterisk read as not significant). Parthenogenesis 25% tests for URM and SIN added with p '<0.05' read from the text ('only KAZ did not differ').
- roach: the interindividual chi-square tests of Table 2 (facing: X12 = 2.6, P = 0.27; moving: X22 = 1.83, P = 0.61) have unclear tables (the df and p do not agree for facing); not recorded.
- mouse (beheco aru143): two more pup-survival chi-square tests in the text (communal vs solitary, chi2 = 3.88; polyandrous vs monandrous, chi2 = 9.49) have no pup counts; n not stated, so no sizes row.
- figworm: the 2015 tests (Ishigaki 2016 vs 2015, Fisher p = 0.0022; 2015 between islands) and the pairwise Fisher tests use counts of Additional file 4 (not read). Fig-stage G-tests have counts in a figure only.
- frog (1471-2156-9-3): Table 4 trend tests (PowerMarker, sex x allele) are not modelled and have no allele counts; not recorded.
- carrion: Table 1 is an image (src/img/PMC3735048_t01_01.jpg, values copied to src/PMC3735048_extra.txt for the token check). The 26 species after the first 6 are now count rows; the old sizes row ecology_h-sz-carrion-rest covers the same tests and can be dropped (32 species in the image, not 37).
- zoophoto: two more post hoc chi-square tests (X2 = 136.096, df = 45; X2 = 125.824, df = 60) are not recorded: the sample (and so n) of each is not stated.
- mice2 (aru037): the printed chi2 values of the mating tests equal the GLMM chi2 of Table 1 (4.27, 5.97), so the old sizes row may not be a contingency test. The ejaculation-frequency chi-square tests of Table 2 (A-C) give only percentages; n per group not printed; not recorded.
- cats (ani7100073): Table 4 prints post-assessment score counts by food interest, but the printed p (Mann-Whitney) is for the pre-post change; not recorded as a count row.
- crab (1471-2148-12-33): Table 1 counts reproduce the full vs half semidome test (X2 = 5.210); added as a count row. The old sizes row ecology_h-sz-crab-pref also covers this test.
- Papers whose old rows are sizes rows only: no new count rows were found, except crab and carrion (above).
