# Summary of published_tests

Generated from published_tests.json (2026-11-27T05:26:51). All numbers are recomputed by `summarize.py`.

- Rows: **2135** tests from **531** papers; duplicates removed: 10.
- By audit: cvm_h 14, dentsport_h 104, digits_h 12, ecology 15, ecology_h 72, econ_h 110, economics 18, ext_large 46, ext_ordinal 42, ext_smallp 28, genetics 55, genetics_h 96, infeasible 22, ks_econ 7, ks_h 39, medicine 30, medicine_h 74, other_algorithms 87, psych_h 93, random_pmc 959, ranks_h 63, rxc_h 61, vetagri_h 88.
- By test family: contingency_2xk 1454, contingency_rxc 141, gof_multinomial 258, ks_discrete 140, maxz_box 11, power 8, rank_ties 101, unconditional_2x2 22.
- Tests not in the paper (auditor checks): 3.
- Rows without public counts (counts_public = false; size, method and tool times on a synthetic table of that size): **502** tests from **187** papers. All other numbers below use only the rows with counts.
- Rows with counts rebuilt (not transcribed): 260.
- Rows where the computation did not finish or failed: 2.

## Key numbers by audit

Field audits (genetics, ecology, medicine, economics and the seven *_h audits of 2006-2023) come from field keyword searches; the other audits are targeted searches for hard cases and are not a sample of the literature (README).

| audit | type | rows | papers | approx vs exact decision differs | reported vs exact differs (approx / reporting error / other) | reporting errors | ours timeout > 60 s | existing tool not ok | median time ours | median time existing (ok) |
|---|---|---|---|---|---|---|---|---|---|---|
| genetics | field | 55 | 14 | 0 | 0 / 3 / 0 | 10 | 0 | 2 | 3 us | 42 us |
| ecology | field | 15 | 9 | 0 | 0 / 0 / 0 | 1 | 0 | 4 | 19 us | 54 us |
| medicine | field | 30 | 18 | 0 | 0 / 0 / 1 | 0 | 0 | 2 | 27 us | 56 us |
| economics | field | 18 | 6 | 1 | 0 / 0 / 0 | 0 | 2 | 3 | 11 us | 140 us |
| infeasible | targeted | 22 | 12 | 0 | 0 / 0 / 0 | 0 | 5 | 12 | 167.8 ms | 415.2 ms |
| ext_large | targeted | 46 | 10 | 0 | 0 / 10 / 2 | 11 | 6 | 27 | 47.6 ms | 1.1 ms |
| ext_smallp | targeted | 28 | 10 | 0 | 0 / 0 / 0 | 2 | 1 | 9 | 22 us | 72 us |
| ext_ordinal | targeted | 42 | 18 | 4 | 1 / 1 / 1 | 6 | 0 | 6 | 140 us | 4.0 ms |
| other_algorithms | targeted | 87 | 8 | 51 | 51 / 0 / 6 | 0 | 1 | 41 | 193 us | 1.1 ms |
| cvm_h | targeted | 14 | 6 | 0 | 0 / 0 / 1 | 2 | 0 | 1 | 15.9 ms | - |
| dentsport_h | field | 104 | 20 | 2 | 1 / 4 / 1 | 15 | 0 | 0 | 3 us | 165 us |
| digits_h | targeted | 12 | 3 | 0 | 0 / 0 / 0 | 0 | 3 | 10 | 552.4 ms | 3.2 ms |
| ecology_h | field | 72 | 21 | 4 | 1 / 5 / 0 | 19 | 0 | 10 | 3 us | 40 us |
| econ_h | field | 110 | 30 | 5 | 1 / 5 / 1 | 14 | 1 | 2 | 4 us | 158 us |
| genetics_h | field | 96 | 21 | 1 | 1 / 3 / 1 | 29 | 0 | 1 | 3 us | 61 us |
| ks_econ | targeted | 7 | 3 | 0 | 0 / 0 / 0 | 2 | 0 | 0 | 54 us | 4.1 ms |
| ks_h | targeted | 39 | 13 | 3 | 3 / 0 / 0 | 10 | 0 | 0 | 3 us | 75 us |
| medicine_h | field | 74 | 20 | 0 | 0 / 1 / 1 | 10 | 1 | 4 | 29 us | 59 us |
| psych_h | field | 93 | 24 | 3 | 3 / 0 / 1 | 2 | 1 | 7 | 3 us | 160 us |
| random_pmc | targeted | 959 | 204 | 23 | 9 / 13 / 11 | 92 | 11 | 33 | 3 us | 157 us |
| ranks_h | targeted | 63 | 16 | 1 | 1 / 3 / 0 | 21 | 0 | 7 | 8 us | 2.5 ms |
| rxc_h | targeted | 61 | 28 | 1 | 1 / 1 / 0 | 14 | 4 | 9 | 84 us | 145 us |
| vetagri_h | field | 88 | 20 | 3 | 0 / 2 / 1 | 7 | 0 | 1 | 3 us | 78 us |

## Decisions: field audits (2024-2026 and *_h of 2006-2023)

- Rows: 755; papers: 203; exact p computed: 750; our tool stopped at 60 s: 5 (certified bound recorded: 5); out of scope (r x c, r >= 3): 0.
- p-value rows with approximate and exact p: 745.
- Approximate p and exact p on different sides of alpha (decision_change): **19**: econ-02 (approx 0.152, exact 0.0233, bound -), genetics_h-wu19-t3-rs6354-ac (approx 0.0481, exact 0.0584, bound -), ecology_h-atrazine-TO (approx 0.0389, exact 0.104, bound -), ecology_h-bicyclus-Cu1 (approx 0.0411, exact 0.0614, bound -), ecology_h-cetacean-Sbre (approx 0.033, exact 0.0525, bound -), ecology_h-culex-sparrow (approx 0.044, exact 0.0558, bound -), psych_h-frick14_5v6 (approx 0.0285, exact 0.0659, bound -), psych_h-frick14_7v8 (approx 0.0493, exact 0.113, bound -), psych_h-hamlin14_e2chi (approx 0.0414, exact 0.0792, bound -), econ_h-chow-3 (approx 0.0434, exact 0.0771, bound -), econ_h-fili-1 (approx 0.0264, exact 0.0527, bound -), econ_h-fosg-1 (approx 0.0496, exact 0.0693, bound -), econ_h-garc-s1-1 (approx 0.0348, exact 0.0634, bound -), econ_h-kotk-1 (approx 0.0474, exact 0.0504, bound -), vetagri_h-dogbcs18-2 (approx 0.0108, exact 0.00545, bound -), vetagri_h-nasha16-5 (approx 0.0381, exact 0.0624, bound -), vetagri_h-srlv19-1 (approx 0.0183, exact 0.118, bound -), dentsport_h-cap_cocaine (approx 0.0457, exact 0.0561, bound -), dentsport_h-peet_sp3 (approx 0.0475, exact 0.0549, bound -).
- Reported conclusion vs exact conclusion, rows with a reported decision: 730; same: 693; changed by cause: approximation 7, reporting error 23, other 7.
  - approximation: genetics_h-wu19-t3-rs6354-ac (reported 0.048, exact 0.0584); ecology_h-atrazine-TO (reported <=0.05, exact 0.104); psych_h-frick14_5v6 (reported <0.05 (asterisk), exact 0.0659); psych_h-frick14_7v8 (reported <0.05 (asterisk), exact 0.113); psych_h-hamlin14_e2chi (reported 0.04, exact 0.0792); econ_h-chow-3 (reported 0.043, exact 0.0771); dentsport_h-cap_cocaine (reported True, exact 0.0561)
  - reporting_error: gen-46 (reported 0.03, exact 0.561); gen-47 (reported 0.10, exact 0.00319); gen-51 (reported 0.150, exact 0.00325); genetics_h-guo13-t1-chol (reported 0.09, exact 0.00475); genetics_h-guo13-t1-htn (reported 0.21, exact 0.0122); genetics_h-penyige10-t1-male (reported 0.781, exact 0.000207); medicine_h-kurashima-death (reported 0.020, exact 0.147); ecology_h-atrazine-ATZ18 (reported <0.01, exact 0.0809); ecology_h-bicyclus-Cu1 (reported 0.003, exact 0.0614); ecology_h-cichlid-SR (reported False, exact 0.0263); ecology_h-culex-sparrow (reported <0.05, exact 0.0558); ecology_h-figworm-plants (reported 0.183, exact 0.00977); econ_h-berk-3 (reported <0.05, exact 0.724); econ_h-hoye-4 (reported <0.05, exact 0.08); econ_h-hoye-6 (reported <0.05, exact 0.314); econ_h-kotk-1 (reported 0.047, exact 0.0504); econ_h-raih-2 (reported 0.05, exact 0.0186); vetagri_h-clover13-4 (reported 2.3×10-58, exact 3.14e-15); vetagri_h-rose12-5 (reported True, exact 0.168); dentsport_h-almo_aas_age (reported 0.04, exact 0.207); dentsport_h-almo_ds_age (reported 0.031, exact 0.0779); dentsport_h-almo_ds_edu (reported 0.052, exact 0.0056); dentsport_h-luom_work (reported 0.16, exact 0.0253)
  - other: med-LongCOVID_T3 (reported 0.050, exact 0.0544); genetics_h-varkonyi10-t1-primipara (reported ns, exact 0.0379); medicine_h-hanin-ffh (reported 0.05, exact 0.0256); psych_h-bhagat16_t1 (reported 0.050, exact 0.0495); econ_h-noori-5 (reported n.s., exact 0.00318); vetagri_h-mct19-4 (reported 0.06, exact 0.0442); dentsport_h-sacz_reframe (reported 0.054, exact 0.0259)
- Reporting errors (reported statistic or p does not match the counts): **107** in 57 papers; not checkable: 60.

## Decisions: targeted searches (infeasible, ext_*, other_algorithms)

- Rows: 1380; papers: 329; exact p computed: 1340; our tool stopped at 60 s: 31 (certified bound recorded: 38); out of scope (r x c, r >= 3): 0.
- p-value rows with approximate and exact p: 1374.
- Approximate p and exact p on different sides of alpha (decision_change): **83**: random_pmc-101-3 (approx 0.0448, exact 0.0523, bound -), random_pmc-103-4 (approx 0.0454, exact 0.117, bound -), random_pmc-161-5 (approx 0.0381, exact 0.055, bound -), random_pmc-19-1 (approx 0.043, exact 0.067, bound -), random_pmc-205-2 (approx 0.0489, exact 0.0685, bound -), random_pmc-216-1 (approx 0.0482, exact 0.0663, bound -), random_pmc-223-1 (approx 0.0332, exact 0.054, bound -), random_pmc-226-4 (approx 0.0444, exact 0.0764, bound -), random_pmc-229-6 (approx 0.0327, exact 0.0528, bound -), random_pmc-240-1 (approx 0.0413, exact 0.0525, bound -), random_pmc-276-3 (approx 0.044, exact 0.0558, bound -), random_pmc-289-2 (approx 0.0411, exact 0.0718, bound -), random_pmc-29-5 (approx 0.0332, exact 0.0513, bound -), random_pmc-347-2 (approx 0.0443, exact 0.0552, bound -), random_pmc-353-5 (approx 0.0371, exact 0.0716, bound -), random_pmc-375-5 (approx 0.0469, exact 0.0599, bound -), random_pmc-54-2 (approx 0.0344, exact 0.0511, bound -), random_pmc-68-3 (approx 0.0357, exact 0.0689, bound -), random_pmc-68-4 (approx 0.0486, exact 0.103, bound -), random_pmc-71-1 (approx 0.0431, exact 0.079, bound -), random_pmc-83-2 (approx 0.0499, exact 0.0506, bound -), random_pmc-96-2 (approx 0.0271, exact 0.0518, bound -), random_pmc-96-4 (approx 0.0304, exact 0.057, bound -), ext_ordinal-LIST_t9 (approx 0.0456, exact 0.0983, bound -), ext_ordinal-PREM_6 (approx 0.0411, exact 0.0525, bound -), ext_ordinal-SHIG_t11 (approx 0.0457, exact 0.0594, bound -), ext_ordinal-SHIG_t14 (approx 0.0406, exact 0.0525, bound -), other_algorithms-01 (approx 0.0763, exact 0.0255, bound -), other_algorithms-02 (approx 0.0686, exact 0.0219, bound -), other_algorithms-03 (approx 0.138, exact 0.0465, bound -), other_algorithms-04 (approx 0.0826, exact 0.0289, bound -), other_algorithms-05 (approx 0.0984, exact 0.0329, bound -), other_algorithms-06 (approx 0.0789, exact 0.0239, bound -), other_algorithms-07 (approx 0.0836, exact 0.028, bound -), other_algorithms-08 (approx 0.0906, exact 0.0313, bound -), other_algorithms-09 (approx 0.0756, exact 0.025, bound -), other_algorithms-10 (approx 0.069, exact 0.0214, bound -), other_algorithms-11 (approx 0.0964, exact 0.0327, bound -), other_algorithms-12 (approx 0.0755, exact 0.0237, bound -), other_algorithms-13 (approx 0.0583, exact 0.0184, bound -), other_algorithms-14 (approx 0.103, exact 0.0344, bound -), other_algorithms-15 (approx 0.0779, exact 0.0254, bound -), other_algorithms-16 (approx 0.127, exact 0.0452, bound -), other_algorithms-17 (approx 0.123, exact 0.0424, bound -), other_algorithms-18 (approx 0.0817, exact 0.0273, bound -), other_algorithms-19 (approx 0.104, exact 0.0356, bound -), other_algorithms-20 (approx 0.0878, exact 0.0294, bound -), other_algorithms-24 (approx 0.11, exact 0.037, bound -), other_algorithms-37 (approx 0.0564, exact 0.0165, bound -), other_algorithms-40 (approx 0.989, exact 0, bound -), other_algorithms-41 (approx 0.989, exact 0, bound -), other_algorithms-42 (approx 1, exact 0, bound -), other_algorithms-43 (approx 1, exact 0, bound -), other_algorithms-44 (approx 1, exact 0, bound -), other_algorithms-45 (approx 1, exact 0, bound -), other_algorithms-46 (approx 0.989, exact 6.56e-151, bound -), other_algorithms-47 (approx 0.989, exact 8.23e-201, bound -), other_algorithms-48 (approx 0.989, exact 3.43e-68, bound -), other_algorithms-49 (approx 0.989, exact 2.14e-89, bound -), other_algorithms-50 (approx 0.989, exact 0, bound -), other_algorithms-51 (approx 0.989, exact -, bound 0), other_algorithms-52 (approx 0.989, exact 0, bound -), other_algorithms-53 (approx 0.989, exact 0, bound -), other_algorithms-54 (approx 0.989, exact 5.58e-290, bound -), other_algorithms-55 (approx 0.73, exact 0, bound -), other_algorithms-56 (approx 0.989, exact 6.81e-278, bound -), other_algorithms-57 (approx 1, exact 0, bound -), other_algorithms-58 (approx 0.989, exact 0, bound -), other_algorithms-59 (approx 0.989, exact 0, bound -), other_algorithms-60 (approx 0.989, exact 0, bound -), other_algorithms-61 (approx 1, exact 1.04e-103, bound -), other_algorithms-62 (approx 1, exact 4.05e-97, bound -), other_algorithms-64 (approx 0.174, exact 0.0366, bound -), other_algorithms-65 (approx 0.165, exact 0.0331, bound -), other_algorithms-69 (approx 0.126, exact 0.0273, bound -), other_algorithms-72 (approx 0.0731, exact 0.012, bound -), other_algorithms-73 (approx 0.0781, exact 0.0139, bound -), other_algorithms-74 (approx 0.0605, exact 0.0101, bound -), ks_h-kurniawan23_toast (approx 0.094, exact 0.0238, bound -), ks_h-siregar22_ga (approx 0.158, exact 0.0267, bound -), ks_h-winarno20_stage (approx 0.111, exact 0.0161, bound -), rxc_h-ipek-1 (approx 0.0814, exact 0.0387, bound -), ranks_h-gerbil-1 (approx 0.0341, exact 0.0718, bound -).
- Reported conclusion vs exact conclusion, rows with a reported decision: 1365; same: 1250; changed by cause: approximation 66, reporting error 28, other 21.
  - approximation: random_pmc-161-5 (reported 0.03, exact 0.055); random_pmc-205-2 (reported <0.05, exact 0.0685); random_pmc-216-1 (reported 0.02, exact 0.0663); random_pmc-229-6 (reported 0.0332, exact 0.0528); random_pmc-240-1 (reported 0.041, exact 0.0525); random_pmc-276-3 (reported 0.044, exact 0.0558); random_pmc-289-2 (reported 0.04, exact 0.0718); random_pmc-347-2 (reported 0.044, exact 0.0552); random_pmc-375-5 (reported 0.047, exact 0.0599); ext_ordinal-PREM_6 (reported 0.040, exact 0.0525); other_algorithms-01 (reported False, exact 0.0255); other_algorithms-02 (reported False, exact 0.0219); other_algorithms-03 (reported False, exact 0.0465); other_algorithms-04 (reported False, exact 0.0289); other_algorithms-05 (reported False, exact 0.0329); other_algorithms-06 (reported False, exact 0.0239); other_algorithms-07 (reported False, exact 0.028); other_algorithms-08 (reported False, exact 0.0313); other_algorithms-09 (reported False, exact 0.025); other_algorithms-10 (reported False, exact 0.0214); other_algorithms-11 (reported False, exact 0.0327); other_algorithms-12 (reported False, exact 0.0237); other_algorithms-13 (reported False, exact 0.0184); other_algorithms-14 (reported False, exact 0.0344); other_algorithms-15 (reported False, exact 0.0254); other_algorithms-16 (reported False, exact 0.0452); other_algorithms-17 (reported False, exact 0.0424); other_algorithms-18 (reported False, exact 0.0273); other_algorithms-19 (reported False, exact 0.0356); other_algorithms-20 (reported False, exact 0.0294); other_algorithms-24 (reported False, exact 0.037); other_algorithms-37 (reported False, exact 0.0165); other_algorithms-40 (reported 0.9895, exact 0); other_algorithms-41 (reported 1.0, exact 0); other_algorithms-42 (reported 1.0, exact 0); other_algorithms-43 (reported 1.0, exact 0); other_algorithms-44 (reported 1.0, exact 0); other_algorithms-45 (reported 1.0, exact 0); other_algorithms-46 (reported 0.9895, exact 6.56e-151); other_algorithms-47 (reported 0.9895, exact 8.23e-201); other_algorithms-48 (reported 1.0, exact 3.43e-68); other_algorithms-49 (reported 0.9895, exact 2.14e-89); other_algorithms-50 (reported 0.9895, exact 0); other_algorithms-51 (reported 0.9895, exact -); other_algorithms-52 (reported 0.9895, exact 0); other_algorithms-53 (reported 0.9895, exact 0); other_algorithms-54 (reported 0.9895, exact 5.58e-290); other_algorithms-55 (reported 0.9895, exact 0); other_algorithms-56 (reported 1.0, exact 6.81e-278); other_algorithms-57 (reported 1.0, exact 0); other_algorithms-58 (reported 0.9895, exact 0); other_algorithms-59 (reported 0.9895, exact 0); other_algorithms-60 (reported 1.0, exact 0); other_algorithms-61 (reported 1.0, exact 1.04e-103); other_algorithms-62 (reported 0.9895, exact 4.05e-97); other_algorithms-64 (reported 0.188, exact 0.0366); other_algorithms-65 (reported 0.179, exact 0.0331); other_algorithms-69 (reported 0.139, exact 0.0273); other_algorithms-72 (reported 0.0811, exact 0.012); other_algorithms-73 (reported 0.0845, exact 0.0139); other_algorithms-74 (reported 0.0666, exact 0.0101); ks_h-kurniawan23_toast (reported 0.123, exact 0.0238); ks_h-siregar22_ga (reported .181, exact 0.0267); ks_h-winarno20_stage (reported 0.149, exact 0.0161); rxc_h-ipek-1 (reported 0.081, exact 0.0387); ranks_h-gerbil-1 (reported 0.03, exact 0.0718)
  - reporting_error: random_pmc-142-4 (reported 2.62 × 10−4, exact 3.88e-05); random_pmc-19-1 (reported <0.01, exact 0.067); random_pmc-265-4 (reported 0.018, exact 0.251); random_pmc-273-4 (reported 0.031, exact 0.412); random_pmc-290-3 (reported 0.014, exact 0.124); random_pmc-293-1 (reported 0.08, exact 0.012); random_pmc-295-5 (reported < 0.05, exact 0.256); random_pmc-309-1 (reported 0.613, exact 0.00577); random_pmc-312-4 (reported 0.01, exact 0.145); random_pmc-312-6 (reported 0.04, exact 0.124); random_pmc-399-5 (reported 0.10, exact 0.0189); random_pmc-66-4 (reported 0.016, exact 1); random_pmc-66-5 (reported 0.02, exact 1); ext_large-07 (reported True, exact 0.0687); ext_large-09 (reported True, exact 0.0419); ext_large-11 (reported True, exact 0.0204); ext_large-12 (reported True, exact 0.758); ext_large-14 (reported True, exact -); ext_large-15 (reported True, exact 0.18); ext_large-24 (reported 0.259, exact 2.01e-08); ext_large-25 (reported 0.898, exact 7.77e-05); ext_large-37 (reported 0.061, exact 0.026); ext_large-40 (reported 0.054, exact 0.0213); ext_ordinal-LIST_t9 (reported 0.036, exact 0.0983); rxc_h-immo-1 (reported 0.20, exact 0.0113); ranks_h-hausp-3 (reported <0.05, exact 0.123); ranks_h-peim-3 (reported 0.056, exact 0.0446); ranks_h-yosmd-6 (reported 0.027, exact 0.113)
  - other: random_pmc-142-1 (reported 3.79 × 10−6, exact 2.52e-06); random_pmc-142-2 (reported 8.67 × 10−3, exact 0.00807); random_pmc-142-3 (reported 1.73 × 10−9, exact 5.78e-10); random_pmc-147-1 (reported 0.019, exact 0.0582); random_pmc-183-1 (reported .07, exact 0.00836); random_pmc-183-2 (reported .05, exact 0.0371); random_pmc-259-1 (reported 0.049, exact 0.105); random_pmc-311-3 (reported NS, exact 0.0108); random_pmc-312-5 (reported 0.04, exact 0.0683); random_pmc-364-3 (reported 0.05, exact 0.0467); random_pmc-4-2 (reported n.s. (no asterisk), exact 0.0277); ext_large-16 (reported True, exact -); ext_large-20 (reported 0.050, exact 0.049); ext_ordinal-SHIG_t12 (reported 0.065, exact 0.0354); other_algorithms-70 (reported 0.0547, exact 0.00728); other_algorithms-80 (reported True, exact 0.37); other_algorithms-82 (reported False, exact 0.028); other_algorithms-83 (reported False, exact 0.0283); other_algorithms-87 (reported True, exact 0.259); other_algorithms-89 (reported True, exact 0.152); cvm_h-yamada22_mult (reported <0.05, exact -)
- Reporting errors (reported statistic or p does not match the counts): **160** in 88 papers; not checkable: 124.

## Size of the approximation error (exact p / approximate p)

- Rows: 2060. Median ratio 1.067; 10th to 90th percentile 0.583 to 1.812; min 5.64e-290, max 5.14e+216.
- Ratio outside [0.8, 1.25]: 846; outside [0.5, 2]: 353.

## Power calculations

| id | reported | noncentral chi-square | exact (one-cell alt.) | exact (linear alt.) |
|---|---|---|---|---|
| gen-55 | power 95.0% | 0.9505 | 0.9368 | 0.9576 |
| med-Power_B12 | power 0.82 | 0.8242 | 0.8351 | 0.8351 |
| med-Power_LEA | power 0.95 | 0.9505 | 0.9368 | 0.9576 |
| med-Power_PA | power 80% | 0.8035 | 0.7968 | 0.7968 |
| med-Power_T1DM | power 80% | 0.8224 | 0.7655 | 0.8322 |
| med-Power_menstrual | power 0.9995731 | 0.9996 | 0.9987 | 0.9998 |
| med-Power_psychedelic | power 0.99 | 0.9901 | 0.9852 | 0.9904 |
| vetagri_h-silage07-1 | power 80% | 0.8022 | 0.8081 | 0.8081 |

## Time per exact p-value

| test family | rows | ours median | ours max | existing tool | existing ok | existing median (ok rows) | existing max | existing not ok |
|---|---|---|---|---|---|---|---|---|
| contingency_2xk | 1454 | 3 us | 60.0 s | R fisher.test | 1431 | 156 us | 25.5 s | failed at workspace 2e9 5, timeout > 60 s 18 |
| contingency_rxc | 141 | 2.4 ms | 60.0 s | R fisher.test | 101 | 432 us | 64.1 s | timeout > 60 s 20, failed at workspace 2e9 20 |
| gof_multinomial | 258 | 3 us | 60.0 s | R ExactMultinom::multinom.test 0.1.3 | 191 | 40 us | 15.6 s | inaccurate 13, negative output 16, timeout > 60 s 38 |
| ks_discrete | 140 | 73 us | 60.0 s | -, R KSgeneral::disc_ks_test(exact=TRUE), R stats::ks.test(exact=TRUE), none, scipy.stats.cramervonmises_2samp(method='exact') | 85 | 441 us | 85.0 ms | not run 39, timeout > 60 s 1, inaccurate 1, no exact tool 11, - 2, not valid with ties 1 |
| maxz_box | 11 | 189 us | 193 us | none | 0 | - | - | no exact tool 11 |
| power | 8 | 5 us | 44.9 ms | none | 0 | - | - | no exact tool 8 |
| rank_ties | 101 | 9 us | 273.6 ms | R wilcox.test(exact=TRUE) | 88 | 5.8 ms | 28.7 s | failed 7, timeout > 60 s 6 |
| unconditional_2x2 | 22 | 233 us | 131.3 ms | scipy.stats.barnard_exact, scipy.stats.boschloo_exact | 16 | 4.1 ms | 7.1 ms | timeout > 60 s 5, inaccurate 1 |

- Existing tool time / our time (rows where both finished and agree): median 39.3x, range 0.48x to 1.84e+06x (R timings include R call overhead, see README).
- Slowest rows (ours): random_pmc-133-4 k=5 n=55899: 60.0 s; random_pmc-230-4 k=5 n=1140: 60.0 s; random_pmc-232-1 k=4 n=34104: 60.0 s; random_pmc-232-3 k=4 n=34104: 60.0 s; random_pmc-301-2 k=5 n=1068: 60.0 s.
- Existing exact tool status over all rows: ok 1912, timeout > 60 s 88, not run 39, no exact tool 30, failed at workspace 2e9 25, negative output 16, inaccurate 15, failed 7, - 2, not valid with ties 1.

## Rows not fully computed

- cvm_h-humphreys17_marriages_brown: ValueError: exact_stat brown_ud2 is not supported for ks_discrete
- cvm_h-humphreys17_martins_brown: ValueError: exact_stat brown_ud2 is not supported for ks_discrete

## Status

- Audits merged: genetics, ecology, medicine, economics, infeasible, ext_large, ext_smallp, ext_ordinal, other_algorithms.
- Audits not merged yet: none. Add one with `python3 recompute.py --add <folder> --jobs 8 && python3 summarize.py` (README, 'Adding an audit').
