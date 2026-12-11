m="Patient characteristics were compared between TYK2 normal and aberrant patients using χ2 test or Fisher exact test for categorical variables while non‐parametric Wilcoxon rank sum test was used for continuous variables."
r="Table 1 depicts the clinical data associated with the MPNSTs in this study. A Fischer Exact Test was performed for each clinical parameter to see if there was any correlation between TYK2 expression."
QUOTES={}
names={1:"sex",2:"NF status (NF1 / sporadic)",3:"stage at diagnosis (IV / other)",4:"site of tumor (extremity / other)"}
for i in range(1,5):
    QUOTES[f"random_pmc-226-{i}"]=(m+" | "+r,"methods|results text","exact",f"Fisher exact test, TYK2 positive vs negative MPNST patients, {names[i]}","method corrected 2026-11 from the quote: the results text says a Fisher exact test was done for each clinical parameter of Table 1")
QUOTES["random_pmc-226-5"]=("The association between TYK2 protein expression and H3K27 me status was assessed by Fisher's Exact Test.","methods")
NOTE="Old rows 1-4 had 'chi-square or Fisher exact (paper does not say which)'. The results text says 'A Fischer Exact Test was performed for each clinical parameter' of Table 1. Corrected to Fisher exact test (method exact)."
