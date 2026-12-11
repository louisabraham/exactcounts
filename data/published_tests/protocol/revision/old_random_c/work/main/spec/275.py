m="Comparison of response distribution between the studied groups was performed using the Chi-squared test."
r="The obtained responses about the frequency of alcohol intake, knowledge of its effects and plans for the future as to alcohol use, suggested that there were no statistically significant differences among the studied age groups, as demonstrated by the Chi-squared test results (P = 0.077, P = 0.082 and P = 0.568)."
QUOTES={f"random_pmc-275-{i}":(m,"methods") for i in range(1,4)}
for i in range(4,7): QUOTES[f"random_pmc-275-{i}"]=(m+" | "+r,"methods|results text")
D=dict(test_family="contingency_rxc",method_reported="asymptotic",exact_stat="chisq",method_quote=m,method_quote_location="methods")
def t(name,c,x,p,tab,cols,extra=""):
    return dict(D,test_reported=f"chi-square, {name}",counts=c,reported_statistic=f"X2={x}",reported_p=p,data_source=f"{tab}, derived (merged cells split by the printed percentages)" if "split" in extra else f"{tab}, exact",
                notes=f"rows: answer categories (including 'without response' where printed); columns: {cols}. Percentages printed next to counts do not all match the counts"+extra)
dg="oligospermia / azoospermia / control"; ed="primary / secondary / university"
mg="; 'none' and 'without response' rows share one table cell in the source (e.g. '115' with '0.913.8'); split by the printed percentages, and the split fits the column sums"
NEW=[t("fertility diagnosis (oligospermia / azoospermia / control) by age category",[[6,54,49],[1,14,14],[70,128,94]],"24.08","<0.001","table 1","age < 20 / 21-40 / >= 41 years"),
 t("smoking (5 categories) by diagnosis",[[24,0,131],[57,11,129],[17,11,24],[3,7,0],[8,0,8]],"227.78","<0.001","table 2",dg),
 t("awareness of the effects of smoking (fully / partially / none) by diagnosis",[[72,12,224],[32,8,66],[5,9,2]],"16.10","0.003","table 2",dg,mg+"; 'without response' row is 0 / 0 / 0 and is dropped"),
 t("future smoking-related behaviour (quitting / decreasing / no change or no response) by diagnosis",[[16,12,31],[47,17,49],[24,0,29]],"37.82","<0.001","table 2",dg,"; 'no change in behavior' and 'without response' rows share one cell with one value each (24*, 0, 29*); recorded as one category; asterisks not explained"),
 t("alcohol consumption (4 categories) by diagnosis",[[21,0,139],[72,10,148],[13,12,5],[3,7,0]],"105.78","<0.001","table 2",dg),
 t("awareness of the effects of alcohol (fully / partially / none / without response) by diagnosis",[[64,10,226],[29,18,66],[1,1,0],[15,0,0]],"26.03","<0.001","table 2",dg,mg),
 t("future alcohol-related behaviour (quitting / decreasing / no change / without response) by diagnosis",[[16,11,21],[31,4,46],[53,7,212],[9,7,13]],"50.45","<0.001","table 2",dg,"; 'no change' and 'without response' share one cell ('539', '77', '21213'); split by the printed percentages (48.6/8.3, 24.1/24.1, 72.6/4.4), and the split fits the column sums 109 / 29 / 292"),
 t("smoking (5 categories) by education level",[[62,50,43],[63,70,62],[8,27,16],[6,6,2],[3,6,6]],"14.972","0.060","table 3",ed),
 t("awareness of the effects of smoking (4 categories) by education level",[[65,120,128],[71,39,1],[2,0,0],[4,0,0]],"102.558","<0.001","table 3",ed),
 t("future smoking-related behaviour (4 categories) by education level",[[21,39,24],[24,38,38],[93,82,67],[4,0,0]],"19.664","0.003","table 3",ed),
 t("alcohol consumption (4 categories) by education level",[[51,59,48],[76,80,73],[10,16,6],[5,4,2]],"4.445","0.617","table 3",ed),
 t("awareness of the effects of alcohol (4 categories) by education level",[[64,115,126],[71,43,3],[2,0,0],[5,1,0]],"94.029","<0.001","table 3",ed,"; university 'none' printed as 0.0"),
 t("future alcohol-related behaviour (4 categories) by education level",[[15,20,15],[35,31,32],[89,106,81],[4,2,1]],"3.517","0.742","table 3",ed,"; primary column sums to 143, other rows of the table give 142")]
UNCAP=(6,19,"Table 1 fertility diagnosis by age; Table 2: 6 tests by diagnosis; Table 3: 6 tests by education. Text test chi2 = 91.97 (Figure 1, percentages only) not recorded")
NOTE="Table 2 merges the 'none' / 'no change' and 'without response' rows into one cell. Split by the printed percentages when the split fits the column sums. Future smoking-related behaviour: only one value per cell (24*, 0, 29*); recorded as one category 'no change or no response'. Many printed percentages in Tables 1-2 do not match the counts."
