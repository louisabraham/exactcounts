q="The Chi-square test was used to compare categorical variables between participants with and without BC and the Mann–Whitney U test was performed to compare continuous variables between the two groups."
QUOTES={f"random_pmc-256-{i}":(q,"methods") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods",data_source="table 1, exact")
NEW=[dict(D,test_reported="Pearson chi-square, tumor size <3 cm / >=3 cm, cases training vs validation",counts=[[37,37],[40,18]],reported_p="0.044",notes="rows: training / validation cases; columns: <3 cm / >=3 cm; unknown size (3 training, 5 validation) left out; the paper does not say if unknowns were in the test"),
     dict(D,test_reported="Pearson chi-square, concomitant CIS yes/no, cases training vs validation",counts=[[13,64],[5,57]],reported_p="0.2",notes="rows: training / validation cases; columns: yes / no; validation cells sum to 62 of 63"),
     dict(D,test_reported="Pearson chi-square, hematuria no/yes, controls training (n=69) vs validation (n=71)",counts=[[43,26],[0,71]],reported_p="< 0.001",notes="rows: training / validation controls; columns: no / yes")]
UNCAP=(6,9,"Table 1: tumor size, concomitant CIS, hematuria in controls. The training vs validation comparisons use only the general chi-square sentence of the methods.")
