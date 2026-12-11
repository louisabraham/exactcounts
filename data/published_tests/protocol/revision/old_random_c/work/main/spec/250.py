q="To gauge alignment among participants’ experience across format of collaboration and their perspectives on factors that support or hinder collaboration between BCBAs and school psychologists, we used Pearson Chi Square analysis."
QUOTES={f"random_pmc-250-{i}":(q,"methods") for i in range(1,7)}
rows=[("factors hindering collaboration: not enough time",110,44,"0.22",""),("factors hindering collaboration: differing philosophies",64,11,"10.3","**"),
("factors hindering collaboration: school division policies do not permit collaboration",39,13,"0.70",""),("factors hindering collaboration: colleagues do not value collaboration",22,8,"0.17",""),
("factors hindering collaboration: other",109,57,"2.63",""),("factors supporting collaboration: enough time",114,37,"3.46",""),
("factors supporting collaboration: share philosophies",133,69,"3.50",""),("factors supporting collaboration: school division policies allow collaboration",160,56,"3.69",""),
("factors supporting collaboration: colleagues value collaboration",225,77,"12.22","**"),("factors supporting collaboration: adequate training",153,75,"2.24",""),
("factors supporting collaboration: other",28,21,"4.44","*")]
NEW=[]
for name,a,b,x,s in rows:
    NEW.append(dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"Pearson chi-square (df 1), BCBA vs school psychologist, {name} (yes / no)",
      counts=[[a,276-a],[b,118-b]],reported_statistic=f"X2={x}",reported_p={"**":"<.01","*":"<.05","":"n.s."}[s],data_source="table 4, derived",
      reconstruction_note="'no' derived: group n (BCBA 276, SP 118) minus 'yes'; printed % agree with these n",
      notes="rows: BCBA / SP; columns: yes / no. p given only by stars (* p<.05, ** p<.01)",method_quote=q+" | Note: *p < .05. **p < .01.",method_quote_location="methods|table footnote"))
UNCAP=(6,17,"Table 4: 11 more chi-square tests; 'limited training' row not tested (footnote 1)")
