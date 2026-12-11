q="The Chi-square test method was used for the two groups."
QUOTES={f"random_pmc-220-{i}":(q,"methods") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods")
def ae(name,a,b,p):
    return dict(D,test_reported=f"chi-square test, adverse event {name} per person-time of three MDA rounds, main island vs outer islands",counts=[[a,103888-a],[b,23318-b]],reported_p=p,data_source="table 2, derived (no = person-times of three rounds minus events, footnote)",reconstruction_note="denominators 103,888 and 23,318 person-times from the table 2 footnote; percentages match",notes="rows: main / outer islands; columns: events / person-times without the event")
NEW=[dict(D,test_reported="chi-square test, age >=16 years, main island vs outer islands",counts=[[21208,15508],[4690,3449]],reported_p="0.819",data_source="table 1, derived (no = registered population minus count)",notes="rows: main / outer islands; columns: in category / not"),
 ae("nausea",374,72,"0.538"),ae("vomiting",387,52,"0.026"),ae("headache",296,40,"0.064"),ae("abdominal pain",247,54,"0.154"),
 ae("diarrhea",172,56,"0.000"),ae("fever",88,10,"0.157"),ae("others",163,26,"0.557")]
UNCAP=(6,14,"Table 1 age >= 16 years; Table 2: 7 adverse-event tests on person-times")
NOTE="Table 2: the layout of the adverse-event tests is not stated. Recorded as events vs person-times without the event (denominators from the footnote). The same person can count in three rounds. Some printed p do not look consistent with this layout (abdominal pain 0.24% vs 0.23%, p = 0.154)."
