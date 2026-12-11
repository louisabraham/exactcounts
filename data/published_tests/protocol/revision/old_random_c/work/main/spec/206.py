q="Fisher’s exact tests were used to compare matching variables between cohorts and for univariable analysis of the number of events per outcome measure."
QUOTES={f"random_pmc-206-{i}":(q,"methods") for i in range(1,7)}
D=dict(test_family="contingency_2xk",method_reported="exact",exact_stat="prob",method_quote=q,method_quote_location="methods")
def ev(name,a,na,b,nb,p,tab,sub,grp):
    return dict(D,test_reported=f"Fisher's exact test, {name}, HL survivors vs controls{sub}",counts=[[a,na-a],[b,nb-b]],reported_p=p,data_source=f"{tab}, derived (no event = n minus events)",notes=f"rows: HL survivors (n={na}) / controls (n={nb}){grp}; columns: event / no event")
def reop(c1,c2,p,tab,sub,grp,na,nb):
    return dict(D,test_reported=f"Fisher's exact test, number of reoperations due to complication (0, 1, 2+), HL survivors vs controls{sub}",counts=[c1,c2],reported_p=p,data_source=f"{tab}, exact",notes=f"rows: HL survivors (n={na}) / controls (n={nb}){grp}; columns: 0 / 1 / 2+")
NEW=[
 ev("ICU admission",3,70,0,121,"0.048","table 3","","",),
 ev("failure or conversion due to complication",5,29,8,55,"0.759","table 4",", direct-to-implant",", direct-to-implant"),
 reop([20,6,3],[36,12,7],"1.000","table 4",", direct-to-implant",", direct-to-implant",29,55),
 ev("capsular contracture",1,29,8,55,"0.154","table 4",", direct-to-implant",", direct-to-implant"),
 ev("failure or conversion due to complication",3,19,5,34,"1.000","table 4",", tissue expander/implant",", tissue expander/implant"),
 reop([12,2,5],[18,16,0],"0.001","table 4",", tissue expander/implant",", tissue expander/implant",19,34),
 ev("capsular contracture",2,19,9,34,"0.290","table 4",", tissue expander/implant",", tissue expander/implant"),
 ev("failure or conversion due to complication",0,8,2,10,"0.477","table 4",", autologous with implant",", autologous with implant"),
 reop([7,1,0],[6,2,2],"0.588","table 4",", autologous with implant",", autologous with implant",8,10),
 ev("failure or conversion due to complication",1,14,0,22,"0.389","table 4",", autologous only",", autologous only"),
 reop([7,5,2],[17,3,2],"0.200","table 4",", autologous only",", autologous only",14,22),
 ev("major donor-site complications",2,14,4,22,"1.000","table 4",", autologous only",", autologous only"),
]
UNCAP=(6,18,"Tables 3-4: 12 more Fisher tests. Two tests with 0 events in both groups (autologous with implant: capsular contracture, donor-site complications, P = 1.000) are not recorded (one empty column, no test).")
NOTE="Table 4, autologous with implant: capsular contracture and major donor-site complications are 0 vs 0 (P = 1.000). Not recorded: the table has one empty column. Old n_with_counts (20) is near the 18 recorded + 2 empty tests."
