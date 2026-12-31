"""Conditional 111 replay: hold observed model margins and dose ledgers fixed."""
from run import model, reconstruct, OUT, REPO, METHODS
import pandas as pd
import numpy as np

source = REPO/"research/inputs/Final/outputs/runs"
ref = pd.read_csv(REPO/"revision/data/factorial.csv").set_index("scenario")
nv = ref.loc["no_vaccination"]
p = model.parameters(1,1)
rows = []
for vaccine in model.PRODUCTS:
    name = model.scenario_id(vaccine,1,1,1)
    root = source/name
    states = np.load(root/"states.npz")["alive_after_births_and_doses"]
    doses = pd.read_csv(root/"doses.csv")
    actual = pd.read_csv(root/"monthly.csv")
    assert len(states)==len(doses)==len(actual)==120
    for method in METHODS:
        stock = model.w6.base.empty_sequela_stock()
        monthly = actual.copy()
        for month,state in enumerate(states):
            a = reconstruct(state,method,month,1)
            for axis in (0,1):
                np.testing.assert_allclose(a.sum(axis),state.sum(axis),atol=1e-7,rtol=0)
            after,stock,flows,_ = model.w6.solve_one_month_week6(a,stock,month,p,True,vaccine,rtol=1e-8,atol=1e-7)
            values = {**flows,**model.incident_sequela_flows(p,flows),**stock}
            values["Monthly_Total_Cases"] = sum(flows[k] for k in model.w6.FLOW_NAMES if k!="New_Deaths_Pneumo")
            for k,val in values.items():
                monthly.at[month,k]=val
        replay = dict(monthly=monthly,doses=doses)
        _,_,details = model.economics(replay,vaccine,name)
        summary = model.summarize(replay,details)
        scale = 1e5/summary["births_denominator"]
        row = dict(vaccine=vaccine,method=method)
        for metric in ("cases_total","deaths_total","qaly_loss","costs_total","vaccine_costs","doses_total"):
            error = (summary[metric]-ref.loc[name,metric])*scale
            if method=="structured" or metric in ("vaccine_costs","doses_total"):
                assert abs(error)<1e-6,(method,metric,error)
            row[metric+"_bias"]=error
            row[metric+"_per100k"]=summary[metric]*scale
        row["qaly_gain_bias"]=-row["qaly_loss_bias"]
        row["savings_bias"]=-row["costs_total_bias"]
        row["qaly_gain"]=(nv.qaly_loss-summary["qaly_loss"])*scale
        row["savings"]=(nv.costs_total-summary["costs_total"])*scale
        rows.append(row)
table=pd.DataFrame(rows)
table.to_csv(OUT/"replay111.csv",index=False)
print(table[["vaccine","method","cases_total_bias","deaths_total_bias","qaly_gain_bias","savings_bias"]].round(5).to_string(index=False))
