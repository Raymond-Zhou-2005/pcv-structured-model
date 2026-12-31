from run import OUT, REPO, METHODS
import numpy as np
import pandas as pd

data = pd.read_csv(OUT/"runs.csv")
reference = pd.read_csv(REPO/"revision/data/factorial.csv").set_index("scenario")
base = data[data.method=="structured"].set_index("scenario")
metrics = ["cases_total","deaths_total","qaly_loss","costs_total","doses_total",
           "cases_averted_per100k","deaths_averted_per100k","qalys_gained_per100k",
           "incremental_costs_per100k","vaccine_costs","disease_costs","productivity_costs","sequela_costs"]
assert len(data)==185 and len(base)==37 and len(reference)==37
assert not data.duplicated(["method","scenario"]).any()
check = base[metrics]-reference.loc[base.index,metrics]
check.to_csv(OUT/"reference_errors.csv")
print("Max errors",check.abs().max())
np.testing.assert_allclose(base[metrics],reference.loc[base.index,metrics],rtol=1e-9,atol=1e-7)
for method, group in data.groupby("method"):
    nv = group[group.scenario=="no_vaccination"].iloc[0]
    np.testing.assert_allclose(nv[metrics].astype(float),base.loc["no_vaccination",metrics].astype(float))
    assert len(group)==37
    for raw,benefit,sign in [("cases_total","cases_averted",-1),("deaths_total","deaths_averted",-1),
                             ("qaly_loss","qalys_gained",-1),("costs_total","incremental_costs",1)]:
        np.testing.assert_allclose((group[raw]-nv[raw])*sign*1e5/group.births_denominator,group[benefit+"_per100k"],atol=1e-8)

data["savings"]=-data.incremental_costs_per100k
data["other_savings"]=data.savings+data.vaccine_costs_per100k
names={"cases":"cases_total_per100k","deaths":"deaths_total_per100k","averted":"cases_averted_per100k",
       "deaths_averted":"deaths_averted_per100k","qaly":"qalys_gained_per100k","savings":"savings",
       "doses":"doses_total_per100k","vacc_cost":"vaccine_costs_per100k","other_savings":"other_savings"}
base=data[data.method=="structured"].set_index("scenario")
rows=[]
for _,row in data.query("method!='structured' and scenario!='no_vaccination'").iterrows():
    ref=base.loc[row.scenario]
    item={k:row[k] for k in ["method","scenario","vaccine","D","W","G","herd_off"]}
    for key,col in names.items():
        diff=row[col]-ref[col]
        item.update({key+"_ref":ref[col],key+"_estimate":row[col],key+"_bias":diff,key+"_pct":100*diff/abs(ref[col])})
    rows.append(item)
out=pd.DataFrame(rows)
np.testing.assert_allclose(out.savings_bias,out.other_savings_bias-out.vacc_cost_bias,atol=1e-7)
np.testing.assert_allclose(out.cases_bias,-out.averted_bias,atol=1e-7)
out.to_csv(OUT/"contrasts.csv",index=False)
on=out[~out.herd_off]
print(on.query("D==W==G==1")[["method","vaccine","cases_pct","deaths_pct","qaly_ref","qaly_estimate","qaly_pct","savings_ref","savings_estimate","savings_pct","doses_pct","vacc_cost_bias","other_savings_bias"]].round(4).to_string(index=False))
print(on.groupby("method")[["cases_pct","qaly_pct","savings_pct","doses_pct"]].agg(["min","max"]).to_string())
effects=[]
for (method,v),subset in out.groupby(["method","vaccine"]):
    table=subset[~subset.herd_off].set_index(["D","W","G"])
    off=subset[subset.herd_off].set_index(["D","W"])
    for idx,row in table.iterrows():
        for switch in ["D","W","G","herd"]:
            if switch=="herd":
                other=off.loc[idx[:2]]
            else:
                pos="DWG".index(switch)
                if idx[pos]==0: continue
                other=table.loc[idx[:pos]+(0,)+idx[pos+1:]]
            for name in ["cases","deaths","qaly","savings","doses"]:
                a,b=row[name+"_bias"],other[name+"_bias"]
                effects.append(dict(method=method,vaccine=v,scenario=row.scenario,switch=switch,
                                    metric=name,bias_on=a,bias_off=b,interaction=a-b,
                                    change_in_absolute_error=abs(a)-abs(b)))
pd.DataFrame(effects).to_csv(OUT/"interactions.csv",index=False)

# Net monetary benefit error at any nonnegative willingness to pay lambda:
# bias(lambda) = savings_bias + lambda * qaly_bias.
nmb=out[["method","scenario","savings_bias","qaly_bias"]].copy()
nmb["positive_crossover_usd_per_qaly"]=(-nmb.savings_bias/nmb.qaly_bias).where(
    (nmb.savings_bias*nmb.qaly_bias<0) & (nmb.qaly_bias.abs()>1e-8))
nmb.to_csv(OUT/"net_benefit.csv",index=False)
