"""Run from this directory in the PCV tree. Only output here is written."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import itertools
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
OUT = HERE / "build"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(REPO / "research/inputs/Ablation/src"))
import run_ablation as model

METHODS = ["structured", "independent", "eligible", "rollout", "late"]
AGES = np.arange(60)
MINIMUM = np.array([0, 0, 2, 4, 12])
INVALID = AGES[None, :] < MINIMUM[:, None]


def reconstruct(state, method, month, delayed):
    age = state.sum(axis=0)
    groups = state.sum(axis=1)
    if method == "structured" or not groups[1:].any():
        return state.copy()
    if method == "independent":
        return np.outer(groups, age / age.sum())
    if method == "late":
        # Keep exact ages through the final visit. Pool only post-visit cohorts
        # born after introduction, leaving pre-programme cohorts unvaccinated.
        mask = (AGES > 16) & (AGES <= month)
        result = state.copy()
        if age[mask].sum() > 0:
            result[:, mask] = np.outer(state[:, mask].sum(axis=1), age[mask]/age[mask].sum())
        return result
    assert method in ("eligible", "rollout")
    # Nested supports (or disjoint windows for on-time rollout). Allocate
    # most restricted groups first, proportionally to residual age mass.
    result = np.zeros_like(state)
    remaining = age.copy()
    for group in (4, 3, 2, 1):
        allowed = AGES >= MINIMUM[group]
        if method == "rollout":
            allowed &= AGES <= month
            if not delayed and group < 4:
                allowed &= AGES < MINIMUM[group+1]
        capacity = remaining[allowed].sum()
        assert groups[group] <= capacity + 1e-7
        if capacity:
            result[group, allowed] = remaining[allowed] * min(1., groups[group]/capacity)
            remaining -= result[group]
    result[0] = remaining
    return result


def run_method(method):
    visits = model.econ.apply_delayed_vaccination_events_counted
    rows = []
    diagnostics = []
    specs = [("no_vaccination", None, 0, 0, 0, True)]
    for product, (prefix, _) in model.PRODUCTS.items():
        specs.extend((model.scenario_id(product,*bits),product,*bits,False) for bits in model.BITS)
        specs.extend((f"{prefix}_D{d}W{w}_herd_off",product,d,w,0,True)
                     for d,w in itertools.product((0,1),repeat=2))
    for name, vaccine, d, w, g, off in specs:
        errors = []
        def project_after_visits(state, params, month, active, product):
            counts = visits(state, params, month, active, product)
            rebuilt = reconstruct(state,method,month,d)
            errors.append(max(abs(rebuilt.sum(axis=i)-state.sum(axis=i)).max() for i in (0,1)))
            state[:] = rebuilt
            return counts
        model.econ.apply_delayed_vaccination_events_counted = project_after_visits
        try:
            run = model.simulate(vaccine,d,w,g,name,herd_off=off)
        finally:
            model.econ.apply_delayed_vaccination_events_counted = visits
        _,_,details = model.economics(run,vaccine,name)
        rows.append(dict(method=method,scenario=name,vaccine=vaccine or "No vaccination",
                         D=d,W=w,G=g,herd_off=off,**model.summarize(run,details)))
        states = run["states"]
        herd = run["herd"][["H_ipd","H_pneumonia","H_aom"]].to_numpy()
        invalid = states[:,INVALID].sum()/states.sum()
        pre = (states[:,1:].sum(axis=1)*(AGES[None,:]>np.arange(120)[:,None])).sum()/states.sum()
        balance = run["balance"].iloc[:,1:3].abs().max().max()
        assert len(errors)==120 and max(errors)<1e-7 and balance<1e-7
        assert states.min()>=0 and herd.min()>=0 and herd.max()<=1
        assert method=="independent" or invalid<1e-12
        assert method in ("independent","eligible") or pre<1e-12
        diagnostics.append(dict(method=method,scenario=name,max_margin_error=max(errors),
            max_balance_error=balance,underage_fraction=invalid,pre_rollout_enrolled_fraction=pre,
            min_state=states.min(),min_H=herd.min(),max_H=herd.max()))
    print(method,"finished",flush=True)
    return model.add_contrasts(pd.DataFrame(rows)),pd.DataFrame(diagnostics)


def swap():
    states = np.load(REPO/"revision/data/aggregation_states.npz")["states"]
    assert np.array_equal(states[0].sum(0),states[1].sum(0))
    assert np.array_equal(states[0].sum(1),states[1].sum(1))
    p = model.parameters(1,1)
    rows = []
    for method in ["structured","independent","eligible","midpoint"]:
        for label, state in zip("AB",states):
            a = states.mean(axis=0) if method=="midpoint" else reconstruct(state,method,60,1)
            cc = model.w6.build_week6_month_coefficients(p,60,a,True,"PCV13")
            mu = cc["mu_all"]
            exposure = a*(-np.expm1(-mu))/mu
            cases = sum((exposure*cc[k]).sum() for k in ["lam_men","lam_pneu","lam_sep","lam_aom"])
            h = model.w6.herd_multiplier_for_endpoint(p,"PCV13","ipd",5,a)[0]
            rows.append(dict(method=method,population=label,cases=cases,
                deaths=(exposure*cc["mu_dis"]).sum(),H_ipd=h,underage=a[INVALID].sum()))
    frame = pd.DataFrame(rows)
    ref = pd.read_csv(REPO/"revision/data/aggregation.csv")
    np.testing.assert_allclose(frame.cases[:2],ref.one_month_cases,rtol=1e-12)
    frame["case_error"] = frame.cases - frame.population.map(dict(zip("AB",frame.cases[:2])))
    frame.to_csv(OUT/"swap.csv",index=False)
    print(frame.to_string(index=False),flush=True)


if __name__=="__main__":
    swap()
    with ProcessPoolExecutor(max_workers=5) as pool:
        results = list(pool.map(run_method,METHODS))
    full = pd.concat([r[0] for r in results],ignore_index=True)
    diagnostics = pd.concat([r[1] for r in results],ignore_index=True)
    full.to_csv(OUT/"runs.csv",index=False)
    diagnostics.to_csv(OUT/"diagnostics.csv",index=False)
