"""Synthetic growth analysis; no experimental or product-safety claims."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

T = np.arange(0, 24.5, 0.5)
DOSES = np.array([0, 1.25, 2.5, 5, 10, 20, 40])
MU0, IC50, A, LAG, OD0, NOISE = .8, 10., 3., 2., .05, .03
OUT = Path(__file__).resolve().parent / 'outputs'


def gompertz(t, A, mu, lam):
    return A * np.exp(-np.exp(np.clip(mu*np.e/A*(lam-t)+1, -700, 700)))


def hill(d, ic50, slope):
    return 100 / (1 + (ic50/d)**slope)


def simulate(seed):
    rng = np.random.default_rng(seed)
    raw, rows = [], []
    for d in DOSES:
        true_mu = MU0/(1+d/IC50)
        clean = OD0*np.exp(gompertz(T, A, true_mu, LAG))
        for rep in range(1, 4):
            od = clean + rng.normal(0, NOISE, T.size)
            raw.extend(dict(dose=d, replicate=rep, time=t, OD600=v) for t,v in zip(T,od))
            # Illustrative threshold: late minus early mean below 3 noise SD.
            row = dict(dose=d, replicate=rep, true_mu=true_mu, mu=np.nan,
                       fit_se=np.nan, A=np.nan, lag=np.nan, status='no growth')
            if np.mean(od[-5:])-np.mean(od[:5]) >= 3*NOISE:
                # Logarithms require positive readings; exclude nonpositive points, no smoothing.
                valid = od > 0
                try:
                    p, cov = curve_fit(gompertz, T[valid], np.log(od[valid]/OD0),
                        p0=[3,.5,2], bounds=([.001,.001,0],[10,5,24]), maxfev=20000)
                    row.update(A=p[0], mu=p[1], lag=p[2], fit_se=np.sqrt(cov[1,1]), status='fit')
                except (RuntimeError, ValueError):
                    row['status'] = 'fit failed'
            rows.append(row)
    wells = pd.DataFrame(rows)
    summary = wells.groupby('dose').mu.agg(['mean','sem','count']).reset_index()
    summary['true_mu'] = MU0/(1+summary.dose/IC50)
    ctrl = summary.loc[0,'mean']
    summary['inhibition'] = 100*(1-summary['mean']/ctrl) if np.isfinite(ctrl) and ctrl>0 else np.nan
    pos = summary.iloc[1:]
    ic, slope = np.nan, np.nan
    status = 'insufficient data'
    if np.isfinite(pos.inhibition).all():
        if pos.inhibition.max()<50:
            status = '>40 mg/mL (not reached)'
        else:
            try:
                p,_ = curve_fit(hill, pos.dose, pos.inhibition, p0=[10,1], bounds=(.001,np.inf), maxfev=20000)
                ic,slope = p
                status = 'fit' if DOSES[1]<=ic<=DOSES[-1] else 'outside tested range'
            except (RuntimeError, ValueError):
                status = 'fit failed'
    return pd.DataFrame(raw), wells, summary, ic, slope, status


def plot(raw,wells,s,ic,slope):
    fig, ax = plt.subplots(1,3,figsize=(15,4.5))
    colors = plt.cm.viridis(np.linspace(0,1,len(DOSES)))
    for d,c in zip(DOSES,colors):
        for rep in range(1,4):
            r=raw[(raw.dose==d)&(raw.replicate==rep)]
            w=wells[(wells.dose==d)&(wells.replicate==rep)].iloc[0]
            ax[0].scatter(r.time,r.OD600,s=5,alpha=.25,color=c)
            if w.status=='fit':
                ax[0].plot(T,OD0*np.exp(gompertz(T,w.A,w.mu,w.lag)),color=c,label=f'{d:g}' if rep==1 else None)
    ax[0].set(xlabel='Time (h)',ylabel='OD600',title='A. Growth curves'); ax[0].legend(title='mg/mL',fontsize=7)
    ax[1].scatter(s.dose.iloc[1:],s.inhibition.iloc[1:]); ax[1].set_xscale('log')
    ax[1].axhline(50,ls='--',color='gray')
    if np.isfinite(ic):
        x=np.geomspace(1.25,40,200); ax[1].plot(x,hill(x,ic,slope))
        if 1.25<=ic<=40: ax[1].scatter(ic,50,label=f'IC50 = {ic:.2f}'); ax[1].legend()
    ax[1].set_xticks(DOSES[1:], labels=[f'{d:g}' for d in DOSES[1:]]); ax[1].set(xlabel='Dose (mg/mL)',ylabel='Inhibition (%)',title='B. Dose response')
    ax[2].errorbar(s.dose,s['mean'],yerr=s['sem'],fmt='o-',capsize=4)
    ax[2].set(xlabel='Dose (mg/mL)',ylabel='Growth rate (h$^{-1}$)',title='C. Mean ± SEM (n=3 in example)')
    fig.tight_layout(); fig.savefig(OUT/'results.png',dpi=180); plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    raw,wells,s,ic,slope,status=simulate(42)
    for name,df in [('raw_data',raw),('well_results',wells),('dose_summary',s)]: df.to_csv(OUT/f'{name}.csv',index=False)
    pd.DataFrame([dict(seed=42,IC50=ic,slope=slope,status=status,input_IC50=IC50,absolute_error_pct=abs(ic-IC50)/IC50*100)]).to_csv(OUT/'ic50.csv',index=False)
    plot(raw,wells,s,ic,slope)
    records=[]
    for seed in range(100,120):
        _,_,q,i,_,st=simulate(seed)
        rec=dict(seed=seed,IC50=i,status=st,IC50_error_pct=abs(i-IC50)/IC50*100)
        for _,r in q.iterrows(): rec[f'mu_error_{r.dose:g}']=abs(r['mean']-r.true_mu)/r.true_mu*100
        records.append(rec)
    v=pd.DataFrame(records); v.to_csv(OUT/'validation.csv',index=False)
    means=v.filter(like='error_').mean(); means.rename_axis('metric').to_csv(OUT/'validation_summary.csv',header=['mean_absolute_percentage_error'])
    fig,ax=plt.subplots(figsize=(9,4)); ax.bar(np.arange(1,21),v.IC50); ax.axhline(IC50,ls='--',label='Input IC50'); ax.legend(); ax.set_xticks(np.arange(1,21)); ax.set(xlabel='Simulation run',ylabel='Estimated IC50 (mg/mL)'); fig.tight_layout(); fig.savefig(OUT/'validation.png',dpi=180); plt.close(fig)
    print(f'Example IC50: {ic:.2f}; {status}'); print(means); print('Successful numeric IC50 estimates:',v.IC50.notna().sum())

if __name__=='__main__': main()
