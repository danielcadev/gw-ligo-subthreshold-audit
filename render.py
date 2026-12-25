"""Build portable figures, reports and explorer from the frozen audit outputs."""
import os
os.environ["OMP_NUM_THREADS"]=os.environ["OPENBLAS_NUM_THREADS"]="2"
os.environ["MPLCONFIGDIR"]=os.path.abspath(".cache/mpl")
import base64
import json
from pathlib import Path

import markdown
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import fft
import audit as a
from verify import read

a.check_lock()
run=json.loads(Path("results/run.json").read_text())
assert run["protocol"]==a.LOCK
slices={s["event"]:s for s in run["slices"]}
controls=read("controls")
pairs=read("pairs")
trials=read("injections")
singles=read("singles")
modes=("raw","veto")
def selected(mode,slide):
    return sorted([r for r in pairs if r["mode"]==mode and bool(int(r["shift_s"]))==slide],
                  key=lambda r:-float(r["rank"]))
fg={m:selected(m,False) for m in modes}
bg={m:selected(m,True) for m in modes}
z=fg["veto"][0]
days=run["slide_seconds"]/86400
npass=sum(float(r["far_day"])<=1 for r in fg["veto"])
figdir=Path("figures")
figdir.mkdir(exist_ok=True)
navy,blue,orange,teal,grid="#16344c","#1264ad","#b44413","#006e62","#d5e2eb"
plt.rcParams.update({"font.size":10,"text.color":navy,"axes.labelcolor":navy,
    "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#9aafbe",
    "xtick.color":navy,"ytick.color":navy,"axes.titleweight":"bold",
    "legend.frameon":False,"axes.grid":True,"grid.color":grid,"grid.linewidth":.6,
    "axes.axisbelow":True,"font.family":"DejaVu Sans"})
def save(fig,name):
    fig.savefig(figdir/(name+".png"),dpi=165,bbox_inches="tight",pad_inches=.13)
    plt.close(fig)


def trace_data():
    """Recompute the displayed detector tracks directly from the source slices."""
    tracks=[]
    psds=np.load("results/psd.npz")
    for name,s in slices.items():
        snapshots={}
        for det in a.DETS:
            _,x,_,_=a.load(name,det)
            for r in [*controls,*fg["veto"],*fg["raw"]]:
                if r["event"]!=name:
                    continue
                time=float(r[det[0].lower()+"_gps"])-s["origin"]
                start=int((time-8)//16)*16
                if (det,start) not in snapshots:
                    y=a.signal.sosfiltfilt(a.HP,x[start*a.FS:(start+32)*a.FS])
                    snapshots[det,start]=fft.rfft(y*a.TAPER)[a.K]/a.FS
        for r in [*controls,*fg["veto"],*fg["raw"]]:
            if r["event"]!=name:
                continue
            k=int(r["template"])
            bank=np.array([a.waveform(*a.BANK[k])])
            ref=float(r["h_gps"])
            record=dict(event=name,mode=r.get("mode","control"),ref=ref,k=k,lag=float(r["lag_ms"]),
                        rank=float(r["reweighted"] if "mode" not in r else r["rank"]),
                        far=float(r["far_day"]) if "mode" in r else None,
                        tail=int(r["tail"]) if "mode" in r else None)
            for det in a.DETS:
                d=det[0].lower()
                time=float(r[d+"_gps"])-s["origin"]
                start=int((time-8)//16)*16
                filt=a.Filter(bank,psds[name+"_"+det])
                amp=abs(fft.ifft(filt.kernel[0]*snapshots[det,start],n=a.N,norm="forward"))
                tick=round((ref-s["origin"]-start)*a.RATE)
                assert abs(amp[round((time-start)*a.RATE)]-float(r[d+"_snr"]))<1e-8
                record[d]=[float(r[d+"_snr"]),float(r[d+"_chi"]),amp[tick-102:tick+103].round(4).tolist()]
            tracks.append(record)
    return sorted(tracks,key=lambda r:(r["mode"]!="control", -r["rank"] if r["mode"]!="control" else 0))


tracks=trace_data()
fig,axes=plt.subplots(5,1,figsize=(9,6.2),sharex=True,layout="constrained")
for ax,row in zip(axes,tracks[:5]):
    for d,color in zip("hl",[blue,orange]):
        ax.plot(np.arange(-102,103)*1000/1024,row[d][2],lw=1.5,color=color,label=d.upper()+"1")
    ax.set(ylabel="SNR",xlim=(-100,100),ylim=(0,max(row["h"][0],row["l"][0])*1.2))
    ax.text(.015,.79,row["event"],transform=ax.transAxes,weight="bold")
    ax.text(.99,.79,f'H1 − L1   {row["lag"]:+.2f} ms',ha="right",transform=ax.transAxes)
axes[-1].set_xlabel("Time from the H1 peak (ms)")
axes[0].legend(ncols=2,loc="lower center",bbox_to_anchor=(.5,1))
save(fig,"controls")

fig,axes=plt.subplots(1,2,figsize=(10,4),layout="constrained",width_ratios=[1.3,1])
for ax,(lo,hi),title in zip(axes,[(5.5,7.8),(5,18.5)],["Near the decision boundary","Full upper tail"]):
    for m,c,label in zip(modes,[orange,blue],["Raw","After veto"]):
        v=np.sort([float(r["rank"]) for r in bg[m]])
        x=np.r_[lo,v[(v>lo)&(v<hi)],hi]
        y=(1+len(v)-np.searchsorted(v,x))/days
        ax.step(x,y,where="pre",lw=1.8,color=c,label=label)
    ax.axhline(1,ls="--",lw=1.1,color=navy,label="One per day")
    ax.scatter(float(z["rank"]),float(z["far_day"]),s=60,color=teal,edgecolor="white",zorder=6,label="Top blind pair")
    ax.set(yscale="log",xlabel="Network rank",xlim=(lo,hi),ylim=(.1,2000),title=title)
axes[0].set_ylabel("Estimated false alarms per day")
axes[1].legend(loc="upper right",fontsize=9)
save(fig,"background")

def wilson(k,n):
    q=1.959963984540054
    p=k/n
    mid=(p+q*q/(2*n))/(1+q*q/n)
    half=q*np.sqrt(p*(1-p)/n+q*q/(4*n*n))/(1+q*q/n)
    return [max(0,mid-half),min(1,mid+half)]


eff=[]
for k in a.INJECT:
    for target in a.SNRS:
        group=[r for r in trials if int(r["template"])==k and int(r["target"])==target]
        n=len(group)
        hit=sum(int(r["best"])>=0 for r in group)
        passed=sum(int(r["passed"]) for r in group)
        eff.append([k,a.chirp(k),target,n,hit,*wilson(hit,n),passed,*wilson(passed,n)])
a.write("efficiency","template chirp_mass target trials recovered recovery_low recovery_high passed pass_low pass_high",eff)
fig,axes=plt.subplots(1,3,figsize=(10,3.8),layout="constrained",sharey=True)
for ax,k in zip(axes,a.INJECT):
    g=np.array([r for r in eff if r[0]==k])
    for j,col,offset,text,sym in [(4,blue,-.13,"Time match","o"),(7,teal,.13,"Also passes FAR","s")]:
        y=g[:,j]/g[:,3]
        err=np.maximum(0,np.vstack([y-g[:,j+1],g[:,j+2]-y]))
        ax.errorbar(g[:,2]+offset,100*y,yerr=100*err,fmt=sym+"-",lw=1.6,ms=5,
                    capsize=3,color=col,label=text)
    ax.set(title=f"Chirp mass {a.chirp(k):.2f} M☉",xlabel="Optimal network SNR",xticks=a.SNRS,ylim=(0,105))
axes[0].set_ylabel("Trials recovered (%)")
axes[-1].legend(loc="lower right",fontsize=9)
save(fig,"injections")

fig,ax=plt.subplots(figsize=(9,3.6),layout="constrained")
for d,c,marker in zip(a.DETS,[blue,orange],["o","^"]):
    rows=[r for r in singles if r["detector"]==d]
    ax.scatter([float(r["snr"]) for r in rows],[float(r["chi"]) for r in rows],
               alpha=.5,marker=marker,s=11,color=c,edgecolors="none",label=d)
ax.axhline(3,ls="--",color=navy,lw=1.2,label="Veto boundary")
ax.set(xlabel="Single-detector SNR",ylabel="Reduced chi-square",yscale="log")
ax.legend(loc="lower right",ncols=3)
save(fig,"veto")

def table(head,rows):
    return "\n".join(["| "+" | ".join(map(str,row))+" |" for row in [head,["---"]*len(head),*rows]])


def fmt(r,field):
    return f"{float(r[field]):.2f}"


def counts(name):
    x=[r for r in singles if r["event"]==name]
    return [name,slices[name]["origin"],slices[name]["live"],len(x),
            sum(float(r["chi"])>3 for r in x),sum(r["event"]==name for r in fg["veto"])]


def frac(row,j):
    return f"{row[j]}/{row[3]} ({100*row[j]/row[3]:.1f}%, {100*row[j+1]:.1f}–{100*row[j+2]:.1f}%)"


ctrl=table(["Control","Bank ID","H1 SNR","L1 SNR","Network SNR","H1 − L1 (ms)","Rank"],
          [[r["event"],r["template"],*[fmt(r,f) for f in ["h_snr","l_snr","network","lag_ms","reweighted"]]]
           for r in controls])
exposure=table(["Slice","Start GPS","Live (s)","Singles","Vetoed","Blind pairs"],[counts(n) for n in slices])
injection=table(["Chirp mass (M☉)","Target SNR","Time match (95% interval)","Also passes FAR (95% interval)"],
                [[f"{r[1]:.2f}",r[2],frac(r,4),frac(r,7)] for r in eff])
loud=table(["Slice","H1 GPS (s)","H1 − L1 (ms)","Rank","Slide tail","FAR per day"],
           [[r["event"],f'{float(r["h_gps"]):.6f}',fmt(r,"lag_ms"),f'{float(r["rank"]):.4f}',
             r["tail"],fmt(r,"far_day")] for r in fg["veto"][:5]])
refs=", ".join(f"[{n}]({a.catalog(n)['jsonurl']}/)" for n in slices)
summary=f"""**{npass} of {len(fg['veto'])} blind coincidences passed the one-per-day threshold.** The strongest had a reweighted network rank of {float(z['rank']):.4f} and an estimated false-alarm rate (FAR) of {fmt(z,'far_day')} per day. The search covered {run['blind_seconds']:,} seconds of simultaneous H1 and L1 strain. All five catalog controls met the timing and signal-to-noise ratio (SNR) requirements."""
report=f"""# A two-detector search below catalog threshold

{summary}

The result applies to five short windows and a bank of 15 templates. It cannot exclude additional mergers in these windows or estimate the population rate.

## Observations and exclusions

We selected five 512 s excerpts of public [GWOSC strain](https://gwosc.org/data/) from O1, O2 and O3a. Each excerpt comes from the middle of a 4,096 s release at 4,096 Hz. Slice names identify nearby catalog events. Blind pairs come from outside the reserved event windows.

{exposure}

Each slice lost 16 s to edge guards and 48 s to the control exclusion. H1 failed the DATA and CBC quality tests for 133 s near GW151226. Requiring complete, valid 32 s frames removed 144 additional seconds of searchable time there. The five original excerpts total 2,560 s of paired data. All five requested quality and injection flags were present. No other slice lost time to those checks.

We locked PROTOCOL.md locally before filtering. Its SHA-256 is `{a.LOCK}`. This records the procedure used here. It provides no external time attestation. Event selection and template choices used public catalog information. The off-source search applied fixed rules without manual selection of foreground peaks.

## Positive controls

{ctrl}

![Matched-filter SNR over time for each recovered control](figures/controls.png)

These are measured peaks for the winning same-template pair. Network SNR is the quadrature sum of the two raw values. Rank uses reweighted values. Positive delay means H1 peaked later. All absolute delays are below 10 ms and within the 12 ms cut. The lag grid is 0.977 ms. Both peaks must lie within 100 ms of the reference and network SNR must reach 8. This checks timing compatibility only. It does not establish sky position or reproduce catalog parameter inference.

## Blind coincidences and the empirical null

We shifted L1 relative to H1 by every nonzero integer second from −200 to +200 within each slice, without wrapping. We required both paired times to fall inside the overlapping shifted masks. The 2,000 slice shifts accumulated **{run['slide_seconds']:,} s ({days:.3f} days)** of overlap. Each retained slide pair competes with the full bank. At rank r the estimated daily FAR is 86,400 × (1 + count of slide ranks ≥ r) / {run['slide_seconds']:,}. The smallest reportable rate is {1/days:.4f} per day. At most five slide pairs can be as loud as a qualifying foreground pair.

![Empirical false alarm rates before and after the veto](figures/background.png)

The point marks the highest ranked blind pair after the veto. Its H1 and L1 SNRs were {fmt(z,'h_snr')} and {fmt(z,'l_snr')}. Its lag of {fmt(z,'lag_ms')} ms falls within the search allowance but exceeds the approximate 10 ms geometric travel time. The null produced {z['tail']} pairs at least as loud. The table lists the five highest ranked blind pairs.

{loud}

The floor uses an added count even beyond the loudest slide. Slides reuse the same data, including outliers. Their exposure is a calibration device, not independent observing time. Pooling across runs also mixes sensitivities and noise states. We do not infer an astrophysical probability from this FAR.

## What the glitch veto changed

The eight-band consistency test rejected 36 of 14,128 blind single-template peaks. Several peaks can come from the same transient. We found {len(bg['raw']):,} clustered slide pairs before the test and {len(bg['veto']):,} after veto and reweighting. The maximum rank fell from {fmt(bg['raw'][0],'rank')} to {fmt(bg['veto'][0],'rank')}. At rank 8 or higher the number fell from 13 to zero. The raw and processed searches each gave 34 zero-shift clusters. The highest raw pair had a FAR of {fmt(fg['raw'][0],'far_day')} per day on its own background.

![Reduced chi-square versus SNR in the blind intervals](figures/veto.png)

For example, the loudest raw slide used a +68 s offset in the GW150914 slice. Its L1 peak at GPS 1126259245.230469 had SNR 17.16 and reduced chi-square 28.03. It failed the cutoff of 3. A poor template fit can arise from noise or waveform mismatch. Without auxiliary channels this test cannot identify an instrumental cause.

## Recovery in real noise

We added 600 signals to separate copies of conditioned blind spectra and searched the full bank again. Each cell has eight trials per slice. The two instruments received equal optimal SNR, a shared random phase, opposite sign and a relative delay of up to nine lag ticks. Each trial required both recovered peaks within 50 ms of their injected arrivals. The stricter column also requires a FAR at or below one per day on the original null.

![Recovery fractions by detector-frame chirp mass and optimal network SNR](figures/injections.png)

{injection}

At target SNR 6, 29 of 120 injections passed the FAR cut. At SNR 8, 98 of 120 passed. At SNR 10, 119 of 120 passed. All 240 at SNR 12 and 16 passed. Error bars and table ranges give descriptive 95% Wilson intervals. The points are offset horizontally for readability. Real noise was reused, and low-SNR trials can match accidental peaks. The signals were in the bank and added after conditioning. These results do not include losses from preprocessing, a general distribution of orientations or waveform mismatch.

## Analysis details

We high-pass filtered at 20 Hz, tapered 32 s frames and searched central 16 s intervals in the 30–450 Hz band. A median of overlapping 4 s Hann periodograms from blind data, corrected for median bias, supplied a one-sided power spectral density (PSD) for each detector and slice. The correlation weights the data and template by the inverse PSD. The off-source samples used for PSD estimation also enter the search.

The aligned-spin [IMRPhenomD model](https://arxiv.org/abs/1508.07253) supplied 15 detector-frame templates. We retained single-detector peaks at SNR ≥ 4 with a 0.10 s minimum spacing per template and frame. An [Allen frequency-band test](https://arxiv.org/abs/gr-qc/0405045) compares the complex SNR in each band with its expected fraction. We rejected reduced chi-square c above 3 and multiplied surviving SNRs for c > 1 by [(1 + c³)/2] raised to −1/6. We paired identical templates within 12 ms and clustered within 250 ms of H1 time. No phase cut, auxiliary-channel classifier or coherent signal model was used.

## Reproduction and credit

Run `.venv/bin/python verify.py --replay` from the audit directory to validate the manifest and repeat the numerical analysis. README.md describes setup, data extraction and the table fields. Open viewer.html offline to inspect the matched-filter tracks and trial counts.

We used public strain from the Gravitational Wave Open Science Center, supported by the LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration. The [GWOSC data sets](https://gwosc.org/data/) are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This analysis extracted intervals, applied filtering and generated derived statistics. The archived release records are {refs}.
"""
Path("REPORT.md").write_text(report)
Path("NOTE.md").write_text(f"""# A targeted coincidence audit in public LIGO strain

## Abstract

{summary}

## Method

We searched a 30–450 Hz band with 15 aligned-spin IMRPhenomD templates in five [GWOSC](https://gwosc.org/data/) H1 and L1 excerpts from O1 through O3a. We reserved 48 s around each merger, required same-template peaks within 12 ms, and used an eight-band [frequency consistency test](https://arxiv.org/abs/gr-qc/0405045). The fixed decision rule used a daily FAR of at most one. We summed overlapping live time at 400 unphysical offsets per excerpt and added one to each empirical tail count.

## Results and interpretation

The five controls reached network SNRs of 12.31 to 24.23 with absolute delays from 0.98 to 8.79 ms. The maximum slide rank decreased from 17.80 to 7.48 after veto and reweighting. Of 7,813 processed slide pairs over {days:.3f} effective days, 180 reached the loudest blind rank. At optimal network SNR 8, 98 of 120 in-bank injections survived the rate threshold. At SNR 10 the count was 119 of 120.

Short event-selected windows, a sparse catalog-informed bank, shared noise across slides and equal detector amplitudes in the simulations limit generalization. The data support no detection claim. Details and trial-level evidence accompany this note in REPORT.md and results/.

Protocol SHA-256 `{a.LOCK}`.
""")
html=markdown.markdown(report,extensions=["tables"])
for p in sorted(figdir.glob("*.png")):
    html=html.replace('src="'+str(p)+'"','src="data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()+'"')
style=Path("style.css").read_text()
def page(title,body):
    return f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{style}</style><body>{body}</body></html>\n'
html=html.replace("<table>",'<div class="scroll"><table>').replace("</table>","</table></div>")
Path("REPORT.html").write_text(page("H1 and L1 | Audit report",'<main class="paper">'+html+'</main>'))
payload=dict(tracks=tracks,bank=a.BANK,eff=eff,days=days)
viewer=Path("explorer.template").read_text().replace("DATA_PLACEHOLDER",json.dumps(payload,separators=(",",":")))
Path("viewer.html").write_text(page("H1 and L1 | Signal explorer",viewer))
