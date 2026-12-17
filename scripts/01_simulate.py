"""Generate synthetic paired feature counts; no clinical data are used."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data'; OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(2026)
n, k = 100, 60
features = [f'ASV_{i+1:03}' for i in range(k)]
# Balanced effects on latent log abundance; names are fictional feature IDs.
effect = np.zeros(k); effect[:4] = [1.2, 1.0, .8, .6]; effect[4:8] = [-1.2,-1.0,-.8,-.6]
base = rng.normal(0, .8, k); base[-10:] -= 9
med_effect = np.zeros(k); med_effect[8:13] = .65
abx_effect = np.zeros(k); abx_effect[13:18] = -.8
batch_effect = np.zeros(k); batch_effect[18:23] = .5
time_effect = np.zeros(k); time_effect[23:28] = .25
rows, counts = [], []
for i in range(n):
    patient = f'P{i+1:03}'
    stable = rng.normal(0, .8, k)
    interval = int(rng.integers(30,181))
    for status in (0,1):
        med = int(rng.random() < (.35+.35*status)); abx = int(rng.random() < (.25-.1*status)); batch = int(rng.random() < (.4+.2*status))
        day = status*interval
        eta = base+stable+status*effect+med*med_effect+abx*abx_effect+batch*batch_effect+day/100*time_effect+rng.normal(0,.35,k)
        prob = np.exp(eta-eta.max()); prob /= prob.sum()
        depth = int(rng.integers(9000,30001)); sid = patient+('_R' if status else '_F')
        counts.append(rng.multinomial(depth,prob)); rows.append([sid,patient,'remission' if status else 'flare',med,abx,batch,day,depth])
meta = pd.DataFrame(rows,columns=['sample_id','patient_id','status','medication','antibiotics','batch','day','depth']).set_index('sample_id')
pd.DataFrame(counts,index=meta.index,columns=features).to_csv(OUT/'counts.tsv',sep='\t')
meta.to_csv(OUT/'metadata.tsv',sep='\t')
pd.DataFrame({'feature':features,'planted_log_effect':effect}).to_csv(OUT/'truth.tsv',sep='\t',index=False)
print(f'Simulated {len(meta)} samples, {n} patients, {k} features')
