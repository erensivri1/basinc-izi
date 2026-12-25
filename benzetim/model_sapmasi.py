"""Model hatasının (gerçek - nominal) sızıntısız basınç sapmasına etkisi: saat ve çap hatasına göre.
Kullanım: python3 -I model_sapmasi.py <L-TOWN.inp> <geçici_klasör>"""
import sys, numpy as np, wntr, os
from wntr.epanet import toolkit
inp_nom = sys.argv[1]; tmp = sys.argv[2]
S33 = ['n1','n4','n31','n54','n105','n114','n163','n188','n215','n229','n288','n296','n332','n342','n410','n415','n429','n458','n469','n495','n506','n516','n519','n549','n613','n636','n644','n679','n722','n726','n740','n752','n769']
def snapshot(hour, path):
    wn = wntr.network.WaterNetworkModel(inp_nom); wn.add_pattern('CONST',[1.0])
    for n,j in wn.junctions():
        q = j.demand_timeseries_list.at((24+hour)*3600); j.demand_timeseries_list.clear(); j.add_demand(base=float(q), pattern_name='CONST')
    wn.options.time.duration=0; wn.options.time.pattern_start=0
    wntr.network.write_inpfile(wn, path, units='CMH')
def open_(p):
    en = toolkit.ENepanet(); en.ENopen(p, p+'.rpt',''); en.ENopenH(); return en
res = {}
for hour in (3, 8, 13, 20):
    p = os.path.join(tmp, f'snap_{hour}.inp'); snapshot(hour, p)
    for dfrac in (0.0, 0.10):
        rms = []
        for seed in range(5):
            rng = np.random.default_rng(seed)
            nom, tru = open_(p), open_(p)
            n = nom.ENgetcount(0); ids = {nom.ENgetnodeid(i): i for i in range(1, n+1)}
            nl = nom.ENgetcount(2)
            for i in range(1, nl+1):
                if tru.ENgetlinktype(i) == 1:
                    tru.ENsetlinkvalue(i, 2, tru.ENgetlinkvalue(i, 2)*rng.uniform(0.9, 1.1))
                    if dfrac: tru.ENsetlinkvalue(i, 0, tru.ENgetlinkvalue(i, 0)*rng.uniform(1-dfrac, 1+dfrac))
            jl = [i for i in range(1, n+1) if nom.ENgetnodetype(i) == 0]
            for i in jl:
                tru.ENsetnodevalue(i, 1, tru.ENgetnodevalue(i, 1)*rng.uniform(0.9, 1.1))
            # nominal'i gerçek toplam talebe ölçekle
            tn = sum(nom.ENgetnodevalue(i, 1) for i in jl); tt = sum(tru.ENgetnodevalue(i, 1) for i in jl)
            for i in jl: nom.ENsetnodevalue(i, 1, nom.ENgetnodevalue(i, 1)*tt/tn)
            out = []
            for en in (nom, tru):
                en.ENinitH(0); en.ENrunH(); out.append(np.array([en.ENgetnodevalue(ids[s], 11) for s in S33]))
            rms.append(np.sqrt(np.mean((out[1]-out[0])**2)))
            dem = tt
        res[(hour, dfrac)] = (np.mean(rms), np.max(rms), dem/3.6)
for k, v in res.items():
    print(f"saat {k[0]:02d}:00  çap hatası ±{int(k[1]*100)}%  -> sızıntısız model artığı RMSE {v[0]:.3f} m (en çok {v[1]:.3f}); toplam talep {v[2]:.1f} L/s")
