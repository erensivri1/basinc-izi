"""Basınç İzi — ön benzetim (L-Town, gece anlık koşulu).

Amaç: Sızıntı konum hatasının üç kaynağını (model hatası, sensör azlığı, eşzamanlı sızıntı)
aynı düzende ölçmek ve sızıntısız günlerden öğrenilen model hatası düzelticisinin kazandırdığını
göstermek. Ayrıca tek sızıntıda %90 kapsamalı aday küme (split-conformal) ile "taranacak boru
uzunluğu" hesaplanır.

Varsayımlar (BattLeDIM problem tanımına dayanır):
  * Gerçek şebeke = nominal L-Town; boru pürüzlülüğü (H-W C), boru çapı ve düğüm taban talepleri
    boru/düğüm başına U(-%10, +%10) bozulur (BattLeDIM tanımında farkın genelde %10'u aşmadığı yazılı).
  * Gün-gün değişkenlik: küresel talep çarpanı U(0.85, 1.15), düğüm gürültüsü N(0, 0.10).
  * Sensör gürültüsü N(0, 0.03 m); giriş debisi ölçüm gürültüsü N(0, %0.5).
  * Sızıntı: düğüme emitter, çap U(8, 23) mm (BattLeDIM sızıntıları 8,7-22,9 mm), Cd = 0.75.
  * Model, talepleri ölçülen giriş debisine göre ölçekler (sızıntı debisi de bu ölçeğe karışır).
Kullanım: python3 -I on_benzetim.py <ltown_snapshot.inp> <ltown_topology.json> <çıktı.json> [tohum ...]
"""
import sys, json, math, time
import numpy as np
import networkx as nx
from scipy.optimize import nnls
from wntr.epanet import toolkit

EN_BASEDEMAND, EN_EMITTER, EN_DEMAND, EN_PRESSURE = 1, 3, 9, 11
EN_ROUGHNESS = 2
EN_DIAMETER = 0
EN_NODECOUNT, EN_LINKCOUNT = 0, 2
EN_JUNCTION = 0
EN_PIPE = 1

SENSORS33 = ['n1', 'n4', 'n31', 'n54', 'n105', 'n114', 'n163', 'n188', 'n215', 'n229', 'n288',
             'n296', 'n332', 'n342', 'n410', 'n415', 'n429', 'n458', 'n469', 'n495', 'n506',
             'n516', 'n519', 'n549', 'n613', 'n636', 'n644', 'n679', 'n722', 'n726', 'n740',
             'n752', 'n769']

inp, topo_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
seeds = [int(s) for s in sys.argv[4:]] or [1, 2, 3]
topo = json.load(open(topo_path))

# --- ağ grafiği ve mesafeler -------------------------------------------------------------
G = nx.Graph()
pipe_len = {}
for name, a, b, length, typ in topo['links']:
    w = length if typ == 'Pipe' else 1.0
    if G.has_edge(a, b):
        w = min(w, G[a][b]['weight'])
    G.add_edge(a, b, weight=w)
    if typ == 'Pipe':
        pipe_len[name] = (a, b, length)
JUN = topo['junctions']
TOTAL_PIPE_KM = sum(v[2] for v in pipe_len.values()) / 1000.0
node_pipes = {}
for name, (a, b, length) in pipe_len.items():
    node_pipes.setdefault(a, []).append(name)
    node_pipes.setdefault(b, []).append(name)


def search_km(nodes):
    ps = set()
    for n in nodes:
        ps.update(node_pipes.get(n, []))
    return sum(pipe_len[p][2] for p in ps) / 1000.0


_dist_cache = {}


def dist_from(src):
    if src not in _dist_cache:
        _dist_cache[src] = nx.single_source_dijkstra_path_length(G, src, weight='weight')
    return _dist_cache[src]


def kcenter(cands, k, first):
    chosen = [first]
    while len(chosen) < k:
        best, bestd = None, -1
        for c in cands:
            if c in chosen:
                continue
            d = min(dist_from(c)[x] for x in chosen)
            if d > bestd:
                best, bestd = c, d
        chosen.append(best)
    return chosen


# medoid sensörden başlayan k-merkez seçimi (15 ve 8 sensörlü alt kümeler)
med = min(SENSORS33, key=lambda s: sum(dist_from(s)[t] for t in SENSORS33))
SENS_SETS = {33: SENSORS33, 15: kcenter(SENSORS33, 15, med), 8: kcenter(SENSORS33, 8, med)}


# --- EPANET yardımcıları --------------------------------------------------------------------
class Net:
    def __init__(self, path):
        self.en = toolkit.ENepanet()
        self.en.ENopen(path, path + '.rpt', '')
        self.en.ENopenH()
        n = self.en.ENgetcount(EN_NODECOUNT)
        self.idx = {self.en.ENgetnodeid(i): i for i in range(1, n + 1)}
        self.jidx = [self.idx[j] for j in JUN]
        self.base0 = np.array([self.en.ENgetnodevalue(i, EN_BASEDEMAND) for i in self.jidx])  # CMH
        self.sidx = [self.idx[s] for s in SENSORS33]
        self.src = [self.idx[x] for x in ('R1', 'R2', 'T1')]
        nl = self.en.ENgetcount(EN_LINKCOUNT)
        self.pipes = [i for i in range(1, nl + 1) if self.en.ENgetlinktype(i) == EN_PIPE]
        self.base = self.base0.copy()

    def perturb(self, rng, frac=0.10):
        for i in self.pipes:
            c = self.en.ENgetlinkvalue(i, EN_ROUGHNESS)
            self.en.ENsetlinkvalue(i, EN_ROUGHNESS, c * rng.uniform(1 - frac, 1 + frac))
            d = self.en.ENgetlinkvalue(i, EN_DIAMETER)
            self.en.ENsetlinkvalue(i, EN_DIAMETER, d * rng.uniform(1 - frac, 1 + frac))
        self.base = self.base0 * rng.uniform(1 - frac, 1 + frac, size=len(self.base0))

    def solve(self, mult=1.0, noise=None, leaks=None):
        d = self.base * mult * (1.0 + noise if noise is not None else 1.0)
        for i, v in zip(self.jidx, d):
            self.en.ENsetnodevalue(i, EN_BASEDEMAND, float(max(v, 0.0)))
        leaks = leaks or {}
        for j, c in leaks.items():
            self.en.ENsetnodevalue(self.idx[j], EN_EMITTER, float(c))
        self.en.ENinitH(0)
        self.en.ENrunH()
        p = np.array([self.en.ENgetnodevalue(i, EN_PRESSURE) for i in self.sidx])
        inflow = -sum(self.en.ENgetnodevalue(i, EN_DEMAND) for i in self.src)
        lp = {j: self.en.ENgetnodevalue(self.idx[j], EN_PRESSURE) for j in leaks}
        for j in leaks:
            self.en.ENsetnodevalue(self.idx[j], EN_EMITTER, 0.0)
        return p, inflow, lp


def emitter_cmh(d_mm, cd=0.75):
    a = math.pi * (d_mm / 1000.0) ** 2 / 4
    return cd * a * math.sqrt(2 * 9.81) * 3600.0  # CMH / m^0.5


def signatures(net):
    """Her aday düğüm için, talep ölçeklemesinden sonra kalan sızıntı imzası (33 sensör)."""
    p0, q0, _ = net.solve(1.0)
    p1, q1, _ = net.solve(1.01)
    g = (p1 - p0) / 0.01
    tot = net.base.sum()
    cref = emitter_cmh(15.0)
    S = np.zeros((len(SENSORS33), len(JUN)))
    for k, j in enumerate(JUN):
        pj, qj, lp = net.solve(1.0, leaks={j: cref})
        ql = cref * math.sqrt(max(lp[j], 0.0))
        S[:, k] = (pj - p0) - (ql / tot) * g
    return S


def run_seed(seed):
    rng = np.random.default_rng(seed)
    nom = Net(inp)
    tru = Net(inp)
    tru.perturb(rng, 0.10)
    t0 = time.time()
    S_nom = signatures(nom)
    S_tru = signatures(tru)
    t_sig = time.time() - t0
    nJ = len(JUN)

    def observe(leaks):
        m = rng.uniform(0.85, 1.15)
        eta = rng.normal(0, 0.10, size=nJ)
        cmap = {j: emitter_cmh(d) for j, d in leaks}
        p, q, _ = tru.solve(m, eta, cmap)
        p = p + rng.normal(0, 0.03, size=p.shape)
        q = q * (1 + rng.normal(0, 0.005))
        r_nom = p - nom.solve(q / nom.base.sum())[0]
        r_tru = p - tru.solve(q / tru.base.sum())[0]
        return r_nom, r_tru, q / nom.base.sum()

    # sızıntısız eğitim günleri -> düzeltici (sensör başına sabit + doğrusal terim; girdi: ölçeklenmiş
    # giriş debisi, eğitim aralığına kırpılır: sızıntı debisi girdiyi şişirdiğinde dış değer üretmez)
    Xtr, Rtr = [], []
    for _ in range(120):
        r_nom, _, mh = observe([])
        Xtr.append(mh)
        Rtr.append(r_nom)
    Xtr, Rtr = np.array(Xtr), np.array(Rtr)
    A = np.vstack([np.ones_like(Xtr), Xtr - 1]).T
    coef, *_ = np.linalg.lstsq(A, Rtr, rcond=None)
    lo, hi = Xtr.min(), Xtr.max()

    def correct(r, mh):
        mh = min(max(mh, lo), hi)
        return r - np.array([1, mh - 1]) @ coef

    # sızıntısız test: artık hatası azalması
    rm_u, rm_c, rm_p = [], [], []
    for _ in range(80):
        r_nom, r_tru, mh = observe([])
        rm_u.append(np.sqrt(np.mean(r_nom ** 2)))
        rm_c.append(np.sqrt(np.mean(correct(r_nom, mh) ** 2)))
        rm_p.append(np.sqrt(np.mean(r_tru ** 2)))

    def draw_leak():
        return (JUN[rng.integers(nJ)], rng.uniform(8, 23))

    def scen(n, k):
        out = []
        for _ in range(n):
            leaks = []
            while len(leaks) < k:
                c = draw_leak()
                if all(c[0] != x[0] for x in leaks):
                    leaks.append(c)
            r_nom, r_tru, mh = observe(leaks)
            out.append({'leaks': [x[0] for x in leaks], 'res': {
                'P': r_tru, 'N': r_nom, 'C': correct(r_nom, mh)}})
        return out

    cal1 = scen(400, 1)
    test1 = scen(400, 1)
    test2 = scen(300, 2)

    Sdict = {'P': S_tru, 'N': S_nom, 'C': S_nom}

    def cos_all(r, S):
        Sn = S / (np.linalg.norm(S, axis=0, keepdims=True) + 1e-12)
        return (r @ Sn) / (np.linalg.norm(r) + 1e-12)

    def nn_omp(r, S, k):
        sel = []
        res = r.copy()
        for _ in range(k):
            c = cos_all(res, S)
            c[sel] = -np.inf
            sel.append(int(np.argmax(c)))
            w, _ = nnls(S[:, sel], r)  # sızıntı büyüklükleri >= 0
            res = r - S[:, sel] @ w
        return [JUN[i] for i in sel]

    def loc_err(pred, true):
        if len(true) == 1:
            return [dist_from(true[0])[pred[0]]]
        d1 = dist_from(true[0])[pred[0]] + dist_from(true[1])[pred[1]]
        d2 = dist_from(true[0])[pred[1]] + dist_from(true[1])[pred[0]]
        if d1 <= d2:
            return [dist_from(true[0])[pred[0]], dist_from(true[1])[pred[1]]]
        return [dist_from(true[0])[pred[1]], dist_from(true[1])[pred[0]]]

    results = {'seed': seed, 'signature_time_s': round(t_sig, 1),
               'residual_rmse_m': {'uncorrected': float(np.mean(rm_u)), 'corrected': float(np.mean(rm_c)),
                                   'perfect': float(np.mean(rm_p))},
               'cells': {}}
    for model in ('P', 'N', 'C'):
        for ns, sset in SENS_SETS.items():
            rows = [SENSORS33.index(s) for s in sset]
            S = Sdict[model][rows, :]
            for kleak, data in ((1, test1), (2, test2)):
                errs = []
                for sc in data:
                    r = sc['res'][model][rows]
                    pred = nn_omp(r, S, kleak)
                    errs += loc_err(pred, sc['leaks'])
                errs = np.array(errs)
                cell = {'mean_m': float(errs.mean()), 'median_m': float(np.median(errs)),
                        'hit300': float(np.mean(errs <= 300)), 'n': int(len(errs))}
                if kleak == 1:
                    # split-conformal %90 aday küme
                    scores = []
                    for sc in cal1:
                        c = cos_all(sc['res'][model][rows], S)
                        scores.append(c.max() - c[JUN.index(sc['leaks'][0])])
                    nC = len(scores)
                    qhat = np.quantile(scores, min(1.0, math.ceil((nC + 1) * 0.9) / nC), method='higher')
                    cov, kms, sizes = [], [], []
                    for sc in test1:
                        c = cos_all(sc['res'][model][rows], S)
                        members = [JUN[i] for i in np.where(c.max() - c <= qhat)[0]]
                        cov.append(sc['leaks'][0] in members)
                        kms.append(search_km(members))
                        sizes.append(len(members))
                    cell.update({'conf90_coverage': float(np.mean(cov)), 'conf90_km_mean': float(np.mean(kms)),
                                 'conf90_km_median': float(np.median(kms)), 'conf90_nodes_mean': float(np.mean(sizes))})
                results['cells'][f'{model}|{ns}|{kleak}'] = cell
    return results


all_res = {'assumptions': __doc__, 'total_pipe_km': TOTAL_PIPE_KM,
           'sensor_sets': {k: v for k, v in SENS_SETS.items()}, 'runs': []}
for s in seeds:
    t = time.time()
    r = run_seed(s)
    r['runtime_s'] = round(time.time() - t, 1)
    all_res['runs'].append(r)
    print('seed', s, 'done in', r['runtime_s'], 's', flush=True)
    json.dump(all_res, open(out_path, 'w'), indent=1, default=float)
print('ok')
