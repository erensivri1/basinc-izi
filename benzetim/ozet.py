"""Ön benzetim sonuçlarını özetler ve hata bütçesini (2x2x2 faktöriyel) hesaplar.
Kullanım: python3 -I ozet.py <sonuç.json>"""
import sys, json, numpy as np, itertools
R = json.load(open(sys.argv[1]))
runs = R['runs']
print('tohum sayısı', len(runs), '| toplam boru km', round(R['total_pipe_km'], 2))
print('sızıntısız artık RMSE (m):', {k: round(np.mean([r['residual_rmse_m'][k] for r in runs]), 3) for k in runs[0]['residual_rmse_m']})
def agg(cell, f):
    xs = [r['cells'][cell][f] for r in runs if f in r['cells'][cell]]
    return np.mean(xs), np.min(xs), np.max(xs)
print('\nhücre    | ort.hata m | medyan m | 300m isabet | %90 kapsama | %90 arama km (aralık) | düğüm')
for k in runs[0]['cells']:
    s = f"{k:8s} | {agg(k,'mean_m')[0]:9.0f} | {agg(k,'median_m')[0]:7.0f} | {agg(k,'hit300')[0]:10.2f}"
    if 'conf90_km_mean' in runs[0]['cells'][k]:
        a = agg(k, 'conf90_km_mean')
        s += f" | {agg(k,'conf90_coverage')[0]:10.2f} | {a[0]:5.2f} ({a[1]:.2f}-{a[2]:.2f}) | {agg(k,'conf90_nodes_mean')[0]:.0f}"
    print(s)
# hata bütçesi: en iyi durum (P,33,1) -> en kötü (N,8,2)
def Y(m, s, k): return agg(f'{m}|{s}|{k}', 'mean_m')[0]
base, worst = Y('P',33,1), Y('N',8,2)
main = {'model': Y('N',33,1)-base, 'sensor': Y('P',8,1)-base, 'eszamanli': Y('P',33,2)-base}
inter = worst - base - sum(main.values())
# Shapley
f = {'model': ('P','N'), 'sensor': (33, 8), 'eszamanli': (1, 2)}
names = list(f)
def val(S):
    m = f['model'][1] if 'model' in S else f['model'][0]
    s = f['sensor'][1] if 'sensor' in S else f['sensor'][0]
    k = f['eszamanli'][1] if 'eszamanli' in S else f['eszamanli'][0]
    return Y(m, s, k)
shap = {n: 0.0 for n in names}
perms = list(itertools.permutations(names))
for p in perms:
    S = set()
    for n in p:
        shap[n] += (val(S | {n}) - val(S)) / len(perms); S |= {n}
tot = worst - base
print(f"\nHATA BÜTÇESİ (ortalama konum hatası, m): en iyi {base:.0f} -> en kötü {worst:.0f}; artış {tot:.0f} m")
for n in names:
    print(f"  {n:10s} tek başına +{main[n]:.0f} m | Shapley payı {shap[n]:.0f} m (%{100*shap[n]/tot:.0f})")
print(f"  etkileşim (kalan) {inter:+.0f} m (%{100*inter/tot:.0f})")
# düzeltici geri kazanımı (33 sensör, tek sızıntı)
for s in (33, 15, 8):
    yP, yN, yC = Y('P',s,1), Y('N',s,1), Y('C',s,1)
    gain = (yN - yC) / (yN - yP) if yN != yP else float('nan')
    kP, kN, kC = agg(f'P|{s}|1','conf90_km_mean')[0], agg(f'N|{s}|1','conf90_km_mean')[0], agg(f'C|{s}|1','conf90_km_mean')[0]
    print(f"{s} sensör tek sızıntı: mükemmel {yP:.0f} m / nominal {yN:.0f} m / düzeltilmiş {yC:.0f} m; model kaynaklı kaybın geri kazanılan payı %{100*gain:.0f}; %90 arama km: {kP:.1f} / {kN:.1f} / {kC:.1f}")
