"""L-Town nominal modelinden gece anlık (snapshot) modeli üretir.
Kullanım: python3 -I ltown_hazirla.py <L-TOWN.inp> <çıktı_klasörü>
Talepler Salı 03:00 (desen başlangıcı Pazartesi 00:00) değerine sabitlenir, süre 0 yapılır.
"""
import sys, os, json
import wntr

inp, outdir = sys.argv[1], sys.argv[2]
T_SNAP = 27 * 3600  # Salı 03:00
wn = wntr.network.WaterNetworkModel(inp)
wn.add_pattern('CONST', [1.0])
tot = 0.0
for name, j in wn.junctions():
    q = j.demand_timeseries_list.at(T_SNAP)  # m3/s, tüm kategoriler
    j.demand_timeseries_list.clear()
    j.add_demand(base=float(q), pattern_name='CONST')
    tot += q
wn.options.time.duration = 0
wn.options.time.pattern_start = 0
wn.options.time.report_start = 0
os.makedirs(outdir, exist_ok=True)
out = os.path.join(outdir, 'ltown_snapshot.inp')
wntr.network.write_inpfile(wn, out, units='CMH')
# boru uzunlukları ve topoloji
links = []
for name, l in wn.links():
    length = getattr(l, 'length', 0.0) if l.link_type == 'Pipe' else 0.0
    links.append([name, l.start_node_name, l.end_node_name, float(length), l.link_type])
json.dump({'links': links, 'total_demand_m3s': tot,
           'junctions': wn.junction_name_list,
           'pipe_total_km': sum(x[3] for x in links) / 1000},
          open(os.path.join(outdir, 'ltown_topology.json'), 'w'))
print('snapshot written', out, 'total demand L/s =', round(tot * 1000, 2),
      'pipes km =', round(sum(x[3] for x in links) / 1000, 2), 'junctions', len(wn.junction_name_list))
