# Basınç İzi

Az sensörlü su şebekelerinde sızıntının yerini daraltmayı amaçlayan proje. GAZİ AI TECH 2026'da ilk 100 finalist arasına girdi.

## Sorun

Sızıntının yeri, ölçülen basınç ile şebekenin bilgisayar modeli karşılaştırılarak aranır. Ancak modeldeki hatalar da sızıntı gibi görünebilir ve ekipler gereğinden çok daha uzun boruyu taramak zorunda kalır.

## Yaklaşım

1. Modelin sistematik hatası, sızıntısız günlerden öğrenilip ölçümden çıkarılır.
2. Kalan sapma her olası sızıntının iziyle karşılaştırılır.
3. Sonuç tek nokta değil, sızıntıyı %90 hedef olasılıkla içeren boru listesidir.

## Ön benzetim sonuçları

BattLeDIM yarışmasının L-Town şebekesinde (782 düğüm, 43 km boru) 5 senaryoda 3.500 sızıntı testi:

| Taranacak boru (ortalama km) | 33 sensör | 15 sensör | 8 sensör |
| --- | --- | --- | --- |
| Hatalı model, düzeltmesiz | 8,9 | 11,8 | 14,9 |
| **Öğrenilen düzeltmeyle** | **4,7** | **8,1** | **11,6** |
| Kusursuz model (üst sınır) | 4,5 | 8,0 | 11,2 |

![Taranacak boru uzunluğu](gorseller/arama-alani.png)

## Çalıştırma

L-Town modeli (`L-TOWN.inp`) depoda yok; [BattLeDIM deposundan](https://github.com/KIOS-Research/BattLeDIM) ya da `epyt` paketinin içinden alınabilir.

```bash
pip install -r requirements.txt
python benzetim/ltown_hazirla.py L-TOWN.inp calisma/ltown
python benzetim/on_benzetim.py calisma/ltown/ltown_snapshot.inp calisma/ltown/ltown_topology.json sonuc.json 1 2 3 4 5
python benzetim/ozet.py sonuc.json
```

## Sınırlar

Bunlar benzetim sonuçlarıdır, gerçek şebekede denenmedi. Bu betiklerdeki düzeltme basit bir regresyondur; makine öğrenmesi eklenen sürüm bu depoda yok.
