# Mutasyon arttıkça minimizer benzerliği ne kadar yanılıyor?

İki DNA dizisinin benzerliği çoğu zaman k-mer kümelerinin Jaccard değeriyle ölçülür. Büyük genomlarda bütün k-mer'leri saklamak pahalı olduğu için araçlar yalnızca bir alt kümeyi, örneğin minimizer'ları saklar. Bu proje, tahmin alt kümeden yapıldığında sonucun ne kadar ve hangi yönde saptığını ölçer; closed syncmer, minmer ve strobemer'in bu sapmayı azaltıp azaltmadığını aynı yoğunlukta karşılaştırır.

Çıkış noktası, Ndiaye ve ark. (2024) derlemesinin 29. sayfasındaki şu bilgidir: minimizer Jaccard kestiricisi yanlıdır (Belbasi ve ark. 2022) ve minmer bu sorun için önerilmiştir (Kille ve ark. 2023).

## Sonuçlar

![Tahmin hatası](results/fig1_error.png)

E. coli K-12, k=21, w=10, yalnızca baz değişimi, 5 tohum. Hata = tahmin − gerçek.

| Mutasyon | Gerçek Jaccard | Minimizer | Closed syncmer | Minmer kümesi (s=10) |
|---|---|---|---|---|
| %1 | 0,680 | −0,020 | 0,000 | −0,040 |
| %5 | 0,205 | −0,019 | 0,000 | −0,021 |
| %10 | 0,058 | −0,009 | 0,000 | −0,007 |
| %20 | 0,005 | −0,001 | 0,000 | −0,001 |

- **Minimizer benzerliği hep düşük gösteriyor.** Göreli hata %0,5 mutasyonda yaklaşık −%1,6, %20 mutasyonda yaklaşık −%22. Yön, denenen beş (k, w) çiftinin hepsinde aynı; w büyüdükçe sapma artıyor ([Şekil 2](results/fig2_params.png)).
- **Neden bağlam.** Mutasyonun hiç dokunmadığı bir k-mer bile, penceresindeki komşular değiştiği için seçimini kaybedebiliyor. %10 mutasyonda sağlam kalan minimizer'ların yalnızca %86'sı ikinci dizide yine seçiliyor; syncmer'de bu oran tam %100 ([Şekil 3](results/fig3_retention.png)).
- **Closed syncmer sapmayı pratikte sıfırlıyor.** Bu deneyde en büyük tekil hata 0,001'in altında.
- **Minmer, kümesi doğrudan karşılaştırılırsa sapmayı gidermiyor.** Yüksek benzerlikte minimizer'dan da kötü. Yansızlık, pencere başına MinHash kestiricisi kullanılınca geliyor: 1000 k-mer'lik pencerelerde %1 mutasyonda ortalama hata minmer kümesiyle −0,017, MinHash ile 0,000 ([Şekil 4](results/fig4_minmer.png)). Kille ve ark.'nın iddiası da bu yerel kestirici içindir.
- **Indel sonucu değiştirmiyor.** Olayların yarısı indel olduğunda ortalama sapmalar neredeyse aynı kalıyor.
- **Gerçek genomlarda tablo aynı** ([Şekil 5](results/fig5_real.png)). İnsan–şempanze chr21'de (k=21, w=10) gerçek Jaccard 0,542; minimizer 0,521, syncmer 0,542, minmer kümesi 0,506 diyor.
- **Sapma sıralamayı pek bozmuyor.** 8 bakteri genomunda bütün şemaların Spearman değeri 0,998 veya üstünde. Primat mitokondrilerinde insana yakınlık sırası (şempanze, goril, orangutan, gibon) tohumların en az %98'inde doğru.

Bütün sayılar: [results/tables.md](results/tables.md).

## Beklendiği gibi gitmeyenler

- Minmer kümesinin sapmayı azaltmasını bekliyorduk. Sabit yoğunlukta s büyüdükçe pencere de büyüyor ve uzaktaki mutasyonlar da seçimi etkiliyor; düşük mutasyonda bu etki baskın çıktı.
- Mitokondride 10 çiftin tam sırası çoğu tohumda bozuluyor. Bazı çiftlerin gerçek Jaccard'ları arasındaki fark (ör. 0,1323 ile 0,1330), genom küçük olduğu için tohumdan gelen gürültüden (std yaklaşık 0,003) küçük. Bu, yansız syncmer'de de oluyor.
- chr21'de k=31, w=20 ile syncmer'de küçük ama sıfır olmayan bir hata kaldı (−0,001 ile −0,003 arası). Bu ayarda s-mer yalnızca 11 baz olduğundan tekrar bölgelerindeki eşitliklerden kaynaklanabilir; bunu ayrıca sınamadık.
- UCSC, panTro6 chr21'i ayrı dosya olarak sunmuyor. `data/download.py`, 795 MB'lık 2bit dosyasından yalnızca bu kromozomu okuyor.

## Yöntem

**Doğru cevap**, iki dizinin tüm kanonik k-mer kümelerinin Jaccard değeridir. Her şemanın tahmini, seçtiği k-mer kümelerinin Jaccard'ıdır.

**Eşit yoğunluk.** Minimizer'ın beklenen yoğunluğu 2/(w+1). Closed syncmer'inki 2/(k−s+1) olduğundan s = k−w alındı. Minmer'in penceresi, s=10 için rastgele dizide aranarak aynı yoğunluğa getirildi. Ölçülen yoğunluklar E. coli'de hedefin %1'i içinde.

| k | w | syncmer s | hedef yoğunluk |
|---|---|---|---|
| 15 | 5 | 10 | 0,333 |
| 21 | 5 | 16 | 0,333 |
| 21 | 10 | 11 | 0,182 |
| 31 | 10 | 21 | 0,182 |
| 31 | 20 | 11 | 0,095 |

**Strobemer'de doğru cevap farklıdır.** Strobemer iki ayrı parçadan oluşur, dolayısıyla tüm strobemer'lerin Jaccard'ı k-mer Jaccard'ından ayrı bir niceliktir (%1 mutasyonda 0,636'ya karşı 0,680). Hatası bu yüzden kendi tam kümesine göre ölçüldü. Yoğunluğu hash eşiğiyle düşürüldüğü için sapmasının sıfır çıkması bu örneklemeden gelir; strobemer'in üstünlüğünü göstermez.

**Mutasyon.** Her baz verilen olasılıkla değişir. Indel deneyinde olayların yarısı, ortalama boyu 2 olan ekleme ya da silmedir; bu oran bilerek yüksek tutuldu.

**Rastgelelik.** Tohum hem mutasyonları hem hash sıralamasını belirler. Tohumlar sabittir: E. coli 5, mitokondri 100, bakteri ve chr21 3.

### Veri

| Katman | Kayıtlar |
|---|---|
| Ana deney | E. coli K-12 MG1655, NC_000913.3 |
| Primat mitokondrisi | insan NC_012920.1, şempanze NC_001643.1, goril NC_001645.1, orangutan NC_002083.1, gibon NC_002082.1 |
| Enterobacteriaceae | E. coli K-12, O157:H7 NC_002695.2, CFT073 NC_004431.1; Shigella flexneri NC_004337.2; E. fergusonii NC_011740.1; Salmonella LT2 NC_003197.2; Citrobacter koseri NC_009792.1; Klebsiella pneumoniae NC_016845.1 |
| İnsan ölçeği | chr21: insan hg38, şempanze panTro6 (UCSC) |

### Sınırlar

- Mutasyonlar genom boyunca bağımsız ve eşit dağılıyor; gerçek mutasyonlar kümelenir.
- Halka genomlar doğrusal dizi gibi işlendi.
- Süreler ([tables.md](results/tables.md)) bu numpy uygulamasına aittir; optimize C/C++ araçları için sıralama farklı olabilir.

## Çalıştırma

```powershell
conda env create -f environment.yml
conda activate minimizer-jaccard
python data/download.py
python -m unittest discover -s tests -t .
python -m experiments.run_all
```

Conda yoksa: `pip install numpy pandas matplotlib certifi` (Python 3.12). Bütün deneyler 12 iş parçacıklı, 16 GB bellekli bir Windows 10 makinesinde yaklaşık 25 dakika sürdü. İlk sonuç için:

```powershell
python -m experiments.exp1_ecoli --quick
```

Deneyler ayrı ayrı da çalışır: `exp1_ecoli`, `exp2_minmer`, `exp3_genomes [mito bacteria chr21]`, `exp4_timing`, `report`.

## Depo yapısı

```
data/download.py   genomları indirir ve doğrular (dosyalar depoya girmez)
src/               kmers, minimizer, syncmer, minmer, strobemer, jaccard, mutate, schemes
experiments/       deneyler ve grafik/tablo üretimi (report.py)
results/           CSV sonuçları, grafikler, tables.md
tests/             sunumdaki simülatör örnekleri ve kaba kuvvet karşılaştırmaları
```

Testler, dersteki sunumun simülatöründen alınan örnekleri de doğrular: tuzak dizisinde alfabetik sıralama 7/18, hash 3/18 k-mer saklar; Senaryo C'deki mutasyonla minimizer 3/13'ten 2/13'e, syncmer 9/13'ten 10/13'e geçer.

## Kaynaklar

- Ndiaye M ve ark. When less is more: sketching with minimizers in genomics. *Genome Biology* 2024;25:270. doi:10.1186/s13059-024-03414-4
- Belbasi M ve ark. The minimizer Jaccard estimator is biased and inconsistent. *Bioinformatics* 2022;38(Suppl 1):i169–i176. doi:10.1093/bioinformatics/btac244
- Kille B ve ark. Minmers are a generalization of minimizers that enable unbiased local Jaccard estimation. *Bioinformatics* 2023;39(9):btad512. doi:10.1093/bioinformatics/btad512
- Closed syncmer ve strobemer: Ndiaye ve ark. 2024, s. 28 (kaynak 23 ve 158)
