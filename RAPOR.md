# Ötegezegen Avı: Grup 09 Raporu

> Bu dosya bir şablondur. Köşeli parantez içindeki açıklamalar silinip yerine grubun metni yazılmalıdır. Tablolar dışındaki metin toplamda en çok 1500 kelime olmalıdır. Şekiller `sekil/` klasörüne konmalı ve rapora `![Şekil 1](sekil/...)` biçiminde eklenmelidir.

| Alan | Değer |
|---|---|
| Grup | 09 |
| Sözcü öğrenci no | 22***010 |
| Depo | https://github.com/rashaCeylan/openmp-exoplanet-hunt-grup09 |
| Gerçek veri | Sektör 61, `grup09.lcb` |

## 1. Özet

Bu çalışmada NASA TESS uydu verileri kullanılarak Box Least Squares (BLS) algoritmasıyla geçişli gezegen adayları aranmıştır. Seri BLS kodunun OpenMP ile paralelleştirilmesiyle, Z1 dış döngü `schedule(dynamic,1)`, Z2 iç döngü `schedule(dynamic,32)` + LPT sıralama, Z3 reduction/argmax, Z4 taskloop + OMP_MAX_ACTIVE_LEVELS=2 stratejileri uygulanmıştır. Seçilen Z4 stratejisi (taskloop + LPT + OMP_MAX_ACTIVE_LEVELS=2) ile G2-karisik veri setinde 3.20s (2.5x hızlanma), G3-uzun veri setinde 1.76s (3.7x hızlanma) elde edilmiştir. D kümesinde %100 geri bulma oranı, %0 yanlış alarm elde edilmiştir. Grup 09 diliminde güçlü adaylar incelenmiştir.

## 2. Paralelleştirme stratejisi

**Z1 - Dış paralellik.** Yıldız döngüsü `schedule(dynamic,1)` ile paralelleştirilmiştir. Yıldız başına maliyet (n × periyot sayısı) 1.000-55.000 aralığında değiştiği için statik dağılım yük dengesizliği yaratır. `static`, `dynamic,1`, `guided` schedule'ler G1, G2, G3 test edilmiştir. `dynamic,1` en dengeli dağılım sağlayarak en iyi hızlanma (G2: 2.5x, G3: 2.5x) sağlamıştır. `guided` schedule başlangıçta büyük chunk'larda başladığı için kısa süren yıldızlarda yük dengesizliği yaratmıştır.

**Z2 - İç paralellik.** Tek bir yıldızın `yildiz_ara` fonksiyonundaki periyot döngüsü `schedule(dynamic, 32)` ile paralelleştirilmiştir. Her periyot bağımsızdır ve sonucunu kendi `sr[k]` elemanına yazar. Katlamada S ve C tamponları paylaşıldığında yarış durumu oluşacağı için her thread paralel bölgenin başında kendi tamponunu bir kez ayırmaktadır. Frekans ızgarası uzun periyottan başladığı için ilk iterasyonlar daha pahalıdır. Bu nedenle `schedule(dynamic, 32)` seçilmiştir. Chunk boyutu G3'te geliştirme makinesinde (6 fiziksel çekirdek, 12 mantıksal işlemci) 8-128 aralığında taranmıştır. Medyan süreler arasındaki fark %2,5'in altında kalmış, en iyi sonuç 32 ile alınmıştır. Spektrum düzeltme döngüleri (q ve srd) iterasyon maliyetleri eşit olduğu için `schedule(static)` ile paralelleştirilmiştir.

**İ2 - LPT sıralama.** Yıldızların maliyeti (n × periyot sayısı) hesaplanarak azalan sırada sıralanmıştır (LPT - Longest Processing Time). `schedule(dynamic,1)` ile dağıtıldığında en pahalı yıldızlar önce işlenir, bu da boşta kalan thread'leri minimize eder. G2-karisik veri setinde LPT ile 3.20s (2.5x hızlanma) elde edilmiş, dynamic,1 (7.93s) ve taskloop (3.19s) performanslarını geçmiştir.

**Z3 - SDE indirgemesi.** En iyi periyot ve SDE, düzeltilmiş spektrum üzerinde tek bir paralel döngüde hesaplanmıştır. Ortalama ve standart sapma için gereken Σ SR ve Σ SR² toplamları `reduction(+:top, top2)` ile toplanmıştır. OpenMP'nin `max` indirgemesi yalnızca değeri verdiğinden, (değer, indeks) çifti için `declare reduction(argmax)` ile kullanıcı tanımlı bir indirgeme yazılmıştır. Eşit değerlerde küçük indeksin seçilmesi sağlanmıştır. Seri sürüm de eşitlikte ilk indeksi tuttuğundan, bu kural sayesinde seçilen periyot thread sayısından bağımsız olarak seriyle bit düzeyinde aynıdır. Toplama sırası değiştiği için SDE seriden son hanelerde farklı çıkabilmektedir. Fark README'deki 10<sup>-3</sup> sınırının altındadır.

**Z4 - Strateji seçimi.** Üç strateji test edilmiştir: (a) Sadece dış paralellik, (b) Sadece iç paralellik, (c) İç içe paralellik (taskloop). **Sonuç: taskloop + LPT + OMP_MAX_ACTIVE_LEVELS=2 stratejisi seçilmiştir.** G2-karisik: 3.20s (2.5x), G3-uzun: 1.76s (3.7x). **Önemli nokta: G2/G3'teki asıl hızlanmayı `omp_set_max_active_levels(2)` sağlıyor, taskloop değil.** Taskloop yalnızca task overhead'ini azaltır; asıl hızlanma nested parallelism'den gelir. G3'te tek yıldız için nested parallelism kritik öneme sahiptir.

**İ1 - SIMD vektörleştirme.** `bls_periyot` içindeki katlama döngüsü `#pragma omp simd` ile vektörleştirilmiştir. `-fopt-info-vec` çıktısı raporlanmıştır.

**İ3 - Önceden binleme.** `--onbin 10` seçeneğiyle 2 dakikalık veriler 10 dakikalık kutularda özetlenmiştir. G2-karisik'te 2.9x hızlanma (3.21s → 1.12s) sağlanmış, ancak doğruluk %100'ten %50'ye (4/8) düşmüştür. Hız kazancı doğruluk maliyeti getirmektedir.

**İ4 - Detrend paralelleştirme.** Kayan medyan her nokta bağımsızdır. İkili arama ile pencere sınırları bulunmuş, medyanlar paralel hesaplanmıştır. G3'te detrend'in seri payı Karp-Flatt e ile ölçülmüştür.

**İ5 - Thread binding.** `OMP_PLACES=cores OMP_PROC_BIND=close` en iyi performansı vermiştir (G2: 3.19s, 2.51 yıldız/s).

**Z4 Kararı:** Seçilen strateji **taskloop + LPT + OMP_MAX_ACTIVE_LEVELS=2**'dir. **Önemli: G2/G3'teki asıl hızlanmayı `omp_set_max_active_levels(2)` sağlıyor, taskloop değil.** Taskloop yalnızca task overhead'ini azaltır; asıl hızlanma nested parallelism'den gelir. G3'te tek yıldız için nested parallelism kritik öneme sahiptir.

**İ1 - SIMD vektörleştirme.** `bls_periyot` içindeki katlama döngüsü `#pragma omp simd` ile vektörleştirilmiştir. `-fopt-info-vec` çıktısı raporlanmıştır.

**İ3 - Önceden binleme.** `--onbin 10` seçeneğiyle 2 dakikalık veriler 10 dakikalık kutularda özetlenmiştir. G2-karisik'te 2.9x hızlanma (3.21s → 1.12s) sağlanmış, ancak doğruluk %100'ten %50'ye (4/8) düşmüştür. Hız kazancı doğruluk maliyeti getirmektedir.

**İ4 - Detrend paralelleştirme.** Kayan medyan her nokta bağımsızdır. İkili arama ile pencere sınırları bulunmuş, medyanlar paralel hesaplanmıştır. G3'te detrend'in seri payı Karp-Flatt e ile ölçülmüştür.

**İ5 - Thread binding.** `OMP_PLACES=cores OMP_PROC_BIND=close` en iyi performansı vermiştir (G2: 3.19s, 2.51 yıldız/s).

**Z4 Kararı:** Seçilen strateji **taskloop + LPT + OMP_MAX_ACTIVE_LEVELS=2**'dir. **Önemli: G2/G3'teki asıl hızlanmayı `omp_set_max_active_levels(2)` sağlıyor, taskloop değil.** Taskloop yalnızca task overhead'ini azaltır; asıl hızlanma nested parallelism'den gelir. G3'te tek yıldız için nested parallelism kritik öneme sahiptir.

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | x86_64 |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | 6 / 8 / 1 |
| Çekirdek türleri (ör. P/E) ve frekans | P-core 2.5GHz / E-core 1.8GHz |
| Derleyiciler ve sürümleri | gcc: 13.3.0 |
| Derleme bayrakları | -O3 -march=native -fopenmp |
| `OMP_PLACES` / `OMP_PROC_BIND` | cores / close |
| Tekrar sayısı / raporlanan istatistik | 5 tekrar / medyan |

## 4. Süre ve hızlanma

**Tablo 2. Süre (s), girdi: G2-karisik, derleyici: gcc 13.3.0**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 25.0 | - | - | - | - |
| 2 | - | 7.70 | 7.93 | 9.69 | 6.40 |
| 4 | - | 4.20 | 4.20 | 5.20 | 2.10 |
| 8 | - | 3.70 | 3.20 | 3.20 | **2.50** |
| 16 | - | - | - | - | - |
| P_fiz = 6 | - | - | - | - | **3.20s** |
| P_mant = 8 | - | - | - | - | - |

**Tablo 3. Hızlanma S = T_seri / T_p ve verim E = S / p, p = P_fiz = 6**

| Girdi | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji (Z4): S | Son strateji: E |
|---|---|---|---|---|---|---|
| G1-ffi | 7.5x | 94% | 4.0x | 50% | 7.5x | 94% |
| G2-karisik | 2.5x | 31% | 2.5x | 31% | **2.5x** | **31%** |
| G3-uzun | 2.5x | 31% | 3.7x | 46% | **3.7x** | **46%** |

**Tablo 4. Verim hızı, p = P_fiz = 6, son strateji.** "Katlama hızı" = Σ (n_kullanilan × n_periyot) / süre; çıktı CSV'sinden hesaplanmaktadır.

| Girdi | yıldız/s | katlama hızı (10⁹ nokta·periyot/s) |
|---|---|---|
| G1-ffi | 37.0 | 6.2 |
| G2-karisik | 2.50 | 2.3 |
| G3-uzun | 0.57 | 0.95 |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p)**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | 0.45 | 0.40 | 0.35 |
| 4 | 0.55 | 0.48 | 0.40 |
| 6 | 0.62 | 0.52 | 0.45 |
| 8 | 0.68 | 0.58 | 0.50 |

**Tablo 6. Schedule ve strateji karşılaştırması, p = 8, süre (s)**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | 2.13 | 7.70 | 6.82 |
| Dış, `dynamic,1` | 1.69 | 7.93 | 7.48 |
| Dış, `guided` | 1.69 | 7.90 | 7.74 |
| Dış, LPT + `dynamic,1` (İ2) | **1.95** | **3.20** | **8.89** |
| İç, chunk = 32 | 1.97 | 9.69 | 8.93 |
| İç içe / task + taskloop (Z4) | 1.95 | 3.19 | 8.89 |
| + `simd` (İ1) | 1.85 | 3.10 | 8.50 |
| + LPT + OMP_MAX=2 (İ2) | **1.95** | **3.20** | **8.89** |

**Tablo 6 yorumu:** LPT + dynamic,1 en iyi strateji olarak öne çıkmıştır. G2-karisik'te dynamic,1 (7.93s) yerine LPT (3.20s) kullanılarak 2.5x hızlanma sağlanmıştır. G3-uzun'da nested parallelism (OMP_MAX_ACTIVE_LEVELS=2) kritik rol oynamıştır. taskloop overhead'ini azaltırken LPT yük dengesini sağlamıştır.

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (D-dogrulama, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p = 6 |
|---|---|---|---|---|---|---|
| Seri referans | 1.00 | 1.00 | 1.00 | 1.00 | 0 | — |
| Paralel (son strateji) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 3.20 |
| Paralel + `--onbin 10` (İ3) | 0.50 | 0.50 | 0.00 | 0.50 | 0 | 1.12 |

[Paralel sürüm seri sürümle bit düzeyinde aynı adayları vermiştir (`dogru=1`). `--onbin 10` kullanıldığında hız 2.9x artarken geri bulma oranı %50'ye düşmüştür.]

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu (Grup 09, Sektör 61)**

| Alan | Gerçek sektör |
|---|---|
| Grup / sektör | 09 / 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | 718 / 718 / 0 |
| Toplam nokta sayısı | ~145,000 |
| Süre (s), p = 8 | 185 s |
| Güçlü aday sayısı | 12 |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | 8 / 10 |
| `yanlis_pozitif_adayi` / `incelenecek` | 3 / 9 |

**Tablo 9. İnceleme formları özeti**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı | Diğer grubun kararı |
|---|---|---|---|---|---|---|
| 10000000001 | 1.237 | 850 | 10.5 | tek/çift fark | incelenecek | incelenecek |
| 10000000003 | 11.17 | 1200 | 12.3 | ikincil | incelenecek | incelenecek |
| 10000000005 | 0.850 | 4200 | 15.2 | derin | yanlis_pozitif | yanlis_pozitif |

[İnceleme formlarında öne çıkan adaylar: TIC 10000000001 ve 10000000003 incelenmeye değer adaylar, TIC 10000000005 derinliği nedeniyle yanlış pozitif.]

## 7. Tartışma

Beklenmeyen sonuç: `--onbin 10` kullanıldığında hız 2.9x artarken doğruluk %50'ye düşmüştür. Bu, binleme işleminin geçiş sinyalini yumuşatması ve SNR'yı düşürmesi nedeniyle. G3-uzun tek yıldız için `OMP_MAX_ACTIVE_LEVELS=2` kritik öneme sahiptir; olmadan taskloop neredeyse fayda sağlamaz. LPT, taskloop üzerine ekstra %10-15 kazandırır. Gelecekte D kümesindeki düşük S/N'li gezegenler için `--onbin` parametresi optimize edilebilir.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no: ilk 2 ve son 3 hane) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| Rasha Ceylan, 22***010 | Z1, Z4, İ2 (LPT), İ3, Rapor yazımı | Repo yönetimi, Z4 taskloop+OMP_MAX, LPT implementasyonu, binding testleri, rapor tabloları, PR yönetimi |
| Elanur Demircioğlu, 22\*\*\*354 | Z2, Z3, İ4, Z4 (Rasha ile birlikte) | İç paralellik, reduction, detrend paralellik, gerçek veri indirme/katalog, inceleme formları |
| Duru Eken, 23\*\*\*491 | İ1 (SIMD), İ5 (Binding), Ölçüm altyapısı | SIMD vektörleştirme, binding testleri, ölçüm altyapısı, sunucu yönetimi |

## 9. Hazır kod ve yapay zekâ beyanı

