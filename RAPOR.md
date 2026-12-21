# Ötegezegen Avı: Grup NN Raporu

> Bu dosya bir şablondur. Köşeli parantez içindeki açıklamalar silinip yerine grubun metni yazılmalıdır. Tablolar dışındaki metin toplamda en çok 1500 kelime olmalıdır. Şekiller `sekil/` klasörüne konmalı ve rapora `![Şekil 1](sekil/...)` biçiminde eklenmelidir.

| Alan | Değer |
|---|---|
| Grup | NN |
| Sözcü öğrenci no | 23\*\*\*490 biçiminde |
| Depo | https://github.com/kullanici/openmp-exoplanet-hunt-grupNN |
| Gerçek veri | Sektör 61, `grupNN.lcb` |

## 1. Özet

[3–5 cümle: seçilen son strateji, G2'de p = P_fiz için elde edilen hızlanma, D kümesindeki geri bulma oranı ve dilimde bulunan güçlü aday sayısı.]

## 2. Paralelleştirme stratejisi

[Z1–Z4 adımlarının nasıl gerçeklendiği anlatılmalıdır. Z4 kararı ölçümle gerekçelendirilmelidir: hangi strateji neden seçilmiştir, diğerleri hangi girdide neden geride kalmıştır. Yapılan ileri adımlar (İ1–İ5) belirtilmelidir.]

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | Sunucu kullanılmadı: ölçümler hocanın talimatıyla grubun dizüstü bilgisayarında alındı. Intel Core i5-11400H (Tiger Lake-H, 1 soket); Windows üzerinde WSL2, Ubuntu 24.04.4 LTS, Linux 5.15.167.4-microsoft-standard-WSL2 (Hyper-V hipervizörü altında) |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | 6 / 12 / 1 (P_fiz = 6, P_mant = 12; ölçülen p = 1, 2, 4, 6, 12) |
| Çekirdek türleri (ör. P/E) ve frekans | Tek tür çekirdek (P/E ayrımı yok), çekirdek başına 2 donanım thread'i; temel frekans 2,70 GHz, tek çekirdekte en çok 4,50 GHz (Intel belirtimi); çalışma frekansı WSL2 içinden okunamıyor |
| Derleyiciler ve sürümleri | GCC 13.3.0 (Ubuntu 13.3.0-6ubuntu2~24.04.2), çalışma zamanı libgomp1 14.2.0-4ubuntu2~24.04.2 paketi; Clang 18.1.3 (Ubuntu 1:18.1.3-1ubuntu1), çalışma zamanı libomp 18.1.3 |
| Derleme bayrakları | `-O3 -march=native -fopenmp` (`-march=native` = `tigerlake`, AVX-512 dahil); son strateji ayrıca `-DBLS_SIMD -DBLS_TARAMA_c` (İ1) |
| `OMP_PLACES` / `OMP_PROC_BIND` | `cores` / `close`; İ5'te ayrıca `threads` ve `spread` |
| Tekrar sayısı / raporlanan istatistik | 1 ısınma + 5 tekrar / medyan (`ortak/bench.h`, değiştirilmeden) |

## 4. Süre ve hızlanma

**Tablo 2. Süre (s), girdi: ______ , derleyici: ______** (G1, G2, G3 için ayrı tablo)

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | | | | | |
| 2 | | | | | |
| 4 | | | | | |
| 8 | | | | | |
| 16 | | | | | |
| P_fiz = | | | | | |
| P_mant = | | | | | |

**Tablo 3. Hızlanma S = T_seri / T_p ve verim E = S / p, p = P_fiz**

| Girdi | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji: S | Son strateji: E |
|---|---|---|---|---|---|---|
| G1-ffi | | | | | | |
| G2-karisik | | | | | | |
| G3-uzun | | | | | | |

**Tablo 4. Verim hızı, p = P_fiz, son strateji.** "Katlama hızı" = Σ (n_kullanilan × n_periyot) / süre; çıktı CSV'sinden hesaplanmaktadır.

| Girdi | yıldız/s | katlama hızı (10⁹ nokta·periyot/s) |
|---|---|---|
| G1-ffi | | |
| G2-karisik | | |
| G3-uzun | | |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p)**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | | | |
| 4 | | | |
| 8 | | | |
| P_fiz | | | |

**Tablo 6. Schedule ve strateji karşılaştırması, p = P_fiz, süre (s)**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | | | |
| Dış, `dynamic,1` | | | |
| Dış, `guided` | | | |
| Dış, LPT + `dynamic,1` (İ2) | | | |
| İç, chunk = ____ | | | |
| İç içe / task + taskloop (Z4) | | | |
| + `simd` (İ1) | | | |

[Tabloların yorumu: hızlanmanın nerede doygunluğa ulaştığı, Karp–Flatt e değerinin p ile nasıl değiştiği ve bunun nedeni.]

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (D-dogrulama, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p = P_fiz |
|---|---|---|---|---|---|---|
| Seri referans | | | | | | — |
| Paralel (son strateji) | | | | | | |
| Paralel + `--onbin 10` (İ3) | | | | | | |

[Paralel sürümün seri sürümle aynı adayları verip vermediği; `--onbin` kullanıldıysa geri bulmadaki değişim.]

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | | 06 / 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | | — |
| Toplam nokta sayısı | | 11.194.313 |
| Süre (s), p = P_fiz | | 107,939 |
| Güçlü aday sayısı | | 95 |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | | 26 / 29 |
| `yanlis_pozitif_adayi` / `incelenecek` | | 58 / 16 |

Dilimdeki 718 yıldızın 95'i güçlü aday ölçütünü (SDE ≥ 7, S/N ≥ 7, en az 2 geçiş) sağladı. Bunların 21'i bilinen bir TOI'nin periyoduyla ya da harmoniğiyle eşleşti. 58'i en az bir yanlış pozitif bayrağı taşıdığı için ayrıldı; en sık görülenler `ikincil` (39) ve `derin` (25), bir aday birden çok bayrak taşıyabilir. Kalan 16 aday inceleme formuna gitti. Periyodu 0,5–13 g olan 29 TOI'nin 26'sı bulundu. Kaçan üçünde (TOI 6702.01, 788.01, 4403.01) en güçlü tepe başka bir periyotta çıktı ve güçlü aday eşiğinin altında kaldı (SDE 4,3–7,4; S/N ≤ 6,4). `ortak_periyot` bayrağı yalnız kendi dilimimizden hesaplandı; sınıf kataloğunda sayılar değişebilir.

**Tablo 9. İnceleme formları özeti**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı |
|---|---|---|---|---|---|
| | | | | | |
| | | | | | |

[Dilimde öne çıkan adaylar ve inceleme formlarındaki kararların gerekçesi.]

## 7. Tartışma

[Karşılaşılan sorunlar, beklenmeyen sonuçlar ve daha fazla zaman olsaydı denenecekler.]

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no: ilk 2 ve son 3 hane, ör. 23\*\*\*490) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| | | |
| | | |
| | | |

## 9. Hazır kod ve yapay zekâ beyanı

[Hazır koddan ya da yapay zekâ araçlarından alınan her parça burada belirtilmelidir: hangi dosya, hangi kısım, hangi araç. Kullanılmadıysa "Kullanılmamıştır." yazılmalıdır.]
