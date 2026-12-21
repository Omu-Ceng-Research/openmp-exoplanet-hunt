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

### Z4: son strateji

Son strateji iç içe görev yapısıdır (`z4_task`): her yıldız bir task olur ve yıldızın periyot döngüsü `taskloop` ile bloklara bölünür. Böylece G1'de yıldızlar, G3'te tek yıldızın periyot blokları, G2'de ikisi birlikte thread'lere dağılır. Blok sayısı sabit `grainsize` yerine takım boyunun 8 katıdır (`num_tasks`): libgomp, takımdaki ve üretilecek task sayısının toplamı takım boyunun 64 katını aşınca blokları üreten thread'de sırayla çalıştırır; sabit `grainsize(64)` G3'te periyot döngüsünü fiilen seri bırakıyordu. Yalnız iç paralellik bulunan G3'te detrend'in seri payı, kayan medyanın yıldız task'ı içinde `taskloop` ile paralelleştirilmesiyle azaltılmıştır.

Seçim ölçümle yapılmıştır (Tablo 3, Tablo 6, Şekil 1, Şekil 2; p = 6). Dış döngü stratejileri G3'te hızlanmaz (S ≈ 1), çünkü tek yıldız tek thread'e düşer; G2'de en uzun yıldız toplam süreyi belirler (S ≈ 1,6). İç strateji yıldızları sırayla işler, yıldızlar arasında paralellik yoktur; G2'de 3,56'da kalır (GCC). Son strateji G2'de 5,54 (Clang 5,92), G3'te 6,08 (Clang 6,42) hızlanma verir. G1'de stratejiler birbirine yakındır; son strateji en hızlısından GCC'de %11, Clang'da %8 yavaştır. Bu fark `simd` sürümünde ortaya çıkar, nedeni ölçülmemiştir. Yine de hız notunda kullanılan G1 ve G3 geometrik ortalaması en yüksek olan stratejidir: GCC'de 4,70 (`simd`'siz 4,11, iç 3,87), Clang'da 5,21 (4,62, 4,40).

![Şekil 1. Hızlanma, GCC 13.3](sekil/hizlanma_gcc.png)

![Şekil 2. Hızlanma, Clang 18.1](sekil/hizlanma_clang.png)

*Şekil 1–2. Hızlanma S = T_seri / T_p; T_seri iki derleyicinin en kısa seri süresidir. Gri alan fiziksel çekirdek sayısının (P_fiz = 6) üstüdür.*

### İ1 ve İ3

İ1'de katlama döngüsü ikiye ayrılmıştır: kutu indeksi `#pragma omp simd` ile hesaplanır, saçılımlı toplama ayrı bir döngüdedir; kutu taraması dallanmasızdır. Derleyici raporlarına göre (`sonuc/vektorlesme_gcc.txt`, `sonuc/vektorlesme_clang.txt`) kutu indeksi döngüsü iki derleyicide de vektörleşmiş, saçılımlı toplama ve tarama vektörleşmemiştir. Kazanç G2'de %25–28, G3'te %27–32'dir (Tablo 6). İ3'te `--onbin 10`, D kümesinde (p = 6, GCC) süreyi 51,8 s'den 23,2 s'ye indirmiş, geri bulma oranı (0,766) ve yanlış alarm sayısı değişmemiştir (Tablo 7).

| Döngü (`kod/bls_paralel.c`, satır) | GCC 13.3 | Clang 18.1 |
|---|---|---|
| Kutu indeksi, `omp simd` (550–552) | `optimized: loop vectorized using 32 byte vectors` | `vectorized loop (vectorization width: 4, interleaved count: 4)` |
| Saçılımlı toplama (567) | `missed: couldn't vectorize loop` | `loop not vectorized` |
| Kutu tarama (592) | `missed: couldn't vectorize loop` | `loop not vectorized` |

Tam çıktılar `sonuc/vektorlesme_gcc.txt` ve `sonuc/vektorlesme_clang.txt`; derleme komutu dosyaların başında.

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
| Grup / sektör | | |
| Dilimdeki TIC sayısı / indirilen / atlanan | | — |
| Toplam nokta sayısı | | |
| Süre (s), p = P_fiz | | |
| Güçlü aday sayısı | | |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | | |
| `yanlis_pozitif_adayi` / `incelenecek` | | |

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
