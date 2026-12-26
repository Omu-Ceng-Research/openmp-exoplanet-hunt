# Ötegezegen Avı: Grup 09 Raporu

> Bu dosya bir şablondur. Köşeli parantez içindeki açıklamalar silinip yerine grubun metni yazılmalıdır. Tablolar dışındaki metin toplamda en çok 1500 kelime olmalıdır. Şekiller `sekil/` klasörüne konmalı ve rapora `![Şekil 1](sekil/...)` biçiminde eklenmelidir.

| Alan | Değer |
|---|---|
| Grup | 09 |
| Sözcü öğrenci no | 22\*\*\*010 |
| Depo | https://github.com/rashaCeylan/openmp-exoplanet-hunt-grup09 |
| Gerçek veri | Sektör 61, `grup09.lcb` |

## 1. Özet

[3–5 cümle: seçilen son strateji, G2'de p = P_fiz için elde edilen hızlanma, D kümesindeki geri bulma oranı ve dilimde bulunan güçlü aday sayısı.]

## 2. Paralelleştirme stratejisi

**Z1 - Dış paralellik.** Yıldız döngüsü `schedule(dynamic,1)` ile paralelleştirilmiştir. Yıldızların nokta sayısı 1.200-55.000 aralığında değiştiği için statik dağılım yük dengesizliği yaratır. `static`, `dynamic,1`, `guided` schedule'ler G1, G2 ve G3'te test edilmiştir. `dynamic,1` her thread'e boşaldığında yeni bir yıldız verdiği için maliyetleri farklı yıldızlarda en esnek dağılımı sağlamaktadır ve bu nedenle seçilmiştir. `guided` büyük parçalarla başlayıp parçaları giderek küçülttüğünden, pahalı yıldızlar ilk parçalarda bir araya gelirse yük dengesizliği oluşabilmektedir. Üç schedule'ın karşılaştırması Tablo 6'da verilmiştir.

**Z2 - İç paralellik.** Tek bir yıldızda `yildiz_ara` içindeki periyot döngüsü paralelleştirilmiştir. Her P_k için `bls_periyot` çağrısı diğer periyotlardan bağımsızdır ve sonucunu yalnızca kendi `sr[k]` elemanına yazmaktadır. Katlamada kullanılan S ve C dizileri paylaşıldığında yarış durumu oluşacağından, her thread paralel bölgenin başında kendi tamponunu bir kez ayırmaktadır. Bir periyodun maliyeti kutu sayısıyla (nb = P / kutu) orantılıdır. Frekans ızgarası uzun periyottan başladığı için ilk iterasyonlar daha pahalıdır. Bu nedenle `schedule(dynamic, 32)` seçilmiştir. Chunk boyutu G3'te geliştirme makinesinde (6 fiziksel çekirdek, 12 mantıksal işlemci, p = 12) 8-128 aralığında taranmıştır (`sonuc/chunk_ic.csv`). Medyan süreler arasındaki fark %2,5'in altında kalmış, en iyi sonuç 32 ile alınmıştır. Spektrum düzeltme döngüleri (q ve srd) iterasyon maliyetleri eşit olduğu için `schedule(static)` ile paralelleştirilmiştir. Her SR(P_k) seri sürümdekiyle aynı işlem sırasıyla hesaplandığından spektrum seriyle bit düzeyinde aynıdır.

**Z3 - SDE indirgemesi.** En iyi periyot ve SDE, düzeltilmiş spektrum üzerinde tek bir paralel döngüde hesaplanmıştır. Ortalama ve standart sapma için gereken Σ SR ve Σ SR<sup>2</sup> toplamları `reduction(+:top, top2)` ile toplanmıştır. OpenMP'nin `max` indirgemesi yalnızca değeri verdiğinden, (değer, indeks) çifti için `declare reduction(argmax)` ile kullanıcı tanımlı bir indirgeme yazılmıştır. Eşit değerlerde küçük indeksin seçilmesi sağlanmıştır. Seri döngü de eşitlikte ilk bulduğu indeksi tuttuğundan bu kural sayesinde seçilen periyot thread sayısından bağımsız olarak seriyle aynıdır. Toplama sırası değiştiği için SDE seriden son hanelerde farklı çıkabilmektedir. Fark README'deki 10<sup>-3</sup> sınırının altındadır.

**Z4 - Strateji seçimi.** Üç strateji test edilmiştir: Sadece dış paralellik (Z1), sadece iç paralellik (Z2), iki düzeyin birleşimi (taskloop). Dış paralellik çok sayıda kısa yıldız içeren G1'de iyi ölçeklenmektedir. Ancak G3'te tek yıldız bulunduğundan yalnızca bir thread çalışmakta, G2'de ise 8 yıldızın maliyetleri çok farklı olduğundan en uzun yıldız toplam süreyi belirlemektedir. İç paralellik G3'te tek etkili yöntemdir; G1'de ise yıldız başına iş az olduğu için her yıldızda tekrarlanan paralel bölge ve eşzamanlama maliyeti öne çıkmaktadır. Bu nedenle iki düzey birleştirilmiştir. İlk sürümde her yıldız için iç paralel bölge açılmış (`omp_set_max_active_levels(2)`), ancak bu yöntem p yerine p<sup>2</sup> thread'e kadar çıkmıştır (p = 6'da 36 thread ölçülmüştür). Son sürümde tek bir thread takımı kullanılmaktadır: yıldızlar `parallel for schedule(dynamic,1)` ile dağıtılmakta, her yıldızın detrend ve periyot döngüleri `taskloop` ile görevlere bölünmektedir. Yıldızı kalmayan thread'ler döngü sonundaki bariyerde bu görevleri çalıştırdığından uzun yıldızlar paylaşılmakta, toplam thread sayısı p'yi aşmamaktadır (Tablo 6).

**İ1 - Simd vektörleştirme.** Katlama döngüsü ikiye ayrılmıştır. Faz kutusu indeksleri `#pragma omp simd` ile thread'e özel bir diziye yazılmakta, saçılımlı toplama ise ayrı bir döngüde yapılmaktadır. Aynı kutuya düşen noktalar çakışabildiği için bu toplama vektörleşmemektedir. Kutu taramasında önce dalsız bir simd geçişiyle, taramaya başlarken bilinen en iyi değeri geçebilecek indekslerin aralığı `reduction(min/max)` ile bulunmakta, asıl karşılaştırma yalnızca bu aralıkta seri olarak yapılmaktadır. Sık örneklenmiş eğrilerde (G2, G3) art arda noktalar aynı kutuya düştüğünden toplama bellek üzerinden bir bağımlılık zinciri oluşturmuş ve ilk sürüm yavaşlamıştır (yerel ölçüm, `sonuc/i1_yerel_m4.csv`). Toplam, kutu değişene kadar yazmaçta tutularak bu zincir kaldırılmış ve üç girdide de hızlanma elde edilmiştir (Tablo 6). İşlem sırası korunduğundan sonuçlar seri sürümle bit düzeyinde aynıdır. `-fopt-info-vec` çıktısı `sonuc/i1_vec_m4.txt` dosyasındadır.

**İ2 - LPT sıralama.** Yıldızlar tahmini maliyete göre azalan sırada dağıtılmaktadır. Periyot ızgarasının adımı gözlem süresiyle ters orantılı olduğundan deneme periyodu sayısı gözlem süresiyle artmaktadır; bu nedenle maliyet nokta sayısı ile gözlem süresinin çarpımı (`n × T`) olarak tahmin edilmiştir. Sıralama `--lpt` seçeneğiyle hem dış `parallel for` hem `taskloop` stratejisine uygulanabilmektedir. Yalnızca dağıtım sırası değiştiğinden sonuçlar `dynamic,1` ile bayt düzeyinde aynıdır. G2'de LPT süreyi kısaltamamıştır: toplam süre en büyük yıldızın tek başına işlenme süresiyle sınırlıdır ve hiçbir sıralama bu sınırın altına inememektedir. Çok sayıda yıldız içeren girdilerde de `dynamic,1` yükü zaten iyi dengelediğinden fark ölçüm gürültüsü düzeyinde kalmıştır (Tablo 6). Seçilen taskloop stratejisinde pahalı yıldızların iç döngüleri görevlere bölünüp boşta kalan thread'ler tarafından da işlendiğinden yük zaten dengelenmektedir. Bu nedenle LPT varsayılan yapılmamış, `--lpt` seçeneği olarak bırakılmıştır.

**İ3 - Önceden binleme.** `--onbin 10` ile ardışık noktalar 10 dakikalık kutularda ortalanmaktadır. Bu bir paralelleştirme değil, algoritmik bir iyileştirmedir; bu nedenle hızlanma tablolarına katılmamış, ayrı raporlanmıştır ve seri referansla karşılaştırma binleme olmadan yapılmıştır. 30 dakikalık kadanslı G1'de her kutuya en fazla bir nokta düştüğünden süre değişmemiştir. 2 dakikalık kadanslı eğrilerde ise süre belirgin biçimde kısalmıştır, ancak kazanç nokta sayısındaki azalmadan küçüktür: detrend binlemeden önce tüm noktalar üzerinde yapılmakta, kutu tarama maliyeti ise nokta sayısına değil periyot ve kutu sayısına bağlıdır. 10 dakikalık kutu en kısa geçiş süresinden çok kısa olduğundan geçiş biçimi korunmuş ve D kümesinde geri bulma oranı ile yanlış alarm sayısı değişmemiştir (Tablo 7).

**İ4 - Detrend'in paralelleştirilmesi.** Kayan medyan her nokta için bağımsızdır, ancak seri kodda pencere sınırları bir önceki noktadan devam eden iki işaretçiyle bulunmakta ve sonlu değerler `m++` ile sıkıştırılmaktadır. Bu iki bağımlılığı kaldırmak için pencere sınırları her nokta için ikili aramayla ayrı ayrı bulunmuştur. Medyanlar paralel döngüde ara bir diziye yazılmıştır. Sıkıştırma ardından seri olarak yapılmış, böylece nokta sırası korunmuştur. `secim` diziyi yerinde değiştirdiğinden her thread kendi tamponunu kullanmaktadır. İkili arama nedeniyle p = 1'de süre seriden bir miktar uzundur. Buna karşılık G3'te detrend'in seri payı büyük ölçüde azalmaktadır (Tablo 5). D kümesinin çıktısı seriyle bayt düzeyinde aynıdır.

**İ5 - Thread bağlama.** [`OMP_PLACES=cores/threads`, `OMP_PROC_BIND=close/spread` ölçümleri ve yorumu.]

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | |
| Çekirdek türleri (ör. P/E) ve frekans | |
| Derleyiciler ve sürümleri | |
| Derleme bayrakları | |
| `OMP_PLACES` / `OMP_PROC_BIND` | |
| Tekrar sayısı / raporlanan istatistik | |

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
| İç, chunk = 32 | | | |
| İç içe / task + taskloop (Z4) | | | |
| + `simd` (İ1) | | | |

[Tabloların yorumu: hızlanmanın nerede doygunluğa ulaştığı, Karp–Flatt e değerinin p ile nasıl değiştiği ve bunun nedeni.]

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (D-dogrulama, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p = P_fiz |
|---|---|---|---|---|---|---|
| Seri referans | 0,44 | 0,86 | 0,85 | 0,77 | 1/70 | — |
| Paralel (son strateji) | 0,44 | 0,86 | 0,85 | 0,77 | 1/70 | |
| Paralel + `--onbin 10` (İ3) | 0,44 | 0,86 | 0,85 | 0,77 | 1/70 | |

Paralel sürümün D kümesi çıktısı seri referansla yıldız yıldız karşılaştırılmış ve 240 yıldızın tamamında uyumlu bulunmuştur (`degerlendir.py --ref`, `dogru=1`); bu nedenle geri bulma oranları ve yanlış alarm sayısı seri sürümle aynıdır. `--onbin 10` ile nokta sayısı belirgin biçimde azalmasına karşın bazı yıldızlarda bulunan periyot değişmiş, ancak bu yıldızların hiçbiri enjekte edilmiş bir gezegen değildir ya da zaten bulunamayan sığ sinyallerdir; geri bulma oranları ve yanlış alarm sayısı değişmemiştir. Paralel çıktı `sonuc/D_adaylar.csv` dosyasındadır.

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | 09 / sentetik | 09 / 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | 100 / - / - | 718 / 718 / 0 |
| Toplam nokta sayısı | 1.754.368 | 11.196.902 |
| Süre (s), p = P_fiz | | |
| Güçlü aday sayısı | 52 | 71 |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | 29 / 36 | 19 / 24 |
| `yanlis_pozitif_adayi` / `incelenecek` | 8 / 18 | 44 / 15 |

**Tablo 9. İnceleme formları özeti**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı |
|---|---|---|---|---|---|
| 173322970 | 12,0291 | 15.142 | 9,62 | yok | Aletsel: anlar veri kenarında ve boşlukta |
| 279056282 | 0,5394 | 3.959 | 8,95 | yok | Yıldız değişkenliği: 2,6 saatlik sürekli dalga |
| 150437899 | 0,5065 | 5.097 | 8,60 | yok | |
| 272086869 | 3,9840 | 12.681 | 8,45 | yok | Örten çift: V biçimli, faz 0,555 civarında ikinci düşüş |
| 443891444 | 0,5996 | 825 | 8,27 | yok | |
| 182938696 | 0,6230 | 218 | 8,04 | yok | Yıldız değişkenliği: 50-60 dakikalık salınımlar |
| 1604040 | 12,0147 | 5.333 | 7,89 | yok | |
| 265137967 | 0,8248 | 487 | 7,85 | yok | Belirsiz: sığ ve geniş düşüş, yıldız değişkenliği dışlanamıyor |
| 179305059 | 0,6198 | 4.033 | 7,82 | yok | Yıldız değişkenliği: geniş ve yuvarlak düşüş |
| 379951339 | 11,9016 | 4.617 | 7,66 | yok | Aletsel: anlar veri kenarında ve boşlukta |
| 286156790 | 0,5812 | 6.961 | 7,63 | yok | Yıldız değişkenliği: 4,7 saatlik sürekli dalga |
| 452895993 | 1,6691 | 7.392 | 7,36 | yok | |
| 382437417 | 11,8161 | 22.563 | 7,35 | yok | Aletsel: anlar veri kenarında ve boşlukta |
| 350654712 | 1,0705 | 194 | 7,34 | yok | |
| 261261490 | 3,5395 | 936 | 7,06 | yok | Gezegen adayı: 6 benzer geçiş, ikincil tutulma yok; ExoFOP'ta CTOI olarak kayıtlı |

[Dilimde öne çıkan adaylar ve inceleme formlarındaki kararların gerekçesi.]

## 7. Tartışma

Girdilerin darboğazları farklı olduğundan (G1'de çok sayıda kısa yıldız, G3'te tek uzun yıldız) tek düzeyli paralelliklerden hiçbiri üç girdide birden yeterli olmamıştır. İç içe paralellik ise `omp_set_max_active_levels(2)` olmadan hata vermeden tek thread ile çalıştığından bu sorunun fark edilmesi zaman almıştır; son sürümde iç içe paralel bölge yerine tek takım ve taskloop görevleri kullanılarak aşırı abonelik de önlenmiştir. Kişisel bilgisayarlardaki ölçümler aynı girdide ısınmaya bağlı belirgin oynamalar göstermiştir; bu nedenle tablolardaki süreler yalnızca sunucuda alınmış, kişisel bilgisayar ölçümleri yalnızca geliştirme sırasındaki karşılaştırmalar için kullanılmıştır. Beklenmeyen sonuçlardan ilki, İ1'in ilk sürümünün sık örneklenmiş eğrilerde yavaşlamasıdır. İkincisi, LPT ve chunk boyutunun süreyi ölçülebilir biçimde değiştirmemesidir; iç döngülerin görevlere bölünmesi yükü zaten dengelemektedir. D kümesinde aktif yıldızlardaki geri bulma oranı sessiz yıldızlardakinden belirgin biçimde düşüktür; kayan medyan, yıldız aktivitesinin değişimini tam olarak temizleyememektedir. Daha fazla zaman olsaydı aktif yıldızlar için daha kısa bir detrend penceresi, GCC ile Clang arasındaki vektörleşme farkının incelenmesi ve kayan medyanın artımlı hesaplanması denenirdi.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no: ilk 2 ve son 3 hane, ör. 23\*\*\*490) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| Rasha Muhammed Ali, 22\*\*\*010 | Z1, İ2, Z4 | |
| Elanur Demircioğlu, 22\*\*\*354 | Z2, Z3, İ4, Z4 | Gerçek veri (grup09.lcb) indirme, Clang testi |
| Elif Duru Eken, 23\*\*\*507 | İ1, İ2, İ3, İ5 | Sınıf provası (sentetik grup 09 dilimi), D kümesi doğrulama |

## 9. Hazır kod ve yapay zekâ beyanı

**Hazır kod.** `kod/bls_seri.c` (BLS çekirdeği, detrend, SDE, aday özellikleri), `ortak/bench.h`,
`kod/Makefile` ve `kod/*.py` araçları ders deposundan alınmıştır. `kod/bls_paralel.c`, `bls_seri.c`
kopyalanarak oluşturulmuştur; grup tarafından eklenen kısımlar OpenMP yönergeleri (Z1–Z4), İ1'deki
katlama/tarama döngüsü değişiklikleri, İ2'deki LPT sıralaması ve `--lpt`/`--dis` seçenekleri ile
İ4'teki ikili aramalı detrend, İ5 için dış döngüde `schedule(runtime)`, `--ic` seçeneği ve `kod/i5_olcum.sh`, `kod/sunucu_olcum.sh` ölçüm betikleridir. BLS için hazır kütüphane (lightkurve, astropy vb.) kullanılmamıştır.
**Yapay zekâ.**
- Elanur Demircioğlu: Claude (Claude Code). Z2, Z3 ve İ4 kodunda hata ayıklama, OpenMP
  kavramlarının açıklanması, git komutları.
- Rasha Muhammed Ali: Claude. Z1 ve Z4 kodu, Z4 strateji karşılaştırma betikleri, hata ayıklama ve git komutları.
- Elif Duru Eken: Claude (Claude Code). İ1'deki yazmaçta toplama ve aralıklı tarama fikirleri, İ2–İ5 kodunun ve ölçüm betiklerinin (`i5_olcum.sh`, `sunucu_olcum.sh`, `--ic` seçeneği) taslakları, hata ayıklama, İ1–İ3 rapor paragraflarının taslakları, inceleme formlarındaki yorumların taslakları ve git komutları. Kodlar öğrenci tarafından incelenip uygulanmış; ölçüm ve doğruluk kontrolleri öğrenci tarafından yapılmıştır.

## 10. Kaynaklar ve teşekkür

**Veri.** Gerçek dilimde TESS sektör 61'in SPOC 2 dakikalık ışık eğrileri (MAST, doi:[10.17909/t9-nmc8-f686](https://doi.org/10.17909/t9-nmc8-f686)), aday karşılaştırmasında ExoFOP-TESS TOI listesi (7 Aralık 2026 tarihli kopya) kullanılmıştır.

- G. Kovács, S. Zucker, T. Mazeh, "A box-fitting algorithm in the search for periodic transits," *Astronomy & Astrophysics*, 391, 369–377, 2002. doi:[10.1051/0004-6361:20020802](https://doi.org/10.1051/0004-6361:20020802)
- G. R. Ricker vd., "Transiting Exoplanet Survey Satellite (TESS)," *Journal of Astronomical Telescopes, Instruments, and Systems*, 1(1), 014003, 2015. doi:[10.1117/1.JATIS.1.1.014003](https://doi.org/10.1117/1.JATIS.1.1.014003)
- J. M. Jenkins vd., "The TESS science processing operations center," *Proc. SPIE* 9913, 99133E, 2016. doi:[10.1117/12.2233418](https://doi.org/10.1117/12.2233418)

*This work includes data collected by the TESS mission. Funding for the TESS mission is provided by NASA's Science Mission Directorate.*

*This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; doi:[10.26134/ExoFOP5](https://doi.org/10.26134/ExoFOP5)) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.*
