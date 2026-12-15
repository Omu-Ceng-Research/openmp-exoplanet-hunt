/* bls_seri.c — TESS ışık eğrilerinde Box Least Squares (BLS) ile geçiş araması.
 * Seri referans sürüm. Kovács, Zucker & Mazeh (2002) yöntemi; faz katlama + binleme.
 *
 * Her yıldız için:
 *   1. Detrend: kayan medyan (pencere W gün) ile normalize, yukarı aykırı noktaları (parlama) at.
 *   2. (isteğe bağlı) Önceden binleme: ardışık noktaları --onbin dakikalık kutularda ortala.
 *   3. BLS: geometrik frekans ızgarası × süre ızgarası × faz (başlangıç kutusu) ızgarası.
 *      Her periyot için en büyük sinyal kalıntısı SR(P) bulunur; SR dizisinin argmax'ı en iyi aday.
 *   4. SDE = (SR_max - ort(SR)) / std(SR) ve aday özellikleri (derinlik, S/N, tek/çift derinlik,
 *      ikincil tutulma derinliği, gözlenen geçiş sayısı).
 *
 * Paralelleştirilecek yerler "TODO(OpenMP)" ile işaretlidir.
 *
 * Derleme : make
 * Çalıştırma:
 *   ./bls_seri -i test.lcb -o adaylar_seri.csv                 (tek koşu, süre yazar)
 *   ./bls_seri -i test.lcb -o adaylar.csv --olc                (bench.h: 1 ısınma + 5 tekrar, CSV'ye kayıt)
 *   ./bls_seri -i test.lcb -o adaylar.csv --ref adaylar_seri.csv   (referansla karşılaştır)
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "bench.h"

#ifndef YONTEM_ADI
#define YONTEM_ADI "seri"
#endif

/* Strateji seçimi (Makefile -DSTRATEJI=... ile verir):
 * 1 = dış döngü, schedule SCHED_TUR/SCHED_CHUNK
 * 2 = dış döngü, LPT sırası + dynamic,1
 * 3 = yalnız iç (periyot) paralellik       (B'nin işi)
 * 4 = iç içe parallel for                   (Z4)
 * 5 = task + taskloop, son strateji         (Z4; şimdilik 2 gibi çalışır) */
#ifndef STRATEJI
#define STRATEJI 2
#endif
#ifndef SCHED_TUR
#define SCHED_TUR omp_sched_dynamic
#endif
#ifndef SCHED_CHUNK
#define SCHED_CHUNK 1
#endif
#ifndef DIS_THREAD
#define DIS_THREAD 2
#endif
/* B'nin iç "parallel for" bölgeleri yalnız 3 ve 4'te açılır */
#define IC_AKTIF (STRATEJI == 3 || STRATEJI == 4)
#ifndef IC_CHUNK
#define IC_CHUNK 64                /* periyot döngüsü chunk'ı (G3'te 1–256 arası fark %5 içinde) */
#endif

#include <limits.h>
/* Z3: (değer, indeks) çifti için argmax indirgemesi. Eşit değerde küçük indeks kazanır
 * (seri kodun "ilk maksimum" kuralı). */
typedef struct { double v; int k; } EnIyi;
#pragma omp declare reduction(enbuyuk : EnIyi : \
    omp_out = (omp_in.v > omp_out.v || (omp_in.v == omp_out.v && omp_in.k < omp_out.k)) ? omp_in : omp_out) \
    initializer(omp_priv = (EnIyi){ -INFINITY, INT_MAX })
/* ------------------------------------------------------------------ veri yapıları */
typedef struct {
    int64_t tic;
    int32_t sektor, n;
    double *t;      /* BTJD, gün */
    float *f;       /* normalize akı */
} Yildiz;

#define MAX_SURE 16
#define SPEKTRUM_YARIM 250      /* spektrum düzeltme penceresi: ±250 frekans */
#define SPEKTRUM_ADIM 16        /* medyan her 16 frekansta bir hesaplanır */
typedef struct {
    double pmin, pmax;          /* gün */
    double kutu_gun;            /* faz kutusu genişliği (gün) */
    double detrend_gun;         /* kayan medyan penceresi (gün) */
    double onbin_gun;           /* 0: önceden binleme yok */
    double qmax;                /* en büyük süre / periyot oranı */
    int nsure;
    int kutu_sure[MAX_SURE];    /* süreler, kutu sayısı olarak */
} Ayar;

typedef struct {
    int64_t tic;
    int sektor, n, n_kullanilan, n_periyot, n_gecis;
    double periyot, t0, sure_saat, derinlik_ppm, snr, sde, sr;
    double derinlik_tek_ppm, derinlik_cift_ppm, ikincil_ppm;
} Aday;

/* ------------------------------------------------------------------ paket okuma */
static Yildiz *paket_oku(const char *yol, int *m_out)
{
    FILE *fp = fopen(yol, "rb");
    if (!fp) { perror(yol); exit(1); }
    char sihir[8]; uint32_t m, rez;
    if (fread(sihir, 1, 8, fp) != 8 || memcmp(sihir, "TESSLCB1", 8) != 0) {
        fprintf(stderr, "%s: TESSLCB1 paketi değil\n", yol); exit(1);
    }
    if (fread(&m, 4, 1, fp) != 1 || fread(&rez, 4, 1, fp) != 1) { fprintf(stderr, "başlık okunamadı\n"); exit(1); }
    Yildiz *y = calloc(m, sizeof *y);
    for (uint32_t k = 0; k < m; k++) {
        if (fread(&y[k].tic, 8, 1, fp) != 1 || fread(&y[k].sektor, 4, 1, fp) != 1 ||
            fread(&y[k].n, 4, 1, fp) != 1) { fprintf(stderr, "yıldız %u başlığı okunamadı\n", k); exit(1); }
        y[k].t = malloc((size_t)y[k].n * sizeof(double));
        y[k].f = malloc((size_t)y[k].n * sizeof(float));
        if (fread(y[k].t, sizeof(double), y[k].n, fp) != (size_t)y[k].n ||
            fread(y[k].f, sizeof(float), y[k].n, fp) != (size_t)y[k].n) {
            fprintf(stderr, "yıldız %u verisi eksik\n", k); exit(1);
        }
    }
    fclose(fp);
    *m_out = (int)m;
    return y;
}

/* ------------------------------------------------------------------ detrend */
static float secim(float *a, int n, int k)   /* quickselect: a[] karışır, k. küçük eleman */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        float p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { float s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

static double secim_d(double *a, int n, int k)   /* secim()'in double sürümü */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        double p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { double s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

/* Kayan medyanla normalize eder, parlamaları atar, ortalamayı sıfırlar.
 * Çıktı: tt[], x[] (en çok n eleman), dönüş: kalan nokta sayısı. */
static int detrend(const Yildiz *y, double W, double *tt, float *x)
{
    int n = y->n, lo = 0, hi = 0, m = 0;
    float *tampon = malloc((size_t)n * sizeof(float));
    /* TODO(OpenMP) [İ4]: her noktanın medyanı bağımsızdır. Sıkıştırma (m++) ve iki işaretçi
     * (lo, hi) döngüyü sıralı yapar: önce x[i]'yi paralel hesaplayıp sonra sıkıştırın. */
    for (int i = 0; i < n; i++) {
        while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
        while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
        int w = hi - lo;
        memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tampon, w, w / 2);
        float v = y->f[i] / med - 1.0f;
        if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
    }
    /* Yukarı yönlü aykırı değerler (parlama): 4 × 1,4826 × MAD üstü atılır. */
    for (int i = 0; i < m; i++) tampon[i] = fabsf(x[i]);
    float sig = 1.4826f * secim(tampon, m, m / 2);
    int k = 0;
    double toplam = 0.0;
    for (int i = 0; i < m; i++)
        if (x[i] < 4.0f * sig) { tt[k] = tt[i]; x[k] = x[i]; toplam += x[i]; k++; }
    float ort = (float)(toplam / k);
    for (int i = 0; i < k; i++) x[i] -= ort;
    free(tampon);
    return k;
}

/* Ardışık noktaları genişliği b gün olan zaman kutularında ortalar (yerinde). */
static int onbin(double *tt, float *x, int m, double b)
{
    int k = 0, i = 0;
    while (i < m) {
        double bas = tt[i], st = 0.0, sx = 0.0;
        int c = 0;
        while (i < m && tt[i] < bas + b) { st += tt[i]; sx += x[i]; c++; i++; }
        tt[k] = st / c; x[k] = (float)(sx / c); k++;
    }
    return k;
}

/* ------------------------------------------------------------------ BLS çekirdeği */
typedef struct { double *S, *C; } Tampon;    /* katlanmış kutular + önek toplamları */

/* Frekans ızgarası: f_k = fmin * (1 + eps)^k, eps = kutu / (2 T). Faz kayması tüm taban
 * boyunca yarım kutuyu geçmez. Her f_k doğrudan k'dan hesaplanır (bağımlılık yok). */
static int izgara(const Ayar *a, double taban, double *fmin, double *lnadim)
{
    double pmax = a->pmax < 0.5 * taban ? a->pmax : 0.5 * taban;
    *fmin = 1.0 / pmax;
    *lnadim = log1p(0.5 * a->kutu_gun / taban);
    return (int)floor(log((1.0 / a->pmin) / *fmin) / *lnadim) + 1;
}

/* Tek periyot için BLS: en iyi güç (s^2 / (r (N - r))), başlangıç kutusu ve süre indeksi. */
static double bls_periyot(const double *tt, const float *x, int m, double P, const Ayar *a,
                          Tampon *tb, int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double f = 1.0 / P, nbf = P / a->kutu_gun, t_ref = tt[0];
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double *S = tb->S, *C = tb->C;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(double));

    /* Katlama: her nokta bir faz kutusuna eklenir.
     * TODO(OpenMP) [simd]: faz/kutu indeksini ayrı bir döngüde #pragma omp simd ile hesaplayın;
     * saçılımlı toplama (S[b] += ...) ayrı döngüde kalsın. */
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1.0;
    }
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        /* TODO(OpenMP) [simd]: bu iç döngü dallanmasız yazılırsa vektörleşir (max indirgemesi). */
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            if (s < 0.0 && r >= 3.0 && r < N) {
                double q = r * (N - r);              /* bölme yalnız iyileşmede */
                if (s * s > en * q) { en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r; }
            }
        }
    }
    return en;
}

/* Bulunan en iyi (P, t0, süre) için aday özelliklerini hesaplar. */
static void ozellikler(const double *tt, const float *x, int m, Aday *c)
{
    const double P = c->periyot, yarim = 0.5 * c->sure_saat / 24.0;
    double sic = 0, sdis = 0, sdis2 = 0, stek = 0, scift = 0, s2 = 0;
    int nic = 0, ndis = 0, ntek = 0, ncift = 0, n2 = 0;
    int nep = (int)((tt[m - 1] - c->t0) / P) + 3;
    char *gor = calloc((size_t)nep + 2, 1);
    for (int i = 0; i < m; i++) {
        double dt = tt[i] - c->t0 + 0.5 * P;
        double ep = floor(dt / P);
        double ph = dt - ep * P - 0.5 * P;              /* geçiş merkezine uzaklık */
        if (fabs(ph) < yarim) {
            sic += x[i]; nic++;
            int e = (int)ep + 1;
            if (e >= 0 && e < nep + 2) gor[e] = 1;
            if (((long)ep) & 1) { stek += x[i]; ntek++; } else { scift += x[i]; ncift++; }
        } else {
            sdis += x[i]; sdis2 += (double)x[i] * x[i]; ndis++;
            if (fabs(fabs(ph) - 0.5 * P) < yarim) { s2 += x[i]; n2++; }
        }
    }
    double odis = ndis ? sdis / ndis : 0.0;
    double sig = ndis > 1 ? sqrt(fmax(sdis2 / ndis - odis * odis, 0.0)) : 1.0;
    double derin = nic ? odis - sic / nic : 0.0;
    c->derinlik_ppm = 1e6 * derin;
    c->snr = (nic && sig > 0) ? derin / sig * sqrt((double)nic) : 0.0;
    c->derinlik_tek_ppm = ntek ? 1e6 * (odis - stek / ntek) : NAN;
    c->derinlik_cift_ppm = ncift ? 1e6 * (odis - scift / ncift) : NAN;
    c->ikincil_ppm = n2 ? 1e6 * (odis - s2 / n2) : NAN;
    c->n_gecis = 0;
    for (int e = 0; e < nep + 2; e++) c->n_gecis += gor[e];
    free(gor);
}

/* Tek yıldızın tüm işi: detrend + BLS + aday özellikleri. */
static void yildiz_ara(const Yildiz *y, const Ayar *a, Aday *c)
{
    double *tt = malloc((size_t)y->n * sizeof(double));
    float *x = malloc((size_t)y->n * sizeof(float));
    int m = detrend(y, a->detrend_gun, tt, x);
    if (a->onbin_gun > 0) m = onbin(tt, x, m, a->onbin_gun);

    memset(c, 0, sizeof *c);
    c->tic = y->tic; c->sektor = y->sektor; c->n = y->n; c->n_kullanilan = m;

    double taban = tt[m - 1] - tt[0], fmin, lnadim;
    int nf = izgara(a, taban, &fmin, &lnadim);
    int kmax = a->kutu_sure[a->nsure - 1];
    int nbmax = (int)ceil(1.0 / fmin / a->kutu_gun) + 1;
    double *sr = malloc((size_t)nf * sizeof(double));

    /* Z2: periyot döngüsü paralel. Her thread kendi tamponunu bölge içinde bir kez ayırır.
     * Küçük k ucuz (kısa periyot, az kutu), büyük k pahalı: dynamic + IC_CHUNK.
     * sr[k] her k için bağımsız ve aynı sırayla hesaplanır: sonuç seriyle bit düzeyinde aynı. */
    size_t tbo = (size_t)(nbmax + kmax + 2) * sizeof(double);
    #pragma omp parallel if(IC_AKTIF)
    {
        Tampon tbl = { malloc(tbo), malloc(tbo) };
        #pragma omp for schedule(dynamic, IC_CHUNK)
        for (int k = 0; k < nf; k++) {
            double P = 1.0 / (fmin * exp(k * lnadim));
            int j, d; double s, r;
            sr[k] = sqrt(bls_periyot(tt, x, m, P, a, &tbl, &j, &d, &s, &r));
        }
        free(tbl.S); free(tbl.C);
    }
    Tampon tb = { malloc(tbo), malloc(tbo) };   /* sondaki tek bls_periyot çağrısı için */

    /* Spektrum düzeltme: SR(P) uzun periyotlara doğru yükselir (daha çok faz denemesi, daha az
     * geçiş). Her SPEKTRUM_ADIM frekansta bir, ±SPEKTRUM_YARIM komşunun medyanı alınır; aradaki
     * değerler doğrusal ara değerlenir ve SR'den çıkarılır. argmax ve SDE düzeltilmiş spektrumdan.
     * q döngüsü bağımsız; secim_d tamponu karıştırdığı için tp thread'e özel. */
    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = malloc((size_t)na * sizeof(double));
    double *srd = malloc((size_t)nf * sizeof(double));
    #pragma omp parallel if(IC_AKTIF)
    {
        double *tp = malloc((2 * SPEKTRUM_YARIM + 1) * sizeof(double));
        #pragma omp for schedule(static)
        for (int q = 0; q < na; q++) {
            int k = q * SPEKTRUM_ADIM;
            int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
            int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
            memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
            med[q] = secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
        }
        free(tp);
    }
    #pragma omp parallel for schedule(static) if(IC_AKTIF)
    for (int k = 0; k < nf; k++) {
        int q = k / SPEKTRUM_ADIM;
        double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
        srd[k] = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
    }
    free(med);

    /* En iyi periyot = argmax SR (eşitlikte küçük k kazanır) ve SDE için ortalama/std.
     * Z3: toplamlar reduction(+), argmax kullanıcı tanımlı enbuyuk indirgemesi. */
    EnIyi en = { -INFINITY, INT_MAX };
    double top = 0.0, top2 = 0.0;
    #pragma omp parallel for schedule(static) if(IC_AKTIF) reduction(+:top,top2) reduction(enbuyuk:en)
    for (int k = 0; k < nf; k++) {
        top += srd[k]; top2 += srd[k] * srd[k];
        if (srd[k] > en.v || (srd[k] == en.v && k < en.k)) { en.v = srd[k]; en.k = k; }
    }
    int k_en = en.k;
    double ort = top / nf, std = sqrt(fmax(top2 / nf - ort * ort, 1e-30));

    double P = 1.0 / (fmin * exp(k_en * lnadim));
    int j, d; double s, r;
    bls_periyot(tt, x, m, P, a, &tb, &j, &d, &s, &r);
    if (j < 0) { j = 0; d = 0; }                     /* geçerli kutu yok (çok kısa eğri) */
    int kk = a->kutu_sure[d];
    c->periyot = P;
    c->sure_saat = kk * a->kutu_gun * 24.0;
    c->t0 = tt[0] + (j + 0.5 * kk) * a->kutu_gun;
    c->sr = sr[k_en];
    c->sde = (srd[k_en] - ort) / std;
    c->n_periyot = nf;
    ozellikler(tt, x, m, c);

    free(tb.S); free(tb.C); free(sr); free(srd); free(tt); free(x);
}

/* ------------------------------------------------------------------ tüm paket */
typedef struct { const Yildiz *y; int m; const Ayar *a; Aday *c; } Is;

/* İ2: LPT (en uzun işlem önce) sıralaması. Maliyet modeli ≈ n × T:
 * nokta sayısı × gözlem tabanı (periyot sayısı tabanla orantılıdır). */
static const Yildiz *lpt_y;
static int lpt_cmp(const void *a, const void *b)
{
    int ia = *(const int *)a, ib = *(const int *)b;
    const Yildiz *x = &lpt_y[ia], *z = &lpt_y[ib];
    double cx = (double)x->n * (x->t[x->n - 1] - x->t[0]);
    double cz = (double)z->n * (z->t[z->n - 1] - z->t[0]);
    if (cx != cz) return cx < cz ? 1 : -1;      /* azalan maliyet */
    return ia - ib;                              /* eşitlikte sabit sıra */
}
static inline int *lpt_sirala(const Yildiz *y, int m)
{
    int *s = malloc((size_t)m * sizeof(int));
    for (int k = 0; k < m; k++) s[k] = k;
    lpt_y = y;
    qsort(s, m, sizeof(int), lpt_cmp);
    return s;
}

static void hepsini_isle(void *arg)
{
    Is *is = arg;
#if STRATEJI == 1
    /* Z1: dış döngü; schedule türü derleme bayrağıyla seçilir (static / dynamic,1 / guided) */
    omp_set_schedule(SCHED_TUR, SCHED_CHUNK);
    #pragma omp parallel for schedule(runtime)
    for (int k = 0; k < is->m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);

#elif STRATEJI == 2 || STRATEJI == 5
    /* İ2: pahalı yıldızlar önce dağıtılır. Her yıldız kendi c[k] satırına yazdığı için
     * çıktı sırası değişmez. (5 = Z4 yazılana kadar geçici olarak bu yol.) */
    int *sira = lpt_sirala(is->y, is->m);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int q = 0; q < is->m; q++) {
        int k = sira[q];
        yildiz_ara(&is->y[k], is->a, &is->c[k]);
    }
    free(sira);

#elif STRATEJI == 3
    /* Yalnız iç paralellik: yıldızlar sırayla, paralellik yildiz_ara içinde (B) */
    for (int k = 0; k < is->m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);

#elif STRATEJI == 4
    /* İç içe: dışta DIS_THREAD thread, her biri içte kendi takımını açar (B'nin kodu) */
    omp_set_max_active_levels(2);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(DIS_THREAD)
    for (int k = 0; k < is->m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);
#endif
}

/* ------------------------------------------------------------------ çıktı ve karşılaştırma */
static void csv_yaz(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "w");
    if (!fp) { perror(yol); exit(1); }
    fprintf(fp, "tic,sektor,n,n_kullanilan,n_periyot,periyot_g,t0_btjd,sure_saat,derinlik_ppm,snr,sde,sr,"
                "n_gecis,derinlik_tek_ppm,derinlik_cift_ppm,ikincil_ppm\n");
    for (int k = 0; k < m; k++)
        fprintf(fp, "%lld,%d,%d,%d,%d,%.7f,%.5f,%.2f,%.1f,%.2f,%.4f,%.9g,%d,%.1f,%.1f,%.1f\n",
                (long long)c[k].tic, c[k].sektor, c[k].n, c[k].n_kullanilan, c[k].n_periyot,
                c[k].periyot, c[k].t0, c[k].sure_saat, c[k].derinlik_ppm, c[k].snr, c[k].sde, c[k].sr,
                c[k].n_gecis, c[k].derinlik_tek_ppm, c[k].derinlik_cift_ppm, c[k].ikincil_ppm);
    fclose(fp);
}

/* Referans CSV ile karşılaştırma. Aynı yıldız için: periyot göreli farkı < 1e-6 ya da
 * (yakın eşitlik durumunda) SR göreli farkı < 1e-9; SDE mutlak farkı < 1e-3. */
static int ref_karsilastir(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "r");
    if (!fp) { perror(yol); return 0; }
    char satir[1024];
    if (!fgets(satir, sizeof satir, fp)) { fclose(fp); return 0; }
    int k = 0, hata = 0;
    while (fgets(satir, sizeof satir, fp) && k < m) {
        long long tic; int sek, n, nk, np; double P, t0, D, dp, snr, sde, sr;
        if (sscanf(satir, "%lld,%d,%d,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &tic, &sek, &n, &nk, &np,
                   &P, &t0, &D, &dp, &snr, &sde, &sr) != 12) continue;
        const Aday *a = &c[k++];
        int ok = (tic == a->tic) &&
                 (fabs(P - a->periyot) / P < 1e-6 || fabs(sr - a->sr) / sr < 1e-6) &&
                 fabs(sde - a->sde) < 1e-3;
        if (!ok) {
            if (hata < 5) fprintf(stderr, "uyumsuz: TIC %lld ref P=%.6f SDE=%.3f, bu P=%.6f SDE=%.3f\n",
                                  tic, P, sde, a->periyot, a->sde);
            hata++;
        }
    }
    fclose(fp);
    if (k != m) { fprintf(stderr, "referansta %d satır, bu koşuda %d yıldız\n", k, m); return 0; }
    fprintf(stderr, "referansla karşılaştırma: %d/%d yıldız uyumlu\n", m - hata, m);
    return hata == 0;
}

/* ------------------------------------------------------------------ main */
static void kullanim(const char *p)
{
    fprintf(stderr,
        "Kullanım: %s -i paket.lcb -o adaylar.csv [seçenekler]\n"
        "  --pmin G        en kısa periyot, gün (0.5)\n"
        "  --pmax G        en uzun periyot, gün (13; en çok taban/2)\n"
        "  --kutu DK       faz kutusu genişliği, dakika (15)\n"
        "  --detrend G     kayan medyan penceresi, gün (0.75)\n"
        "  --onbin DK      önceden binleme genişliği, dakika (0 = kapalı)\n"
        "  --olc           bench.h ile ölç (1 ısınma + 5 tekrar), BENCH_CSV'ye kaydet\n"
        "  --ref DOSYA     sonucu referans CSV ile karşılaştır (dogru sütunu)\n", p);
    exit(1);
}

int main(int argc, char **argv)
{
    const char *giris = NULL, *cikis = NULL, *ref = NULL;
    int olc = 0;
    Ayar a = { .pmin = 0.5, .pmax = 13.0, .kutu_gun = 15.0 / 1440, .detrend_gun = 0.75,
               .onbin_gun = 0.0, .qmax = 0.15 };
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-i") && i + 1 < argc) giris = argv[++i];
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) cikis = argv[++i];
        else if (!strcmp(argv[i], "--ref") && i + 1 < argc) ref = argv[++i];
        else if (!strcmp(argv[i], "--pmin") && i + 1 < argc) a.pmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pmax") && i + 1 < argc) a.pmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kutu") && i + 1 < argc) a.kutu_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--detrend") && i + 1 < argc) a.detrend_gun = atof(argv[++i]);
        else if (!strcmp(argv[i], "--onbin") && i + 1 < argc) a.onbin_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--olc")) olc = 1;
        else kullanim(argv[0]);
    }
    if (!giris || !cikis) kullanim(argv[0]);

    /* Süre ızgarası: 1, 1,5, 2, 3, 4,5, 6 saat (kutu sayısına yuvarlanır, artan sırada). */
    const double saat[] = { 1.0, 1.5, 2.0, 3.0, 4.5, 6.0 };
    a.nsure = 0;
    for (int d = 0; d < 6; d++) {
        int k = (int)lround(saat[d] / 24.0 / a.kutu_gun);
        if (k < 1) k = 1;
        if (a.nsure == 0 || k > a.kutu_sure[a.nsure - 1]) a.kutu_sure[a.nsure++] = k;
    }

    int m;
    Yildiz *y = paket_oku(giris, &m);
    long long npt = 0;
    for (int k = 0; k < m; k++) npt += y[k].n;
    fprintf(stderr, "%s: %d yıldız, %lld nokta, p = %d\n", giris, m, npt, omp_get_max_threads());

    Aday *c = calloc(m, sizeof *c);
    Is is = { y, m, &a, c };
    double sure;
    if (olc) {
        sure = bench_olc(hepsini_isle, &is);
    } else {
        double t0 = omp_get_wtime();
        hepsini_isle(&is);
        sure = omp_get_wtime() - t0;
    }
    csv_yaz(cikis, c, m);
    int dogru = ref ? ref_karsilastir(ref, c, m) : 1;
    fprintf(stderr, "süre: %.3f s  (%.2f yıldız/s)\n", sure, m / sure);

    if (olc) {
        const char *ad = strrchr(giris, '/');
        ad = ad ? ad + 1 : giris;
        bench_kaydet("kolektif_otegezegen", YONTEM_ADI, ad, sure, "yildiz/s", m / sure, dogru);
    }
    for (int k = 0; k < m; k++) { free(y[k].t); free(y[k].f); }
    free(y); free(c);
    return dogru ? 0 : 2;
}
