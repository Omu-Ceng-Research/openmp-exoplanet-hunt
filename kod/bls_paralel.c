/* bls_paralel.c — TESS ışık eğrilerinde Box Least Squares (BLS) ile geçiş araması.
 * OpenMP paralel sürüm (grup 09), bls_seri.c temel alınmıştır.
 * Kovács, Zucker & Mazeh (2002) yöntemi; faz katlama + binleme.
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
 * Derleme : make bls_paralel YONTEM=dis_dinamik   (yöntem adı bench.h kaydına yazılır)
 * Çalıştırma:
 *   ./bls_paralel -i test.lcb -o adaylar.csv                      (tek koşu, süre yazar)
 *   ./bls_paralel -i test.lcb -o adaylar.csv --olc                (bench.h: 1 ısınma + 5 tekrar, CSV'ye kayıt)
 *   ./bls_paralel -i test.lcb -o adaylar.csv --ref adaylar_seri.csv   (referansla karşılaştır)
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "bench.h"

#ifndef YONTEM_ADI
#define YONTEM_ADI "paralel"
#endif

#ifndef CHUNK_IC
#define CHUNK_IC 32
#endif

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
    int seri_detrend;           /* 1: İ4 öncesi seri detrend (Tablo 5 karşılaştırması) */
    int gorev;                  /* Z4: >0 ise iç döngüler bu kadar göreve bölünür (taskloop) */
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

/* İ4: t[] sıralı; ilk t[i] >= d olan indeks (seri kodun lo işaretçisiyle aynı sonuç) */
static int alt_sinir(const double *t, int n, double d)
{
    int lo = 0, hi = n;
    while (lo < hi) { int o = (lo + hi) / 2; if (t[o] < d) lo = o + 1; else hi = o; }
    return lo;
}

/* İ4: ilk t[i] > d olan indeks (seri kodun hi işaretçisiyle aynı sonuç) */
static int ust_sinir(const double *t, int n, double d)
{
    int lo = 0, hi = n;
    while (lo < hi) { int o = (lo + hi) / 2; if (t[o] <= d) lo = o + 1; else hi = o; }
    return lo;
}

/* Z4 görevi: v[bas..son-1] noktalarının kayan medyanla normalize edilmesi. */
static void detrend_blok(const Yildiz *y, double W, float *v, int bas, int son)
{
    int n = y->n;
    float *tmp = malloc((size_t)n * sizeof(float));
    for (int i = bas; i < son; i++) {
        int lo = alt_sinir(y->t, n, y->t[i] - 0.5 * W);
        int hi = ust_sinir(y->t, n, y->t[i] + 0.5 * W);
        int w = hi - lo;
        memcpy(tmp, y->f + lo, (size_t)w * sizeof(float));
        v[i] = y->f[i] / secim(tmp, w, w / 2) - 1.0f;
    }
    free(tmp);
}

/* Kayan medyanla normalize eder, parlamaları atar, ortalamayı sıfırlar.
 * Çıktı: tt[], x[] (en çok n eleman), dönüş: kalan nokta sayısı. */
static int detrend(const Yildiz *y, double W, double *tt, float *x, int gorev)
{
    int n = y->n, m = 0;
    float *v = malloc((size_t)n * sizeof(float));
    /* TODO(OpenMP) [İ4]: her noktanın medyanı bağımsızdır. Sıkıştırma (m++) ve iki işaretçi
     * (lo, hi) döngüyü sıralı yapar: önce x[i]'yi paralel hesaplayıp sonra sıkıştırın. */
    if (gorev) {
        #pragma omp taskloop grainsize(1)
        for (int g = 0; g < gorev; g++)
            detrend_blok(y, W, v, (int)((long long)n * g / gorev), (int)((long long)n * (g + 1) / gorev));
    } else
    #pragma omp parallel
    {
        float *tmp = malloc((size_t)n * sizeof(float));   /* thread'e özel medyan tamponu */
    #pragma omp for schedule(static)
    for (int i = 0; i < n; i++) {
        int lo = alt_sinir(y->t, n, y->t[i] - 0.5 * W);
        int hi = ust_sinir(y->t, n, y->t[i] + 0.5 * W);
        int w = hi - lo;
        memcpy(tmp, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tmp, w, w / 2);
        v[i] = y->f[i] / med - 1.0f;
    }
    free(tmp);
    }
    float *tampon = malloc((size_t)n * sizeof(float));
    for (int i = 0; i < n; i++)
        if (isfinite(v[i])) { tt[m] = y->t[i]; x[m] = v[i]; m++;}
    free(v);
    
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

/* İ4 öncesi seri detrend (bls_seri.c ile aynı). Yalnız --seri-detrend ile kullanılır:
 * Tablo 5'te G3'ün iç paralellikteki seri payı İ4 öncesi ve sonrası karşılaştırılır. */
static int detrend_seri(const Yildiz *y, double W, double *tt, float *x)
{
    int n = y->n, lo = 0, hi = 0, m = 0;
    float *tampon = malloc((size_t)n * sizeof(float));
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
typedef struct { double *S, *C; int *idx; } Tampon;    /* katlanmış kutular + önek toplamları + nokta başına kutu indeksi */
/* argmax için değer indeks çifti*/
typedef struct { double v; int k; } EnIyi;
#pragma omp declare reduction(argmax : EnIyi : \
    omp_out = (omp_in.v > omp_out.v || (omp_in.v == omp_out.v && omp_in.k < omp_out.k)) ? omp_in : omp_out) \
    initializer(omp_priv = omp_orig)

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

#ifdef SIMDSIZ   /* İ1 öncesi katlama (Tablo 6 karşılaştırması, -DSIMDSIZ) */
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1.0;
    }
#else
   /* Katlama iki döngüde yapılır.
     * (1) Faz ve kutu indeksi: her nokta bağımsızdır, simd ile vektörleşir.
     *     if yerine koşullu ifade kullanılır (min işlemi, dallanma yok).
     * (2) Saçılımlı toplama: aynı kutuya düşen noktalar çakışabildiği için vektörleşmez;
     *     seri kalır. Toplama sırası (i = 0..m-1) seri kodla aynıdır. */
    int *idx = tb->idx;
    #pragma omp simd
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        idx[i] = b < nb ? b : nb - 1;
    }
    
    /* Art arda noktalar çoğunlukla aynı kutuya düşer (2 dk kadans, 15 dk kutu). S[b] += x
     * belleğe yazıp hemen geri okuduğu için bağımlılık zinciri oluşur. Kutu değişmedikçe
     * toplam yazmaçta tutulur; toplama sırası aynı kaldığından sonuç bit düzeyinde aynıdır. */
    {
        int bo = idx[0] + 1;
        double as = S[bo], ac = C[bo];
        for (int i = 0; i < m; i++) {
            int b = idx[i] + 1;
            if (b != bo) { S[bo] = as; C[bo] = ac; bo = b; as = S[b]; ac = C[b]; }
            as += x[i];
            ac += 1.0;
        }
        S[bo] = as; C[bo] = ac;
    }
#endif
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        int jlo = 0, jhi = nb - 1;
#ifndef SIMDSIZ
         /* (a) simd geçişi: döngü başındaki en'i geçebilen j'lerin aralığını bul (dalsız).
         * en döngü boyunca yalnızca artar; bu yüzden başlangıçtaki en'i geçemeyen j
         * sonradan da geçemez. Karşılaştırma seri kodla aynı ifadedir (s*s > en*q). */
        jlo = nb; jhi = -1;
        #pragma omp simd reduction(min:jlo) reduction(max:jhi)
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            double q = r * (N - r);
            int aday = (s < 0.0) & (r >= 3.0) & (r < N) & (s * s > en * q);
            jlo = aday && j < jlo ? j : jlo;
            jhi = aday && j > jhi ? j : jhi;
        }
#endif
        /* (b) seri geçiş: orijinal döngü yalnızca [jlo, jhi] aralığında
         * (eşitlikte küçük j kuralı ve sonuç bit düzeyinde korunur). */
        for (int j = jlo; j <= jhi; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            if (s < 0.0 && r >= 3.0 && r < N) {
                double q = r * (N - r);              /* bölme yalnız iyileşmede */
                if (s * s > en * q) { en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r; }
            }
        }
    }
    return en;
}

/* Z4 görevi: k = bas, bas+adim, ... periyotları, göreve özel tamponla. */
static void periyot_blok(const double *tt, const float *x, int m, const Ayar *a, double fmin, double lnadim,
                         int boy, double *sr, int nf, int bas, int adim)
{
    Tampon tb = { malloc((size_t)boy * sizeof(double)), malloc((size_t)boy * sizeof(double)),
                  malloc((size_t)m * sizeof(int)) };
    for (int b = bas * CHUNK_IC; b < nf; b += adim * CHUNK_IC)
        for (int k = b; k < nf && k < b + CHUNK_IC; k++) {
            double P = 1.0 / (fmin * exp(k * lnadim));
            int j, d; double s, r;
            sr[k] = sqrt(bls_periyot(tt, x, m, P, a, &tb, &j, &d, &s, &r));
        }
    free(tb.S); free(tb.C); free(tb.idx);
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
    int m = a->seri_detrend ? detrend_seri(y, a->detrend_gun, tt, x)
                            : detrend(y, a->detrend_gun, tt, x, a->gorev);
    if (a->onbin_gun > 0) m = onbin(tt, x, m, a->onbin_gun);

    memset(c, 0, sizeof *c);
    c->tic = y->tic; c->sektor = y->sektor; c->n = y->n; c->n_kullanilan = m;

    double taban = tt[m - 1] - tt[0], fmin, lnadim;
    int nf = izgara(a, taban, &fmin, &lnadim);
    int kmax = a->kutu_sure[a->nsure - 1];
    int nbmax = (int)ceil(1.0 / fmin / a->kutu_gun) + 1;
    double *sr = malloc((size_t)nf * sizeof(double));

    /* TODO(OpenMP) [iç paralellik]: periyot döngüsünü paralelleştirin. Tampon her thread'e
     * özel olmalı (paralel bölgenin içinde ayırın). sr[k] her k için bağımsızdır. */
    Tampon tb = { malloc((size_t)(nbmax + kmax + 2) * sizeof(double)),
                  malloc((size_t)(nbmax + kmax + 2) * sizeof(double)),
                  malloc((size_t)m * sizeof(int)) };
    if (a->gorev) {
        #pragma omp taskloop grainsize(1)
        for (int g = 0; g < a->gorev; g++)
            periyot_blok(tt, x, m, a, fmin, lnadim, nbmax + kmax + 2, sr, nf, g, a->gorev);
    } else
    #pragma omp parallel 
    {
        Tampon tbt = { malloc((size_t)(nbmax + kmax + 2) * sizeof(double)),
                       malloc((size_t)(nbmax + kmax + 2) * sizeof(double)),
                       malloc((size_t)m * sizeof(int)) };
        #pragma omp for schedule(dynamic, CHUNK_IC)
        for (int k = 0; k < nf; k++) {
            double P = 1.0 / (fmin * exp(k * lnadim));
            int j, d; double s, r;
            sr[k] = sqrt(bls_periyot(tt, x, m, P, a, &tbt, &j, &d, &s, &r));
        }
        free(tbt.S); free(tbt.C); free(tbt.idx);
    }

    /* Spektrum düzeltme: SR(P) uzun periyotlara doğru yükselir (daha çok faz denemesi, daha az
     * geçiş). Her SPEKTRUM_ADIM frekansta bir, ±SPEKTRUM_YARIM komşunun medyanı alınır; aradaki
     * değerler doğrusal ara değerlenir ve SR'den çıkarılır. argmax ve SDE düzeltilmiş spektrumdan.
     * TODO(OpenMP) [iç paralellik]: q döngüsü bağımsızdır; tampon thread'e özel olmalı. */
    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = malloc((size_t)na * sizeof(double));
    double *srd = malloc((size_t)nf * sizeof(double));
    #pragma omp parallel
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
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nf; k++) {
        int q = k / SPEKTRUM_ADIM;
        double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
        srd[k] = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
    }
    free(med);

    /* En iyi periyot = argmax SR (eşitlikte küçük k kazanır) ve SDE için ortalama/std.
     * TODO(OpenMP) [reduction]: toplamlar reduction(+:...), argmax için kullanıcı tanımlı
     * reduction (declare reduction) ya da thread-yerel en iyi + birleştirme. */
    EnIyi en = { srd[0], 0 };
    double top = 0.0, top2 = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:top, top2) reduction(argmax:en)
    for (int k = 0; k < nf; k++) {
        top += srd[k]; top2 += srd[k] * srd[k];
        if (srd[k] > en.v) { en.v = srd[k]; en.k = k; }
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

    free(tb.S); free(tb.C); free(tb.idx); free(sr); free(srd); free(tt); free(x);
}

/* ------------------------------------------------------------------ tüm paket */
typedef struct { const Yildiz *y; int m; const Ayar *a; Aday *c; const int *sira; } Is;

static void hepsini_isle_taskloop(void *arg);
static void yildizlari_lpt_sirala(const Yildiz *y, int m, int *sira);
/* Z1 stratejisi (dış parallel for). --dis ile seçilir (Tablo 6 karşılaştırması). */
static void hepsini_isle(void *arg)
{
    Is *is = arg;
    /* TODO(OpenMP) [dış paralellik]: yıldız döngüsü. Yıldızların nokta sayısı 1.000 ile 55.000
     * arasında değişir ve maliyet ~ n × periyot sayısıdır: hangi schedule?
     * İ5: schedule(runtime). Varsayılan dynamic,1 (main'de ayarlanır); OMP_SCHEDULE=static
     * verilirse yeniden derlemeden static ile karşılaştırılabilir. */
    #pragma omp parallel for schedule(runtime)
    for (int k = 0; k < is->m; k++) {
        int i = is->sira ? is->sira[k] : k;            
        yildiz_ara(&is->y[i], is->a, &is->c[i]);
    }
}

/* Z2 stratejisi (yalnız iç paralellik). --ic ile seçilir (Tablo 2 "İç (periyot)" sütunu):
 * yıldızlar sırayla işlenir, her yıldızın periyot döngüsü yildiz_ara içindeki paralel
 * bölgeyle tüm thread'lere bölünür. */
static void hepsini_isle_ic(void *arg)
{
    Is *is = arg;
    for (int k = 0; k < is->m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);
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
       "  --ref DOSYA     sonucu referans CSV ile karşılaştır (dogru sütunu)\n"
        "  --lpt           yıldızları tahmini maliyete (n × T) göre azalan sırada dağıt (İ2)\n"
        "  --dis           yalnız dış paralellik (Z1, dynamic,1); varsayılan taskloop (Z4)\n"
        "                  (--dis ile OMP_SCHEDULE=static verilirse static dağıtım, İ5)\n"
        "  --ic            yalnız iç paralellik (Z2): yıldızlar sırayla, periyot döngüsü paralel\n"
        "  --seri-detrend  İ4 öncesi seri detrend (Tablo 5 karşılaştırması)\n", p);
    exit(1);
}

int main(int argc, char **argv)
{
    const char *giris = NULL, *cikis = NULL, *ref = NULL;
    int olc = 0, lpt = 0, dis = 0, ic = 0;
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
        else if (!strcmp(argv[i], "--lpt")) lpt = 1;
        else if (!strcmp(argv[i], "--dis")) dis = 1;
        else if (!strcmp(argv[i], "--ic")) ic = 1;
        else if (!strcmp(argv[i], "--seri-detrend")) a.seri_detrend = 1;
        else kullanim(argv[0]);
    }
    if (!giris || !cikis || (dis && ic)) kullanim(argv[0]);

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
    if (m <= 0) { fprintf(stderr, "%s: pakette yıldız yok\n", giris); return 1; }
    long long npt = 0;
    for (int k = 0; k < m; k++) npt += y[k].n;
    fprintf(stderr, "%s: %d yıldız, %lld nokta, p = %d\n", giris, m, npt, omp_get_max_threads());

    Aday *c = calloc(m, sizeof *c);
     /* İ2: --lpt verilirse yıldızlar tahmini maliyete (n × T) göre azalan sırada dağıtılır.
     * Sıralama tek seferliktir ve ölçülen bölgenin dışındadır (birkaç yüz yıldız için ihmal edilebilir). */
    int *sira = NULL;
    if (lpt) {
        sira = malloc((size_t)m * sizeof *sira);
        yildizlari_lpt_sirala(y, m, sira);
    }
    Is is = { y, m, &a, c, sira };

    /* Varsayılan: Z4 (tek takım + taskloop). --dis: yalnız dış parallel for (Z1), iç paralel
     * bölge tek thread ile çalışır. --ic: yalnız iç paralellik (Z2). Hiçbirinde iç içe paralel
     * bölge açılmaz: toplam thread sayısı her zaman p'dir. */
    void (*isle)(void *) = dis ? hepsini_isle : ic ? hepsini_isle_ic : hepsini_isle_taskloop;
    omp_set_max_active_levels(1);
    /* İ5: dış döngü schedule(runtime) kullanır. OMP_SCHEDULE verilmemişse önceki davranış
     * (dynamic,1) korunur. */
    if (!getenv("OMP_SCHEDULE")) omp_set_schedule(omp_sched_dynamic, 1);
    double sure;
    if (olc) {
        sure = bench_olc(isle, &is);
    } else {
        double t0 = omp_get_wtime();
        isle(&is);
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
    free(y); free(c); free(sira);
    return dogru ? 0 : 2;
}


/* ------------------------------------------------------------------ taskloop stratejisi (Z4 Kazanan) */
/* Tek takım, toplam p thread. Yıldızlar dynamic,1 ile dağıtılır; her yıldızın detrend ve periyot
 * döngüsü taskloop ile görevlere bölünür. Yıldızı kalmayan thread döngü sonundaki bariyerde
 * beklerken bu görevleri çalıştırır, böylece uzun yıldız paylaşılır. İç içe paralel bölge
 * açılmaz (aşırı abonelik yok).
 * Görev sayısı: yıldız başına en çok 8p. libgomp kuyrukta 64p'den çok görev varsa yenilerini
 * hemen (seri) çalıştırdığı için aynı anda işlenen yıldızların toplamı 48p'de tutulur. */
static void hepsini_isle_taskloop(void *arg)
{
    Is *is = arg;
    Ayar a = *is->a;
    int p = omp_get_max_threads(), es = is->m < p ? is->m : p;   /* es: aynı anda işlenen yıldız */
    a.gorev = 48 * p / es < 8 * p ? 48 * p / es : 8 * p;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < is->m; k++) {
        int i = is->sira ? is->sira[k] : k;
        yildiz_ara(&is->y[i], &a, &is->c[i]);
    }
}

/* ------------------------------------------------------------------ İ2: LPT sıralaması */
/* Bir yıldızın maliyeti ~ nokta sayısı × deneme periyodu sayısı. izgara()'da frekans adımı
 * kutu / (2 T) olduğundan periyot sayısı gözlem süresi T ile orantılıdır: maliyet ~ n × T. */
typedef struct { int idx; double maliyet; } Maliyet;

static double yildiz_maliyet(const Yildiz *y)
{
    double T = y->n > 1 ? y->t[y->n - 1] - y->t[0] : 0.0;
    return (double)y->n * T;
}

/* Azalan maliyet; eşit maliyette dosya sırası (sonuç her koşuda aynı sırayı verir). */
static int maliyet_karsilastir(const void *p, const void *q)
{
    const Maliyet *a = p, *b = q;
    if (a->maliyet != b->maliyet) return a->maliyet < b->maliyet ? 1 : -1;
    return a->idx - b->idx;
}

/* sira[k]: k'ıncı dağıtılacak yıldızın indeksi (en pahalı önce). */
static void yildizlari_lpt_sirala(const Yildiz *y, int m, int *sira)
{
    Maliyet *ml = malloc((size_t)m * sizeof *ml);
    for (int i = 0; i < m; i++) ml[i] = (Maliyet){ i, yildiz_maliyet(&y[i]) };
    qsort(ml, (size_t)m, sizeof *ml, maliyet_karsilastir);
    for (int i = 0; i < m; i++) sira[i] = ml[i].idx;
    free(ml);
}




