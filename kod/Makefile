# Ötegezegen avı: seri referans BLS ve veri üreticiler.
# Ortak ölçüm düzeneği ortak/bench.h (değiştirmeden) kullanılır.
CC      ?= gcc
CFLAGS  ?= -O3 -march=native -fopenmp -Wall -Wextra
BENCH   := ../ortak
PY      ?= python3

all: bls_seri bls_paralel

bls_seri: bls_seri.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -o $@ $< -lm

# ---------------------------------------------------------------- paralel sürüm (grup 01)
# Tüm stratejiler tek kaynaktan (bls_paralel.c) -DSTRATEJI=... ile derlenir.
# 1 = dış (schedule SCHED_TUR), 2 = dış LPT + dynamic,1, 3 = yalnız iç,
# 4 = iç içe parallel for, 5 = task + taskloop (son strateji)
PAR = $(CC) $(CFLAGS) -I$(BENCH) -o $@ bls_paralel.c -lm

bls_paralel: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=5 -DYONTEM_ADI=\"son_task_taskloop\"
bls_dis_static: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=1 -DSCHED_TUR=omp_sched_static -DSCHED_CHUNK=0 -DYONTEM_ADI=\"dis_static\"
bls_dis_dyn: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=1 -DSCHED_TUR=omp_sched_dynamic -DSCHED_CHUNK=1 -DYONTEM_ADI=\"dis_dynamic1\"
bls_dis_guided: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=1 -DSCHED_TUR=omp_sched_guided -DSCHED_CHUNK=0 -DYONTEM_ADI=\"dis_guided\"
bls_dis_lpt: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=2 -DYONTEM_ADI=\"dis_lpt_dynamic1\"
bls_ic: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=3 -DYONTEM_ADI=\"ic_periyot\"
bls_icice: bls_paralel.c $(BENCH)/bench.h
	$(PAR) -DSTRATEJI=4 -DYONTEM_ADI=\"ic_ice\"

STRATEJILER = bls_paralel bls_dis_static bls_dis_dyn bls_dis_guided bls_dis_lpt bls_ic bls_icice
stratejiler: $(STRATEJILER)

# ---------------------------------------------------------------- sentetik girdiler
# Depoya konmaz; her makinede aynı tohumla aynı dosya üretilir.
veri: kucuk.lcb G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb D-dogrulama.lcb

kucuk.lcb:          # geliştirme için, birkaç saniye
	$(PY) sentetik_uret.py --yildiz 6 --tohum 7 --kadans 10 -o $@ --gercek kucuk_gercek.csv
G1-ffi.lcb:         # 64 kısa yıldız (30 dk FFI, 1 sektör)
	$(PY) sentetik_uret.py --yildiz 64 --tohum 11 --kadans 30 --sektor 1 -o $@ --gercek G1-ffi_gercek.csv
G2-karisik.lcb:     # 8 yıldız, karışık kadans ve sektör sayısı
	$(PY) sentetik_uret.py --yildiz 8 --tohum 3 -o $@ --gercek G2-karisik_gercek.csv
G3-uzun.lcb:        # tek uzun yıldız (2 dk, 3 sektör)
	$(PY) sentetik_uret.py --yildiz 1 --tohum 5 --kadans 2 --sektor 3 -o $@ --gercek G3-uzun_gercek.csv
D-dogrulama.lcb:    # 240 yıldız, geri bulma oranı ve katalog provası için
	$(PY) sentetik_uret.py --yildiz 240 --tohum 2026 -o $@ --gercek D-dogrulama_gercek.csv --toi D-dogrulama_toi.csv

# ---------------------------------------------------------------- seri referans çıktıları
ref: bls_seri G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb
	./bls_seri -i G1-ffi.lcb -o G1-ffi_seri.csv
	./bls_seri -i G2-karisik.lcb -o G2-karisik_seri.csv
	./bls_seri -i G3-uzun.lcb -o G3-uzun_seri.csv

# Hızlı duman testi: küçük küme + geri bulma özeti
dogrula: bls_seri kucuk.lcb
	./bls_seri -i kucuk.lcb -o kucuk_seri.csv
	$(PY) degerlendir.py --aday kucuk_seri.csv --gercek kucuk_gercek.csv

clean:
	rm -f bls_seri $(STRATEJILER) *.o

temizle: clean
	rm -f *.lcb *_gercek.csv *_toi.csv *_seri.csv

.PHONY: all veri ref dogrula clean temizle stratejiler