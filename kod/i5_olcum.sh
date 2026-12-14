#!/bin/bash
# İ5 - Thread bağlama ve donanım ölçümü. Sunucuda iş kuyruğu üzerinden TEK İŞ olarak çalıştırılır.
#
#   cd kod && bash i5_olcum.sh
#
# Ölçülenler: OMP_PLACES ∈ {cores, threads} × OMP_PROC_BIND ∈ {close, spread} × p ∈ {P_fiz, P_mant}
#             × girdi ∈ {G1, G2, G3} × yöntem ∈ {taskloop (Z4), dış dynamic,1, dış static}.
# Çıktılar (sonuc/ klasörüne):
#   i5_ortam.txt       işlemci, çekirdek türleri (P/E), NUMA, derleyici bilgisi (Tablo 1 için)
#   i5_olcumler.csv    bench.h kayıtları (places ve bind sütunları bench.h tarafından yazılır)
#
# Ortam değişkenleriyle değiştirilebilir:
#   P_FIZ, P_MANT   thread sayıları (verilmezse lscpu'dan bulunur)
#   GIRDILER        ölçülecek girdiler (varsayılan "G1-ffi G2-karisik G3-uzun")
#   CC              derleyici (varsayılan gcc)
#   SONUC           çıktı klasörü (varsayılan ../sonuc)
set -euo pipefail
cd "$(dirname "$0")"

CC=${CC:-gcc}
GIRDILER=${GIRDILER:-"G1-ffi G2-karisik G3-uzun"}
SONUC=${SONUC:-../sonuc}
mkdir -p "$SONUC"
CSV=$SONUC/i5_olcumler.csv
ORTAM=$SONUC/i5_ortam.txt

# ------------------------------------------------------------------ donanım bilgisi (Tablo 1)
if command -v lscpu >/dev/null; then
    SOKET=$(lscpu | awk -F: '/^Socket\(s\)/ {gsub(/ /,"",$2); print $2}')
    CEKIRDEK=$(lscpu | awk -F: '/^Core\(s\) per socket/ {gsub(/ /,"",$2); print $2}')
    P_FIZ=${P_FIZ:-$((SOKET * CEKIRDEK))}
fi
P_MANT=${P_MANT:-$(nproc 2>/dev/null || sysctl -n hw.logicalcpu)}
P_FIZ=${P_FIZ:-$P_MANT}

{
    echo "=== tarih: $(date -Iseconds 2>/dev/null || date)   makine: $(hostname)"
    echo "=== P_fiz = $P_FIZ   P_mant = $P_MANT"
    echo; echo "=== lscpu";                         lscpu 2>/dev/null || echo "(lscpu yok)"
    echo; echo "=== lscpu -e (çekirdek başına; MAXMHZ farkı P/E çekirdeklerini gösterir)"
    lscpu -e=CPU,CORE,SOCKET,NODE,MAXMHZ 2>/dev/null || echo "(lscpu -e yok)"
    echo; echo "=== numactl -H";                     numactl -H 2>/dev/null || echo "(numactl yok)"
    echo; echo "=== derleyici";                      $CC --version | head -1
} > "$ORTAM"
echo "donanım bilgisi: $ORTAM  (P_fiz=$P_FIZ, P_mant=$P_MANT)"

# ------------------------------------------------------------------ girdiler ve seri referanslar
make -s veri
for g in $GIRDILER; do
    [ -f "${g}_seri.csv" ] || make -s CC="$CC" ref
done

# ------------------------------------------------------------------ derleme
# Yöntem adı bench.h'nin "yontem" sütununa derleme sırasında yazılır; üç ad için üç ikili.
# dış dynamic ile dış static aynı koddur, OMP_SCHEDULE ile ayrılır (schedule(runtime)).
for ad in taskloop dis_dinamik dis_static; do
    $CC -O3 -march=native -fopenmp -Wall -I../ortak -DYONTEM_ADI=\"$ad\" \
        -o "bls_i5_$ad" bls_paralel.c -lm
done

# ------------------------------------------------------------------ ölçüm
calistir() {   # $1 = yöntem adı, $2... = ek seçenekler
    local ad=$1; shift
    OMP_NUM_THREADS=$p OMP_PLACES=$pl OMP_PROC_BIND=$bd BENCH_CSV=$CSV \
        "./bls_i5_$ad" -i "$g.lcb" -o /dev/null --olc --ref "${g}_seri.csv" "$@" 2>&1 \
        | awk -v k="p=$p $pl/$bd $ad $g" '/uyumlu|süre/ {printf "%s  %s\n", k, $0}'
}

for p in $(echo "$P_FIZ $P_MANT" | tr ' ' '\n' | sort -un); do
    for pl in cores threads; do
        for bd in close spread; do
            for g in $GIRDILER; do
                calistir taskloop
                calistir dis_dinamik --dis
                OMP_SCHEDULE=static calistir dis_static --dis
            done
        done
    done
done

rm -f bls_i5_taskloop bls_i5_dis_dinamik bls_i5_dis_static
echo "bitti: $CSV"
