#!/bin/bash
# Nihai ölçüm betiği (OLCUM_KURALLARI.md). kod/ klasöründen:  bash olcum.sh
# - Her derleyici (GCC, Clang) için seri ve nihai paralel sürüm derlenir.
# - Her girdi için önce seri ölçülür (OMP_NUM_THREADS=1); çıktısı o derleyicinin seri referansıdır.
# - Paralel sürüm p = 1, 2, 4, ..., P_fiz, P_mant ile ölçülür ve bu referansla karşılaştırılır.
# - Seri ve paralel koşularda bağlama aynıdır: OMP_PLACES=cores OMP_PROC_BIND=close.
# - Satırları bench.h (--olc) yazar: BENCH_CSV, varsayılan ../sonuc/olcumler.csv.
# Ayarlar: DERLEYICILER="gcc clang"  GIRDILER="G1-ffi G2-karisik G3-uzun"
set -u
cd "$(dirname "$0")" || exit 1

export OMP_PLACES=cores OMP_PROC_BIND=close
export BENCH_CSV=${BENCH_CSV:-../sonuc/olcumler.csv}
mkdir -p "$(dirname "$BENCH_CSV")"
DERLEYICILER=${DERLEYICILER:-"gcc clang"}
GIRDILER=${GIRDILER:-"G1-ffi G2-karisik G3-uzun"}

# Topoloji (rapordaki Tablo 1 için)
echo "===== TOPOLOJI"
lscpu | grep -E 'Model name|Socket|Core|Thread|NUMA node\(s\)'
P_FIZ=$(lscpu -p=CORE,SOCKET | grep -v '^#' | sort -u | wc -l)
P_MANT=$(nproc)
PLER=$( { p=1; while [ $p -lt $P_FIZ ]; do echo $p; p=$((p*2)); done; echo $P_FIZ; echo $P_MANT; } | sort -n -u )
echo "P_fiz=$P_FIZ P_mant=$P_MANT p listesi:" $PLER

for g in $GIRDILER; do make -s $g.lcb || exit 1; done
ONCE=$( [ -f "$BENCH_CSV" ] && wc -l < "$BENCH_CSV" || echo 1 )

for cc in $DERLEYICILER; do
    echo "===== DERLEYICI $cc"
    $cc --version | head -n 1
    if ! make -B -s bls_seri CC=$cc || ! make -B -s bls_paralel CC=$cc; then
        echo "$cc ile derlenemedi, atlanıyor (Clang için libomp-dev gerekir)"; continue
    fi
    for g in $GIRDILER; do
        ref=${g}_${cc}_seri.csv
        echo "--- $g seri"
        OMP_NUM_THREADS=1 ./bls_seri -i $g.lcb -o $ref --olc
        for p in $PLER; do
            echo "--- $g paralel p=$p"
            OMP_NUM_THREADS=$p ./bls_paralel -i $g.lcb -o /tmp/olcum_paralel.csv --ref $ref --olc
        done
    done
done

YENI=$(tail -n +$((ONCE + 1)) "$BENCH_CSV")
echo "===== OZET: $(echo "$YENI" | grep -c .) yeni satır, yanlış (dogru=0): $(echo "$YENI" | grep -c ',0,[^,]*,[^,]*$')"
