#!/bin/bash
# Nihai paralel programı derleyip çalıştırır. kod/ klasöründen:
#   bash calistir.sh                          G1, G2, G3 + seri referansla doğruluk kontrolü
#   bash calistir.sh DOSYA.lcb [CIKTI.csv]    verilen paketi işler
#     örnek: bash calistir.sh D-dogrulama.lcb ../sonuc/D_adaylar.csv
# DOSYA_seri.csv varsa referansla, DOSYA_gercek.csv varsa geri bulma oranıyla karşılaştırır.
# Thread sayısı OMP_NUM_THREADS ile verilir; verilmezse fiziksel çekirdek sayısı (P_fiz).
set -u
cd "$(dirname "$0")" || exit 1

export OMP_PLACES=${OMP_PLACES:-cores} OMP_PROC_BIND=${OMP_PROC_BIND:-close}
P_FIZ=$(lscpu -p=CORE,SOCKET | grep -v '^#' | sort -u | wc -l)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-$P_FIZ}

make -B bls_paralel || exit 1          # Makefile'daki nihai seçeneklerle

if [ $# -eq 0 ]; then
    make G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb || exit 1
    [ -f G1-ffi_seri.csv ] && [ -f G2-karisik_seri.csv ] && [ -f G3-uzun_seri.csv ] || make ref || exit 1
    set -- G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb
    TEK=0
else
    TEK=1
fi

echo "p=$OMP_NUM_THREADS OMP_PLACES=$OMP_PLACES OMP_PROC_BIND=$OMP_PROC_BIND"
HATA=0
for girdi in "$@"; do
    [ -f "$girdi" ] || { echo "dosya yok: $girdi"; exit 1; }
    ad=${girdi%.lcb}
    if [ $TEK = 1 ]; then cikti=${2:-/tmp/${ad##*/}_paralel.csv}; else cikti=/tmp/${ad}_paralel.csv; fi
    echo "===== $girdi -> $cikti"
    REF=()
    [ -f "${ad}_seri.csv" ] && REF=(--ref "${ad}_seri.csv")
    ./bls_paralel -i "$girdi" -o "$cikti" "${REF[@]}" || HATA=1
    if [ -f "${ad}_gercek.csv" ]; then
        python3 degerlendir.py --aday "$cikti" --gercek "${ad}_gercek.csv" | tail -n 3
    fi
    [ $TEK = 1 ] && break
done
exit $HATA
