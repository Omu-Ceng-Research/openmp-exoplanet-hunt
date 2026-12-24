#!/bin/bash
# Sunucuda alınacak tüm ölçümler. İş kuyruğuna TEK İŞ olarak gönderilir (ya da doğrudan):
#
#   cd kod && bash sunucu_olcum.sh
#
# Önce gcc ile tüm adımlar, ardından (kuruluysa) clang ile tablo ölçümleri alınır.
# Tek derleyici için: CC=gcc bash sunucu_olcum.sh  ya da  CC=clang bash sunucu_olcum.sh
#
# Gerekenler:
#   - Depo "git clone" ile alınmalı (ZIP olmaz: İ1 öncesi sürüm git geçmişinden derlenir).
#   - grup09.lcb ve toi.csv kod/ klasöründe olmalı; başka yerdeyse: VERI=/klasör bash sunucu_olcum.sh
#
# Yarıda kesilirse aynı komutla yeniden çalıştırılır: olcumler.csv'de zaten bulunan
# (yöntem, girdi, p) ölçümleri ve biten adımlar atlanır.
#
# Sıra (en önemli ölçümler önce; sunucu süresi sınırlı olduğu için):
#   1. ortam bilgisi                         -> sonuc/ortam.txt               (Tablo 1)
#   2. seri ölçüm, G1-G3 (her biri bir kez)  -> sonuc/olcumler.csv            (Tablo 2)
#   3. p = P_fiz: tüm stratejiler, G1-G3     -> sonuc/olcumler.csv            (Tablo 3, 4, 6)
#   4. gerçek dilim grup09.lcb (varsa, 1 kez) -> sonuc/adaylar_grup09_s61.csv  (Tablo 8)
#   5. diğer p değerleri, Tablo 2 stratejileri                                (Tablo 2, 5)
#   6. D kümesi ve sınıf provası süreleri (seri referansla karşılaştırılır)   (Tablo 7, 8)
#      --onbin 10 sonucu değiştirdiği için referanssızdır -> sonuc/onbin_olcumler.csv
#   7. İ5 (i5_olcum.sh)                      -> sonuc/i5_*.{txt,csv}
#   8. özet tablo                            -> sonuc/hizlanma_tablosu.txt
#   Vektörleştirme raporu (İ1)               -> sonuc/i1_vec.txt
#   (clang ile: 4, 6 ve 7. adımlar atlanır; dosyalar _clang ekiyle yazılır)
#
# Stratejiler (yöntem adı = bench.h "yontem" sütunu):
#   seri              bls_seri
#   dis_static        --dis, OMP_SCHEDULE=static          (Z1)
#   dis_dinamik       --dis, dynamic,1                    (Z1)
#   dis_guided        --dis, OMP_SCHEDULE=guided          (Tablo 6, yalnız P_fiz)
#   dis_lpt           --dis --lpt                         (İ2, yalnız P_fiz)
#   ic                --ic, chunk = CHUNK_IC (32)         (Z2)
#   taskloop_simdsiz  İ1 öncesi sürüm (commit 4110577)    (Z4, yalnız P_fiz)
#   ic_seridetrend    --ic --seri-detrend, yalnız G3      (Tablo 5, İ4 öncesi)
#   taskloop          son strateji (Z4 + İ1)
#
# Ortam değişkenleriyle değiştirilebilir:
#   P_FIZ, P_MANT  thread sayıları (verilmezse lscpu/nproc ile bulunur)
#   GIRDILER       varsayılan "G1-ffi G2-karisik G3-uzun"
#   CC             verilirse yalnız o derleyici (varsayılan: gcc, sonra clang)
#   VERI           grup09.lcb ve toi.csv'nin klasörü (varsayılan: kod/)
#   VERISIZ=1      gerçek veri olmadan da çalış (4. adım atlanır)
#   SONUC          çıktı klasörü (varsayılan ../sonuc)
#   ATLA_I5=1      İ5 adımını atla
set -uo pipefail
cd "$(dirname "$0")"

TEK_DERLEYICI=${CC:-}          # boşsa gcc bittikten sonra clang da çalıştırılır
CC=${CC:-gcc}
VERI=${VERI:-.}
GIRDILER=${GIRDILER:-"G1-ffi G2-karisik G3-uzun"}
SONUC=${SONUC:-../sonuc}
mkdir -p "$SONUC"
SONUC=$(cd "$SONUC" && pwd)
# gcc -> olcumler.csv; başka derleyici -> olcumler_<derleyici>.csv
# (degerlendir.py ölçümleri derleyiciye göre ayırmadığı için dosyalar ayrı tutulur)
if [ "$CC" = gcc ]; then EK=""; else EK="_$(basename "$CC")"; fi
CSV=$SONUC/olcumler$EK.csv
LOG=$SONUC/sunucu_log$EK.txt
exec > >(tee -a "$LOG") 2>&1

# Ölçüm kuralları, madde 6: varsayılan bağlama
export OMP_PLACES=cores OMP_PROC_BIND=close
export BENCH_CSV=$CSV

adim() { echo; echo "=== $(date '+%H:%M:%S')  $*"; }

# ------------------------------------------------------------------ ön denetim (ölçüme başlamadan)
SIMDSIZ=4110577                # İ1 öncesi sürüm (Tablo 6)
if ! git cat-file -e "$SIMDSIZ:kod/bls_paralel.c" 2>/dev/null; then
    echo "HATA: $SIMDSIZ commit'i yok. Depo ZIP ya da --depth ile değil, tam 'git clone' ile alınmalı."; exit 1
fi
if [ "$CC" = gcc ] && [ "${VERISIZ:-0}" != 1 ]; then
    for d in grup09.lcb toi.csv; do
        [ -f "$VERI/$d" ] || { echo "HATA: $d bulunamadı (aranan klasör: $(cd "$VERI" 2>/dev/null && pwd || echo "$VERI"))."
            echo "      Dosyayı kod/ klasörüne koyun ya da VERI=/klasör verin. Gerçek veri olmadan: VERISIZ=1"; exit 1; }
    done
fi

# ------------------------------------------------------------------ 1. ortam (Tablo 1)
if command -v lscpu >/dev/null; then
    SOKET=$(lscpu | awk -F: '/^Socket\(s\)/ {gsub(/ /,"",$2); print $2}')
    CEKIRDEK=$(lscpu | awk -F: '/^Core\(s\) per socket/ {gsub(/ /,"",$2); print $2}')
    [ -n "$SOKET" ] && [ -n "$CEKIRDEK" ] && P_FIZ=${P_FIZ:-$((SOKET * CEKIRDEK))}
fi
P_MANT=${P_MANT:-$(nproc 2>/dev/null || sysctl -n hw.logicalcpu)}
P_FIZ=${P_FIZ:-$P_MANT}

# p listesi: 1, 2, 4, 8, ... (P_fiz'den küçük), P_fiz, P_mant
P_LISTE="1"
for ((q = 2; q < P_FIZ; q *= 2)); do P_LISTE="$P_LISTE $q"; done
P_LISTE=$(echo "$P_LISTE $P_FIZ $P_MANT" | tr ' ' '\n' | sort -un | tr '\n' ' ')

adim "ortam bilgisi  (P_fiz=$P_FIZ, P_mant=$P_MANT, p: $P_LISTE)"
{
    echo "tarih: $(date)   makine: $(hostname)"
    echo "P_fiz = $P_FIZ   P_mant = $P_MANT   OMP_PLACES=$OMP_PLACES OMP_PROC_BIND=$OMP_PROC_BIND"
    echo "derleme: $CC -O3 -march=native -fopenmp   tekrar: bench.h (1 ısınma + 5 tekrar, medyan)"
    echo; echo "--- lscpu";   lscpu 2>/dev/null || echo "(lscpu yok)"
    echo; echo "--- lscpu -e (MAXMHZ farkı P/E çekirdeklerini gösterir)"
    lscpu -e=CPU,CORE,SOCKET,NODE,MAXMHZ 2>/dev/null || echo "(lscpu -e yok)"
    echo; echo "--- numactl -H"; numactl -H 2>/dev/null || echo "(numactl yok)"
    echo; echo "--- derleyiciler"
    $CC --version | head -1
    command -v clang >/dev/null && clang --version | head -1
} > "$SONUC/ortam$EK.txt"

# ------------------------------------------------------------------ hazırlık
adim "veri, seri referanslar, derleme"
make -s veri
make -s -B CC="$CC" bls_seri   # -B: önceki derleyicinin ikilisi kullanılmasın
for g in $GIRDILER; do [ -f "${g}_seri.csv" ] || ./bls_seri -i "$g.lcb" -o "${g}_seri.csv"; done

IKILI=$(mktemp -d)
trap 'rm -rf "$IKILI"' EXIT
derle() {   # $1 = yöntem adı, $2 = kaynak dosya
    $CC -O3 -march=native -fopenmp -I../ortak -DYONTEM_ADI=\"$1\" -o "$IKILI/$1" "$2" -lm || exit 1
}
for ad in dis_static dis_dinamik dis_guided dis_lpt ic ic_seridetrend taskloop taskloop_onbin10; do
    derle $ad bls_paralel.c
done
git show "$SIMDSIZ:kod/bls_paralel.c" > "$IKILI/simdsiz.c" || exit 1
derle taskloop_simdsiz "$IKILI/simdsiz.c"

# İ1: vektörleştirme raporu, yalnız bls_periyot() satırları
if $CC --version | grep -qi clang; then VEC="-Rpass=loop-vectorize -Rpass-missed=loop-vectorize"
else VEC="-fopt-info-vec-optimized-missed"; fi
ILK=$(grep -n '^static double bls_periyot' bls_paralel.c | cut -d: -f1)
SON=$(grep -n '^static void ozellikler' bls_paralel.c | cut -d: -f1)
# shellcheck disable=SC2086
$CC -O3 -march=native -fopenmp $VEC -I../ortak -c -o "$IKILI/vec.o" bls_paralel.c 2>&1 \
    | awk -F: -v a="$ILK" -v b="$SON" '$1 == "bls_paralel.c" && $2 >= a && $2 < b && /vectorized|vectorize loop/' \
    | sort -u | sort -s -t: -k2,2n > "$SONUC/i1_vec$EK.txt"

# ------------------------------------------------------------------ ölçüm yardımcıları
var_mi() {  # $1 = yöntem, $2 = girdi dosyası, $3 = p  -> CSV'de varsa 0
    [ -f "$CSV" ] && grep -q ",$1,$(basename "$2"),$3," "$CSV"
}
olc() {     # $1 = yöntem, $2 = girdi adı (uzantısız), $3 = p, $4... = ek seçenekler
    local ad=$1 g=$2 p=$3; shift 3
    var_mi "$ad" "$g.lcb" "$p" && return
    local ref=(); [ -z "${REFSIZ:-}" ] && [ -f "${g}_seri.csv" ] && ref=(--ref "${g}_seri.csv")
    local ortam=(); case $ad in
        dis_static) ortam=(OMP_SCHEDULE=static) ;;
        dis_guided) ortam=(OMP_SCHEDULE=guided) ;;
    esac
    env ${ortam[@]+"${ortam[@]}"} OMP_NUM_THREADS=$p "$IKILI/$ad" -i "$g.lcb" -o /dev/null --olc ${ref[@]+"${ref[@]}"} "$@" 2>&1 \
        | awk -v k="$ad p=$p $g" '/uyumlu|uyumsuz|süre/ {printf "  %-36s %s\n", k, $0}'
}
secenek() { # yöntem adına göre bls_paralel seçenekleri
    case $1 in
        dis_*) echo "--dis" ;;
        ic)    echo "--ic" ;;
    esac
    [ "$1" = dis_lpt ] && echo "--lpt"
}

TABLO2="dis_static dis_dinamik ic taskloop"
TABLO6="dis_guided dis_lpt taskloop_simdsiz"

# ------------------------------------------------------------------ 2. seri
adim "seri ölçüm (G1-G3, her biri bir kez)"
for g in $GIRDILER; do
    var_mi seri "$g.lcb" 1 && continue
    OMP_NUM_THREADS=1 ./bls_seri -i "$g.lcb" -o /dev/null --olc 2>&1 | sed "s/^/  seri $g: /" | grep süre
done

# ------------------------------------------------------------------ 3. p = P_fiz, tüm stratejiler
adim "p = P_fiz = $P_FIZ, tüm stratejiler"
for g in $GIRDILER; do
    for ad in $TABLO2 $TABLO6; do
        # shellcheck disable=SC2046
        olc $ad $g $P_FIZ $(secenek $ad)
    done
done

# ------------------------------------------------------------------ 4. gerçek dilim (bir kez)
if [ "$CC" = gcc ] && [ -f "$VERI/grup09.lcb" ] && [ ! -f "$SONUC/adaylar_grup09_s61.csv" ]; then
    adim "gerçek dilim grup09.lcb (son strateji, p = P_fiz, bir kez)"
    python3 lcb.py "$VERI/grup09.lcb" | tee "$SONUC/dilim_ozet.txt"
    OMP_NUM_THREADS=$P_FIZ "$IKILI/taskloop" -i "$VERI/grup09.lcb" -o "$SONUC/adaylar_grup09_s61.csv" 2>&1 \
        | tee -a "$SONUC/dilim_ozet.txt"
    if [ -f "$VERI/toi.csv" ]; then
        python3 katalog_birlestir.py "$SONUC/adaylar_grup09_s61.csv" --toi "$VERI/toi.csv" -o katalog_grup09.csv \
            | tee -a "$SONUC/dilim_ozet.txt"
    fi
elif [ "$CC" = gcc ] && [ ! -f "$VERI/grup09.lcb" ]; then
    adim "gerçek dilim ATLANDI: grup09.lcb yok (VERISIZ=1)"
fi

# ------------------------------------------------------------------ 5. diğer p değerleri
adim "Tablo 2: p = $P_LISTE"
for p in $P_LISTE; do
    for g in $GIRDILER; do
        for ad in $TABLO2; do
            # shellcheck disable=SC2046
            olc $ad $g $p $(secenek $ad)
        done
    done
done
# Tablo 5: G3, yalnız iç paralellik, İ4 öncesi seri detrend
for p in $P_LISTE; do olc ic_seridetrend G3-uzun $p --ic --seri-detrend; done

# ------------------------------------------------------------------ 6. D kümesi ve prova
if [ "$CC" = gcc ]; then   # tek seferlik: yalnız gcc ile
    adim "D kümesi ve sınıf provası (son strateji, p = P_fiz)"
    [ -f prova_grup09.lcb ] || python3 sentetik_uret.py --yildiz 1700 --grup 09 --toplam 17 -o prova_grup09.lcb \
        --gercek prova_grup09_gercek.csv --toi prova_toi.csv
    # Seri referanslar (ölçüm değildir; dogru sütunu gerçekten denetlensin diye bir kez üretilir)
    PIDLER=()
    for g in D-dogrulama prova_grup09; do
        [ -f "${g}_seri.csv" ] && continue
        env -u OMP_PLACES -u OMP_PROC_BIND ./bls_seri -i "$g.lcb" -o "${g}_seri.csv" 2>/dev/null &
        PIDLER+=($!)
    done
    [ ${#PIDLER[@]} -gt 0 ] && wait "${PIDLER[@]}"
    for g in D-dogrulama prova_grup09; do
        if [ -f "${g}_seri.csv" ]; then olc taskloop $g $P_FIZ
        else echo "  HATA: ${g}_seri.csv üretilemedi, $g ölçülmedi"; fi
    done
    # --onbin sonucu değiştirir, referansla karşılaştırılamaz: ayrı dosyaya yazılır
    ( CSV=$SONUC/onbin_olcumler.csv; export BENCH_CSV=$CSV; REFSIZ=1
      olc taskloop_onbin10 D-dogrulama $P_FIZ --onbin 10 )
fi

# ------------------------------------------------------------------ 7. İ5
if [ "$CC" = gcc ] && [ "${ATLA_I5:-0}" != 1 ] && [ ! -f "$SONUC/i5_olcumler.csv" ]; then
    adim "İ5: thread bağlama (i5_olcum.sh)"
    env -u OMP_PLACES -u OMP_PROC_BIND -u BENCH_CSV CC="$CC" SONUC="$SONUC" P_FIZ=$P_FIZ P_MANT=$P_MANT \
        GIRDILER="$GIRDILER" bash i5_olcum.sh
fi

# ------------------------------------------------------------------ 8. özet
adim "özet: $SONUC/hizlanma_tablosu$EK.txt"
python3 degerlendir.py --olcum "$CSV" > "$SONUC/hizlanma_tablosu$EK.txt"
echo "dogru=0 olan ölçüm sayısı: $(awk -F, 'NR > 1 && $11 == 0' "$CSV" | wc -l)"
adim "bitti ($CC)"

# ------------------------------------------------------------------ 9. clang
if [ -z "$TEK_DERLEYICI" ]; then
    if echo 'int main(void){return 0;}' | clang -fopenmp -x c -o "$IKILI/deneme" - 2>/dev/null; then
        CC=clang SONUC="$SONUC" P_FIZ=$P_FIZ P_MANT=$P_MANT GIRDILER="$GIRDILER" bash "$(basename "$0")"
    else
        adim "clang ATLANDI: kurulu değil ya da OpenMP desteği (libomp) yok"
    fi
fi
