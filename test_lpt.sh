#!/bin/bash
cd ~/openmp-exoplanet-hunt-grup09/kod

echo "=== İ2 LPT TESTİ ==="
make -B bls_paralel YONTEM=lpt
echo "--- LPT vs dynamic,1 (G2-karisik) ---"
OMP_NUM_THREADS=8 ./bls_paralel -i G2-karisik.lcb -o /dev/null --olc 2>&1 | grep -E "(süre|yıldız/s|yöntem)"
echo ""
echo "--- taskloop + OMP_MAX_ACTIVE_LEVELS=2 (G2-karisik) ---"
OMP_NUM_THREADS=8 ./bls_paralel -i G2-karisik.lcb -o /dev/null --olc 2>&1 | grep -E "(süre|yıldız/s|yöntem)"
echo ""
echo "--- LPT + OMP_MAX_ACTIVE_LEVELS=2 (G3-uzun) ---"
OMP_MAX_ACTIVE_LEVELS=2 OMP_NUM_THREADS=8 ./bls_paralel -i G3-uzun.lcb -o /dev/null --olc 2>&1 | grep -E "(süre|yıldız/s|yöntem)"
