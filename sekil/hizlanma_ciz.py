"""hizlanma_ciz.py — bench.h ölçümlerinden hızlanma grafiği (S = T_seri / T_p).

Çalıştırma (depo kökünden):
    python3 sekil/hizlanma_ciz.py                                  # sonuc/olcumler.csv -> sekil/hizlanma.png
    python3 sekil/hizlanma_ciz.py --olcum sonuc/olcumler_clang.csv -o sekil/hizlanma_clang.png
    python3 sekil/hizlanma_ciz.py --pfiz 16                        # P_fiz'e dikey çizgi

Her girdi (G1, G2, G3) ayrı panelde çizilir. Her (girdi, yöntem, p) için birden çok satır
varsa medyan alınır; dogru = 0 olan satırlar atlanır (degerlendir.py ile aynı kural).
T_seri, aynı girdinin "seri" satırıdır; seri ölçümü olmayan girdi çizilmez.
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Tablo 2'deki stratejiler: yöntem adı -> (etiket, işaretçi, çizgi)
VARSAYILAN = {
    "dis_static":  ("Dış, static",        "s", ":"),
    "dis_dinamik": ("Dış, dynamic,1",     "o", "--"),
    "ic":          ("İç (periyot)",       "^", "-."),
    "taskloop":    ("Son strateji (Z4)",  "D", "-"),
}
ISARET = "osD^vP*Xh"


def oku(yol):
    sure = defaultdict(list)
    with open(yol, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("dogru", "1") != "1":
                continue
            girdi = r["girdi"][:-4] if r["girdi"].endswith(".lcb") else r["girdi"]
            sure[(girdi, r["yontem"], int(r["p"]))].append(float(r["sure_s"]))
    return {k: sorted(v)[len(v) // 2] for k, v in sure.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--olcum", default="sonuc/olcumler.csv", help="bench.h CSV dosyası")
    ap.add_argument("-o", "--cikti", default="sekil/hizlanma.png", help="PNG dosyası (yanına .svg de yazılır)")
    ap.add_argument("--yontem", nargs="+", help="çizilecek yöntemler (varsayılan: Tablo 2 stratejileri)")
    ap.add_argument("--girdi", nargs="+", help="çizilecek girdiler (varsayılan: seri ölçümü olan hepsi)")
    ap.add_argument("--pfiz", type=int, help="P_fiz (dikey kesikli çizgi)")
    ap.add_argument("--baslik", default="", help="şekil başlığı (ör. 'gcc 13.3, 16 çekirdek')")
    a = ap.parse_args()

    if not os.path.exists(a.olcum):
        sys.exit(f"{a.olcum} bulunamadı")
    med = oku(a.olcum)
    yontemler = a.yontem or list(VARSAYILAN)
    girdiler = a.girdi or sorted({g for (g, y, p) in med if y == "seri"})
    if not girdiler:
        sys.exit("seri ölçümü olan girdi yok: hızlanma hesaplanamaz")

    fig, eksen = plt.subplots(1, len(girdiler), figsize=(4.2 * len(girdiler), 3.8), squeeze=False)
    for ax, g in zip(eksen[0], girdiler):
        tser = med.get((g, "seri", 1))
        if tser is None:
            print(f"uyarı: {g} için seri ölçüm yok, panel boş", file=sys.stderr)
            continue
        pmax = 1
        for i, y in enumerate(yontemler):
            nokta = sorted((p, tser / t) for (gg, yy, p), t in med.items() if gg == g and yy == y)
            if not nokta:
                continue
            etiket, isaret, cizgi = VARSAYILAN.get(y, (y, ISARET[i % len(ISARET)], "-"))
            ps, ss = zip(*nokta)
            ax.plot(ps, ss, marker=isaret, linestyle=cizgi, label=etiket)
            pmax = max(pmax, max(ps))
            print(f"{g:12s} {y:18s} " + "  ".join(f"p={p}:S={s:.2f}" for p, s in nokta))
        ax.plot([1, pmax], [1, pmax], color="gray", linewidth=0.8, label="ideal (S = p)")
        if a.pfiz:
            ax.axvline(a.pfiz, color="gray", linestyle="--", linewidth=0.8)
            ax.text(a.pfiz, 1, " P_fiz", color="gray", fontsize=8, va="bottom")
        ax.set_xscale("log", base=2)
        ax.set_xticks(sorted({p for (gg, yy, p) in med if gg == g}))
        ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.set_title(f"{g}  (T_seri = {tser:.2f} s)", fontsize=10)
        ax.set_xlabel("thread sayısı p")
        ax.set_ylabel("hızlanma S")
        ax.grid(True, linewidth=0.3)
        ax.legend(fontsize=8)
    if a.baslik:
        fig.suptitle(a.baslik)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.cikti) or ".", exist_ok=True)
    fig.savefig(a.cikti, dpi=150)
    fig.savefig(os.path.splitext(a.cikti)[0] + ".svg")
    print(f"yazıldı: {a.cikti}")


if __name__ == "__main__":
    main()
