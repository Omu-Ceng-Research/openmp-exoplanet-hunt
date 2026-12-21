import argparse
import csv
import math
from pathlib import Path
from collections import defaultdict
from statistics import median

KOK = Path(__file__).resolve().parent.parent

parser = argparse.ArgumentParser()
parser.add_argument(
    "--girdi",
    type=Path,
    default=KOK / "sonuc" / "olcumler.csv"
)
parser.add_argument(
    "--cikti",
    type=Path,
    default=KOK / "sonuc" / "final_analiz.csv"
)
parser.add_argument(
    "--grafik",
    type=Path,
    default=None,
    help="Grafiklerin kaydedilecegi klasor"
)
parser.add_argument(
    "--markdown",
    type=Path,
    default=None,
    help="Markdown rapor tablolarinin dosyasi"
)
parser.add_argument(
    "--beklenen-p",
    type=int,
    nargs="+",
    default=None,
    help="Beklenen thread sayilari"
)
args = parser.parse_args()

if not args.girdi.is_file():
    raise SystemExit(f"Dosya bulunamadi: {args.girdi}")

gruplar = defaultdict(list)
gecersiz = 0

with args.girdi.open(encoding="utf-8-sig") as f:
    for satir in csv.DictReader(f):
        if satir["dogru"] != "1":
            gecersiz += 1
            continue

        p = int(satir["p"])
        sure = float(satir["sure_s"])

        if p < 1 or not math.isfinite(sure) or sure <= 0:
            gecersiz += 1
            continue

        anahtar = (
            satir["problem"],
            satir["makine"],
            satir["derleyici"],
            satir["girdi"],
            satir["places"],
            satir["bind"],
            satir["yontem"],
            p
        )

        gruplar[anahtar].append(sure)

sureler = {
    anahtar: median(degerler)
    for anahtar, degerler in gruplar.items()
}

referanslar = {
    anahtar[:6]: sure
    for anahtar, sure in sureler.items()
    if anahtar[6] == "seri" and anahtar[7] == 1
}

is_yukleri = {}

for girdi in ("G1-ffi", "G2-karisik", "G3-uzun"):
    dosya = KOK / "kod" / f"{girdi}_seri.csv"

    if not dosya.is_file():
        print(f"UYARI: Aday dosyasi eksik: {dosya}")
        continue

    with dosya.open(encoding="utf-8-sig") as f:
        satirlar = list(csv.DictReader(f))

    yildiz = len(satirlar)
    toplam = sum(
        int(s["n_kullanilan"]) * int(s["n_periyot"])
        for s in satirlar
    )

    is_yukleri[girdi + ".lcb"] = (yildiz, toplam)

is_yukleri = {}

for girdi in ("G1-ffi", "G2-karisik", "G3-uzun"):
    dosya = KOK / "kod" / f"{girdi}_seri.csv"

    if not dosya.is_file():
        print(f"UYARI: Aday dosyasi eksik: {dosya}")
        continue

    with dosya.open(encoding="utf-8-sig") as f:
        satirlar = list(csv.DictReader(f))

    yildiz = len(satirlar)
    toplam = sum(
        int(s["n_kullanilan"]) * int(s["n_periyot"])
        for s in satirlar
    )

    is_yukleri[girdi + ".lcb"] = (yildiz, toplam)

sonuclar = []
eksik = 0

for anahtar, sure in sorted(sureler.items()):
    problem, makine, derleyici, girdi, places, bind, yontem, p = anahtar

    if yontem == "seri":
        continue

    seri = referanslar.get(anahtar[:6])

    if seri is None:
        print(f"UYARI: Seri referans eksik: {anahtar}")
        eksik += 1
        continue

    hizlanma = seri / sure
    verim = hizlanma / p

    e = (
        (1 / hizlanma - 1 / p) / (1 - 1 / p)
        if p > 1 else None
    )

    yildiz, toplam = is_yukleri.get(
        Path(girdi).name, (None, None)
    )

    yildiz, toplam = is_yukleri.get(
        Path(girdi).name, (None, None)
    )

    sonuclar.append({
        "problem": problem,
        "makine": makine,
        "derleyici": derleyici,
        "girdi": girdi,
        "places": places,
        "bind": bind,
        "yontem": yontem,
        "p": p,
        "seri_s": f"{seri:.6f}",
        "sure_s": f"{sure:.6f}",
        "hizlanma": f"{hizlanma:.6f}",
        "verim": f"{verim:.6f}",
        "karp_flatt": f"{e:.6f}" if e is not None else "",
        "yildiz_s": (
            f"{yildiz / sure:.6f}"
            if yildiz is not None else ""
        ),
        "katlama_10e9_s": (
            f"{toplam / sure / 1e9:.6f}"
            if toplam is not None else ""
        ),
        "yildiz_s": (
            f"{yildiz / sure:.6f}"
            if yildiz is not None else ""
        ),
        "katlama_10e9_s": (
            f"{toplam / sure / 1e9:.6f}"
            if toplam is not None else ""
        ),
        "kayit_sayisi": len(gruplar[anahtar])
    })

if not sonuclar:
    raise SystemExit("Hesaplanabilir sonuc bulunamadi.")

args.cikti.parent.mkdir(parents=True, exist_ok=True)

with args.cikti.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(sonuclar[0])
    )
    writer.writeheader()
    writer.writerows(sonuclar)

print(f"Analiz edilen grup: {len(sonuclar)}")
print(f"Gecersiz kayit: {gecersiz}")
print(f"Seri referansi eksik grup: {eksik}")
print(f"Sonuc dosyasi: {args.cikti}")


if args.grafik is not None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    args.grafik.mkdir(parents=True, exist_ok=True)

    grafik_gruplari = defaultdict(list)

    for s in sonuclar:
        anahtar = (
            s["problem"],
            s["makine"],
            s["girdi"],
            s["places"],
            s["bind"]
        )
        grafik_gruplari[anahtar].append(s)

    metrikler = {
        "sure_s": "Calisma suresi (s)",
        "hizlanma": "Hizlanma (S)",
        "verim": "Paralel verim (%)",
        "karp_flatt": "Karp-Flatt (e)",
        "yildiz_s": "Yildiz/s",
        "katlama_10e9_s": "Katlama hizi (10^9 nokta-periyot/s)"
    }

    grafik_sayisi = 0

    for anahtar, kayitlar in grafik_gruplari.items():
        problem, makine, girdi, places, bind = anahtar
        seriler = defaultdict(list)

        for s in kayitlar:
            seriler[(s["derleyici"], s["yontem"])].append(s)

        for metrik, etiket in metrikler.items():
            fig, ax = plt.subplots(figsize=(9, 5.5))
            threadler = set()
            cizildi = False

            for (derleyici, yontem), satirlar in sorted(seriler.items()):
                satirlar = sorted(satirlar, key=lambda s: s["p"])

                x = []
                y = []

                for s in satirlar:
                    if s[metrik] == "":
                        continue

                    deger = float(s[metrik])

                    if metrik == "verim":
                        deger *= 100

                    x.append(s["p"])
                    y.append(deger)

                if not x:
                    continue

                ax.plot(
                    x, y,
                    marker="o",
                    label=f"{derleyici} / {yontem}"
                )

                threadler.update(x)
                cizildi = True

            if not cizildi:
                plt.close(fig)
                continue

            if metrik == "hizlanma":
                x = sorted(threadler)
                ax.plot(x, x, "--", label="Ideal hizlanma")

            if metrik == "verim":
                ax.axhline(100, linestyle="--", label="Ideal verim")

            ax.set_xlabel("Thread sayisi (p)")
            ax.set_ylabel(etiket)
            ax.set_title(f"{girdi} - {etiket}")
            ax.set_xticks(sorted(threadler))
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8)

            fig.tight_layout()

            ad = f"{problem}_{makine}_{Path(girdi).stem}_{places}_{bind}_{metrik}"
            ad = "".join(
                c if c.isalnum() or c in "-_" else "_"
                for c in ad
            )

            fig.savefig(
                args.grafik / f"{ad}.png",
                dpi=180,
                bbox_inches="tight"
            )

            plt.close(fig)
            grafik_sayisi += 1

    print(f"Uretilen grafik: {grafik_sayisi}")
    print(f"Grafik klasoru: {args.grafik}")


if args.markdown is not None:
    args.markdown.parent.mkdir(
        parents=True, exist_ok=True
    )

    tablo_gruplari = defaultdict(list)

    for s in sonuclar:
        anahtar = (
            s["problem"],
            s["makine"],
            s["derleyici"],
            s["girdi"],
            s["places"],
            s["bind"]
        )
        tablo_gruplari[anahtar].append(s)

    def bicim(deger, basamak=3):
        if deger == "":
            return "—"
        return f"{float(deger):.{basamak}f}".replace(".", ",")

    with args.markdown.open("w", encoding="utf-8") as f:
        print("# Performans analiz tablolari", file=f)
        print(file=f)
        print(f"Kaynak: {args.girdi.name}", file=f)
        print(f"Gecersiz kayit: {gecersiz}", file=f)
        print(f"Eksik seri referansi: {eksik}", file=f)

        for anahtar, satirlar in sorted(tablo_gruplari.items()):
            problem, makine, derleyici, girdi, places, bind = anahtar

            print(file=f)
            print(f"## {girdi} - {derleyici}", file=f)
            print(file=f)
            print(f"Makine: {makine}", file=f)
            print(f"Baglama: {places}, {bind}", file=f)
            print(
                f"Seri referans: {bicim(satirlar[0]['seri_s'], 6)} s",
                file=f
            )
            print(file=f)

            print(
                "| Yontem | p | Sure (s) | Hizlanma | Verim (%) | "
                "Karp-Flatt | Yildiz/s | Katlama hizi (10^9) | Kayit |",
                file=f
            )

            print(
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
                file=f
            )

            for s in sorted(
                satirlar,
                key=lambda s: (s["yontem"], s["p"])
            ):
                degerler = [
                    s["yontem"],
                    str(s["p"]),
                    bicim(s["sure_s"]),
                    bicim(s["hizlanma"]),
                    bicim(float(s["verim"]) * 100, 2),
                    bicim(s["karp_flatt"], 4),
                    bicim(s["yildiz_s"]),
                    bicim(s["katlama_10e9_s"]),
                    str(s["kayit_sayisi"])
                ]

                print(
                    "| " + " | ".join(degerler) + " |",
                    file=f
                )

    print(f"Markdown dosyasi: {args.markdown}")


if args.beklenen_p is not None:
    beklenen = set(args.beklenen_p)

    if any(p < 1 for p in beklenen):
        raise SystemExit("Thread sayilari pozitif olmali.")

    mevcut = defaultdict(set)

    for s in sonuclar:
        anahtar = (
            s["problem"],
            s["makine"],
            s["derleyici"],
            s["girdi"],
            s["places"],
            s["bind"],
            s["yontem"]
        )
        mevcut[anahtar].add(s["p"])

    eksik_sayisi = 0

    for anahtar, threadler in sorted(mevcut.items()):
        eksikler = sorted(beklenen - threadler)

        if eksikler:
            eksik_sayisi += len(eksikler)
            print(
                f"UYARI: {anahtar} "
                f"eksik thread sayilari: {eksikler}"
            )

    print(f"Toplam eksik thread olcumu: {eksik_sayisi}")
