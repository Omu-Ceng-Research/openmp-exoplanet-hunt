import matplotlib.pyplot as plt
from pathlib import Path
import csv
from statistics import mean

cikti = Path("../sekil")
cikti.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.size": 11,
    "figure.figsize": (8, 5),
    "figure.dpi": 150
})

def kaydet(ad):
    plt.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(cikti / ad, dpi=300)
    plt.close()

# I3 - On binleme

binler = [0, 5, 10, 20, 30]
sureler = [46.912, 23.883, 20.056, 14.206, 12.745]
geri_bulma = [100 * n / 124 for n in [95, 95, 95, 92, 91]]

plt.figure()
plt.plot(binler, sureler, "o-", color="#2563eb")
plt.xlabel("Ön binleme genişliği (dakika)")
plt.ylabel("Çalışma süresi (s)")
plt.title("İ3 - Ön Binlemenin Performansa Etkisi")
plt.xticks(binler)
kaydet("i3_onbin_sure.png")

plt.figure()
plt.plot(binler, geri_bulma, "o-", color="#059669")
plt.xlabel("Ön binleme genişliği (dakika)")
plt.ylabel("Geri bulma oranı (%)")
plt.title("İ3 - Ön Binlemenin Doğruluğa Etkisi")
plt.xticks(binler)
plt.ylim(0, 100)
kaydet("i3_onbin_dogruluk.png")

# I4 - CSV dosyasindan olcumleri oku

with open("../sonuc/laptop_i4.csv") as f:
    satirlar = list(csv.DictReader(f))

def sure(yontem, p):
    return mean([
        float(s["sure_s"])
        for s in satirlar
        if s["yontem"] == yontem
        and int(s["p"]) == p
        and s["girdi"] == "G3-uzun.lcb"
        and s["dogru"] == "1"
    ])

p = [1, 2, 4, 8, 12]

kapali = [sure("z2", n) for n in p]
acik = [sure("z2_i4", n) for n in p]

seri = sure("seri", 1)

# I4 - Calisma suresi

plt.figure()
plt.plot(p, kapali, "o-", label="İ4 kapalı")
plt.plot(p, acik, "s-", label="İ4 açık")
plt.xlabel("Thread sayısı")
plt.ylabel("Çalışma süresi (s)")
plt.title("İ4 - G3 Çalışma Süresi Karşılaştırması")
plt.xticks(p)
plt.legend()
kaydet("i4_sure.png")

# I4 - Speedup

speedup_kapali = [seri / t for t in kapali]
speedup_acik = [seri / t for t in acik]

plt.figure()
plt.plot(p, p, "--", color="gray", label="İdeal hızlanma")
plt.plot(p, speedup_kapali, "o-", label="İ4 kapalı")
plt.plot(p, speedup_acik, "s-", label="İ4 açık")
plt.xlabel("Thread sayısı")
plt.ylabel("Hızlanma (Speedup)")
plt.title("İ4 - G3 Hızlanma Karşılaştırması")
plt.xticks(p)
plt.legend()
kaydet("i4_speedup.png")

# Karp-Flatt

def karp_flatt(n, t):
    return (n * t / seri - 1) / (n - 1)

kf_kapali = [
    karp_flatt(n, t)
    for n, t in zip(p, kapali) if n > 1
]

kf_acik = [
    karp_flatt(n, t)
    for n, t in zip(p, acik) if n > 1
]

plt.figure()
plt.plot(p[1:], kf_kapali, "o-", label="İ4 kapalı")
plt.plot(p[1:], kf_acik, "s-", label="İ4 açık")
plt.xlabel("Thread sayısı")
plt.ylabel("Karp-Flatt metriği")
plt.title("İ4 - G3 Karp-Flatt Analizi")
plt.xticks(p[1:])
plt.legend()
kaydet("i4_karp_flatt.png")

print("Seri referans:", seri)
print("5 grafik basariyla olusturuldu.")
# G2 - Karp-Flatt

with open("../sonuc/laptop_karp_flatt_g2.csv") as f:
    g2 = list(csv.DictReader(f))

def g2_sure(yontem, p):
    return mean([
        float(s["sure_s"])
        for s in g2
        if s["yontem"] == yontem
        and int(s["p"]) == p
        and s["dogru"] == "1"
    ])

g2_seri = g2_sure("seri", 1)
g2_p = [2, 4, 8, 12]

g2_kf = [
    (n * g2_sure("z4_task", n) / g2_seri - 1) / (n - 1)
    for n in g2_p
]

plt.figure()
plt.plot(g2_p, g2_kf, "o-", label="Z4 task + taskloop")
plt.xlabel("Thread sayısı")
plt.ylabel("Karp-Flatt metriği")
plt.title("Z4 - G2 Karp-Flatt Analizi")
plt.xticks(g2_p)
plt.legend()
kaydet("g2_karp_flatt.png")

print("G2 Karp-Flatt grafigi olusturuldu.")