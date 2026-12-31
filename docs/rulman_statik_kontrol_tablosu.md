# Rulman statik kontrol tablosu

> 23.12.2026 girdileriyle. Konik rulmanlar için ayrı K (K_A = 1.60, K_B = 1.79). Yüz temas oranı şartı m_F ≥ 2; en hafif (seçilen) aday 3 mm 21/43.

Ölçüt: s0 = C0 / P0, uygun sayılması için s0 ≥ s0_min. P0 = max(F_r, X0·F_r + Y0·F_a).
Sınırlar takım kararı (20.12.2026): A ve B için 4, C için 2, D için 3. Sınırlar o gün kaynaksız kondu; 24.12.2026'da bulunan JTEKT Tablo 5-10 (dönen rulman, darbeli yük: bilyalı 1,5, makaralı 3) ile uyumlu.

| Rulman | Tip | C0 [kN] | s0_min | P0 [kN] (en kötü aday) | En küçük s0 (uygun adaylar içinde) | Pay | En hafif adayda s0 |
|---|---|---|---|---|---|---|---|
| A | 30308 (konik) | 95.0 | 4 | 15.5 | **6.15** (2 mm 35/72) | 54 % | 6.17 |
| B | 30307 (konik) | 73.5 | 4 | 18.2 | **4.05** (2.75 mm 22/45) | 1 % | 4.64 |
| C | 6310 (bilyalı) | 38.0 | 2 | 18.0 | **2.11** (2.75 mm 22/45) | 5 % | 2.24 |
| D | KT 303620 (iğneli) | 36.5 | 3 | 8.0 | **4.59** (2 mm 35/72) | 53 % | 4.66 |

"Pay" = en küçük s0'ın sınırın kaç yüzde üstünde olduğu. "En hafif aday" = 3 mm, 21/43 diş, b = 37 mm, 5.496 kg.

## Sonuç

- 35 adaydan 24'ü uygun. Statik sınırlar kapalıyken de açıkken de uygun küme aynı: statik kontrol tek başına hiçbir adayı elemiyor. En hafif adayı statik kontrol belirlemiyor.
- Elenen 11 adayın hepsi yalnız b_max = 54 mm yüzünden eleniyor (sınıra en yakın ikisi 2.0 mm 36/73 ve 3.0 mm 23/47, b = 55 mm).
- 2.75 mm 22/45 ve 2.25 mm 27/55 önceki modelde (K_f = 1.7) mil yorulmasından eleniyordu; K_f kesit başına hesaplanınca uygun kümeye girdiler (22.12.2026). Bu tablodaki B ve C'nin en küçük s0 değerleri bu yüzden 2.75 mm 22/45'ten geliyor.
- Pay en dar B rulmanında (30307, %1; 2.75 mm 22/45'te, seçilen adayda %16) ve C rulmanında (6310, %5).
- Dinamik C10 payı en dar C rulmanında: 55.6 / 65 kN (%17); D'de gereken en çok 15.9 kN, katalog 23.3 kN (%47).
- Dönüş yönü: yalnız gerçek motor yönü (rot_both = 0).

## Duyarlılık

- Y0_B = 1.1 (30307, SKF: Y = 1.9) ve Y0_A = 0.9 (30308, SKF: Y = 1.7). Koyo değerleri (Y0 = 1.05 ve 0.96) birlikte kullanılsa 24 aday yine uygun kalır (en küçük s0: A 6.15, B 4.19), en hafif aday değişmez.
- K_A = 1.60, K_B = 1.79 (K ≈ 0.94·Y, katalog değeri değil): A ve B'nin eksenel yükü buradan geliyor. Uygun aday sayısı: K_A/K_B = 1.60/1.79 ve 1.70/1.90 için 24, ikisi 1.5 için 23, 1.3 için 22, 1.0 için 17. En hafif aday 1.3 ve üstünde aynı; ikisi 1.0 için 2.75 mm 24/49 (b = 39, 5.722 kg) olur.
- Mil kavis yarıçapları (`mil_kesitleri.csv`): r_omuz = 1.5 mm olsaydı uygun aday 23 olurdu; en hafif aday değişmez.
- C0 değerleri: A 95, B 73.5, C 38 kN (SKF), D 36.5 kN (IKO kataloğu).
- X0 = 0.5 (konik), X0 = 0.6 ve Y0 = 0.5 (bilyalı) Koyo (JTEKT) katalogundan okundu.

Girdiler: `data/inputs/` altında `mil_ve_rulman_sabitleri.csv`, `mil_kesitleri.csv` ve `kisitlar_ve_arama_uzayi.csv`.
