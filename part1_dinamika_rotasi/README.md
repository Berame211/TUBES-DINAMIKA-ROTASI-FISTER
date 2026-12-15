# Part 1 — Dinamika Rotasi: Diagnostik & *Balancing* Rotor Berlubang

Dokumentasi teknis untuk simulasi Python dan naskah jurnal IEEE pada folder `part1_dinamika_rotasi/`. Ringkasan umum dan konteks studi kasus dapat dibaca di [README utama](../README.md).

### Skrip & Berkas Penting

- **`src/rotor_simulation.py`** — melakukan verifikasi geometri massa (metode massa negatif + teorema Steiner vs integrasi polar 2D), integrasi ODE *run-up* RK4 + uji usaha–energi Simpson, simulasi akselerometer MEMS virtual ($\pm 4g$, 16-bit, $f_s = 1000\text{ Hz}$), analisis FFT dengan jendela Hann, regresi linear + matriks kovarians, evaluasi **ISO 21940-11**, serta propagasi ketidakpastian **GUM** dan **Monte Carlo** ($N = 10\,000$).
- **`data/`** — menyimpan rekaman sinyal mentah `sensor_raw_1500rpm_unbalanced.csv` dan `sensor_raw_1500rpm_balanced.csv`, ringkasan sapuan kecepatan `measurement_summary.csv` (`450–1800 RPM`), serta seluruh metrik numerik di `results_summary.json`.
- **`figures/`** — berisi 5 gambar siap cetak (`.pdf` vektor untuk LaTeX dan `.png` 300 DPI).
- **`paper/`** — berisi `main.tex` (format `IEEEtran` 2-kolom) dan `references.bib` (15 pustaka terindeks dan standar metrologi).

![Geometri rotor berlubang dan kurva run-up RK4](figures/fig1_rotor_geometry_runup.png)

### Ringkasan Angka Kunci

| Pengujian / Parameter | Nilai Hasil Simulasi |
| :--- | :--- |
| Massa rotor ($M$) & Eksentrisitas teori ($e_{\text{teori}}$) | `1,25402 kg`, `0,87662 mm` |
| Galat integrasi numerik 2D polar ($M, x_{\text{cm}}, I_O$) | `0,0007%`, `0,0614%`, `0,0009%` |
| Sisa identitas Steiner & sisa relatif usaha–energi RK4 | `0,00 kg·m²` dan `6,86e-15` |
| Regresi FFT $F$ vs $\omega^2$ ($e_{\text{ukur}}$) | `(0,8681 ± 0,0027) mm` ($R^2 = 0,99981$, selisih `-0,97%`) |
| Massa penyeimbang dipasang ($r_c = 85\text{ mm}$) | `12,880 g` (ideal `12,808 g`) |
| Reduksi getaran $1\times\text{RPM}$ pada `1500 RPM` | `98,88%` (`10,836` ke `0,122 m/s²`) |
| Indeks **ISO 21940-11 G2.5** (`<= 2,50 mm/s`) | Awal `136,37 mm/s` menjadi `1,36 mm/s` (Lolos) |
| Ketidakpastian GUM vs Monte Carlo (`1500 RPM`) | `(0,8766 ± 0,0100) mm` ($u_{\text{rel}} = 1,15\%$), beda std `0,81%` |

![Regresi linear gaya sentrifugal terhadap kuadrat kecepatan sudut](figures/fig3_regression_force_omega2.png)

### Cara Menjalankan dari Folder Ini

```bash
pip install -r requirements.txt
python src/rotor_simulation.py --lang id          # Simpan grafik & data CSV/JSON
python src/rotor_simulation.py --lang id --show   # Simpan sekaligus tampilkan grafik di layar
python src/rotor_simulation.py --lang en          # Ubah label grafik ke Bahasa Inggris
```

### Kompilasi Laporan LaTeX

- **Overleaf:** unggah `paper/main.tex`, `paper/references.bib`, dan seluruh berkas `figures/*.pdf`, lalu jalankan **pdfLaTeX**.
- **TeX Live / MiKTeX lokal:**
  ```bash
  cd paper
  pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
  ```
- Jangan lupa mengganti placeholder `Nama Mahasiswa 1 (NRP)` dan `Nama Mahasiswa 2 (NRP)` pada `paper/main.tex` sebelum mengunduh PDF final.
