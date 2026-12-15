# Diagnostik Ketidakseimbangan & *Single-Plane Balancing* Rotor Berlubang

Proyek simulasi komputasi Python dan laporan ilmiah (*format IEEEtran*) untuk mata kuliah **Fisika Terapan — Part 1: Dinamika Rotasi**, Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS).

- **Dosen Pengampu:** Ahmad Radhy, S.Si., M.Si.
- **Anggota Kelompok:** *Muhammad Daviq Athoirrohman* (`2042251012`) & *Higmatiar Maulana Sakti* (`2042251128`)

---

### Mengapa Studi Kasus Ini Diambil?

Pada cakram Aluminium 6061 berdiameter 20 cm (`1,254 kg`), satu lubang berjari-jari `12 mm` yang digeser `60 mm` dari poros hanya menggeser pusat massa sejauh **`0,8766 mm`**. Sekilas tampak sepele—tetapi pada kecepatan kerja `1500 RPM`, eksentrisitas sekecil itu sudah memicu gaya sentrifugal **`27,12 N`** (lebih dari dua kali berat rotornya sendiri) karena gaya ketidakseimbangan tumbuh kuadratik terhadap kecepatan putar ($F = M e \omega^2$).

Alih-alih berhenti pada simulasi gerak rotasi ideal, proyek ini memodelkan **seluruh rantai pengukuran di industri**: mulai dari penurunan momen inersia benda berlubang, simulasi *run-up* motor dengan metode Runge–Kutta orde-4 (RK4), pembacaan sensor getaran **akselerometer MEMS virtual** ($\pm 4g$, 16-bit, lengkap dengan bias nol, derau putih, dan harmonisa $2\times\text{RPM}$), ekstraksi spektrum **FFT**, hingga perancangan massa penyeimbang dan uji kepatuhan terhadap standar **ISO 21940-11 Kelas G2.5**.

---

### Cuplikan Hasil Simulasi

![Perbandingan sinyal waktu dan spektrum FFT pada 1500 RPM](part1_dinamika_rotasi/figures/fig2_time_fft_comparison.png)

1. **Verifikasi Model Fisika:** Metode massa negatif dan teorema sumbu sejajar Steiner menghasilkan $M = 1{,}25402\text{ kg}$, $e_{\text{teori}} = 0{,}87662\text{ mm}$, dan $I_O = 6{,}29445 \times 10^{-3}\text{ kg}\cdot\text{m}^2$ yang cocok dengan integrasi numerik 2D polar hingga galat `< 0,07%`. Integrator RK4 juga memenuhi neraca usaha–energi dengan sisa relatif `6,86e-15`.
2. **Kenapa Harus Pakai FFT?** Jika gaya ketidakseimbangan dihitung langsung dari RMS sinyal mentah tanpa membuang bias DC (`0,35 m/s²`), derau dan harmonisa $2\times\text{RPM}$ menimbulkan bias positif hingga **`+20,9%`** pada `450 RPM`. Ekstraksi puncak $1\times\text{RPM}$ lewat jendela Hann + FFT serta regresi $F$ terhadap $\omega^2$ menghasilkan $e_{\text{ukur}} = (0{,}8681 \pm 0{,}0027)\text{ mm}$ ($R^2 = 0{,}99981$), hanya berselisih **`-0,97%`** dari teori.
3. **Efek *Single-Plane Balancing* terhadap ISO 21940-11:** Memasang massa koreksi **`12,88 g`** pada jarak $r_c = 85\text{ mm}$ (termasuk toleransi pemasangan bengkel $+0{,}08\text{ g}$ dan galat sudut $0{,}6^\circ$) memangkas percepatan getaran `1500 RPM` sebesar **`98,88%`** (dari `10,836` menjadi `0,122 m/s²`) dan menurunkan indeks kualitas keseimbangan dari `136,37 mm/s` ke **`1,36 mm/s`** — lolos ambang batas kelas **G2.5** (`<= 2,50 mm/s`).
4. **Ketidakpastian GUM vs Monte Carlo:** Anggaran ketidakpastian GUM pada `1500 RPM` memberi $e = (0{,}8766 \pm 0{,}0100)\text{ mm}$ ($u_{\text{rel}} = 1{,}15\%$), selaras dengan simulasi Monte Carlo `10.000` iterasi (selisih simpangan baku `0,81%`). Pengukuran kecepatan sudut $\omega$ menyumbang `37,33%` varians karena masuk dalam bentuk kuadrat.

![Evaluasi keseimbangan rotor terhadap standar ISO 21940-11](part1_dinamika_rotasi/figures/fig4_iso21940_balancing.png)

---

### Isi Repositori

```text
.
├── README.md
└── part1_dinamika_rotasi/
    ├── src/rotor_simulation.py      # Simulasi penuh (RK4, MEMS, FFT, balancing, GUM, Monte Carlo)
    ├── data/                        # Log CSV mentah 1500 RPM, rekap sapuan RPM, & results_summary.json
    ├── figures/                     # 5 grafik publikasi (.png 300 DPI dan .pdf vektor)
    ├── paper/                       # Naskah jurnal IEEEtran (main.tex & references.bib - 15 rujukan)
    ├── requirements.txt
    └── README.md                    # Ringkasan angka detail & petunjuk teknis Part 1
```

*(Repositori ini dikhususkan untuk **Part 1: Dinamika Rotasi**. Materi untuk Part 2 Mekanika Fluida dan Part 3 Getaran & Gelombang akan dikelola terpisah pada tahap berikutnya.)*

---

### Menjalankan Simulasi & Kompilasi Laporan

Semua perhitungan numerik ditulis murni memakai `numpy` dan `matplotlib`.

```bash
pip install -r part1_dinamika_rotasi/requirements.txt

# Menyimpan data CSV/JSON dan 5 grafik ke part1_dinamika_rotasi/figures/
python part1_dinamika_rotasi/src/rotor_simulation.py --lang id

# Tambahkan --show jika ingin membuka jendela grafik langsung di layar
python part1_dinamika_rotasi/src/rotor_simulation.py --lang id --show

# Gunakan --lang en untuk mengubah label seluruh grafik ke Bahasa Inggris
python part1_dinamika_rotasi/src/rotor_simulation.py --lang en
```

Untuk menghasilkan PDF laporan jurnal, unggah `part1_dinamika_rotasi/paper/main.tex`, `references.bib`, dan seluruh berkas `part1_dinamika_rotasi/figures/*.pdf` ke **Overleaf**, lalu kompilasi dengan **pdfLaTeX**.
