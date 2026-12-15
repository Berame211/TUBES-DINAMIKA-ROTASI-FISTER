"""
Simulasi Dinamika Rotasi, Akselerometer MEMS Virtual, Analisis FFT,
dan Single-Plane Balancing Rotor Cakram Berlubang terhadap ISO 21940-11.

Modul Fisika Terapan Part 1 - Departemen Teknik Instrumentasi, ITS
Hanya menggunakan numpy, matplotlib, dan pustaka standar Python.
"""

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib
if "--show" not in sys.argv:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np


# ==============================================================================
# Kamus Teks Dwibahasa (Indonesia & English) untuk Grafik dan Keluaran
# ==============================================================================
TEXTS = {
    "id": {
        "fig1a_title": "(a) Geometri Rotor Berlubang & Massa Penyeimbang",
        "fig1a_xlabel": "x (mm)",
        "fig1a_ylabel": "y (mm)",
        "fig1a_hole": "Lubang eksentrik\n($r_h = 12$ mm, $d_h = 60$ mm)",
        "fig1a_cm": "Pusat massa\n($x_{cm}$)",
        "fig1a_bal": "Massa penyeimbang\n($m_c$, $r_c = 85$ mm)",
        "fig1a_origin": "Poros putar $O$",
        "fig1b_title": "(b) Dinamika Run-Up Rotor (RK4)",
        "fig1b_xlabel": "Waktu, $t$ (s)",
        "fig1b_ylabel1": "Kecepatan Putar (RPM)",
        "fig1b_ylabel2": "Energi Kinetik Rotasi, $K_{\\mathrm{rot}}$ (J)",
        "fig1b_rpm_leg": "Putaran rotor (RPM)",
        "fig1b_krot_leg": "$K_{\\mathrm{rot}}$ (J)",
        "fig1b_ss_label": "Tunak: 1500 RPM",
        "fig2a_title": "(a) Sinyal Akselerometer Domain Waktu (1500 RPM)",
        "fig2a_xlabel": "Waktu, $t$ (s)",
        "fig2a_ylabel": "Percepatan, $a$ ($\\mathrm{m/s^2}$)",
        "fig2b_title": "(b) Spektrum FFT Satu-Sisi (1500 RPM)",
        "fig2b_xlabel": "Frekuensi, $f$ (Hz)",
        "fig2b_ylabel": "Amplitudo Percepatan ($\\mathrm{m/s^2}$)",
        "before_bal": "Sebelum Balancing (Tak Seimbang)",
        "after_bal": "Sesudah Balancing (Seimbang)",
        "peak_1x": "$1\\times$RPM (25 Hz)",
        "peak_2x": "$2\\times$RPM (50 Hz)",
        "fig3a_title": "(a) Gaya Sentrifugal terhadap Kecepatan Putar",
        "fig3a_xlabel": "Kecepatan Putar (RPM)",
        "fig3a_ylabel": "Gaya Ketidakseimbangan, $F$ (N)",
        "fig3b_title": "(b) Regresi Linear $F$ terhadap $\\omega^2$",
        "fig3b_xlabel": "Kuadrat Kecepatan Sudut, $\\omega^2$ ($\\mathrm{rad^2/s^2}$)",
        "fig3b_ylabel": "Gaya Terkalibrasi, $F_{\\mathrm{FFT}}$ (N)",
        "theory_lbl": "Teori ($F = M e_{\\mathrm{teori}} \\omega^2$)",
        "fft_lbl": "Terukur FFT + Koreksi $H(\\omega)$",
        "rms_lbl": "RMS Mentah (Tanpa FFT/Koreksi Bias)",
        "bal_lbl": "Sesudah Balancing (FFT)",
        "fit_lbl": "Regresi Linear",
        "fig4_title": "Evaluasi Kualitas Keseimbangan Rotor terhadap Standar ISO 21940-11",
        "fig4_xlabel": "Kecepatan Operasi, $N$ (RPM)",
        "fig4_ylabel": "Ketidakseimbangan Spesifik Izin / Terukur, $e$ (mm)",
        "iso_unbal": "Rotor Awal (Tak Seimbang)",
        "iso_bal": "Rotor Sesudah Balancing",
        "iso_op": "Titik Operasi (1500 RPM)",
        "fig5a_title": "(a) Anggaran Ketidakpastian GUM ($e$ pada 1500 RPM)",
        "fig5a_xlabel": "Kontribusi Varians (%)",
        "fig5a_vars": [
            "Massa rotor ($M$)",
            "Massa efektif rig ($m_{\\mathrm{eff}}$)",
            "Kecepatan sudut ($\\omega$, pangkat 2)",
            "Amplitudo FFT ($a_{1\\times}$)",
        ],
        "fig5b_title": "(b) Validasi Monte Carlo ($N = 10\\,000$) vs GUM & Teori",
        "fig5b_xlabel": "Eksentrisitas Terukur, $e$ (mm)",
        "fig5b_ylabel": "Kerapatan Probabilitas",
        "mc_hist": "Histogram Monte Carlo",
        "gum_pdf": "Distribusi Normal GUM",
        "theory_line": "Nilai Teori ($e_{\\mathrm{teori}}$)",
    },
    "en": {
        "fig1a_title": "(a) Eccentric-Hole Rotor Geometry & Balancing Mass",
        "fig1a_xlabel": "x (mm)",
        "fig1a_ylabel": "y (mm)",
        "fig1a_hole": "Eccentric hole\n($r_h = 12$ mm, $d_h = 60$ mm)",
        "fig1a_cm": "Center of mass\n($x_{cm}$)",
        "fig1a_bal": "Balancing mass\n($m_c$, $r_c = 85$ mm)",
        "fig1a_origin": "Rotation axis $O$",
        "fig1b_title": "(b) Rotor Run-Up Dynamics (RK4)",
        "fig1b_xlabel": "Time, $t$ (s)",
        "fig1b_ylabel1": "Rotational Speed (RPM)",
        "fig1b_ylabel2": "Rotational Kinetic Energy, $K_{\\mathrm{rot}}$ (J)",
        "fig1b_rpm_leg": "Rotor speed (RPM)",
        "fig1b_krot_leg": "$K_{\\mathrm{rot}}$ (J)",
        "fig1b_ss_label": "Steady state: 1500 RPM",
        "fig2a_title": "(a) Time-Domain Accelerometer Signal (1500 RPM)",
        "fig2a_xlabel": "Time, $t$ (s)",
        "fig2a_ylabel": "Acceleration, $a$ ($\\mathrm{m/s^2}$)",
        "fig2b_title": "(b) Single-Sided FFT Spectrum (1500 RPM)",
        "fig2b_xlabel": "Frequency, $f$ (Hz)",
        "fig2b_ylabel": "Acceleration Amplitude ($\\mathrm{m/s^2}$)",
        "before_bal": "Before Balancing (Unbalanced)",
        "after_bal": "After Balancing (Balanced)",
        "peak_1x": "$1\\times$RPM (25 Hz)",
        "peak_2x": "$2\\times$RPM (50 Hz)",
        "fig3a_title": "(a) Centrifugal Force vs Rotational Speed",
        "fig3a_xlabel": "Rotational Speed (RPM)",
        "fig3a_ylabel": "Unbalance Force, $F$ (N)",
        "fig3b_title": "(b) Linear Regression of $F$ vs $\\omega^2$",
        "fig3b_xlabel": "Squared Angular Velocity, $\\omega^2$ ($\\mathrm{rad^2/s^2}$)",
        "fig3b_ylabel": "Calibrated Force, $F_{\\mathrm{FFT}}$ (N)",
        "theory_lbl": "Theory ($F = M e_{\\mathrm{theory}} \\omega^2$)",
        "fft_lbl": "Measured FFT + $H(\\omega)$ Correction",
        "rms_lbl": "Raw RMS (No FFT/Bias Removal)",
        "bal_lbl": "After Balancing (FFT)",
        "fit_lbl": "Linear Fit",
        "fig4_title": "Rotor Balance Quality Evaluation Against ISO 21940-11",
        "fig4_xlabel": "Operating Speed, $N$ (RPM)",
        "fig4_ylabel": "Permissible / Measured Specific Unbalance, $e$ (mm)",
        "iso_unbal": "Initial Rotor (Unbalanced)",
        "iso_bal": "Balanced Rotor",
        "iso_op": "Operating Point (1500 RPM)",
        "fig5a_title": "(a) GUM Uncertainty Budget ($e$ at 1500 RPM)",
        "fig5a_xlabel": "Variance Contribution (%)",
        "fig5a_vars": [
            "Rotor mass ($M$)",
            "Effective rig mass ($m_{\\mathrm{eff}}$)",
            "Angular speed ($\\omega$, squared)",
            "FFT amplitude ($a_{1\\times}$)",
        ],
        "fig5b_title": "(b) Monte Carlo ($N = 10\\,000$) vs GUM & Theory",
        "fig5b_xlabel": "Measured Eccentricity, $e$ (mm)",
        "fig5b_ylabel": "Probability Density",
        "mc_hist": "Monte Carlo Histogram",
        "gum_pdf": "GUM Normal Distribution",
        "theory_line": "Theoretical Value ($e_{\\mathrm{theory}}$)",
    },
}


# ==============================================================================
# 1. Geometri Massa, Metode Massa Negatif, Steiner & Uji Konsistensi 2D
# ==============================================================================
def compute_geometry_and_inertia():
    rho = 2700.0  # kg/m^3 (Aluminium 6061)
    R = 0.100     # m (Jari-jari cakram)
    h = 0.015     # m (Ketebalan cakram)
    r_h = 0.012   # m (Jari-jari lubang eksentrik)
    d_h = 0.060   # m (Posisi pusat lubang pada sumbu +x)

    # Analitik (metode massa negatif)
    M0 = rho * np.pi * R**2 * h
    m_h = rho * np.pi * r_h**2 * h
    M = M0 - m_h

    x_cm = -m_h * d_h / M
    y_cm = 0.0
    e_teori = abs(x_cm)
    U_teori = M * e_teori  # = m_h * d_h

    I0 = 0.5 * M0 * R**2
    I_h_O = 0.5 * m_h * r_h**2 + m_h * d_h**2
    I_O = I0 - I_h_O
    I_cm = I_O - M * e_teori**2

    # Uji konsistensi internal #1: identitas Steiner
    steiner_residual = abs(I_O - (I_cm + M * e_teori**2))

    # Uji silang integrasi numerik 2D dalam koordinat polar (N_r = 600, N_theta = 1440)
    n_r = 600
    n_th = 1440
    dr = R / n_r
    dth = (2.0 * np.pi) / n_th
    r_mid = (np.arange(n_r) + 0.5) * dr
    th_mid = (np.arange(n_th) + 0.5) * dth
    RR, TT = np.meshgrid(r_mid, th_mid, indexing="ij")
    X = RR * np.cos(TT)
    Y = RR * np.sin(TT)

    outside_hole = ((X - d_h) ** 2 + Y**2) >= r_h**2
    dA = RR * dr * dth
    dm = rho * h * dA

    M_num = float(np.sum(dm[outside_hole]))
    x_cm_num = float(np.sum((X * dm)[outside_hole]) / M_num)
    I_O_num = float(np.sum(((X**2 + Y**2) * dm)[outside_hole]))

    rel_err_M = abs(M_num - M) / M * 100.0
    rel_err_xcm = abs(x_cm_num - x_cm) / abs(x_cm) * 100.0
    rel_err_IO = abs(I_O_num - I_O) / I_O * 100.0

    return {
        "rho": rho,
        "R": R,
        "h": h,
        "r_h": r_h,
        "d_h": d_h,
        "M0": M0,
        "m_h": m_h,
        "M": M,
        "x_cm": x_cm,
        "y_cm": y_cm,
        "e_teori": e_teori,
        "U_teori": U_teori,
        "I0": I0,
        "I_h_O": I_h_O,
        "I_O": I_O,
        "I_cm": I_cm,
        "steiner_residual": steiner_residual,
        "M_num": M_num,
        "x_cm_num": x_cm_num,
        "I_O_num": I_O_num,
        "rel_err_M_pct": rel_err_M,
        "rel_err_xcm_pct": rel_err_xcm,
        "rel_err_IO_pct": rel_err_IO,
    }


# ==============================================================================
# 2. Simulasi Dinamika Run-Up (ODE RK4) & Uji Usaha-Energi (Simpson)
# ==============================================================================
def simpson_integral(y, x):
    """Integrasi numerik kaidah Simpson komposit (untuk jumlah titik ganjil)."""
    n = len(x) - 1
    if n % 2 != 0:
        raise ValueError("Kaidah Simpson memerlukan jumlah subinterval genap.")
    h = (x[-1] - x[0]) / n
    s = y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2])
    return (h / 3.0) * s


def simulate_runup_rk4(I_O):
    omega_target = 1500.0 * 2.0 * np.pi / 60.0  # 157.0796 rad/s (1500 RPM)
    tau_motor = 0.65       # N.m
    tau_f = 0.025          # N.m (gesekan kering bantalan)
    b = (tau_motor - tau_f) / omega_target  # redaman viskos efektif

    t_end = 8.0
    dt = 0.001
    n_steps = int(round(t_end / dt))  # 8000 subinterval (8001 titik -> ganjil, cocok Simpson)
    t = np.linspace(0.0, t_end, n_steps + 1)
    theta = np.zeros_like(t)
    omega = np.zeros_like(t)

    def deriv(state):
        _, w = state
        tau_net = tau_motor - tau_f - b * w
        return np.array([w, tau_net / I_O])

    state = np.array([0.0, 0.0])
    for i in range(n_steps):
        k1 = deriv(state)
        k2 = deriv(state + 0.5 * dt * k1)
        k3 = deriv(state + 0.5 * dt * k2)
        k4 = deriv(state + dt * k3)
        state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        theta[i + 1], omega[i + 1] = state

    tau_net_arr = tau_motor - tau_f - b * omega
    K_rot = 0.5 * I_O * omega**2
    P_motor = tau_motor * omega
    rpm = omega * 60.0 / (2.0 * np.pi)

    # Uji konsistensi internal #2: Teorema Usaha-Energi (W_net == Delta K_rot)
    power_net = tau_net_arr * omega
    W_net = simpson_integral(power_net, t)
    delta_K = K_rot[-1] - K_rot[0]
    work_energy_abs_res = abs(W_net - delta_K)
    work_energy_rel_res = work_energy_abs_res / delta_K

    # Waktu mencapai 98% kecepatan tunak
    reached = omega >= 0.98 * omega_target
    t_98 = float(t[int(np.argmax(reached))]) if np.any(reached) else float("nan")

    return {
        "t": t,
        "theta": theta,
        "omega": omega,
        "rpm": rpm,
        "K_rot": K_rot,
        "P_motor": P_motor,
        "tau_motor": tau_motor,
        "tau_f": tau_f,
        "b": b,
        "omega_target": omega_target,
        "t_98": t_98,
        "W_net": float(W_net),
        "delta_K": float(delta_K),
        "work_energy_abs_res": float(work_energy_abs_res),
        "work_energy_rel_res": float(work_energy_rel_res),
    }


# ==============================================================================
# 3. Simulasi Akselerometer MEMS Virtual & Analisis FFT
# ==============================================================================
def dynamic_magnification(omega, omega_n, zeta):
    r = omega_n / omega
    return 1.0 / np.sqrt((1.0 - r**2) ** 2 + (2.0 * zeta * r) ** 2)


def simulate_mems_measurement(
    rpm_nom,
    U_true,
    rng,
    rig_params,
    sensor_params,
    phase_shift=0.35,
):
    m_eff = rig_params["m_eff"]
    omega_n = rig_params["omega_n"]
    zeta = rig_params["zeta"]

    fs = sensor_params["fs"]
    T = sensor_params["T"]
    N = int(round(fs * T))
    t = np.arange(N) / fs

    # Fluktuasi kecil putaran antar-pengujian (0.3% std)
    rpm_actual = rpm_nom * (1.0 + rng.normal(0.0, 0.003))
    f_rot = rpm_actual / 60.0
    omega = 2.0 * np.pi * f_rot

    H = dynamic_magnification(omega, omega_n, zeta)
    a_1x_ideal = (U_true * omega**2 / m_eff) * H

    # Sinyal 1xRPM + harmonisa kecil 2xRPM (misalignment minor) + bias DC + derau
    a_2x = 0.06 * a_1x_ideal + 0.08
    dc_bias = sensor_params["dc_bias"]
    sigma_noise = sensor_params["sigma_noise"]

    a_cont = (
        a_1x_ideal * np.cos(omega * t + phase_shift)
        + a_2x * np.cos(2.0 * omega * t + 1.1)
        + dc_bias
        + rng.normal(0.0, sigma_noise, size=N)
    )

    # Kuantisasi ADC 16-bit pada rentang +/- 4g
    g0 = 9.80665
    full_scale = 4.0 * g0
    lsb = (2.0 * full_scale) / (2**16)
    a_clipped = np.clip(a_cont, -full_scale, full_scale - lsb)
    a_quant = np.round(a_clipped / lsb) * lsb

    # Pengolahan sinyal: buang rata-rata (koreksi bias DC) + jendela Hann + rFFT
    a_ac = a_quant - np.mean(a_quant)
    hann = np.hanning(N)
    spectrum = np.abs(np.fft.rfft(a_ac * hann)) * (2.0 / np.sum(hann))
    freqs = np.fft.rfftfreq(N, d=1.0 / fs)

    # Ambil puncak di sekitar frekuensi nominal +/- 1.5 Hz
    f_nom = rpm_nom / 60.0
    band = (freqs >= f_nom - 1.5) & (freqs <= f_nom + 1.5)
    a_1x_meas = float(np.max(spectrum[band]))

    # Koreksi fungsi transfer mekanik rig untuk memperoleh gaya ketidakseimbangan
    omega_nom = 2.0 * np.pi * f_nom
    H_nom = dynamic_magnification(omega_nom, omega_n, zeta)
    F_fft = m_eff * a_1x_meas / H_nom

    # Pembanding naif (tanpa FFT & tanpa koreksi bias DC / H) -> RMS mentah * sqrt(2)
    F_rms_naive = m_eff * np.sqrt(2.0) * float(np.sqrt(np.mean(a_quant**2)))

    return {
        "t": t,
        "a_raw": a_quant,
        "freqs": freqs,
        "spectrum": spectrum,
        "f_nom": f_nom,
        "omega_nom": omega_nom,
        "a_1x_meas": a_1x_meas,
        "F_fft": F_fft,
        "F_rms_naive": F_rms_naive,
        "H_nom": H_nom,
    }


def run_rpm_sweep(rpm_list, n_trials, U_true, rng, rig_params, sensor_params):
    all_omega2 = []
    all_F_fft = []
    summary_rows = []
    sample_1500 = None

    for rpm in rpm_list:
        F_fft_trials = []
        F_rms_trials = []
        a1x_trials = []

        for trial in range(n_trials):
            res = simulate_mems_measurement(
                rpm, U_true, rng, rig_params, sensor_params, phase_shift=0.35 + 0.4 * trial
            )
            F_fft_trials.append(res["F_fft"])
            F_rms_trials.append(res["F_rms_naive"])
            a1x_trials.append(res["a_1x_meas"])
            all_omega2.append(res["omega_nom"] ** 2)
            all_F_fft.append(res["F_fft"])
            if rpm == 1500 and trial == 0:
                sample_1500 = res

        omega_nom = 2.0 * np.pi * (rpm / 60.0)
        F_theory = U_true * omega_nom**2
        summary_rows.append(
            {
                "rpm": rpm,
                "f_hz": rpm / 60.0,
                "omega": omega_nom,
                "omega2": omega_nom**2,
                "F_theory": float(F_theory),
                "a1x_mean": float(np.mean(a1x_trials)),
                "a1x_std": float(np.std(a1x_trials, ddof=1)),
                "F_fft_mean": float(np.mean(F_fft_trials)),
                "F_fft_std": float(np.std(F_fft_trials, ddof=1)),
                "F_rms_mean": float(np.mean(F_rms_trials)),
            }
        )

    return np.array(all_omega2), np.array(all_F_fft), summary_rows, sample_1500


# ==============================================================================
# 4. Regresi Linear + Kovarians, ISO 21940-11, & Single-Plane Balancing
# ==============================================================================
def regression_and_balancing(all_omega2, all_F_fft, geom, rng, rig_params, sensor_params, rpm_list, n_trials):
    M = geom["M"]
    e_teori = geom["e_teori"]
    U_teori = geom["U_teori"]

    # Regresi F = U * omega^2 + F0 beserta matriks kovarians (seperti K-4)
    koef, kov = np.polyfit(all_omega2, all_F_fft, 1, cov=True)
    U_ukur = float(koef[0])
    F0 = float(koef[1])
    u_U_reg, u_F0 = np.sqrt(np.diag(kov))

    F_pred = U_ukur * all_omega2 + F0
    ss_res = np.sum((all_F_fft - F_pred) ** 2)
    ss_tot = np.sum((all_F_fft - np.mean(all_F_fft)) ** 2)
    R2 = float(1.0 - ss_res / ss_tot)

    e_ukur = U_ukur / M
    u_e_reg = float(u_U_reg) / M
    disc_e_pct = (e_ukur - e_teori) / e_teori * 100.0

    # Perancangan single-plane balancing pada radius r_c = 0.085 m di sisi +x (0 deg, di luar lubang)
    r_c = 0.085
    m_c_ideal = (U_ukur / r_c)  # kg
    # Praktik bengkel: massa penyeimbang dibulatkan 0.1 g dengan sedikit galat pemasangan & sudut
    m_c_installed = round(m_c_ideal * 1000.0, 1) / 1000.0 + 0.00008  # +0.08 g toleransi sekrup/washer
    delta_phi_rad = np.radians(0.6)  # galat sudut pemasangan 0.6 derajat

    # Vektor ketidakseimbangan sisa (U_true adalah di -x, m_c dipasang di +x + delta_phi)
    Ux_sisa = -U_teori + m_c_installed * r_c * np.cos(delta_phi_rad)
    Uy_sisa = m_c_installed * r_c * np.sin(delta_phi_rad)
    U_sisa_teori = float(np.hypot(Ux_sisa, Uy_sisa))
    e_sisa_teori = U_sisa_teori / M

    # Simulasi pengukuran rotor sesudah balancing
    bal_omega2, bal_F_fft, bal_rows, bal_sample_1500 = run_rpm_sweep(
        rpm_list, n_trials, U_sisa_teori, rng, rig_params, sensor_params
    )
    koef_bal, kov_bal = np.polyfit(bal_omega2, bal_F_fft, 1, cov=True)
    U_sisa_ukur = float(max(koef_bal[0], 0.0))
    u_U_sisa = float(np.sqrt(np.diag(kov_bal))[0])
    e_sisa_ukur = U_sisa_ukur / M
    u_e_sisa = u_U_sisa / M

    # Evaluasi ISO 21940-11 pada 1500 RPM (G2.5 -> e*omega <= 2.5 mm/s)
    omega_op = 1500.0 * 2.0 * np.pi / 60.0
    ew_unbal = (e_ukur * 1000.0) * omega_op      # mm/s
    ew_bal_teori = (e_sisa_teori * 1000.0) * omega_op
    ew_bal_ukur = (e_sisa_ukur * 1000.0) * omega_op

    return {
        "U_ukur": U_ukur,
        "u_U_reg": float(u_U_reg),
        "F0": F0,
        "u_F0": float(u_F0),
        "R2": R2,
        "e_ukur": float(e_ukur),
        "u_e_reg": float(u_e_reg),
        "disc_e_pct": float(disc_e_pct),
        "r_c": r_c,
        "m_c_ideal_g": float(m_c_ideal * 1000.0),
        "m_c_installed_g": float(m_c_installed * 1000.0),
        "delta_phi_deg": 0.6,
        "U_sisa_teori": U_sisa_teori,
        "e_sisa_teori": float(e_sisa_teori),
        "U_sisa_ukur": U_sisa_ukur,
        "e_sisa_ukur": float(e_sisa_ukur),
        "u_e_sisa": float(u_e_sisa),
        "bal_rows": bal_rows,
        "bal_sample_1500": bal_sample_1500,
        "omega_op": float(omega_op),
        "ew_unbal_mms": float(ew_unbal),
        "ew_bal_teori_mms": float(ew_bal_teori),
        "ew_bal_ukur_mms": float(ew_bal_ukur),
    }


# ==============================================================================
# 5. Anggaran Ketidakpastian GUM & Validasi Monte Carlo (N = 10.000)
# ==============================================================================
def uncertainty_gum_and_mc(geom, unbal_sample_1500, rig_params, rng):
    """
    Model pengukuran pada 1500 RPM:
        e = (m_eff * a_1x) / (M * H * omega^2)
    Dengan ketidakpastian baku relatif instrumen:
        u(M)/M       = 0.15%
        u(m_eff)/m   = 0.40%
        u(omega)/w   = 0.35%  (pangkat -2 -> faktor pengali varians 4)
        u(a_1x)/a_1x = 0.80%
    """
    M_nom = geom["M"]
    m_eff_nom = rig_params["m_eff"]
    omega_nom = unbal_sample_1500["omega_nom"]
    H_nom = unbal_sample_1500["H_nom"]
    a1x_nom = unbal_sample_1500["a_1x_meas"]

    e_nom = (m_eff_nom * a1x_nom) / (M_nom * H_nom * omega_nom**2)

    rel_u = {
        "M": 0.0015,
        "m_eff": 0.0040,
        "omega": 0.0035,
        "a1x": 0.0080,
    }
    powers = {
        "M": -1.0,
        "m_eff": 1.0,
        "omega": -2.0,
        "a1x": 1.0,
    }

    var_terms = {k: (powers[k] * rel_u[k]) ** 2 for k in rel_u}
    total_rel_var = sum(var_terms.values())
    rel_u_comb = float(np.sqrt(total_rel_var))
    u_e_gum = float(e_nom * rel_u_comb)

    contrib_pct = {k: float(var_terms[k] / total_rel_var * 100.0) for k in rel_u}

    # Simulasi Monte Carlo N = 10.000
    n_mc = 10000
    M_mc = rng.normal(M_nom, rel_u["M"] * M_nom, n_mc)
    m_eff_mc = rng.normal(m_eff_nom, rel_u["m_eff"] * m_eff_nom, n_mc)
    omega_mc = rng.normal(omega_nom, rel_u["omega"] * omega_nom, n_mc)
    a1x_mc = rng.normal(a1x_nom, rel_u["a1x"] * a1x_nom, n_mc)

    e_mc = (m_eff_mc * a1x_mc) / (M_mc * H_nom * omega_mc**2)
    mc_mean = float(np.mean(e_mc))
    mc_std = float(np.std(e_mc, ddof=1))
    mc_ci95 = [float(np.percentile(e_mc, 2.5)), float(np.percentile(e_mc, 97.5))]

    return {
        "e_nom_1500": float(e_nom),
        "rel_u_pct": {k: float(v * 100.0) for k, v in rel_u.items()},
        "powers": powers,
        "rel_u_comb_pct": float(rel_u_comb * 100.0),
        "u_e_gum": u_e_gum,
        "contrib_pct": contrib_pct,
        "n_mc": n_mc,
        "e_mc": e_mc,
        "mc_mean": mc_mean,
        "mc_std": mc_std,
        "mc_ci95": mc_ci95,
        "gum_vs_mc_std_diff_pct": float(abs(mc_std - u_e_gum) / u_e_gum * 100.0),
    }


# ==============================================================================
# 6. Ekspor Data CSV dan JSON
# ==============================================================================
def save_data_files(data_dir, unbal_sample, bal_sample, unbal_rows, bal_rows, results_json):
    def write_raw_csv(path, sample):
        with open(path, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["time_s", "accel_mps2"])
            for ti, ai in zip(sample["t"], sample["a_raw"]):
                writer.writerow([f"{ti:.6f}", f"{ai:.6f}"])

    write_raw_csv(data_dir / "sensor_raw_1500rpm_unbalanced.csv", unbal_sample)
    write_raw_csv(data_dir / "sensor_raw_1500rpm_balanced.csv", bal_sample)

    with open(data_dir / "measurement_summary.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "rpm", "freq_hz", "omega_rad_s", "F_theory_N",
            "a1x_unbal_mps2", "F_fft_unbal_mean_N", "F_fft_unbal_std_N",
            "F_rms_naive_N", "a1x_bal_mps2", "F_fft_bal_mean_N"
        ])
        for u_r, b_r in zip(unbal_rows, bal_rows):
            writer.writerow([
                u_r["rpm"], f"{u_r['f_hz']:.2f}", f"{u_r['omega']:.4f}",
                f"{u_r['F_theory']:.5f}", f"{u_r['a1x_mean']:.5f}",
                f"{u_r['F_fft_mean']:.5f}", f"{u_r['F_fft_std']:.5f}",
                f"{u_r['F_rms_mean']:.5f}", f"{b_r['a1x_mean']:.5f}",
                f"{b_r['F_fft_mean']:.5f}",
            ])

    with open(data_dir / "results_summary.json", "w", encoding="utf-8") as f:
        json.dump(results_json, f, indent=2)


# ==============================================================================
# 7. Pembuatan 5 Grafik Publikasi (PDF + PNG 300 DPI)
# ==============================================================================
def configure_plot_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
    })


def save_figure(fig, fig_dir, stem, show=False):
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    if not show:
        plt.close(fig)


def plot_all_figures(fig_dir, lang, geom, runup, unbal_rows, bal_rows, unbal_sample, bal_sample, reg_bal, gum_mc, show=False):
    txt = TEXTS[lang]
    configure_plot_style()

    # Palet ramah buta warna (Okabe-Ito)
    c_blue = "#0072B2"
    c_orange = "#D55E00"
    c_green = "#009E73"
    c_purple = "#CC79A7"
    c_dark = "#222222"
    c_gray = "#7F7F7F"

    # --------------------------------------------------------------------------
    # Gambar 1: Skema Geometri Rotor + Kurva Run-Up RK4
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))

    R_mm = geom["R"] * 1000.0
    r_h_mm = geom["r_h"] * 1000.0
    d_h_mm = geom["d_h"] * 1000.0
    x_cm_mm = geom["x_cm"] * 1000.0
    r_c_mm = reg_bal["r_c"] * 1000.0

    disc = patches.Circle((0, 0), R_mm, facecolor="#DCE6F1", edgecolor=c_blue, lw=1.8)
    hole = patches.Circle((d_h_mm, 0), r_h_mm, facecolor="white", edgecolor=c_orange, lw=1.8, hatch="///")
    ax1.add_patch(disc)
    ax1.add_patch(hole)

    # Sumbu referensi
    ax1.axhline(0, color=c_gray, lw=0.8, ls=":")
    ax1.axvline(0, color=c_gray, lw=0.8, ls=":")

    # Titik poros, pusat massa, dan massa penyeimbang
    ax1.plot(0, 0, "ko", ms=5, zorder=5)
    ax1.plot(x_cm_mm, 0, "d", color=c_purple, ms=6.5, zorder=6)
    ax1.plot(r_c_mm, 0, "^", color=c_green, ms=8.5, zorder=6)

    ax1.annotate(
        txt["fig1a_origin"], xy=(0, 0), xytext=(-68, -58),
        arrowprops=dict(arrowstyle="->", color=c_dark, lw=0.9), fontsize=8
    )
    ax1.annotate(
        txt["fig1a_hole"], xy=(d_h_mm, r_h_mm), xytext=(8, 66),
        arrowprops=dict(arrowstyle="->", color=c_orange, lw=1.0), fontsize=8, color=c_orange
    )
    ax1.annotate(
        txt["fig1a_cm"], xy=(x_cm_mm, 0), xytext=(-88, 42),
        arrowprops=dict(arrowstyle="->", color=c_purple, lw=1.0), fontsize=8, color=c_purple
    )
    ax1.annotate(
        txt["fig1a_bal"], xy=(r_c_mm, -2), xytext=(12, -82),
        arrowprops=dict(arrowstyle="->", color=c_green, lw=1.0), fontsize=8, color=c_green
    )

    ax1.set_xlim(-120, 120)
    ax1.set_ylim(-115, 115)
    ax1.set_aspect("equal")
    ax1.set_title(txt["fig1a_title"])
    ax1.set_xlabel(txt["fig1a_xlabel"])
    ax1.set_ylabel(txt["fig1a_ylabel"])

    # Panel (b) Run-up RK4
    l1, = ax2.plot(runup["t"], runup["rpm"], color=c_blue, lw=2.0, label=txt["fig1b_rpm_leg"])
    ax2.axhline(1500, color=c_blue, ls="--", lw=1.0, alpha=0.6)
    ax2.text(4.6, 1540, txt["fig1b_ss_label"], color=c_blue, fontsize=8)
    ax2.set_xlabel(txt["fig1b_xlabel"])
    ax2.set_ylabel(txt["fig1b_ylabel1"], color=c_blue)
    ax2.tick_params(axis="y", labelcolor=c_blue)
    ax2.set_ylim(0, 1720)
    ax2.set_title(txt["fig1b_title"])

    ax2_r = ax2.twinx()
    l2, = ax2_r.plot(runup["t"], runup["K_rot"], color=c_orange, lw=1.8, ls="-.", label=txt["fig1b_krot_leg"])
    ax2_r.set_ylabel(txt["fig1b_ylabel2"], color=c_orange)
    ax2_r.tick_params(axis="y", labelcolor=c_orange)
    ax2_r.grid(False)
    ax2_r.set_ylim(0, max(runup["K_rot"]) * 1.15)

    ax2.legend([l1, l2], [txt["fig1b_rpm_leg"], txt["fig1b_krot_leg"]], loc="lower right")
    fig.tight_layout()
    save_figure(fig, fig_dir, "fig1_rotor_geometry_runup", show=show)

    # --------------------------------------------------------------------------
    # Gambar 2: Sinyal Domain Waktu & Spektrum FFT pada 1500 RPM
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.2))

    win_mask = unbal_sample["t"] <= 0.20  # tampilkan 5 siklus (0.20 s) agar gelombang terlihat jelas
    ax1.plot(unbal_sample["t"][win_mask], unbal_sample["a_raw"][win_mask], color=c_orange, lw=1.1, label=txt["before_bal"])
    ax1.plot(bal_sample["t"][win_mask], bal_sample["a_raw"][win_mask], color=c_green, lw=1.1, alpha=0.9, label=txt["after_bal"])
    ax1.set_title(txt["fig2a_title"])
    ax1.set_xlabel(txt["fig2a_xlabel"])
    ax1.set_ylabel(txt["fig2a_ylabel"])
    ax1.legend(loc="upper right")

    f_mask = unbal_sample["freqs"] <= 100.0
    ax2.plot(unbal_sample["freqs"][f_mask], unbal_sample["spectrum"][f_mask], color=c_orange, lw=1.5, label=txt["before_bal"])
    ax2.plot(bal_sample["freqs"][f_mask], bal_sample["spectrum"][f_mask], color=c_green, lw=1.4, label=txt["after_bal"])

    peak_1x_val = unbal_sample["a_1x_meas"]
    ax2.annotate(
        f"{txt['peak_1x']}\n({peak_1x_val:.2f} m/s$^2$)",
        xy=(25.0, peak_1x_val), xytext=(2.5, peak_1x_val * 0.78),
        arrowprops=dict(arrowstyle="->", color=c_dark, lw=0.9), fontsize=8
    )
    ax2.annotate(
        txt["peak_2x"], xy=(50.0, 0.72), xytext=(58.0, peak_1x_val * 0.35),
        arrowprops=dict(arrowstyle="->", color=c_gray, lw=0.8), fontsize=8, color=c_gray
    )
    ax2.set_title(txt["fig2b_title"])
    ax2.set_xlabel(txt["fig2b_xlabel"])
    ax2.set_ylabel(txt["fig2b_ylabel"])
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, peak_1x_val * 1.15)
    ax2.legend(loc="upper right")

    fig.tight_layout()
    save_figure(fig, fig_dir, "fig2_time_fft_comparison", show=show)

    # --------------------------------------------------------------------------
    # Gambar 3: Gaya vs RPM & Regresi Linear F terhadap omega^2
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.2))

    rpms = np.array([r["rpm"] for r in unbal_rows])
    w2 = np.array([r["omega2"] for r in unbal_rows])
    F_th = np.array([r["F_theory"] for r in unbal_rows])
    F_fft_m = np.array([r["F_fft_mean"] for r in unbal_rows])
    F_fft_s = np.array([r["F_fft_std"] for r in unbal_rows])
    F_rms = np.array([r["F_rms_mean"] for r in unbal_rows])
    F_bal_m = np.array([r["F_fft_mean"] for r in bal_rows])

    rpm_dense = np.linspace(400, 1850, 200)
    w_dense = rpm_dense * 2.0 * np.pi / 60.0
    ax1.plot(rpm_dense, geom["U_teori"] * w_dense**2, color=c_dark, lw=1.6, ls="--", label=txt["theory_lbl"])
    ax1.errorbar(rpms, F_fft_m, yerr=F_fft_s, fmt="o", color=c_blue, capsize=3, ms=5.5, label=txt["fft_lbl"])
    ax1.plot(rpms, F_rms, "^", color=c_purple, ms=5.5, label=txt["rms_lbl"])
    ax1.plot(rpms, F_bal_m, "s", color=c_green, ms=5.5, label=txt["bal_lbl"])
    ax1.set_title(txt["fig3a_title"])
    ax1.set_xlabel(txt["fig3a_xlabel"])
    ax1.set_ylabel(txt["fig3a_ylabel"])
    ax1.legend(loc="upper left", fontsize=7.8)

    # Panel (b): Regresi F vs omega^2
    w2_line = np.linspace(0, max(w2) * 1.05, 100)
    F_fit_line = reg_bal["U_ukur"] * w2_line + reg_bal["F0"]
    ax2.errorbar(w2, F_fft_m, yerr=F_fft_s, fmt="o", color=c_blue, capsize=3, ms=5.5, label=txt["fft_lbl"])
    ax2.plot(w2_line, F_fit_line, color=c_orange, lw=1.8, label=txt["fit_lbl"])
    eq_str = (
        f"$F = ({reg_bal['U_ukur']*1e3:.4f} \\times 10^{{-3}})\\omega^2 + {reg_bal['F0']:.3f}$\n"
        f"$R^2 = {reg_bal['R2']:.5f}$\n"
        f"$e_{{\\mathrm{{ukur}}}} = ({reg_bal['e_ukur']*1e3:.4f} \\pm {reg_bal['u_e_reg']*1e3:.4f})$ mm"
    )
    ax2.text(
        0.05, 0.70, eq_str, transform=ax2.transAxes, fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor=c_gray, alpha=0.9)
    )
    ax2.set_title(txt["fig3b_title"])
    ax2.set_xlabel(txt["fig3b_xlabel"])
    ax2.set_ylabel(txt["fig3b_ylabel"])
    ax2.legend(loc="lower right", fontsize=8)

    fig.tight_layout()
    save_figure(fig, fig_dir, "fig3_regression_force_omega2", show=show)

    # --------------------------------------------------------------------------
    # Gambar 4: Evaluasi Standar ISO 21940-11 (Sebelum vs Sesudah Balancing)
    # --------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.2, 4.4))

    rpm_grid = np.linspace(400, 2000, 300)
    omega_grid = rpm_grid * 2.0 * np.pi / 60.0

    for G, col, ls in [(16.0, c_purple, ":"), (6.3, c_orange, "-."), (2.5, c_green, "--")]:
        e_lim_mm = G / omega_grid
        ax.loglog(rpm_grid, e_lim_mm, color=col, ls=ls, lw=1.6, label=f"ISO 21940-11 G{G:g} ($e\\omega = {G:g}$ mm/s)")

    ax.loglog(rpm_grid, np.full_like(rpm_grid, reg_bal["e_ukur"] * 1000.0), color=c_orange, lw=2.2, label=txt["iso_unbal"])
    ax.loglog(rpm_grid, np.full_like(rpm_grid, reg_bal["e_sisa_ukur"] * 1000.0), color=c_blue, lw=2.2, label=txt["iso_bal"])

    ax.plot(1500, reg_bal["e_ukur"] * 1000.0, "o", color=c_orange, ms=7.5, zorder=5)
    ax.plot(1500, reg_bal["e_sisa_ukur"] * 1000.0, "s", color=c_blue, ms=7.5, zorder=5)
    ax.axvline(1500, color=c_gray, ls=":", lw=1.0)
    ax.text(1525, 1.3, txt["iso_op"], fontsize=8.2, color=c_dark)

    ax.set_title(txt["fig4_title"])
    ax.set_xlabel(txt["fig4_xlabel"])
    ax.set_ylabel(txt["fig4_ylabel"])
    ax.set_xlim(400, 2000)
    ax.set_ylim(0.004, 3.2)
    ax.set_xticks([450, 600, 750, 900, 1200, 1500, 1800])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.legend(loc="upper left", ncol=2, fontsize=7.5, framealpha=0.92)

    fig.tight_layout()
    save_figure(fig, fig_dir, "fig4_iso21940_balancing", show=show)

    # --------------------------------------------------------------------------
    # Gambar 5: Anggaran Ketidakpastian GUM & Validasi Monte Carlo
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.2))

    keys = ["M", "m_eff", "omega", "a1x"]
    contribs = [gum_mc["contrib_pct"][k] for k in keys]
    labels = txt["fig5a_vars"]
    bars = ax1.barh(labels, contribs, color=[c_gray, c_green, c_orange, c_blue], height=0.55)
    for bar, val in zip(bars, contribs):
        ax1.text(val + 1.2, bar.get_y() + bar.get_height() / 2.0, f"{val:.1f}%", va="center", fontsize=8.5)
    ax1.set_xlim(0, max(contribs) * 1.22)
    ax1.set_title(txt["fig5a_title"])
    ax1.set_xlabel(txt["fig5a_xlabel"])

    # Panel (b): Histogram Monte Carlo + Kurva Normal GUM
    e_mc_mm = gum_mc["e_mc"] * 1000.0
    mu_mm = gum_mc["e_nom_1500"] * 1000.0
    sig_mm = gum_mc["u_e_gum"] * 1000.0

    ax2.hist(e_mc_mm, bins=40, density=True, color=c_blue, alpha=0.45, edgecolor="white", label=txt["mc_hist"])
    x_pdf = np.linspace(mu_mm - 4.0 * sig_mm, mu_mm + 4.0 * sig_mm, 300)
    y_pdf = (1.0 / (sig_mm * np.sqrt(2.0 * np.pi))) * np.exp(-0.5 * ((x_pdf - mu_mm) / sig_mm) ** 2)
    ax2.plot(x_pdf, y_pdf, color=c_orange, lw=2.0, label=txt["gum_pdf"])
    ax2.axvline(geom["e_teori"] * 1000.0, color=c_green, ls="--", lw=1.8, label=txt["theory_line"])

    ax2.set_title(txt["fig5b_title"])
    ax2.set_xlabel(txt["fig5b_xlabel"])
    ax2.set_ylabel(txt["fig5b_ylabel"])
    ax2.legend(loc="upper right", fontsize=7.8)

    fig.tight_layout(w_pad=2.5)
    save_figure(fig, fig_dir, "fig5_uncertainty_budget", show=show)
    if show:
        plt.show()


# ==============================================================================
# 8. Orkestrasi Utama
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(description="Simulasi Dinamika Rotasi & Balancing Rotor")
    parser.add_argument("--lang", choices=["id", "en"], default="id", help="Bahasa label grafik (id/en)")
    parser.add_argument("--fig-dir", type=str, default=None, help="Direktori keluaran grafik opsional")
    parser.add_argument("--show", action="store_true", help="Tampilkan seluruh grafik secara interaktif di layar")
    args = parser.parse_args()

    base_dir = Path(__file__).resolve().parent.parent
    data_dir = base_dir / "data"
    fig_dir = Path(args.fig_dir) if args.fig_dir else (base_dir / "figures")
    data_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(42)

    # 1. Geometri & Inersia
    geom = compute_geometry_and_inertia()

    # 2. Run-up RK4
    runup = simulate_runup_rk4(geom["I_O"])

    # 3. Parameter Rig & Sensor MEMS Virtual
    rig_params = {
        "m_eff": 2.50,                   # kg
        "f_n": 1.5,                      # Hz
        "omega_n": 2.0 * np.pi * 1.5,    # rad/s
        "zeta": 0.15,
    }
    sensor_params = {
        "fs": 1000.0,        # Hz
        "T": 2.0,            # s -> df = 0.5 Hz
        "dc_bias": 0.35,     # m/s^2 (~36 mg offset MEMS tanpa kalibrasi nol)
        "sigma_noise": 0.22, # m/s^2
    }
    rpm_list = [450, 600, 750, 900, 1200, 1500, 1800]
    n_trials = 3

    all_omega2, all_F_fft, unbal_rows, unbal_sample = run_rpm_sweep(
        rpm_list, n_trials, geom["U_teori"], rng, rig_params, sensor_params
    )

    # 4. Regresi & Balancing
    reg_bal = regression_and_balancing(
        all_omega2, all_F_fft, geom, rng, rig_params, sensor_params, rpm_list, n_trials
    )

    # 5. Ketidakpastian GUM & Monte Carlo
    gum_mc = uncertainty_gum_and_mc(geom, unbal_sample, rig_params, rng)

    # Hitung persentase reduksi getaran 1xRPM pada 1500 RPM
    a1x_before_1500 = unbal_rows[5]["a1x_mean"]
    a1x_after_1500 = reg_bal["bal_rows"][5]["a1x_mean"]
    reduction_pct = (1.0 - a1x_after_1500 / a1x_before_1500) * 100.0

    results_json = {
        "geometry": {k: float(v) for k, v in geom.items()},
        "runup": {
            "tau_motor_Nm": runup["tau_motor"],
            "tau_f_Nm": runup["tau_f"],
            "b_Nms_rad": float(runup["b"]),
            "omega_target_rads": float(runup["omega_target"]),
            "omega_end_rads": float(runup["omega"][-1]),
            "K_rot_end_J": float(runup["K_rot"][-1]),
            "P_motor_end_W": float(runup["P_motor"][-1]),
            "t_98_s": runup["t_98"],
            "W_net_J": runup["W_net"],
            "delta_K_J": runup["delta_K"],
            "work_energy_abs_res_J": runup["work_energy_abs_res"],
            "work_energy_rel_res": runup["work_energy_rel_res"],
        },
        "rig_and_sensor": rig_params | sensor_params,
        "unbalanced_sweep": unbal_rows,
        "balanced_sweep": reg_bal["bal_rows"],
        "regression_and_balancing": {
            k: v for k, v in reg_bal.items() if k not in ("bal_rows", "bal_sample_1500")
        } | {
            "a1x_before_1500_mps2": float(a1x_before_1500),
            "a1x_after_1500_mps2": float(a1x_after_1500),
            "vibration_reduction_pct": float(reduction_pct),
            "iso_g25_limit_mms": 2.5,
            "pass_iso_g25": bool(reg_bal["ew_bal_ukur_mms"] <= 2.5),
        },
        "uncertainty_gum_mc": {
            k: v for k, v in gum_mc.items() if k != "e_mc"
        },
    }

    save_data_files(
        data_dir, unbal_sample, reg_bal["bal_sample_1500"],
        unbal_rows, reg_bal["bal_rows"], results_json
    )

    plot_all_figures(
        fig_dir, args.lang, geom, runup, unbal_rows, reg_bal["bal_rows"],
        unbal_sample, reg_bal["bal_sample_1500"], reg_bal, gum_mc,
        show=args.show,
    )

    # Cetak ringkasan hasil
    print("=" * 68)
    print("RINGKASAN SIMULASI DINAMIKA ROTASI & BALANCING ROTOR")
    print("=" * 68)
    print(f"Massa rotor (M)             : {geom['M']:.5f} kg (numerik: {geom['M_num']:.5f} kg, galat {geom['rel_err_M_pct']:.4f}%)")
    print(f"Eksentrisitas teori (e)     : {geom['e_teori']*1e3:.5f} mm (numerik: {abs(geom['x_cm_num'])*1e3:.5f} mm, galat {geom['rel_err_xcm_pct']:.4f}%)")
    print(f"Momen inersia I_O           : {geom['I_O']*1e3:.5f} x 10^-3 kg.m^2 (galat numerik {geom['rel_err_IO_pct']:.4f}%)")
    print(f"Sisa identitas Steiner      : {geom['steiner_residual']:.2e} kg.m^2")
    print(f"Sisa relatif Usaha-Energi   : {runup['work_energy_rel_res']:.2e} (t_98% = {runup['t_98']:.3f} s, K_rot = {runup['K_rot'][-1]:.2f} J)")
    print("-" * 68)
    print(f"Regresi U_ukur              : ({reg_bal['U_ukur']*1e3:.4f} +/- {reg_bal['u_U_reg']*1e3:.4f}) g.m | R^2 = {reg_bal['R2']:.5f}")
    print(f"Eksentrisitas ukur (e_ukur) : ({reg_bal['e_ukur']*1e3:.4f} +/- {reg_bal['u_e_reg']*1e3:.4f}) mm (beda {reg_bal['disc_e_pct']:+.2f}% dr teori)")
    print(f"Massa penyeimbang ideal/psg : {reg_bal['m_c_ideal_g']:.3f} g / {reg_bal['m_c_installed_g']:.3f} g @ r_c = {reg_bal['r_c']*1e3:.0f} mm")
    print(f"Reduksi getaran @1500 RPM   : {a1x_before_1500:.3f} -> {a1x_after_1500:.3f} m/s^2 ({reduction_pct:.2f}%)")
    print(f"ISO 21940-11 @1500 RPM      : Awal = {reg_bal['ew_unbal_mms']:.2f} mm/s | Akhir = {reg_bal['ew_bal_ukur_mms']:.2f} mm/s (Batas G2.5 = 2.50 mm/s)")
    print("-" * 68)
    print(f"GUM e @1500 RPM             : ({gum_mc['e_nom_1500']*1e3:.4f} +/- {gum_mc['u_e_gum']*1e3:.4f}) mm (u_rel = {gum_mc['rel_u_comb_pct']:.2f}%)")
    print(f"Monte Carlo (N={gum_mc['n_mc']})      : ({gum_mc['mc_mean']*1e3:.4f} +/- {gum_mc['mc_std']*1e3:.4f}) mm (beda std {gum_mc['gum_vs_mc_std_diff_pct']:.2f}%)")
    print("=" * 68)


if __name__ == "__main__":
    main()
