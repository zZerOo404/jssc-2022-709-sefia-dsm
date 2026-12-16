"""
p2_system_dsm.py — System-level NTF synthesis, CIFF coefficient scaling,
kT/C noise budget, and behavioral simulation for JSSC-2022-709
(3rd-order discrete-time SC Delta-Sigma Modulator with SEFIA, OSR=125, 1-bit).
"""
import numpy as np

# 1. Design 3rd-order NTF with optimized zeros for OSR=125, 1-bit quantizer
OSR = 125
fs = 200e3
bw = fs / (2 * OSR)  # 800 Hz
vdd = 1.5
vref = 1.5  # differential VREF = +/- 1.5 V (VREFP=1.5, VREFN=0 -> Vref_diff = 1.5 V)

# Optimized NTF zeros for 3rd order: z = 1, exp(+/- j * sqrt(3/5) * pi/OSR)
theta_z = np.sqrt(3.0 / 5.0) * np.pi / OSR
g_res_ideal = 2 * (1 - np.cos(theta_z))  # local resonator feedback product g = c2 * c3 * g_fb
print(f"OSR={OSR}, BW={bw:.1f} Hz, optimal resonator g_ideal = {g_res_ideal:.6e}")

# Let's check NTF pole placement for H_inf ~ 1.45 - 1.55 (1-bit 3rd order stable MSA)
# Standard Schreier 3rd-order Butterworth-like poles for H_inf = 1.5:
# NTF(z) = (z - 1)(z^2 - (2 - g)z + 1) / D(z)
# Let's synthesize D(z) cleanly via Butterworth mapping or direct optimization
def synth_ntf_3rd(h_inf=1.5, g=g_res_ideal):
    # Parameterize D(z) = (z - p0)(z^2 - 2 r cos(phi) z + r^2)
    # Using Butterworth-style scaled cutoff wc so max|NTF(e^jw)| = h_inf
    from scipy.signal import butter
    lo, hi = 0.01, 0.45
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        b, a = butter(3, mid, btype='high')
        # Replace numerator with our exact optimized-zero numerator
        num = np.polymul([1.0, -1.0], [1.0, -(2.0 - g), 1.0])
        # Scale num so leading coeff is 1 (monic NTF -> NTF(inf)=1)
        den = a / a[0]
        w = np.linspace(0, np.pi, 4096)
        z = np.exp(1j * w)
        H = np.polyval(num, z) / np.polyval(den, z)
        peak = np.max(np.abs(H))
        if peak > h_inf:
            hi = mid
        else:
            lo = mid
    return num, den, peak

num, den, peak = synth_ntf_3rd(h_inf=1.50, g=g_res_ideal)
print(f"Synthesized NTF (H_inf={peak:.4f}):")
print("  num:", num)
print("  den:", den)

# Compute Loop Filter L1(z) = (1 - NTF(z)) / NTF(z) = (den - num) / num
# For CIFF with delaying 1st integrator I1(z)=z^-1/(1-z^-1) and resonator [I2, I3]
# Wait: check exact Fig. 8 timing!
# Stage 1: samples on phi1, integrates on phi2 -> delaying: H1(z) = c1 * z^-1 / (1 - z^-1) (at phi2)
# Stage 2: samples Stage 1 (valid on phi2) on phi2, integrates on phi1 -> H2(z) = c2 / (1 - z^-1) (no extra full-cycle delay relative to phi2->phi1!)
# Stage 3: samples Stage 2 (valid on phi1) on phi1, integrates on phi2 -> H3(z) = c3 * z^-1 / (1 - z^-1) (total 1 cycle delay from phi2(n) -> phi1(n+0.5) -> phi2(n+1)!)
# Wait! Let's trace discrete-time sample index k carefully!
# Cycle k consists of:
#   phi1[k] (first half of cycle k):
#     - Stage 1: AZ + samples V_in[k] onto CS1
#     - Stage 2: integrates CS2 (holding V1[k-1]) into CINT2, AND local resonator x (holding V3[k-1]) into CINT2!
#                So V2[k] = V2[k-1] + c2 * V1[k-1] - g2 * V3[k-1]
#     - Stage 3: AZ + samples V2[k] onto CS3
#   phi2[k] (second half of cycle k):
#     - Stage 1: integrates (V_in[k] - V_DAC[k-1]) into CINT1!
#                Wait: Y[k-1] was latched at end of phi2[k-1] (phi_EVAL)!
#                So V1[k] = V1[k-1] + c1 * (V_in[k] - Y[k-1])
#     - Stage 2: AZ + samples V1[k] onto CS2, and resonator samples V3[k] onto Cx
#     - Stage 3: integrates CS3 (holding V2[k]) into CINT3!
#                So V3[k] = V3[k-1] + c3 * V2[k]
#     - Passive feedforward sum + Quantizer (at end of phi2[k], phi_EVAL):
#                Vsum[k] = f1*V1[k] + f2*V2[k] + f3*V3[k] + f0*V_in[k]
#                Y[k] = sign(Vsum[k])
#
# CHECK Z-TRANSFORMS OF THIS EXACT FIG. 8 TIMING!
#   V1(z) = c1 * (U(z) - z^-1 Y(z)) / (1 - z^-1)
#   V2(z) = (c2 * z^-1 V1(z) - g2 * z^-1 V3(z)) / (1 - z^-1)
#   V3(z) = c3 * V2(z) / (1 - z^-1)
# Look at V2 & V3 loop:
#   V2(z) * (1 - z^-1) = c2*z^-1*V1(z) - g2*c3*z^-1 / (1 - z^-1) * V2(z)
#   V2(z) * [ (1 - z^-1)^2 + g2*c3*z^-1 ] = c2 * z^-1 * (1 - z^-1) * V1(z)
#   WHOA!! Look at the denominator: (1 - z^-1)^2 + (g2*c3)*z^-1 = 1 - (2 - g2*c3)*z^-1 + z^-2 !!
#   THAT HAS EXACTLY UNIT-CIRCLE OPTIMIZED NTF ZEROS AT cos(theta) = 1 - g2*c3/2!!
#   And look at the loop transfer function from -Y(z) to Vsum(z):
#     -V1(z)/Y(z) = c1 * z^-1 / (1 - z^-1)
#     -V2(z)/Y(z) = c1*c2 * z^-2 / [ (1 - z^-1)^2 + g*z^-1 ]  (Wait: multiplied by 1/(1-z^-1) -> denominator is (1-z^-1)[(1-z^-1)^2 + g*z^-1]!)
#     -V3(z)/Y(z) = c1*c2*c3 * z^-2 / { (1 - z^-1) * [ (1 - z^-1)^2 + g*z^-1 ] }
#   Notice that:
#     L1(z) = [ a1 * z^-1 * ((1 - z^-1)^2 + g*z^-1) + a2 * z^-2 * (1 - z^-1) + a3 * z^-2 ] / { (1 - z^-1) * ((1 - z^-1)^2 + g*z^-1) }
#   Wait: check the powers of z^-1 in the numerator of L1(z)!
#     num_NTF(z) = (1 - z^-1)*((1 - z^-1)^2 + g*z^-1) = 1 + n1*z^-1 + n2*z^-2 + n3*z^-3
#     den_NTF(z) = 1 + d1*z^-1 + d2*z^-2 + d3*z^-3
#     den_NTF(z) - num_NTF(z) = (d1-n1)*z^-1 + (d2-n2)*z^-2 + (d3-n3)*z^-3
#   Match with:
#     a1 * (z^-1 - (2-g)*z^-2 + z^-3) + a2 * (z^-2 - z^-3) + a3 * z^-2
#     Coeff of z^-1: a1 = d1 - n1
#     Coeff of z^-3: a1 - a2 = d3 - n3  => a2 = a1 - (d3 - n3)
#     Coeff of z^-2: -(2-g)*a1 + a2 + a3 = d2 - n2 => a3 = (d2 - n2) + (2-g)*a1 - a2
#   EXACT 3-EQUATION CLOSED-FORM SOLUTION!! ZERO APPROXIMATION!!

n1, n2, n3 = num[1], num[2], num[3]
d1, d2, d3 = den[1], den[2], den[3]
g = g_res_ideal

a1 = d1 - n1
a2 = a1 - (d3 - n3)
a3 = (d2 - n2) + (2.0 - g) * a1 - a2

print(f"\nExact unscaled CIFF loop coefficients (for Fig. 8 exact clock timing):")
print(f"  a1 = c1*f1       = {a1:.6f}")
print(f"  a2 = c1*c2*f2    = {a2:.6f}")
print(f"  a3 = c1*c2*c3*f3 = {a3:.6f}")
print(f"  g  = c3*g2       = {g:.6e}")

# Verify NTF algebraically
L1_num = np.array([0.0, a1, -(2-g)*a1 + a2 + a3, a1 - a2])
NTF_check_den = num + L1_num
print("  Max coeff error vs target den:", np.max(np.abs(NTF_check_den - den)))

# Now simulate behavioral DSM to find optimal state scaling (c1, c2, c3, f1, f2, f3, f0)
# such that max(|V1|, |V2|, |V3|) <= 0.35 * Vref (~0.52 V diff at 1.5V, well within SEFIA 1.12V swing!)
def sim_dsm(u, c1, c2, c3, g2, f1, f2, f3, f0, A_dc=1e9, kt_c_sigma=0.0, seed=0):
    N = len(u)
    y = np.zeros(N)
    v1 = np.zeros(N)
    v2 = np.zeros(N)
    v3 = np.zeros(N)
    rng = np.random.default_rng(seed)
    # Finite DC gain leak factor: alpha = 1 / (1 + c / A_dc) approx, leak = A_dc/(A_dc+1)
    # Exact SC integrator with gain A: H(z) = c / (1 + (1+c)/A - z^-1*(1 + 1/A))
    def int_update(v_prev, charge_term, c_ratio):
        if A_dc > 1e8:
            return v_prev + charge_term
        return (v_prev * (1.0 + 1.0/A_dc) + charge_term) / (1.0 + (1.0 + c_ratio)/A_dc)

    y_prev = 0.0
    v1_p, v2_p, v3_p = 0.0, 0.0, 0.0
    noise = rng.normal(0.0, kt_c_sigma, N) if kt_c_sigma > 0 else np.zeros(N)
    for k in range(N):
        # phi1[k]: Stage 2 integrates V1[k-1] and resonator -V3[k-1]
        v2_k = int_update(v2_p, c2 * v1_p - g2 * v3_p, c2 + g2)
        # phi2[k]: Stage 1 integrates (u[k] + noise[k] - y_prev); Stage 3 integrates v2_k
        v1_k = int_update(v1_p, c1 * (u[k] + noise[k] - y_prev), c1)
        v3_k = int_update(v3_p, c3 * v2_k, c3)
        # Quantizer at end of phi2[k]
        vsum = f1 * v1_k + f2 * v2_k + f3 * v3_k + f0 * u[k]
        yk = 1.0 if vsum >= 0.0 else -1.0
        y[k] = yk
        v1[k], v2[k], v3[k] = v1_k, v2_k, v3_k
        y_prev, v1_p, v2_p, v3_p = yk, v1_k, v2_k, v3_k
    return y, v1, v2, v3

def calc_sndr(y, fin_bin, osr=125, discard=1024):
    seg = y[discard:]
    N = len(seg)
    win = np.hanning(N)
    win /= np.sum(win)
    Y = np.fft.rfft(seg * win)
    P = 2.0 * np.abs(Y)**2
    bw_bin = int(np.floor(N / (2.0 * osr)))
    # Signal power (Hanning window spreads across +/- 1..2 bins)
    sig_bins = np.arange(max(1, fin_bin - 2), min(bw_bin + 1, fin_bin + 3))
    Psig = np.sum(P[sig_bins])
    # In-band mask (exclude DC bins 0..2 and signal bins)
    mask = np.ones(bw_bin + 1, dtype=bool)
    mask[:3] = False
    mask[sig_bins] = False
    P_ib = P[:bw_bin + 1]
    Pnd = np.sum(P_ib[mask])
    # Harmonics 2..9
    harm_mask = np.zeros(bw_bin + 1, dtype=bool)
    for h in range(2, 10):
        hb = h * fin_bin
        if hb <= bw_bin:
            harm_mask[max(3, hb-2):min(bw_bin+1, hb+3)] = True
    harm_mask &= mask
    Ph = np.sum(P_ib[harm_mask])
    Pn = np.sum(P_ib[mask & (~harm_mask)])
    sndr = 10 * np.log10(Psig / (Pnd + 1e-30))
    snr = 10 * np.log10(Psig / (Pn + 1e-30))
    thd = 10 * np.log10((Ph + 1e-30) / Psig)
    max_spur = np.max(P_ib[mask])
    sfdr = 10 * np.log10(Psig / (max_spur + 1e-30))
    return sndr, snr, sfdr, thd

# First test unscaled with f0=0 vs f0=1 (direct input feedforward keeps V1 swing small!)
# Note: in Fig. 8, notice C_F1..C_F4!
# With direct input feedforward f0 = 1 (normalized to quantizer input = f1*V1 + f2*V2 + f3*V3 + f0*U):
# Wait: STF(z) = (L0(z) + L1(z)) / (1 + L1(z)) = 1 if L0(z) = 1 -> V1 ONLY processes quantization noise, NOT signal U!
# That gives SUPER small V1 swing and ultra-low distortion (paper Section IV: "feedforward topology for low distortion")!
Nfft = 65536
discard = 2048
fin_bin = 37  # 37/65536 * 200kHz = 112.9 Hz (3rd harm 339Hz, 5th 565Hz, 7th 790Hz all in 800Hz BW!)
t = np.arange(Nfft + discard)
amp_dbfs = -3.0
amp = 10**(amp_dbfs / 20.0)
u = amp * np.sin(2 * np.pi * fin_bin * t / Nfft)

# Unscaled run (c1=c2=c3=1, f0=1.0 -> STF=1)
y0, v1_0, v2_0, v3_0 = sim_dsm(u, 1.0, 1.0, 1.0, g, a1, a2, a3, 1.0)
sndr0, snr0, sfdr0, thd0 = calc_sndr(y0, fin_bin, OSR, discard)
print(f"\nUnscaled (-3 dBFS, f0=1.0): SQNR={snr0:.2f} dB, SNDR={sndr0:.2f} dB")
print(f"  Peak states (normalized to Vref): |V1|={np.max(np.abs(v1_0)):.3f}, |V2|={np.max(np.abs(v2_0)):.3f}, |V3|={np.max(np.abs(v3_0)):.3f}")

# Scale c1, c2, c3 to clean rational capacitor ratios keeping all states <= 0.30 * Vref (<= 0.45 V diff at 1.5V!)
# Choose clean integer/half-integer ratios:
# Target |V1| <= 0.25, |V2| <= 0.25, |V3| <= 0.25 (gives huge headroom even at VDD=1.2V where swing=0.82V diff -> +/-0.41V!)
target_peak = 0.28
c1_s = target_peak / np.max(np.abs(v1_0))
c2_s = target_peak / (np.max(np.abs(v2_0)) * c1_s)
c3_s = target_peak / (np.max(np.abs(v3_0)) * c1_s * c2_s)
print(f"Raw ideal scaling for peak={target_peak}: c1={c1_s:.4f}, c2={c2_s:.4f}, c3={c3_s:.4f}")

# Round to super clean rational capacitor ratios (compatible with square unit MIM caps!)
# Stage 1: CS1 = 1.0 pF (paper Section IV!), CINT1 = 4.0 pF -> c1 = 1/4 = 0.25
# Stage 2: CS2 = 0.20 pF, CINT2 = 0.50 pF -> c2 = 0.40  (or CS2=0.25pF, CINT2=0.50pF -> c2=0.50)
# Stage 3: CS3 = 0.15 pF, CINT3 = 0.50 pF -> c3 = 0.30  (or CS3=0.125pF, CINT3=0.50pF -> c3=0.25)
c1 = 0.25
c2 = 0.40
c3 = 0.25
g2 = g / c3
f1 = a1 / c1
f2 = a2 / (c1 * c2)
f3 = a3 / (c1 * c2 * c3)
f0 = 1.0

# Normalize passive feedforward capacitor weights to sum nicely (e.g. CF_unit = 50 fF)
f_scale = f0  # keep ratios f0 : f1 : f2 : f3
print(f"\nClean Rational Scaled Coefficients:")
print(f"  c1 = CS1/CINT1 = {c1:.4f} (CS1=1.0 pF, CINT1=4.0 pF)")
print(f"  c2 = CS2/CINT2 = {c2:.4f} (CS2=0.20 pF, CINT2=0.50 pF)")
print(f"  c3 = CS3/CINT3 = {c3:.4f} (CS3=0.125 pF, CINT3=0.50 pF)")
print(f"  g2 = Cx/CINT2  = {g2:.6f} (Cx = {g2*500:.2f} fF for CINT2=500 fF -> wait check!)")
print(f"  Feedforward weights: f0={f0:.4f}, f1={f1:.4f}, f2={f2:.4f}, f3={f3:.4f}")
print(f"  Feedforward caps (CF4=100fF for f0=1): CF4={f0*100:.1f}fF, CF1={f1*100:.1f}fF, CF2={f2*100:.1f}fF, CF3={f3*100:.1f}fF")

# Test across amplitudes (-3, -2, -1 dBFS) and finite DC gain (50 dB = 316) + kT/C noise!
kB = 1.380649e-23
T = 300.0
CS1 = 1.0e-12
# Differential switched-cap kT/C noise:
# Each phase (phi1 sample + phi2 DAC transfer) contributes 2*kT/CS1 differential (two caps CS1 in diff pair -> 2 * kT/CS1 per phase -> 4*kT/CS1 total per cycle!)
v_noise_rms_cycle = np.sqrt(4 * kB * T / CS1)
# In-band thermal noise power (normalized to Vref=1.5V, full-scale sine peak = 1.5V -> rms = 1.5/sqrt(2))
v_noise_inband = v_noise_rms_cycle / np.sqrt(OSR)
v_fs_rms = vref / np.sqrt(2.0)
snr_ktc_only = 20 * np.log10(v_fs_rms / v_noise_inband)
print(f"\nkT/C Noise Budget (CS1=1pF, Vref=1.5V, OSR=125):")
print(f"  Per-cycle diff noise sigma = {v_noise_rms_cycle*1e6:.2f} uVrms")
print(f"  In-band kT/C noise = {v_noise_inband*1e6:.2f} uVrms")
print(f"  Ideal FS / kT/C DR limit = {snr_ktc_only:.2f} dB (Paper measured DR = 94.1 dB -> ~{snr_ktc_only-94.1:.1f} dB budget for SEFIA noise!)")

for amp_dbfs in [-10.0, -4.0, -3.0, -2.0, -1.5, -1.0]:
    amp = 10**(amp_dbfs / 20.0)
    u = amp * np.sin(2 * np.pi * fin_bin * t / Nfft)
    y_id, v1, v2, v3 = sim_dsm(u, c1, c2, c3, g2, f1, f2, f3, f0, A_dc=1e9)
    sndr_id, snr_id, _, _ = calc_sndr(y_id, fin_bin, OSR, discard)
    y_50, _, _, _ = sim_dsm(u, c1, c2, c3, g2, f1, f2, f3, f0, A_dc=316.2)  # 50 dB DC gain
    sndr_50, snr_50, _, _ = calc_sndr(y_50, fin_bin, OSR, discard)
    # With kT/C + 1.5x OTA thermal noise (~2.5x kT/C power)
    sigma_norm = (v_noise_rms_cycle * np.sqrt(2.2)) / vref
    y_n, _, _, _ = sim_dsm(u, c1, c2, c3, g2, f1, f2, f3, f0, A_dc=316.2, kt_c_sigma=sigma_norm, seed=42)
    sndr_n, snr_n, _, _ = calc_sndr(y_n, fin_bin, OSR, discard)
    print(f"  Amp={amp_dbfs:5.1f} dBFS | Ideal SQNR={snr_id:6.2f} dB | A=50dB SQNR={snr_50:6.2f} dB | +Noise SNR={snr_n:6.2f} dB | Peaks(V@1.5V): V1={np.max(np.abs(v1))*1.5:.3f}V, V2={np.max(np.abs(v2))*1.5:.3f}V, V3={np.max(np.abs(v3))*1.5:.3f}V")
