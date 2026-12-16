"""
p2_coeff_opt.py — Optimize exact physical capacitor values (GF180MCU MIM-friendly)
for JSSC-2022-709 3rd-order CIFF SEFIA DTDSM (OSR=125, fs=200kHz, VDD=1.5V).
"""
import numpy as np
from scipy.signal import butter

OSR = 125
fs = 200e3
vref = 1.5
theta_z = np.sqrt(3.0 / 5.0) * np.pi / OSR
g_opt = 2 * (1 - np.cos(theta_z))  # 3.79e-4

def synth_ntf(h_inf=1.45, g=g_opt):
    lo, hi = 0.01, 0.45
    num = np.polymul([1.0, -1.0], [1.0, -(2.0 - g), 1.0])
    w = np.linspace(0, np.pi, 4096)
    z = np.exp(1j * w)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        _, a = butter(3, mid, btype='high')
        den = a / a[0]
        peak = np.max(np.abs(np.polyval(num, z) / np.polyval(den, z)))
        if peak > h_inf:
            hi = mid
        else:
            lo = mid
    return num, den, peak

def sim_dsm(u, c1, c2, c3, g2, f1, f2, f3, f0, A_dc=1e9, kt_c_sigma=0.0, seed=0):
    N = len(u)
    y = np.zeros(N)
    v1 = np.zeros(N)
    v2 = np.zeros(N)
    v3 = np.zeros(N)
    rng = np.random.default_rng(seed)
    noise = rng.normal(0.0, kt_c_sigma, N) if kt_c_sigma > 0 else np.zeros(N)
    def upd(vp, dq, cr):
        if A_dc > 1e8:
            return vp + dq
        return (vp * (1.0 + 1.0/A_dc) + dq) / (1.0 + (1.0 + cr)/A_dc)
    yp = v1p = v2p = v3p = 0.0
    for k in range(N):
        v2k = upd(v2p, c2 * v1p - g2 * v3p, c2 + g2)
        v1k = upd(v1p, c1 * (u[k] + noise[k] - yp), c1)
        v3k = upd(v3p, c3 * v2k, c3)
        vsum = f1 * v1k + f2 * v2k + f3 * v3k + f0 * u[k]
        yk = 1.0 if vsum >= 0.0 else -1.0
        y[k], v1[k], v2[k], v3[k] = yk, v1k, v2k, v3k
        yp, v1p, v2p, v3p = yk, v1k, v2k, v3k
    return y, v1, v2, v3

def calc_metrics(y, fin_bin, osr=125, discard=1024):
    seg = y[discard:]
    N = len(seg)
    win = np.hanning(N)
    win /= np.sum(win)
    Y = np.fft.rfft(seg * win)
    P = 2.0 * np.abs(Y)**2
    bw_bin = int(np.floor(N / (2.0 * osr)))
    P_ib = P[:bw_bin + 1]
    sig_bins = np.arange(max(1, fin_bin - 2), min(bw_bin + 1, fin_bin + 3))
    Psig = np.sum(P_ib[sig_bins])
    mask = np.ones(bw_bin + 1, dtype=bool)
    mask[:3] = False
    mask[sig_bins] = False
    Pnd = np.sum(P_ib[mask])
    return 10 * np.log10(Psig / (Pnd + 1e-30))

# Choose H_inf = 1.44 (high MSA ~ -1.8 dBFS, SQNR > 105 dB)
# Physical MIM-friendly capacitors (using unit MIM caps in GF180MCU):
# Notice: if C_S1 = 1.0 pF, C_INT1 = 5.0 pF -> c1 = 0.20
#         if C_S2 = 0.30 pF, C_INT2 = 1.0 pF -> c2 = 0.30
#         if C_S3 = 0.10 pF, C_INT3 = 1.0 pF -> c3 = 0.10
#         Resonator: g_opt = 3.79e-4 => g2 = g_opt / c3 = 3.79e-3
#         Wait: if C_INT2 = 2.0 pF, C_S2 = 0.60 pF (c2=0.30), then C_x = g2 * C_INT2 = 7.6 fF!
#         Or even simpler: C_S3 = 0.05 pF (50 fF), C_INT3 = 1.0 pF -> c3 = 0.05, g2 = 7.58e-3,
#         with C_INT2 = 1.5 pF -> C_x = 11.4 fF (~12 fF MIM cap -> g = 4.0e-4, almost exact optimal zero!)
num, den, peak = synth_ntf(h_inf=1.44, g=4.0e-4)
n1, n2, n3 = num[1], num[2], num[3]
d1, d2, d3 = den[1], den[2], den[3]
g = 4.0e-4
a1 = d1 - n1
a2 = a1 - (d3 - n3)
a3 = (d2 - n2) + (2.0 - g) * a1 - a2

# Clean physical capacitor table:
CS1, CINT1 = 1.0, 5.0        # pF -> c1 = 0.20
CS2, CINT2 = 0.50, 1.50      # pF -> c2 = 1/3 = 0.3333
CS3, CINT3 = 0.05, 0.50      # pF -> c3 = 0.10 (Wait: let's check V3 swing with c3=0.10 vs 0.20!)
# Let's try CS3 = 0.10, CINT3 = 0.50 -> c3 = 0.20, OR CS3 = 0.06, CINT3 = 0.60 -> c3 = 0.10
for (CS1, CINT1, CS2, CINT2, CS3, CINT3, Cx) in [
    (1.0, 5.0, 0.45, 1.50, 0.05, 0.50, 0.006),  # c1=0.20, c2=0.30, c3=0.10, g2=0.004 -> g=4e-4
    (1.0, 4.0, 0.50, 1.25, 0.10, 0.50, 0.0025), # c1=0.25, c2=0.40, c3=0.20, g2=0.002 -> g=4e-4
    (1.0, 5.0, 0.50, 1.50, 0.10, 1.00, 0.006),  # c1=0.20, c2=0.333, c3=0.10, g2=0.004 -> g=4e-4
]:
    c1, c2, c3, g2 = CS1/CINT1, CS2/CINT2, CS3/CINT3, Cx/CINT2
    f0 = 1.0
    f1 = a1 / c1
    f2 = a2 / (c1 * c2)
    f3 = a3 / (c1 * c2 * c3)
    # Normalize passive FF caps so smallest cap (CF4 for f0) is 50 fF (or 40 fF):
    # Wait: check total capacitive load on each integrator from FF summing!
    # Csum_total = CF4 + CF1 + CF2 + CF3
    cu = 40.0  # fF -> CF4 = 40 fF
    CF4, CF1, CF2, CF3 = f0*cu, f1*cu, f2*cu, f3*cu
    print(f"\nConfig: CS1={CS1}p, CINT1={CINT1}p (c1={c1:.3f}) | CS2={CS2}p, CINT2={CINT2}p (c2={c2:.3f}) | CS3={CS3}p, CINT3={CINT3}p (c3={c3:.3f}), Cx={Cx*1000:.1f}f (g={c3*g2:.1e})")
    print(f"  FF weights: f0={f0:.2f}, f1={f1:.2f}, f2={f2:.2f}, f3={f3:.2f}  =>  CF4={CF4:.1f}f, CF1={CF1:.1f}f, CF2={CF2:.1f}f, CF3={CF3:.1f}f (sum={CF4+CF1+CF2+CF3:.1f}fF)")
    Nfft, discard, fin_bin = 65536, 2048, 37
    t = np.arange(Nfft + discard)
    for amp_db in [-3.0, -2.0, -1.5]:
        u = (10**(amp_db/20.0)) * np.sin(2*np.pi*fin_bin*t/Nfft)
        y, v1, v2, v3 = sim_dsm(u, c1, c2, c3, g2, f1, f2, f3, f0, A_dc=316.2)
        sqnr = calc_metrics(y, fin_bin, OSR, discard)
        print(f"    {amp_db:4.1f} dBFS | SQNR(50dB)={sqnr:6.2f} dB | Max|V1|={np.max(np.abs(v1))*1.5:.3f}V, |V2|={np.max(np.abs(v2))*1.5:.3f}V, |V3|={np.max(np.abs(v3))*1.5:.3f}V")
