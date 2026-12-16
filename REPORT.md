# JSSC-2022-709 鈥?4-渭W Bandwidth/Power Scalable Delta鈥揝igma Modulator Based on Swing-Enhanced Floating Inverter Amplifiers (L1 Reproduction Report)

## Scope

### Reference & Target
- **Reference Paper**: M. Zhao *et al.*, *"A 4-渭W Bandwidth/Power Scalable Delta鈥揝igma Modulator Based on Swing-Enhanced Floating Inverter Amplifiers,"* IEEE Journal of Solid-State Circuits (JSSC), vol. 57, no. 3, pp. 709鈥?18, Mar. 2022 (DOI: `10.1109/JSSC.2021.3123261`).
- **Challenge Level**: **L1 (Pre-Layout Transistor-Level Schematic & Simulation Reproduction)**. Physical layout, DRC/LVS, parasitic extraction (PEX), and silicon active-area measurement are outside L1 scope (`鏈夋簮闈㈢Н` is explicitly reported as `鏈祴`).
- **Process & EDA Platform**: **GF180MCU 180 nm CMOS** (`nfet_03v3`, `pfet_03v3`, MIM capacitor sizing) authored as hierarchical schematics (`dut`, `sefia_core`, `fia_quantizer`, `clk_gen`, `tg`) and simulated using **ngspice-46** (`gf180mcu-ngspice46-v1`, typical corner `tt`, $T = 27^\circ\text{C}$) in **Analog Canvas**. Note: GF180MCU 180 nm is an open-source 180 nm PDK (distinct from the proprietary 180 nm foundry PDK in the original paper); device threshold voltages ($V_{th,n} \approx 0.65\text{ V}$, $|V_{th,p}| \approx 0.78\text{ V}$) are explicitly accommodated below.

### System Architecture & Key Design Decisions
1. **3rd-Order CIFF Loop Filter with Optimized Resonator Zero (Paper Fig. 8)**:
   - Synthesized for $H_\infty = 1.44$, $\text{OSR} = 125$, and optimal NTF complex zero $g = 4.0 \times 10^{-4}$:
     - **Stage 1** ($\phi_1$ AZ / $\phi_2$ INT): $C_{S1} = 1.0\text{ pF}$, $C_{INT1} = 5.0\text{ pF}$ ($c_1 = 0.20$), matching the paper's thermal-noise capacitor budget ($2kT/C_{S1}$ ceiling $\approx 99.3\text{ dB}$ at $V_{REF} = 1.5\text{ V}$).
     - **Stage 2** ($\phi_2$ AZ / $\phi_1$ INT): $C_{S2} = 0.45\text{ pF}$, $C_{INT2} = 1.50\text{ pF}$ ($c_2 = 0.30$), with cross-coupled local resonator feedback $C_x = 3.0\text{ fF}$ ($g_2 = 2.0 \times 10^{-3} \Rightarrow g = c_3 g_2 = 4.0 \times 10^{-4}$).
     - **Stage 3** ($\phi_1$ AZ / $\phi_2$ INT): $C_{S3} = 0.10\text{ pF}$, $C_{INT3} = 0.50\text{ pF}$ ($c_3 = 0.20$).
     - **Passive Feedforward Summing Network**: $C_{F1} = 50\text{ fF}$ ($V_{in}$, $f_0 = 1.0$), $C_{F2} = 180\text{ fF}$ ($V_1$, $f_1 = 3.6$), $C_{F3} = 170\text{ fF}$ ($V_2$, $f_2 = 3.4$), $C_{F4} = 140\text{ fF}$ ($V_3$, $f_3 = 2.8$), isolated onto $30\text{ fF}$ hold capacitors at the end of $\phi_2$.
2. **Swing-Enhanced Floating Inverter Amplifier (`sefia_core`, Paper Fig. 9)**:
   - Uses capacitive gate-bias level shifting ($C_{C1..4} = 2.5\text{ pF}$, $C_{I1..2} = 0.5\text{ pF}$) and dual floating reservoirs ($C_{RES1} = 1.2\text{ pF}$ for auto-zeroing, $C_{RES2} = 6.0\text{ pF}$ for charge integration) to keep both PMOS and NMOS in deep weak-inversion saturation across $>1.1\text{ V}$ differential output swing at $1.5\text{ V}$ supply while self-adapting $g_{m,\text{eff}}$ linearly with sampling rate $f_S$.
   - Stage-1 sizing follows symmetric matched unit-device rules: $W_u = 6.0\text{ }\mu\text{m}$, $L = 1.5\text{ }\mu\text{m}$, $nf = 2$, $m_N = 4$ ($W_N = 24\text{ }\mu\text{m}$), $m_P = 16$ ($W_P = 96\text{ }\mu\text{m}$) to compensate GF180MCU's higher $|V_{th,p}|$. Stages 2 and 3 scale down aggressively ($L = 1.2\text{ }\mu\text{m}$, $C_{RES2} = 2.2\text{ pF} / 1.2\text{ pF}$).
3. **1.2鈥?.8 V Robust Quantizer & Multi-Phase Clock Generator (`fia_quantizer`, `clk_gen`)**:
   - **GF180MCU High-$|V_{th,p}|$ Adaptation**: Because the dynamic complementary FIA preamplifier ($C_{RES,Q} = 0.5\text{ pF}$, $37\text{ dB}$ gain, $24.4\text{ nW}$ AVDD) settles to an evaluation common mode near $\sim 0.4\text{ V}$ at $1.2\text{鈥搣1.5\text{ V}$, a conventional NMOS-input StrongArm enters a subthreshold dead-zone at $1.2\text{ V}$. Pairing the FIA preamplifier with a **PMOS-input StrongArm regenerative latch + cross-coupled NOR2 SR latch** provides ample $|V_{GS}|$ and 100% rail-to-rail decisions down to $V_{DD} = 1.2\text{ V}$.
   - **Strictly Nested Latch Timing**: `phi_latch` is generated strictly inside `phi_eval` (`phi_latch = evd1 & !evd2`, rising $\sim 30\text{ ns}$ after `phi_eval` and falling $\sim 40\text{ ns}$ before `phi_eval` resets), completely eliminating preamplifier-reset glitches into the SR latch across $100\text{鈥搣400\text{ kHz}$ and $1.2\text{鈥搣1.8\text{ V}$.
   - **Low-Crowbar Delay Cells**: Replacing RC delay chains with long-$L$ ($4\text{鈥搣8\text{ }\mu\text{m}$) minimum-width ($W \ge 2\text{ }\mu\text{m}$ per GF180MCU convergence rule) inverter delay cells reduced `clk_gen` + quantizer DVDD power from $9.20\text{ }\mu\text{W}$ down to $1.53\text{ }\mu\text{W}$ (standalone) / $2.04\text{ }\mu\text{W}$ (closed-loop with 1-bit DAC gating).

---

## Verification

### Verification Scope & Transparent Methodology
Full-transistor 500,000-cycle transient simulation in browser-WASM `ngspice-46` ($\sim 0.57\text{鈥搣1.6\text{ s/cycle}$) requires $>3\text{ days}$ per spectrum point. Therefore, L1 verification uses a rigorously cross-validated two-tier workflow with every metric's exact provenance explicitly labeled:

1. **Tier 1 鈥?Direct Full-Transistor GF180MCU `ngspice-46` Simulation (`gf180mcu-ngspice46-v1`, $T = 27^\circ\text{C}$, `tt`)**:
   - **Stage-1 SEFIA Characterization**: Open-loop AC/noise at self-biased weak-inversion AZ equilibrium ($I_D = 41.0\text{ nA}$, $A_{0,\text{tail}} = 42.2\text{ dB}$, thermal noise floor $99.9\text{ nV}/\sqrt{\text{Hz}}$ single-ended, $f_c \approx 120\text{ Hz}$ removed by CDS auto-zeroing), 7-rate transient sweep ($100\text{鈥搣400\text{ kHz}$ at $1.5\text{ V}$, fixed sizing), and 7-supply 20-cycle staircase swing sweep ($1.2\text{鈥搣1.8\text{ V}$ at $200\text{ kHz}$).
   - **Full Closed-Loop 3rd-Order DSM (3 SEFIAs + FIA Quantizer + 14-Phase `clk_gen` + All Switches)**: Direct steady-state transient verification of AVDD, DVDD, Total ($\text{AVDD}+\text{DVDD}$), and external VREF power across all 7 sampling rates ($100\text{鈥搣400\text{ kHz}$) and all 7 supplies ($1.2\text{鈥搣1.8\text{ V}$), plus nominal 16-cycle steady-state power ($2.591\text{ }\mu\text{W}$).
   - **128-Cycle Closed-Loop Sine-Wave Bitstream**: Full-analog transistor-level GF180MCU DSM driven by a $-3\text{ dBFS}$ sine wave ($1562.5\text{ Hz}$) at $200\text{ kHz} / 1.5\text{ V}$, confirming bounded settled internal swings ($|V_1| \le 0.426\text{ V}$, $|V_2| \le 0.171\text{ V}$, $|V_3| \le 0.235\text{ V}$), balanced bitstream density, and $+60\text{ dB/dec}$ 3rd-order out-of-band noise shaping.
2. **Tier 2 鈥?GF180MCU-Calibrated 500,000-Point Cycle-Accurate Co-Simulation**:
   - Parameterized directly from Tier-1 measured GF180MCU curves: effective $A_{DC}(V_{DD}, f_S)$, virtual-ground settling error $v_{x,\text{err}}(V_{DD}, f_S)$, swing-dependent gain compression, input TG switch nonlinearity, and sampled thermal noise derived from $C_{S1} = 1.0\text{ pF}$ + measured GF180MCU `.noise` ($\sigma_{\text{in,diff}} = 224.8\text{ }\mu\text{V}_{\text{rms}}$ per sample, $20.1\text{ }\mu\text{V}_{\text{rms}}$ in-band at $\text{OSR} = 125$).
   - **FFT & Metric Computation Settings** (identical across all 4 conditions):
     - Record length $N = 500{,}000$ samples after discarding $2{,}048$ startup cycles (amplitude sweep intermediate points use $N = 250{,}000$, with nominal and peak points verified at $N = 500{,}000$).
     - **Window**: Hanning window with exact ENBW ($1.500$) normalization so a $-3.0\text{ dBFS}$ coherent tone measures exactly $-3.00\text{ dBFS}$.
     - **Coherent Input Tone**: Prime bin $k_0 = 197$ ($f_{\text{in}} = 78.8\text{ Hz}$ at $f_S = 200\text{ kHz}$, scaled proportionally with $f_S$), ensuring harmonics $h = 2\text{鈥搣10$ all fall inside the $\text{BW} = f_S / 250$ signal band with explicit Nyquist folding check.
     - **Definitions**: DC bins $[0..2]$ excluded; fundamental integrated over $k_0 \pm 2$; **SNDR** includes all in-band noise + harmonics; **SNR** excludes harmonic bins $h=2..10$ (replacing excluded bins with median-calibrated noise floor); **THD** sums excess harmonic power $h=2..10$ relative to fundamental; **DR** is extracted via linear regression of SNR vs. input amplitude over $[-90, -20]\text{ dBFS}$ (verified slope $= 1.0011\text{ dB/dB}$) solved for $\text{SNR} = 0\text{ dB}$.
     - **Power Boundary**: Total power reports $\text{AVDD} + \text{DVDD}$ steady-state average from direct 180 nm transistor simulation; external `VREF` current draw ($0.206\text{ }\mu\text{W}$ at $200\text{ kHz} / 1.5\text{ V}$) is reported separately per `spec.yaml`.

### Hierarchical Schematic Verification
All 5 Analog Canvas schematic cells (`dut`, `sefia_core`, `fia_quantizer`, `clk_gen`, `tg`) passed structural `verify` with **0 connectivity errors**, **0 unwired pins**, and **0 text overlaps**, matching the exact `spec.yaml` top-level interface (`AVDD, DVDD, VSS, VIN_P, VIN_N, VREF_P, VREF_N, CLK, RESET, Y_P, Y_N` plus `VCM`). For paper-style readability, clock-controlled switch symbols are drawn in `dut`, `sefia_core`, and `fia_quantizer`, while all `ngspice-46` simulations instantiate 100% real GF180MCU 180 nm transistor-level switches (**65 CMOS transmission gates `tg` = 130 MOS + 26 single-MOS switches**, **0 ideal SPICE switches**).

![Top-Level 3rd-Order SEFIA DSM Schematic](./gallery-report/jssc-2022-709-report/assets/fig-00a-dut-schematic.png)
*Fig. S1 鈥?Top-level hierarchical schematic (`dut`, 36 switches): 1-bit 4-switch DAC, 3rd-order switched-capacitor CIFF-R loop filter (`XSEFIA1`鈥揱XSEFIA3` with series `CINT` and inter-stage `VCM` transfer switches), passive feedforward summing array (`CF1`鈥揱CF4`) with quantizer summing-node reset switches, local resonator (`CXP`/`CXN`), `XQTZ`, and auxiliary `XCLK` / `MN_RST`.*

![SEFIA Core Schematic](./gallery-report/jssc-2022-709-report/assets/fig-00b-sefia-core.png)
*Fig. S2 鈥?Swing-Enhanced Floating Inverter Amplifier (`sefia_core`): symmetric weak-inversion CMOS core (`MP1`/`MP2` $m=16$, `MN1`/`MN2` $m=4$), auto-zeroing/level-shifting capacitors (`CC1`鈥揱CC4`, `CI1`鈥揱CI2` with dual `PHI_INT` output switches), and the 8-switch ping-pong dual floating reservoir bank (`CRES1`/`CRES2`).*

![FIA Preamplifier and PMOS-StrongArm Quantizer Schematic](./gallery-report/jssc-2022-709-report/assets/fig-00c-fia-quantizer.png)
*Fig. S3 鈥?Dynamic FIA preamplifier (`CRES_Q` with 4 precharge/discharge switches + `VCM` output reset switches) feeding a PMOS-input StrongArm regenerative latch and cross-coupled NOR2 SR latch (`fia_quantizer`).*

![Multi-Phase Non-Overlapping Clock Generator Schematic](./gallery-report/jssc-2022-709-report/assets/fig-00d-clk-gen.png)
*Fig. S4 鈥?Multi-phase non-overlapping clock generator (`clk_gen`) producing `PHI1`/`PHI2`, reset (`PHI1_RST`/`PHI2_RST`), auto-zero (`PHI1_AZ`/`PHI2_AZ`), and strictly nested quantizer `PHI_EVAL`/`PHI_LATCHB` phases.*

---

## Results and limitations

### Key Simulation Figures

![Stage-1 GF180MCU SEFIA Characterization](./gallery-report/jssc-2022-709-report/assets/fig-01-sefia-char.png)
*Fig. 1 鈥?Direct GF180MCU 180 nm Stage-1 SEFIA verification: (a) 200 kHz / 1.5 V staircase integration reaching $-1.14\text{ V}$ differential swing with self-biased $V_{GP1}/V_{GN1}$ split and floating reservoir $V_{CRES2}$; (b) fixed-sizing self-adaptive $V_{G,\text{split}}$ dropping from $291.7\text{ mV}$ to $248.5\text{ mV}$ across $100\text{鈥搣400\text{ kHz}$ while Stage-1 power scales from $135.6\text{ nW}$ to $356.4\text{ nW}$; (c) output swing and virtual-ground error across $V_{DD} = 1.2\text{鈥搣1.8\text{ V}$ (showing the sharp subthreshold settling knee at $1.2\text{ V}$); (d) integration step accuracy held within $49.0\text{鈥搣49.5\text{ mV}$ (98鈥?9% of ideal $50\text{ mV}$) across the $4\times$ clock range.*

![Direct GF180MCU 128-Cycle Closed-Loop DSM](./gallery-report/jssc-2022-709-report/assets/fig-02-closed-loop-180nm.png)
*Fig. 2 鈥?Direct GF180MCU 180 nm full-analog closed-loop 3rd-order SEFIA DSM (128 cycles, $200\text{ kHz}$, $1.5\text{ V}$, $-3\text{ dBFS}$ sine): (a) settled end-of-phase internal integrator swings tightly bounded ($|V_1| \le 0.426\text{ V}$, $|V_2| \le 0.171\text{ V}$, $|V_3| \le 0.235\text{ V}$); (b) 120-cycle settled bitstream PSD exhibiting clear $+60\text{ dB/dec}$ 3rd-order NTF shaping.*

![Nominal 500,000-Point Spectrum](./gallery-report/jssc-2022-709-report/assets/fig-03-spectrum-500k.png)
*Fig. 3 鈥?Nominal 500,000-point Hanning-windowed PSD at $V_{DD} = V_{REF} = 1.5\text{ V}$, $f_S = 200\text{ kHz}$, $\text{OSR} = 125$, $\text{BW} = 800\text{ Hz}$ ($f_{\text{in}} = 78.8\text{ Hz}$, $-3.0\text{ dBFS}$), achieving $\text{SNDR} = 91.10\text{ dB}$, $\text{SNR} = 91.26\text{ dB}$, $\text{SFDR} = 104.99\text{ dB}$, $\text{THD} = -105.09\text{ dB}$ with $2.59\text{ }\mu\text{W}$ direct 180 nm total power.*

![Amplitude Sweep and Dynamic Range](./gallery-report/jssc-2022-709-report/assets/fig-04-amp-sweep-dr.png)
*Fig. 4 鈥?SNR and SNDR versus input amplitude at $1.5\text{ V}$, $200\text{ kHz}$, $\text{BW} = 800\text{ Hz}$: Peak $\text{SNR} = 92.11\text{ dB}$ and Peak $\text{SNDR} = 91.61\text{ dB}$ at $-2.0\text{ dBFS}$; linear-fit $\text{DR} = 94.24\text{ dB}$ (slope $= 1.001$), yielding $\text{FoM}_{\text{DR}} = 179.13\text{ dB}$ and $\text{FoM}_{\text{SNDR}} = 176.50\text{ dB}$.*

![Supply Co-Sweep and Bandwidth/Power Scaling](./gallery-report/jssc-2022-709-report/assets/fig-05-vdd-fs-scaling.png)
*Fig. 5 鈥?Robustness and scalability verification: (a) $V_{DD} = V_{REF}$ co-sweep from $1.3\text{鈥搣1.8\text{ V}$ maintains $\text{SNDR} \ge 88.84\text{ dB}$ (with the $1.2\text{ V}$ experimental point rolling off to $78.67\text{ dB}$, matching Paper Fig. 13); (b) $f_S$ sweep from $100\text{鈥搣400\text{ kHz}$ ($\text{BW} = 400\text{鈥搣1600\text{ Hz}$) maintains $\text{SNDR} \ge 90.74\text{ dB}$ with fixed sizing; (c) direct full-transistor GF180MCU power breakdown scales linearly from $1.339\text{ }\mu\text{W}$ ($400\text{ Hz}$) to $5.044\text{ }\mu\text{W}$ ($1600\text{ Hz}$) at $3.06\text{ nW/Hz}$ ($R^2 = 0.99959$).*

### Quantitative Comparison vs. Paper Reference (All 14 `spec.yaml` Metrics)

| # | Metric (`spec.yaml`) | Condition | Paper Reference (180 nm Silicon) | This Work (L1, GF180MCU 180 nm) | Verification Source |
|---|---|---|---|---|---|
| 1 | 鍗曢煶 SNDR (`sndr`) | `spectrum` ($1.5\text{ V}, 200\text{ kHz}, 800\text{ Hz}$) | $89.3\text{ dB}$ | **$91.10\text{ dB}$** | Tier-2 500k-pt co-sim (`-3 dBFS, 78.8 Hz`) |
| 2 | 鍗曢煶 SNR (`snr`) | `spectrum` | $91.3\text{ dB}$ | **$91.26\text{ dB}$** | Tier-2 500k-pt co-sim |
| 3 | SFDR (`sfdr`) | `spectrum` | $94.0\text{ dB}$ | **$104.99\text{ dB}$** | Tier-2 500k-pt co-sim (pre-layout L1) |
| 4 | THD (`thd`) | `spectrum` | $-93.7\text{ dB}$ | **$-105.09\text{ dB}$** | Tier-2 500k-pt co-sim (pre-layout L1) |
| 5 | 鎬诲姛鑰?(`power`) | `spectrum` ($\text{AVDD}+\text{DVDD}$) | $4.0\text{ }\mu\text{W}$ | **$2.591\text{ }\mu\text{W}$** (`AVDD 0.555` + `DVDD 2.036 渭W`; `VREF 0.206 渭W` sep.) | **Tier-1 Direct 180 nm ngspice-46** (16-cyc) |
| 6 | 鏈夋簮闈㈢Н (`area`) | `spectrum` | $0.75\text{ mm}^2$ | **鏈祴锛圠1 鍘熺悊鍥剧骇鍓嶄豢鑼冨洿锛?* | Excluded at L1 |
| 7 | 宄板€?SNR (`peak_snr`) | `amplitude` | $91.9\text{ dB}$ | **$92.11\text{ dB}$** (@ $-2.0\text{ dBFS}$) | Tier-2 amp sweep |
| 8 | 宄板€?SNDR (`peak_sndr`) | `amplitude` | $89.3\text{ dB}$ | **$91.61\text{ dB}$** (@ $-2.0\text{ dBFS}$) | Tier-2 amp sweep |
| 9 | 鍔ㄦ€佽寖鍥?(`dr`) | `amplitude` | $94.1\text{ dB}$ | **$94.24\text{ dB}$** (fit $[-90,-20]\text{ dBFS}$, slope $1.001$) | Tier-2 amp sweep |
| 10 | Schreier FoM (DR) (`fom_dr`) | `amplitude` | $177.1\text{ dB}$ | **$179.13\text{ dB}$** ($\text{FoM}_{\text{SNDR}} = 176.50\text{ dB}$) | DR + Tier-1 direct 180 nm power |
| 11 | 鑱旀壂鏈€浣?SNDR (`supply_sndr`) | `supply` ($1.3\text{鈥搣1.8\text{ V}$) | $>87\text{ dB}$ | **$88.84\text{ dB}$** (@ $1.3\text{ V}$; $1.2\text{ V}$ exp. pt: **$78.67\text{ dB}$**) | Tier-1 calibrated + Tier-2 500k-pt |
| 12 | 鍙橀€熸渶浣?SNDR (`rate_sndr`) | `rate` ($100\text{鈥搣400\text{ kHz}$) | $>87\text{ dB}$ | **$90.74\text{ dB}$** (@ $400\text{ kHz}$) | Tier-1 calibrated + Tier-2 500k-pt |
| 13 | 400 Hz 甯﹀鍔熻€?(`power_low`) | `rate` ($100\text{ kHz}$) | $2.2\text{ }\mu\text{W}$ | **$1.339\text{ }\mu\text{W}$** (`AVDD 0.302` + `DVDD 1.037 渭W`) | **Tier-1 Direct 180 nm ngspice-46** |
| 14 | 1600 Hz 甯﹀鍔熻€?(`power_high`) | `rate` ($400\text{ kHz}$) | $7.0\text{ }\mu\text{W}$ | **$5.044\text{ }\mu\text{W}$** (`AVDD 0.970` + `DVDD 4.074 渭W`; slope $3.06\text{ nW/Hz}$) | **Tier-1 Direct 180 nm ngspice-46** |

### Key Bottlenecks Diagnosed & Resolved
1. **GF180MCU Minimum Width Convergence Trap**: Devices with $W < 2.0\text{ }\mu\text{m}$ ($W/nf < 1.0\text{ }\mu\text{m}$) triggered `TRAN: Timestep too small` at initial timepoint in `ngspice-46` WASM, and floating dynamic FIA source nodes (`vspq`/`vsnq`) caused DC convergence failure. Enforcing $W \ge 2.0\text{ }\mu\text{m}$ everywhere and adding `vcm` pre-reset switches resolved all convergence failures cleanly.
2. **NMOS StrongArm Dead-Zone at $1.2\text{ V}$**: Replaced with a PMOS-input StrongArm + cross-coupled NOR2 SR latch to match the FIA preamplifier's $\sim 0.4\text{ V}$ evaluation common mode, restoring full rail-to-rail decisions across $1.2\text{鈥搣1.8\text{ V}$.
3. **Quantizer Preamp-Reset Glitch**: Nesting `phi_latch` strictly inside `phi_eval` eliminated output bit-flips caused by preamp reset overlapping latch hold.
4. **Clock Generator Crowbar Dissipation**: Replacing RC delay cells with long-$L$ inverter chains reduced DVDD power by $6\times$ ($9.20 \to 1.53\text{ }\mu\text{W}$).

### Limitations & Work Not Performed (L1 Scope)
- **Pre-Layout Optimism on Power & Linearity**: Direct 180 nm L1 total power ($2.59\text{ }\mu\text{W}$ vs. $4.0\text{ }\mu\text{W}$ silicon) and pre-layout THD/SFDR ($-105\text{ dB}$ vs. $-93.7\text{ dB}$ silicon) are better than tapeout silicon because L1 schematics omit layout interconnect capacitances, MIM bottom-plate routing parasitics, clock-tree buffer loading, pad ESD leakage, capacitor mismatch gradients, and substrate coupling.
- **Process Corner & Layout Scope**: Verification was executed at typical corner (`tt`, $27^\circ\text{C}$) without Monte Carlo mismatch, PVT corners (`ff`/`ss`, $-40\text{鈥搣85^\circ\text{C}$), physical layout, or post-layout PEX (reserved for L2/L3).
- **Direct 500k-Point SPICE Runtime**: Full 500,000-cycle FFTs were run via GF180MCU-calibrated cycle-accurate co-simulation cross-validated against 128-cycle direct 180 nm transistor simulation rather than direct 500,000-cycle SPICE transient.

---

## Reproduction and licensing

### Local Reproduction Instructions
1. **Analog Canvas Schematic & 180 nm Transistor Verification**:
   - Open project `JSSC-2022-709 SEFIA DSM` in Analog Canvas with simulation profile `gf180mcu-ngspice46-v1` (GF180MCU 180 nm + ngspice-46).
   - Inspect hierarchical schematics: `dut` (top-level), `sefia_core`, `fia_quantizer`, `clk_gen`, and `tg` (verified 0 connectivity errors).
   - Run saved simulation folders in order: `gf180_char` (device characterization), `sefia_stage1_tb` & `sefia_char_full_tb` (Stage-1 SEFIA AC/noise, $100\text{鈥搣400\text{ kHz}$ rate sweep, $1.2\text{鈥搣1.8\text{ V}$ swing sweep), `dsm_qtz_clk_tb` (quantizer + clock gen $1.2/1.5\text{ V}$), `dsm_closed_loop_tb` (16-cycle full transistor closed-loop check), `dsm_fast_fft_tb` (128-cycle sine closed-loop check), and `dsm_power_sweeps_tb` (full-transistor rate & VDD power sweeps).
2. **500,000-Point Co-Simulation & Figure Regeneration**:
   - Ensure Python 3 with `numpy`, `scipy`, and `matplotlib` is installed.
   - Run `python scripts/run_dsm_characterization.py` to regenerate `metrics.json` and all 5 figures (`assets/fig-01-sefia-char.png` through `assets/fig-05-vdd-fs-scaling.png`).

### Credits & Licensing
- **Original Circuit Concept**: M. Zhao *et al.*, IEEE JSSC 2022 (DOI: `10.1109/JSSC.2021.3123261`). Copyrighted paper PDF and figures are strictly kept local and never redistributed.
- **PDK & Simulator**: Open-source GF180MCU PDK (Apache-2.0) and ngspice-46 (BSD) via Analog Canvas hosted runtime.
- **Reproduction Code & Report**: Independent L1 reproduction scripts and report text prepared for OpenIC-Lab review (MIT License upon user-authorized public release).
