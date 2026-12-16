# Replay Instructions — JSSC-2022-709 (L1 GF180MCU Reproduction)

## 1. Analog Canvas Schematics & 180 nm Transistor Simulations
1. Open the saved Analog Canvas project **`JSSC-2022-709 SEFIA DSM`** with profile **`gf180mcu-ngspice46-v1`** (GF180MCU 180 nm CMOS + ngspice-46).
2. Inspect the verified hierarchical schematics (`errors = 0`, `textOverlaps = 0`):
   - Top-level: `dut` (all 11 `spec.yaml` ports + `VCM`, 3rd-order CIFF SEFIA DSM)
   - Sub-blocks: `sefia_core`, `fia_quantizer`, `clk_gen`, `tg`
3. Re-run the 7 saved simulation testbenches (`run.cir` in each folder):
   - `gf180_char`: GF180MCU `nfet_03v3` / `pfet_03v3` subthreshold, intrinsic gain, and TG $R_{on}$.
   - `sefia_stage1_tb`: Stage-1 SEFIA 200 kHz staircase swing (>1.13 V) & 100/200/400 kHz comparison.
   - `sefia_char_full_tb`: Stage-1 SEFIA AC/noise + 7-rate (100–400 kHz) + 7-VDD (1.2–1.8 V) sweep.
   - `dsm_qtz_clk_tb`: 14-phase `clk_gen` + FIA preamp + PMOS-StrongArm quantizer at 1.5 V & 1.2 V.
   - `dsm_closed_loop_tb`: Full transistor-level 3rd-order DSM 16-cycle closed-loop verification & nominal power (`2.591 uW`).
   - `dsm_fast_fft_tb`: Full-analog transistor-level 128-cycle `-3 dBFS` sine bitstream & internal swing check.
   - `dsm_power_sweeps_tb`: Full-transistor closed-loop DSM rate (100–400 kHz) & VDD (1.2–1.8 V) power sweeps.

## 2. 500,000-Point Calibrated Co-Simulation & Plot Generation
```bash
python scripts/run_dsm_characterization.py
```
Outputs:
- `metrics.json`
- `gallery-report/jssc-2022-709-report/assets/fig-01-sefia-char.png` .. `fig-05-vdd-fs-scaling.png`

## 3. Local Compliance Check
```bash
oic report check --dir "./gallery-report/jssc-2022-709-report"
```
