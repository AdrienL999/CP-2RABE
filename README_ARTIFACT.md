# Supplementary Artifact: CP-2RABE Four-Prime Type A1 Prototype & Benchmark Logs

**Manuscript:** *CP-2RABE: Correlated-Power Compression for Two-Authority Registered ABE with Adaptive Secret-Exposure Security*

## 1. Archive Contents (Self-Contained)
- `reproduce_all.sh`: One-command reproduction script supporting both `figures-only` (regenerates Figures 1--6 directly from `data/*.json`) and `full` (compiles and executes all three C benchmarks with `taskset -c 0`, then regenerates all figures).
- `src/bench_four_prime.c`: Primary PBC 0.5.14 Type A1 four-prime C benchmark (1024-bit and 2047-bit core scaling, outer-layer $L=4, N=121$ workflow, and Proposition 3 rank-2 zero-corruption attack verification at $N=25, e_D=154$).
- `src/bench_planb_supp.c`: Supplementary three-suite benchmark ($\Omega = 1024$-bit, $2047$-bit, and $3070$-bit; raw vs. fixed-base precomputed `Encrypt`; `7/5/3`-pairing `Decrypt`; controlled Setup with/without precomputation at $n=16$; unpinned 3070-bit core run).
- `src/bench_rev3_trials.c`: CPU-pinned (`taskset -c 0`) repeated-trial benchmark saving **complete per-trial raw sample arrays** in `data/bench_rev3_trials.json`:
  1. Identity bit-width sweep ($\ell_{\mathrm{id}} \in \{8, 16, 32, 64, 128\}$, $n \in \{16, 32, 64\}$, $\Omega=1024$-bit, 1 warm-up + 5 interleaved trials; the 8-bit point uses deterministic small integers `100+i`, while 16--128-bit points use random integers with exact forced MSB bit-width; 128-bit 3-pairing decryption is verified on the $(n=16, \text{slot } 0)$ first-trial instance with identical row aggregates);
  2. Outer-layer $N=121$ repeated trials (3 **interleaved** B1-P vs. LWW Setup trials; **grouped** KeyGenBundle runs of 5 $\mathsf{C}_1$ trials followed by 3 $\mathsf{C}_0$ trials; 5 default-cache and incremental Block-4 trials);
  3. 3070-bit interleaved core trials (5/5/3 Setup trials and 1 warm-up + 10 interleaved Aggregate trials at $n \in \{4, 8, 16\}$).
- `src/generate_schematic_figures.py`: Self-contained Python script reading `data/*.json` and generating all 6 vector PDF + PNG manuscript figures in `figures/`.
- `data/bench_omega1024.json`: Earlier primary 1024-bit benchmark log (**summary statistics: means & stds**; Table 8, Figures 3 & 4b & 5a & 6).
- `data/bench_omega2048.json`: Earlier primary 2047-bit benchmark log (**summary statistics: means & stds**; Table 8, Figure 6a).
- `data/bench_planb_supp.json`: Earlier three-suite endpoint, microbenchmark, Setup ablation, and unpinned 3070-bit log (**summary statistics: means & stds**; Tables 7 & 9, Figures 4a & 6a).
- `data/bench_rev3_trials.json`: New CPU-pinned repeated-trial and identity-width log (**full per-trial raw sample arrays + means & stds**; Table 8 3070-bit rows, Section 8.2 identity-width sweep, Figure 5b Setup/KeyGenBundle error bars).

## 2. Quick Reproduction (Linux / Ubuntu 22.04 with Python 3 + Matplotlib, PBC 0.5.14, GMP 6.2.1)

### Option A: Regenerate Figures 1--6 from Included JSON Logs (~5 seconds)
```bash
chmod +x reproduce_all.sh
./reproduce_all.sh figures-only
```

### Option B: Full End-to-End C Compilation, Execution, and Figure Regeneration
```bash
./reproduce_all.sh full /path/to/pbc_prefix
```
where `/path/to/pbc_prefix` contains `include/pbc/pbc.h` and `lib/libpbc.a` (or `libpbc.so`).
