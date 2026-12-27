# Thurston geometries and parameter constraints from SNIa data

Code, chains and analysis scripts for

> T. Gupta, A. Verma, S. Panda, P. K. Aluri,
> *Thurston geometries and parameter constraints from SNIa data*,
> [arXiv:2602.02936](https://arxiv.org/abs/2602.02936).

We constrain the homogeneous but anisotropic Thurston geometries R × H²/S², Nil and Solv, as extensions of flat ΛCDM, with the Pantheon+&SH0ES Type Ia supernovae (1701 light curves, full covariance matrix) and nested sampling (PolyChord through Cobaya).

**Main result:** no evidence for anisotropy. Flat ΛCDM is favoured by the Bayesian evidence (Δ log Z ≃ 5.0–5.2).

> **Nil and Solv share one fit.** At the order used in the paper, and with the y and z directions of Nil averaged, their likelihoods are identical. They differ only in how Ω_κ relates to the curvature radius, and so in L₀/R₀. The Nil limits are indicative only.

---

## 1. Folder structure

```
├── README.md
├── run_all.sh       # runs all chains, mocks and z_CMB fits, one after another
├── data/            # pplus.csv and pplus_cov.txt (Pantheon+&SH0ES)
├── analysis/        # scripts that make the tables and figures
├── lcdm/            # flat ΛCDM
├── rh2s2/           # R × H²/S²
├── solv/            # Solv (this fit is also used for Nil)
├── nil/             # Nil code; its chains are a link to solv/solv_chains
├── results/         # summary.txt (all numbers quoted in the paper), run_all.log
└── figures/         # final figures
```

Each geometry folder contains:

| File | Purpose |
|---|---|
| `<model>_pplus.py` | likelihood (`my_likelihood`) |
| `<model>_pplus.yaml` | Cobaya + PolyChord settings and priors |
| `<model>_pplus_zcmb.py` | the same likelihood, reading `zCMB` instead of `zHD` |
| `<model>_chains/chain.1.txt` | posterior samples |
| `<model>_chains/chain.logZ` | Bayesian evidence |
| `null_tests.py` | maximum-likelihood fits to the real data and to the mocks |
| `res_<model>_pplus_real.txt` | fit to the real data (z_HD) |
| `res_<model>_pplus_zcmb_real.txt` | fit to the real data (z_CMB) |
| `res_<model>_pplus_mock.txt` | fits to the 64 isotropic mocks |

`pplus.csv` and `pplus_cov.txt` inside the model folders, and `nil/nil_chains`, are symbolic links. If your system does not support links, copy the files there instead.

---

## 2. Installation

```bash
python -m venv venv && source venv/bin/activate
pip install numpy scipy pandas astropy cobaya getdist matplotlib emcee tqdm corner
```

Then install PolyChord as described in the Cobaya documentation, and **change the line `path: /home/tanay/PolyChordLite` in each YAML file** to your own PolyChord folder. PolyChord is needed only for the nested sampling, not for the mocks or the analysis scripts.

### Check your setup

From the main folder:

```bash
for g in rh2s2 nil solv; do
  (cd $g && python -c "from ${g}_pplus import my_likelihood as L; print('$g', -2*L(0.73, 0.005, 0.1, 0.33, 0.1, 275, 7, -19.25, 0))")
done
```

Expected χ² at this test point (it is not a best fit):

| rh2s2 | nil | solv |
|---|---|---|
| 1549.079 | 1713.551 | 1713.551 |

---

## 3. The model in brief

**Parameters:** h, σ (shear), e² (eccentricity), Ω_m, Ω_κ, the axis (l_a, b_a) in Galactic coordinates, and M₀. The matter equation of state is fixed to w̄ = 0, and Ω_Λ follows from the constraint equation.

**The axis (l_a, b_a)** is the direction associated with the scale factor b(t): the z-axis for R × H²/S² and Solv, and the x-axis for Nil. In the codes, `alpha` is the angle between a supernova and this axis, so `t2 = sin²(alpha)` in every model. (The paper measures α from the x–y plane for R × H²/S² and Solv, which gives cos²α there.)

**Focusing of light by curvature** is included at leading order in Ω_κ, with d the comoving distance in units of c/H₀:

| Model | Factor multiplying d_L (in code variables) |
|---|---|
| R × H²/S² | `1 + (om_k/4) * d**2 * t2` |
| Solv, Nil (averaged) | `1 + (om_k/2) * d**2 * (1 - t2)` |

**Priors** are listed in table 2 of the paper. The prior on the axis is uniform on the sphere (uniform in l_a and in sin b_a).

---

## 4. Running the chains, mocks and z_CMB fits

Everything, one after another:

```bash
nohup bash run_all.sh > results/run_all.log 2>&1 &
```

Or separately:

```bash
# nested sampling
cd rh2s2
mpirun -n 16 cobaya-run -f rh2s2_pplus.yaml     # -f overwrites existing chains

# maximum-likelihood fits: <module> <real|mock> <number of runs> [workers]
python null_tests.py rh2s2_pplus real 1         # real data, about 2 min
python null_tests.py rh2s2_pplus mock 64 16     # 64 mocks, about 30 min with 16 workers
python null_tests.py rh2s2_pplus_zcmb real 1    # real data with z_CMB
```

Use `solv` in place of `rh2s2` for the Nil/Solv fit. Nil does not need a separate run.

**Flat ΛCDM** uses the R × H²/S² likelihood with σ = e² = Ω_κ = 0 (`lcdm/lcdm.yaml`). `lcdm/rh2s2_pplus.py` must be identical to `rh2s2/rh2s2_pplus.py`.

**Mocks:** isotropic flat ΛCDM (h = 0.734, Ω_m = 0.334, M₀ = −19.248) at the real redshifts and sky positions, with noise from the full covariance matrix. Seeds 1000–1063 are used for both fits. The axis is scanned on a 20-point grid over one hemisphere. The p-value is `(1 + #{Δχ²_mock ≥ Δχ²_real}) / (1 + N_mock)`.

The columns of the `res_*.txt` files are

```
dchi2 sigma e2 Om Ok la ba h M0 chi2_lcdm chi2_geo
```

---

## 5. Making the tables and figures

Run these **from the main folder**, not from inside `analysis/`:

| Command | Gives |
|---|---|
| `python analysis/check_table3.py` | means, standard deviations and χ² (table 3) |
| `python analysis/lr_chains.py` | limits on Ω_κ and L₀/R₀ |
| `python analysis/analyse_mock.py` | mock tests (table 4) |
| `python analysis/compare_z.py` | z_HD against z_CMB (table 5) |
| `python analysis/check3_all.py` | minimum χ² of every chain |
| `python analysis/plot_fig2.py` | contour plots, saved in `rh2s2/` and `solv/` |
| `python analysis/sky.py` | sky map, saved as `sky.png` (the 68% axis regions are computed from the chains) |

### Two things to watch

1. **Evidence.** Use the log Z in `<model>_chains/chain.logZ`. The value in `chain.stats`, which `check_table3.py` prints, is higher by about 0.35 for the anisotropic fits, because it leaves out the roughly 30% of the prior volume that is rejected (sec. 3.3 of the paper).
2. **Burn-in.** Nested-sampling chains have none. In GetDist, set `ignore_rows` to 0; otherwise valid samples are lost and the errors come out too small.

---

## 6. Reference results

| | flat ΛCDM | R × H²/S² | Nil / Solv |
|---|---|---|---|
| h | 0.734 ± 0.010 | 0.733 ± 0.010 | 0.733 ± 0.010 |
| σ (95%) | – | [−0.008, 0.011] | [−0.009, 0.009] |
| Ω_m | 0.334 ± 0.018 | 0.329 ± 0.022 | 0.322 ± 0.025 |
| Ω_κ (95%) | – | [−0.044, 0.049] | < 0.029 |
| log Z | −771.894 ± 0.094 | −776.850 ± 0.133 | −777.118 ± 0.135 |
| minimum χ² in the chain | 1522.42 | 1512.96 | 1512.94 |
| L₀/R₀ (95% lower bound) | – | 2.63 | Nil 1.77, Solv 3.54 |
| Mock test: real Δχ² | – | 8.79 | 8.82 |
| Mock test: p-value | – | 0.200 | 0.123 |

e² and the axis (l_a, b_a) are not constrained: their posteriors follow the priors. Nested sampling is random, so a rerun reproduces log Z only to about 0.1–0.2.

---

## 7. Changes since the previous version

Results from earlier versions of this repository are superseded.

- **Sky angle:** for R × H²/S² and Solv, the angle was measured from the wrong reference direction. This is corrected.
- **Focusing:** the luminosity distances now include the leading-order focusing of light by curvature.
- **Axis prior:** now uniform on the sphere (previously uniform in b_a).
- **Evidence:** now normalised to the full prior volume.
- **Nil and Solv** are presented as one shared fit.
- All anisotropic chains, mocks and z_CMB fits were rerun. The ΛCDM chain is unchanged.

---

## 8. Limitations

- Light propagation and distances are treated at leading order in x/L.
- For Nil, the difference between the y and z scale factors is neglected, so its limits are indicative only.
- The direction grid of the mock tests is coarse (about 30° spacing), so best-fit axes are approximate.
- The mocks calibrate Δχ² and the best-fit σ and Ω_κ, but not the Bayesian evidence.

---

## Data and citation

The data are from the public Pantheon+&SH0ES release (Scolnic et al. 2022, ApJ 938, 113). Please cite it, together with PolyChord (Handley et al. 2015) and Cobaya (Torrado & Lewis 2021), if you use this repository.

```bibtex
@article{Gupta:2026thurston,
  author        = {Gupta, Tanay and Verma, Anshul and Panda, Sukanta and Aluri, Pavan K.},
  title         = {Thurston geometries and parameter constraints from {SNIa} data},
  year          = {2026},
  eprint        = {2602.02936},
  archivePrefix = {arXiv}
}
```

## Contact

Tanay Gupta (tanay23@iiserb.ac.in)
