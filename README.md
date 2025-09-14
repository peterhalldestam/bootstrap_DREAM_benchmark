# DREAM Bootstrap Benchmarking with AUG Data #

This repository benchmarks the bootstrap current $j_{\rm bs}$ implementation in [DREAM](https://github.com/chalmersplasmatheory/DREAM) against experimental data from ASDEX Upgrade (AUG).
It provides utilities to download AUG profiles, set up minimal DREAM simulations to compare simulated bootstrap currents with experimental results.
Note that the bootstrap model implemented in DREAM is based on the paper [A.~Redl *et al.*](https://doi.org/10.1063/5.0012664), while the experimental data uses an older version of the same model as presented in [O.~Sauter *et al.*](https://doi.org/10.1063/1.873240).
Furthermore, in the simulation setup we approximate the ion composition to include a main deuterium species as well as a single impurity species with charge $Z$.
Because of this, one cannot simultanously set the effective charge $Z_{\rm eff}$, electron density $n_e$, and ion density $n_i$.
The three possible ion density configuration, depending on which one of these three profiles is disregarded, are explained in more detail in `docs/ion_density_configurations.tex`.

---

## Repository structure
- **`benchmark.py`** — Benchmarking DREAM against AUG data.  
- **`AUG_data.py`** — Utilities to download/load AUG input data:  
  - `IDF`: profiles (bootstrap current $j_{\rm bs}$, electron density $n_e$, electron temperature $T_e$, ion density $n_i$, ion temperature $T_i$, and effective charge $Z_{\rm eff}$)  
  - `IDE`: equilibrium reconstruction.  
- **`generate.py`** — Sets up and runs a minimal DREAM simulation with bootstrap current enabled.

Downloaded AUG profiles and equilibria are stored as HDF5 files in the `aug_data/` directory.
If the user does not have access to AUG shotfiles, any pre-downloaded data in `aug_data/` can be used for benchmarking.

---

## Usage
Run the benchmark script with an AUG shot number and time:

```bash
python benchmark.py <shotnumber> <time> [--Zimp Z] [--scan_Zimp]
