# Additional reproducibility data — Electronic Structure revision R3

This directory records the additional calculations for **Representation Inequivalence in Open-Shell ADAPT-VQE: Projected Optimization versus Full-Space Implementation**, by Lucia Malíčková and Petr Klenovský. The R3 evidence was generated on 27 November 2026. The original repository state is preserved at commit `b479d1b7f66d6ce2e6c1a345a24bf40b6e2c7af6`.

## Data and code map

| Study | Code | Archived data |
| --- | --- | --- |
| Extended OH ADAPT, 1–9 factors | `01_OH_Cu/calculations/oh_length_audit.py`, `check_oh.py` | `01_OH_Cu/runs/20261127_124228_871/OH/` |
| Cu optimizer, initialization, constraint and order tests | `01_OH_Cu/calculations/cu_optimizer_audit.py` | `01_OH_Cu/runs/20261127_124228_871/Cu/` (all 13 endpoints, including unsuccessful runs) |
| Independent Cu reconstruction and two tighter-constraint continuations | `02_Cu_followup/followup.py` | `02_Cu_followup/followup_results/` |
| Spin-scalar Hubbard inversion-parity audit | `03_Hubbard/parity_audit.py` | `03_Hubbard/results/` (selected sequences, angles, all prefixes and checks) |
| Hubbard exact-state correlation diagnostics | `03_Hubbard/hubbard_correlation.py` | `03_Hubbard/results/hubbard_correlation.csv` |
| Alternative preliminary Hubbard site-spin pool | `03_Hubbard/site_pool_audit.py` | `03_Hubbard/site_pool_results/` (not the spin-scalar parity results used in the paper) |
| Determinant truncation, matched-angle replay | `04_truncation/truncation_audit.py` | `04_truncation/results/` (six cutoffs, 726 prefixes, fixed order and angles) |
| R3 figure files | `figures/draw_figure1.py` for the revised schematic; `../../paper/make_all_figures.py` and `../../paper/source_data_*.csv` for the original numerical figures | `figures/` (the exact R3 PDF figure files) |

The original study's code, data and documentation remain at the repository root and are needed for the original benchmarks. In particular, see `../../REPRODUCIBILITY.md`. The input snapshots in `01_OH_Cu` and `02_Cu_followup` make the new numerical tests reproducible independently of subsequent repository changes. `PROVENANCE.json` records the source archive, member name and SHA-256 for each original file. All original numerical outputs and input/code bytes were preserved; the public distribution excludes private review and manuscript-draft materials, local launcher/setup logs, and Python caches. `SHA256SUMS.txt` covers every tracked file in this directory except itself.

## Reproduction

Use Python 3.12 or 3.13 (the archived runs used 3.12.10 on Windows and 3.13.5 on Linux), NumPy 2.3.5, SciPy 1.17.0, and a single BLAS thread. The commands below run from this directory. Create a fresh virtual environment outside this directory, install `requirements.txt` there, and use that environment's Python for the following commands. No PySCF or Qiskit installation is required for these additional audits. Matplotlib is needed only to redraw the schematic.

    python -m pip install -r requirements.txt
    python reproduce.py --verify-only
    python reproduce.py --mode quick --output /path/to/new/reproduced_ES_R3
    python reproduce.py --mode all --output /path/to/new/reproduced_ES_R3_all

For Windows, replace the example output paths with new Windows paths. The driver uses an absolute path for each archived input, sets single-thread BLAS environment variables for the child processes, and never modifies the archived data. The output directory must not exist and must lie outside this evidence directory. `quick` checks the inputs and reruns the OH, spin-scalar parity, correlation and truncation tests. `all` additionally reruns the Cu optimizer and continuation audits and the preliminary parity control. Output comparisons use explicit tolerances; individual optimizer trajectories may change across numerical-library builds or platforms. The original archived optimizer status, feasibility flags and endpoint records remain authoritative for the reported search history.

## Interpretation and limitations

- Cu: energy errors are measured from the exact target-doublet eigenvalue. The 121 original parent applications are preserved in number; order changes are specific tested permutations, not an exhaustive search. Feasibility in p_D uses a 1e-9 tolerance. Only reported successful and feasible endpoints are used in best-endpoint comparisons. In particular the best tested permuted endpoints are 1.053062 mEh (p_D >= 0.999) and 1.545463 mEh (p_D >= 0.9999). The latter normalized doublet component is 1.479005 mEh above the exact doublet.
- OH: per-iteration optimized states, not prefixes of a single final-angle vector. The nine-factor projected result is numerically exact while the same-angle parent error is about 1.05094 mEh.
- Hubbard parity: all primary parents preserve total spin; the target projector is even spatial inversion. The alternative site-spin pool is retained for transparency and is not mixed with the primary results. Energies are in units of hopping t. The correlation diagnostics do not establish that correlation alone determines the mismatch.
- Truncation: fixed, previously optimized Cu order and amplitudes, exact factor action, normalized top-K truncation after each factor. Fidelity is to the exact same-angle parent, not the original projected state. This is neither truncated ADAPT optimization nor a reproduction of SWCS. The certificate is evaluated from the retained/discarded weights, not from knowledge of the exact final state. A loose lower bound is not evidence that the actual fidelity is low.
- No globally optimal parameters, globally optimal order, scalable general projector implementation or chemical convergence are claimed.
