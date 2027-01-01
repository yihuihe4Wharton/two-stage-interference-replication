# Simulation Study (Section 5 and Supplementary Material)

This directory reproduces the Monte Carlo study in Section 5 (Table 1) and the full simulation tables in the Supplementary Material.

## Files

| File | Purpose |
|---|---|
| `data_generation.R` | Spatial $k$-medoids clustering, geometric + Erd\H{o}s--R\'enyi network construction, and potential-outcome DGP |
| `our_helper.R` | MRN, CRN, and bias-corrected HAC variance estimation helpers |
| `leung_helper.R` | Cluster-level IPTW and difference-in-means helpers |
| `server_helper.R`, `summary_helper.R` | Parallel execution, checkpointing, and summary aggregation |
| `test_server.R` | Main simulation runner (supports CLI arguments and batch config files) |
| `submit_sge.sh`, `collect_summaries_sge.R` | SGE cluster batch submission and result collection |
| `config_main_binom.txt` | Main 9-configuration grid under independent Bernoulli cluster randomization |
| `config_main_hypergeom.txt` | Main 9-configuration grid under complete cluster randomization |
| `summaries_to_latex.R`, `build_sim_tables.sh` | Converts `results/*_accuracy_summaries.txt` into LaTeX tables |
| `results/` | Pre-computed summary text files from 2,000 replications (`binom`, `hypergeom`, `hypergeom_bc`) |

## Reproducing the tables

To regenerate the LaTeX tables from the pre-computed 2,000-replication summaries:

```bash
bash build_sim_tables.sh
```

## Re-running the simulations

Single configuration test (quick check):

```bash
Rscript test_server.R --n=500 --n_sims=200 --prob1=0.5 --prob0=0 --distC=binom --probC=0.7 --erdos_prop=0.5 --ncores=4 --seed=123
```

Full 9-configuration batches (2,000 replications per configuration; recommended on a multi-core server or HPC cluster):

```bash
Rscript test_server.R --config_file=config_main_binom.txt --ncores=8
Rscript test_server.R --config_file=config_main_hypergeom.txt --ncores=8
```
