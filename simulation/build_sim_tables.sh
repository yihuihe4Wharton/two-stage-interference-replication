#!/bin/bash
# Generate the main simulation tables and optional CRN comparison (tab:sim_binom, tab:sim_hypergeom)
# matching Section 5 and the Supplementary Material of the manuscript.
#
# Usage:
#   ./build_sim_tables.sh [out.tex] [results_directory]
#
# Defaults to sim_tables.tex in the current directory.

set -euo pipefail

OUT="${1:-sim_tables.tex}"

# Generate corrected summaries first with Rscript run_local.R
RESULTS="${2:-results/wald}"
BINOM_HAC="$RESULTS/binom_accuracy_summaries.txt"
HYPER_HAC="$RESULTS/hypergeom_accuracy_summaries.txt"
HYPER_BC="$RESULTS/hypergeom_bc_accuracy_summaries.txt"

for f in "$BINOM_HAC" "$HYPER_HAC" "$HYPER_BC"; do
  [ -f "$f" ] || { echo "Missing: $f" >&2; exit 1; }
done

{
  Rscript summaries_to_latex.R \
    --hac "$BINOM_HAC" \
    --label tab:sim_binom \
    --caption "Simulation results under \textbf{Bernoulli cluster randomization} (\$n=\mathrm{round}(N^{2/3})\$, \$C_i\overset{\mathrm{iid}}{\sim}\mathrm{Bernoulli}(0.7)\$). \$\phi_1=\mathrm{Bernoulli}(0.5)\$ vs.\ \$\phi_0\equiv 0\$. Overall effect \$\mathrm{CE}^O(\phi_1,\phi_0)\$."

  echo ""
  echo ""

  Rscript summaries_to_latex.R \
    --hac "$HYPER_HAC" \
    --bc  "$HYPER_BC" \
    --label tab:sim_hypergeom \
    --caption "Simulation results under \textbf{complete cluster randomization} (\$n=\mathrm{round}(N^{2/3})\$, exactly \$\mathrm{round}(0.7n)\$ treated clusters). \$\phi_1=\mathrm{Bernoulli}(0.5)\$ vs.\ \$\phi_0\equiv 0\$. Overall effect \$\mathrm{CE}^O(\phi_1,\phi_0)\$. For the Marginal Radon--Nikodym estimator, rows labeled HAC and BC correspond to the uncorrected estimator \$\hat{\mathbf{\Sigma}}_{1,\mathrm{marg}}\$ and the bias-corrected estimator \$\hat{\mathbf{\Sigma}}_{2,\mathrm{marg}}\$, respectively."
  if [ -f "$RESULTS/crn_binom_accuracy_summaries.txt" ]; then
    Rscript summaries_to_latex.R \
      --hac "$RESULTS/crn_binom_accuracy_summaries.txt" \
      --methods leung,md,marginal_Radon,base_Radon --label tab:sim_crn \
      --caption 'Separate CRN comparison under Bernoulli cluster randomization with $\phi_1=\mathrm{Bernoulli}(0.5)$ and $\phi_0=\mathrm{Bernoulli}(0.2)$.'
  fi
} > "$OUT"

echo "Wrote: $OUT"
