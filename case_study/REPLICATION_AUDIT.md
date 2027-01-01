# Leung (2025) replication audit

## Conclusion

The estimator code is usable as a numerical reference once a valid distance
matrix is supplied, but the publicly distributed folder cannot reproduce the
empirical tables as delivered. Exact reproduction requires the restricted
`villages_extended_distancematrix.dta` used by the authors.

## Checks performed

1. The two copies of `data-results.zip` in the research archive and Downloads
   are byte-identical (SHA-256
   `e2ddf738aa86ba96c1780770e59627b4906d2e2c8934bc38ef6188debf66729c`).
2. The archive contains only one data file,
   `villages_extended_distancematrix.dta`, and an empty `results/` directory.
3. The authors' README states that village sizes and distances in this file are
   randomly generated and that the original file is needed to reproduce the
   paper.
4. The distributed file stores village identifiers as numeric values, whereas
   `app_elig.py` and `app_nonelig.py` call `.isnumeric()` on them. The scripts
   therefore fail before estimation when run as delivered.
5. After a type-only compatibility patch in a temporary copy, the synthetic
   matrix yields 100% exclusion at both attempted radii, undefined Hajek
   estimates, and a later table-formatting error. It does not yield Tables 3 or
   SA.4.1--SA.4.3.

## What is validated

- The current published values at \(r_n=1.6\) and \(r_n=2\) are stored as a
  versioned benchmark and checked by a full-file checksum.
- The manuscript benchmark table is generated directly from that checked file.
- On the same public proxy network, `generalClusterExp::iptw()` and a direct R
  implementation of the Leung estimator agree in point estimates to machine
  precision (maximum absolute difference about \(10^{-11}\)).
- The IPTW--MRN comparison is generated from one shared network and therefore
  remains an apples-to-apples estimator comparison.

## Interpretation

The published benchmark and the public-proxy comparison answer different
questions and must not be placed in the same numerical column as though they
used identical geography. The manuscript therefore presents a compact
published benchmark first, then labels the IPTW--MRN estimates as results on
the public proximity proxy.
