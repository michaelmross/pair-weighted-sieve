# Pair-weighted sieve and square-residue certificates

This repository contains the reproducibility files for two papers by Michael M. Ross (2026).

- [*A Pair-Credit Sieve Bound for Primes and Rough Semiprimes Between P² and (P+2)²*](https://doi.org/10.5281/zenodo.24657316)
- [*Survivors of Square-Residue Coverings at p=419 and p=881*](https://doi.org/10.5281/zenodo.24657380)

Run the commands from the repository root with Node.js 18 or newer. The scripts use the Node.js standard library and require no package installation.

## Reproduce the sieve bound

```sh
node pair_weight_constants_certified.cjs 4 3
```

The arguments `4 3` select the limiting sieve level $g=4/3$. The program encloses the one-body coefficient $K_1$, the pair credit $\Gamma$, and the semiprime benchmark $\mu$. Run it without arguments for the comparison across sieve levels.

For $I=(P^2,(P+2)^2]$, set $A=(4P+4)/(2\log P)$. The paper proves

```math
\Pi(I)+S_w(I)\ge (C_{\ast}-o(1))A,\qquad C_{\ast}=K_1+\Gamma\approx 1.33137186.
```

Here $\Pi(I)$ counts primes. The sum $S_w(I)$ counts semiprimes in the interval whose two prime factors exceed $P^{4/15}$, giving each the paper’s Richert weight with $b=0.9999$. The pair credit increases the lower bound while keeping those semiprime weights fixed. The benchmark is $\mu\approx1.10004832$, so $C_*-\mu\approx0.23132354$. If $S_w(I)/A\le C_*-\eta$ uniformly for a fixed $\eta>0$, then $\Pi(I)\ge(\eta-o(1))A$.

### Additive weights at level 9/7

```sh
node sharp_shell_checkpoint.cjs
node richert_nonconvex_refinement.cjs --global
```

The first command evaluates the roughness cutoff for convex tags. The second checks 79 interior strips and calls the 58-strip exterior certificate. Together they give an upper bound of $0.040785656$ for the margin attainable by admissible measurable additive tags at $g=9/7$. At that same level the pair-weighted margin is about $0.072736$. The earlier `pair_credit_constants.cjs` verifier is also available for comparison.

## Verify the square-residue certificates

Each certificate counts offsets that remain uncovered when one admissible residue class is chosen for each sieving prime. At $p=881$, a *fixed prefix through* $q$ means that the residues for primes up to and including $q$ agree with those of $881^2$. The other admissible classes may vary.

| Command | What it certifies |
| --- | --- |
| `node square_anchor_four.cjs 419 2` | At $p=419$, every admissible choice leaves at least **four** offsets uncovered. The verifier checks 1,440 initial branches and subdivides at 19 and 23 as needed. Allow several minutes. |
| `node square_anchor_four.cjs --lp881` | At $p=881$, the unbranched row-weight method cannot certify four survivors through 59 ($3976/1326<3$). The same verifier certifies four through 61 ($873/256>3$). |
| `node square_anchor_881_through_59.cjs` | With the actual prefix through **59**, checking all 30 admissible choices at 61 proves at least **four** survivors. The smallest certified bound is $790872/262143>3$. |
| `node verify_881_through_61.cjs` | With the actual prefix through **61**, the stronger certificate gives $1565/256>6$, hence at least **seven** survivors. |

The actual open shells contain 151 primes at $p=419$ and 262 at $p=881$. The four-survivor question with all admissible phases free at $p=881$ remains open.

## Reproduce the semiprime audit

```sh
node audit_cohort.cjs
node three_band_tables.cjs
node three_band_semiprime_audit.cjs --check
```

`audit_cohort.cjs` reads `semiprime_191_numeric_copy.csv` and checks the open- and closed-endpoint values. `three_band_tables.cjs` compares the prime and terminal-semiprime counts in `richert_semiprime_three_bands_191.csv` and `perron_8tau_three_bands_191.csv`. To enumerate the roots and recompute the semiprime rows, use `three_band_semiprime_audit.cjs --check`. Omit `--check` and redirect standard output to a new CSV to save a fresh computation.

| Lower twin-prime root $P$ | Roots | Mean $S_w/A$ | Maximum $S_w/A$ |
| --- | ---: | ---: | ---: |
| $10{,}000\le P<15{,}000$ | 67 | 1.050159 | 1.080302 |
| $100{,}000\le P<110{,}000$ | 96 | 1.066951 | 1.077058 |
| $3{,}995{,}000\le P<4{,}000{,}000$ | 28 | 1.089735 | 1.091332 |

The table uses the right-closed interval in the theorem. For twin-prime roots, opening the upper endpoint removes $(P+2)^2$, a semiprime of weight one, so $S_w/A$ falls by exactly $1/A$. The largest observation in these 191 cells occurs at $P=3{,}996{,}791$. The finite comparison model enumerates the smaller prime $r$ exactly and estimates the prime-cofactor count by $(4P+4)/(r\log(P^2/r))$.

## Archived Perron smoothing experiment

```sh
node perron_section6.cjs --self-test
node perron_section6.cjs --root 104309 --scales 8 --out-dir pilot
node perron_row_sign_null.cjs
```

These scripts reproduce the earlier sharp-versus-Gaussian comparison with $a=1/4$, $b=0.98$, and $c=0.90$. The pilot runs one root at $8\tau$. Use `--cohort` for the 96 middle-band roots and choose a fresh output directory to preserve previous results. The row-sign calculation gives a middle-band reference correlation of $-0.84904135$.

## Checksums

`SHA256SUMS` records the earlier release, including its README and `pair_weighted_square_shells.tex`. The current checkout contains the revised verifiers and omits that earlier manuscript. To check an archived data file against its entry, run `sha256sum richert_semiprime_three_bands_191.csv` on Unix-like systems or `Get-FileHash richert_semiprime_three_bands_191.csv -Algorithm SHA256` in PowerShell.

## License

Code: MIT. Note and data: CC-BY 4.0.
