# Reproducibility files

Michael M. Ross, *A Pair-Weighted Sieve and Four-Survivor Certificates Between P² and (P+2)²*.

Extract into an empty directory with a standard tar reader. On Windows, macOS or Linux:

    tar -xf pair_weighted_square_shells.tar

Run the commands below in that directory. The programs require Node.js 18 or newer and use the standard library. The manuscript can be built with two passes of pdflatex.

    pdflatex pair_weighted_square_shells.tex
    pdflatex pair_weighted_square_shells.tex

## Sieve bounds

    node pair_credit_constants.cjs
    node sharp_shell_checkpoint.cjs
    node richert_nonconvex_refinement.cjs --global

The first command encloses the one-body margin and positive pair credit. At the Bourgain level its lower endpoints add to 0.115558265. The second evaluates the roughness optimization for convex tags at b=0.9999. The last verifies the 79 interior roughness strips and calls the 58-strip exterior certificate. Together these give a global upper bound of 0.040785656 for admissible measurable additive tags at the original level 9/7.

## Four-survivor certificates

    node square_anchor_four.cjs 419 2
    node square_anchor_four.cjs --lp881

The 419 command checks 1,440 initial branches and their necessary subdivisions at 19 and 23; allow several minutes. Every leaf has at least four survivors. The 881 command independently checks the explicit rational cover after fixing successive actual phases through 59, and the integer lower certificate after fixing 61. The deficit is 3976/1326 at 59. The lower bound is 873/256 at 61. The unrestricted four-survivor question at 881 remains open.

## Semiprime audit

    node three_band_tables.cjs
    node three_band_semiprime_audit.cjs --check

The first command reconstructs the three-band tables from the two CSV files and cross-checks all 191 prime and terminal-semiprime counts. The second enumerates the twin roots and recomputes every main-text row. To generate a new CSV, redirect the second program's standard output without the --check option.

The main-text data use the right-closed interval (P²,(P+2)²] with a=4/15 and b=0.9999. The open interval loses the upper twin-prime square, with weight one. The smaller prime in the finite comparison model is enumerated exactly. The prime-cofactor count is replaced by L/[r log(P²/r)].

## Smoothing appendix

    node perron_section6.cjs --self-test
    node perron_section6.cjs --root 104309 --scales 8 --out-dir pilot
    node three_band_tables.cjs
    node perron_row_sign_null.cjs

These calculations use a=1/4, b=0.98 and c=0.90. The archived per-root results provide both sharp and Gaussian-smoothed components. The Gaussian program can also compute ten widths across the 96 middle-band roots with --cohort. Its output files are replaced in the selected output directory. The row-sign program calculates the correlation from the expected covariance matrix analytically; the middle-band value is −0.84904135.

## Contents and integrity

All numerical work uses unsuffixed input files next to the programs. The CSVs retain their numerical fields and order; decimal formatting and line endings have been standardized. The scripts for the main-text semiprime check and expected random-sign covariance operate independently of the stored per-root figures. SHA256SUMS contains hashes of all other members. For example, in Unix-like environments:

    sha256sum -c SHA256SUMS

PowerShell users can inspect an individual digest with Get-FileHash.
